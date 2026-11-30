// MBD-NL clusters on the device (vdw_type = mbd-nl, vdw_nl_device): for each centre handed over, what
// mbd_nl_cluster (src/mbd_nl.f90) does on the host -- the coupled-oscillator matrix C of its cluster, the
// eigendecomposition C = V diag(lambda) V^T, the energy 1/2 sum_p |u_p|^2 sqrt(lambda_p) - 3/2 omega_centre, dE/dC
// = G = 1/2 V Y V^T with Y_pq = u_p.u_q / (s_p + s_q), and G contracted with dC over the member pairs.
//
// The host gathers every cluster into flat member arrays (mbd_nl_gather); they go up once, in that layout. Centres
// are bucketed by member count so that each cuSOLVER batched eigensolver call (cusolverDnXsyevBatched) holds
// matrices of one size: nothing is padded. A bucket larger than MBD_NL_CHUNK centres is split. mbd_nl_gpu_launch
// hands the queueing to a worker thread and returns at once, so the host threads can solve the remaining clusters:
// for matrices above 128 rows the batched eigensolver blocks its caller until it is nearly done (0.25 of 0.31 s a
// call at 24300 atoms on a GH200), which on the calling thread kept host and device from overlapping.
// mbd_nl_gpu_wait joins the worker, syncs and brings the results down. Each member's gradient sums over its partners in a fixed
// order and the energy is a fixed tree, so a run reproduces itself; the eigensolver is not LAPACK's, so device and
// host agree to round-off.
//
// cuSOLVER only: hipSOLVER has no batched syevd. On any other target mbd_nl_gpu_available() is 0 and the host
// solves every cluster.
#include "gap_gpu.h"
#include "gpu_backend.h"
#include "gpu_common.h"

#include <thread>
#include <vector>

#if defined(HOP_TARGET_CUDA) || defined(CUDA)
#include <hipsolver/hipsolver.h>
#define MBD_NL_DEVICE 1
#else
#define MBD_NL_DEVICE 0
#endif

// cusolverDnXsyevBatched runs out of workspace at 24300 matrices of 128 (gst_mbd-nl_eig-bench_gh200) and is no
// faster per matrix above a few thousand; larger clusters take fewer at a time, C, Y and G within MBD_NL_CHUNK_BYTES.
#define MBD_NL_CHUNK 4096
#define MBD_NL_CHUNK_BYTES 2.0e9
#define MBD_NL_REDUCE_TPB 128

namespace mbd_nl_gpu {

#if MBD_NL_DEVICE

struct context {
  bool ready = false;
  hipStream_t stream;
  hipblasHandle_t blas;
  hipsolverHandle_t solver;
  hipsolverDnParams_t params;
  hipEvent_t started;
  hipEvent_t finished;
  // members, in the host's flat layout
  size_t cap_members = 0;
  double* xm = nullptr; // 3 x members, from the centre
  double* alpha = nullptr;
  double* c6 = nullptr;
  double* r_vdw = nullptr;
  double* w = nullptr;
  double* de_dx = nullptr; // 3 x members
  double* de_dalpha = nullptr;
  double* de_dc6 = nullptr;
  double* de_dr = nullptr;
  double* de_dw = nullptr;
  // centres
  size_t cap_centres = 0;
  int* m_first = nullptr;
  double* energy = nullptr;
  int* info = nullptr;
  int* order = nullptr; // centres bucketed by size
  // one chunk of matrices
  size_t cap_matrix = 0;
  double* mat = nullptr; // C, then V
  double* y = nullptr;
  double* g = nullptr;
  size_t cap_lambda = 0;
  double* lambda = nullptr;
  size_t cap_solver_info = 0;
  int* solver_info = nullptr;
  size_t cap_work = 0;
  void* work = nullptr;
  std::vector<char> host_work;
  // what the next wait() copies down
  int n_centres = 0;
  size_t n_members = 0;
  bool gradients = false;
  std::thread worker;
};

static context g_ctx;

template <class T> static void grow(T** p, size_t* cap, size_t n) {
  if (n <= *cap)
    return;
  if (*p)
    gpuErrchk(hipFree(*p));
  gpuErrchk(hipMalloc((void**) p, n * sizeof(T)));
  *cap = n;
}

static void ensure_members(context& c, size_t n) {
  if (n <= c.cap_members)
    return;
  double** arrays[] = {&c.alpha, &c.c6, &c.r_vdw, &c.w, &c.de_dalpha, &c.de_dc6, &c.de_dr, &c.de_dw};
  for (double** a : arrays) {
    if (*a)
      gpuErrchk(hipFree(*a));
    gpuErrchk(hipMalloc((void**) a, n * sizeof(double)));
  }
  double** vectors[] = {&c.xm, &c.de_dx};
  for (double** a : vectors) {
    if (*a)
      gpuErrchk(hipFree(*a));
    gpuErrchk(hipMalloc((void**) a, 3 * n * sizeof(double)));
  }
  c.cap_members = n;
}

static void ensure_centres(context& c, size_t n) {
  if (n <= c.cap_centres)
    return;
  if (c.m_first) {
    gpuErrchk(hipFree(c.m_first));
    gpuErrchk(hipFree(c.energy));
    gpuErrchk(hipFree(c.info));
    gpuErrchk(hipFree(c.order));
  }
  gpuErrchk(hipMalloc((void**) &c.m_first, n * sizeof(int)));
  gpuErrchk(hipMalloc((void**) &c.energy, n * sizeof(double)));
  gpuErrchk(hipMalloc((void**) &c.info, n * sizeof(int)));
  gpuErrchk(hipMalloc((void**) &c.order, n * sizeof(int)));
  c.cap_centres = n;
}

static void ensure_matrices(context& c, size_t batch, int n3) {
  size_t elems = batch * (size_t) n3 * n3;
  if (elems > c.cap_matrix) {
    if (c.mat) {
      gpuErrchk(hipFree(c.mat));
      gpuErrchk(hipFree(c.y));
      gpuErrchk(hipFree(c.g));
    }
    gpuErrchk(hipMalloc((void**) &c.mat, elems * sizeof(double)));
    gpuErrchk(hipMalloc((void**) &c.y, elems * sizeof(double)));
    gpuErrchk(hipMalloc((void**) &c.g, elems * sizeof(double)));
    c.cap_matrix = elems;
  }
  grow(&c.lambda, &c.cap_lambda, batch * (size_t) n3);
  grow(&c.solver_info, &c.cap_solver_info, batch);
}

static void init(context& c) {
  if (c.ready)
    return;
  gpuErrchk(hipStreamCreate(&c.stream));
  hipblasCreate(&c.blas);
  hipblasSetStream(c.blas, c.stream);
  if (hipsolverDnCreate(&c.solver) != HIPSOLVER_STATUS_SUCCESS ||
      hipsolverSetStream(c.solver, c.stream) != HIPSOLVER_STATUS_SUCCESS ||
      hipsolverDnCreateParams(&c.params) != HIPSOLVER_STATUS_SUCCESS) {
    fprintf(stderr, "MBD-NL: could not set up cuSOLVER\n");
    exit(1);
  }
  gpuErrchk(hipEventCreate(&c.started));
  gpuErrchk(hipEventCreate(&c.finished));
  c.ready = true;
}

TG_INLINE_FUNCTION double fermi(double r, double s_vdw, double a_damp) {
  return 1.0 / (1.0 + exp(-a_damp * (r / s_vdw - 1.0)));
}

// Energy and info of one centre per block. A raw launch: a floating-point sum in a fixed tree, which the parallel_for
// layer would let Kokkos reassociate.
__global__ void energy_kernel(int n3, const double* mat, const double* lambda, const int* solver_info, const int* order,
                              const int* m_first, const double* c6, const double* alpha, double* energy, int* info) {
  __shared__ double part[MBD_NL_REDUCE_TPB];
  const int b = blockIdx.x;
  const long long per = (long long) n3 * n3;
  const double* v = mat + b * per;
  const double* l = lambda + (long long) b * n3;
  double s = 0.0;
  for (int p = threadIdx.x; p < n3; p += blockDim.x) {
    const double u2 = v[(long long) p * n3] * v[(long long) p * n3] + v[(long long) p * n3 + 1] * v[(long long) p * n3 + 1] +
                      v[(long long) p * n3 + 2] * v[(long long) p * n3 + 2];
    s += u2 * sqrt(fmax(l[p], 0.0));
  }
  part[threadIdx.x] = s;
  __syncthreads();
  for (int h = blockDim.x / 2; h > 0; h /= 2) {
    if (threadIdx.x < h)
      part[threadIdx.x] += part[threadIdx.x + h];
    __syncthreads();
  }
  if (threadIdx.x == 0) {
    const int centre = order[b];
    const int m0 = m_first[centre];
    const double o = 4.0 * c6[m0] / (3.0 * alpha[m0] * alpha[m0]);
    energy[centre] = 0.5 * part[0] - 1.5 * o;
    // the eigenvalues come back in ascending order
    info[centre] = (solver_info[b] != 0 || l[0] <= 0.0) ? 1 : 0;
  }
}

// One chunk of one bucket: the centres order[first .. first + batch - 1], each with nm members.
static void solve_chunk(context& c, int first, int batch, int nm, double beta, double a_damp, bool gradients) {
  const int n3 = 3 * nm;
  const long long per = (long long) n3 * n3;
  hipStream_t* st = &c.stream;
  ensure_matrices(c, batch, n3);
  const double* xm = c.xm;
  const double* alpha = c.alpha;
  const double* c6 = c.c6;
  const double* r_vdw = c.r_vdw;
  const double* w = c.w;
  const int* m_first = c.m_first;
  const int* order = c.order + first;
  double* mat = c.mat;

  // C: omega_j^2 on the diagonal blocks, omega_j omega_k sqrt(alpha_j alpha_k) w_j w_k f_jk T_jk off them
  tg_parallel_for_long(
      "mbd_nl_build_c", (long long) batch * per, st, TG_LAMBDA(const long long idx) {
        const int b = (int) (idx / per);
        const int col = (int) ((idx % per) / n3);
        const int row = (int) (idx % n3);
        const int j = row / 3;
        const int k = col / 3;
        const int p = row % 3;
        const int q = col % 3;
        const int m0 = m_first[order[b]];
        const double oj = 4.0 * c6[m0 + j] / (3.0 * alpha[m0 + j] * alpha[m0 + j]);
        double v = 0.0;
        if (j == k) {
          v = (p == q) ? oj * oj : 0.0;
        } else {
          const double ok = 4.0 * c6[m0 + k] / (3.0 * alpha[m0 + k] * alpha[m0 + k]);
          double rv[3];
          for (int d = 0; d < 3; d++)
            rv[d] = xm[3 * (m0 + j) + d] - xm[3 * (m0 + k) + d];
          const double r2 = rv[0] * rv[0] + rv[1] * rv[1] + rv[2] * rv[2];
          const double r = sqrt(r2);
          const double f = fermi(r, beta * (r_vdw[m0 + j] + r_vdw[m0 + k]), a_damp);
          const double t = ((p == q) ? 1.0 / (r2 * r) : 0.0) - 3.0 * rv[p] * rv[q] / (r2 * r2 * r);
          v = sqrt(alpha[m0 + j] * alpha[m0 + k]) * oj * ok * w[m0 + j] * w[m0 + k] * f * t;
        }
        mat[idx] = v;
      });

  size_t dev_bytes = 0;
  size_t host_bytes = 0;
  if (cusolverDnXsyevBatched_bufferSize(c.solver, c.params, HIPSOLVER_EIG_MODE_VECTOR, HIPSOLVER_FILL_MODE_LOWER, n3, CUDA_R_64F,
                                        mat, n3, CUDA_R_64F, c.lambda, CUDA_R_64F, &dev_bytes, &host_bytes,
                                        batch) != HIPSOLVER_STATUS_SUCCESS) {
    fprintf(stderr, "MBD-NL: cusolverDnXsyevBatched_bufferSize failed\n");
    exit(1);
  }
  if (dev_bytes > c.cap_work) {
    if (c.work)
      gpuErrchk(hipFree(c.work));
    gpuErrchk(hipMalloc(&c.work, dev_bytes));
    c.cap_work = dev_bytes;
  }
  if (host_bytes > c.host_work.size())
    c.host_work.resize(host_bytes);
  if (cusolverDnXsyevBatched(c.solver, c.params, HIPSOLVER_EIG_MODE_VECTOR, HIPSOLVER_FILL_MODE_LOWER, n3, CUDA_R_64F, mat, n3,
                             CUDA_R_64F, c.lambda, CUDA_R_64F, c.work, dev_bytes, host_bytes > 0 ? c.host_work.data() : nullptr,
                             host_bytes, c.solver_info, batch) != HIPSOLVER_STATUS_SUCCESS) {
    fprintf(stderr, "MBD-NL: cusolverDnXsyevBatched failed\n");
    exit(1);
  }

  // energy and info: one block per centre, a fixed tree over the modes
  {
    const double* lambda = c.lambda;
    const int* solver_info = c.solver_info;
    double* energy = c.energy;
    int* info = c.info;
    const int tpb = MBD_NL_REDUCE_TPB;
    dim3 grid(batch, 1, 1);
    dim3 block(tpb, 1, 1);
    TG_CHECK_LAUNCH("mbd_nl_energy", grid, block, "batch", batch);
    energy_kernel<<<grid, block, 0, *st>>>(n3, mat, lambda, solver_info, order, m_first, c6, alpha, energy, info);
  }
  if (!gradients)
    return;

  // Y_pq = u_p.u_q / (s_p + s_q), u_p = the centre's three rows of eigenvector p
  {
    const double* lambda = c.lambda;
    double* y = c.y;
    tg_parallel_for_long(
        "mbd_nl_y", (long long) batch * per, st, TG_LAMBDA(const long long idx) {
          const int b = (int) (idx / per);
          const int q = (int) ((idx % per) / n3);
          const int p = (int) (idx % n3);
          const double* v = mat + (long long) b * per;
          const double* l = lambda + (long long) b * n3;
          const double uu = v[(long long) p * n3] * v[(long long) q * n3] + v[(long long) p * n3 + 1] * v[(long long) q * n3 + 1] +
                            v[(long long) p * n3 + 2] * v[(long long) q * n3 + 2];
          y[idx] = uu / (sqrt(fmax(l[p], 0.0)) + sqrt(fmax(l[q], 0.0)));
        });
  }

  // G = 1/2 V Y V^T, two strided batched products: g = V Y, then y = 1/2 g V^T
  const double one = 1.0;
  const double half = 0.5;
  const double zero = 0.0;
  hipblasDgemmStridedBatched(c.blas, HIPBLAS_OP_N, HIPBLAS_OP_N, n3, n3, n3, &one, mat, n3, per, c.y, n3, per, &zero, c.g, n3, per,
                             batch);
  hipblasDgemmStridedBatched(c.blas, HIPBLAS_OP_N, HIPBLAS_OP_T, n3, n3, n3, &half, c.g, n3, per, mat, n3, per, &zero, c.y, n3, per,
                             batch);

  // one member per thread: its partners in order, then omega -> alpha, C6
  {
    const double* gmat = c.y;
    double* de_dx = c.de_dx;
    double* de_dalpha = c.de_dalpha;
    double* de_dc6 = c.de_dc6;
    double* de_dr = c.de_dr;
    double* de_dw = c.de_dw;
    tg_parallel_for(
        "mbd_nl_pairs", batch * nm, st, TG_LAMBDA(const int idx) {
          const int b = idx / nm;
          const int j = idx % nm;
          const int m0 = m_first[order[b]];
          const double* gb = gmat + (long long) b * per;
          const int jb = 3 * j;
          const double aj = alpha[m0 + j];
          const double oj = 4.0 * c6[m0 + j] / (3.0 * aj * aj);
          double dx[3] = {0.0, 0.0, 0.0};
          double d_omega =
              2.0 * oj *
              (gb[(long long) jb * n3 + jb] + gb[(long long) (jb + 1) * n3 + jb + 1] + gb[(long long) (jb + 2) * n3 + jb + 2]);
          double d_alpha = 0.0;
          double d_r = 0.0;
          double d_w = 0.0;
          for (int k = 0; k < nm; k++) {
            if (k == j)
              continue;
            const int kb = 3 * k;
            const double ak = alpha[m0 + k];
            const double ok = 4.0 * c6[m0 + k] / (3.0 * ak * ak);
            double rv[3];
            for (int d = 0; d < 3; d++)
              rv[d] = xm[3 * (m0 + j) + d] - xm[3 * (m0 + k) + d];
            const double r2 = rv[0] * rv[0] + rv[1] * rv[1] + rv[2] * rv[2];
            const double r = sqrt(r2);
            const double r3 = r2 * r;
            const double r5 = r3 * r2;
            const double s_vdw = beta * (r_vdw[m0 + j] + r_vdw[m0 + k]);
            const double f = fermi(r, s_vdw, a_damp);
            double gt = 0.0;
            double gdt[3] = {0.0, 0.0, 0.0};
            for (int q = 0; q < 3; q++) {
              for (int p = 0; p < 3; p++) {
                const double gpq = gb[(long long) (kb + q) * n3 + jb + p];
                const double t = ((p == q) ? 1.0 / r3 : 0.0) - 3.0 * rv[p] * rv[q] / r5;
                gt += gpq * t;
                for (int cc = 0; cc < 3; cc++) {
                  double dt = -5.0 * t * rv[cc] / r2;
                  if (p == q)
                    dt += 2.0 * rv[cc] / r5;
                  if (p == cc)
                    dt -= 3.0 * rv[q] / r5;
                  if (q == cc)
                    dt -= 3.0 * rv[p] / r5;
                  gdt[cc] += gpq * dt;
                }
              }
            }
            const double mw = sqrt(aj * ak) * oj * ok;
            const double m = mw * w[m0 + j] * w[m0 + k];
            const double df_dr = a_damp / s_vdw * f * (1.0 - f);
            const double df_ds = -a_damp * r / (s_vdw * s_vdw) * f * (1.0 - f);
            for (int d = 0; d < 3; d++)
              dx[d] += 2.0 * m * (f * gdt[d] + gt * df_dr * rv[d] / r);
            d_omega += 2.0 * f * gt * m / oj;
            d_alpha += f * gt * m / aj;
            d_w += 2.0 * f * gt * mw * w[m0 + k];
            d_r += 2.0 * m * gt * df_ds * beta;
          }
          if (j == 0)
            d_omega -= 1.5;
          const int mj = m0 + j;
          for (int d = 0; d < 3; d++)
            de_dx[3 * mj + d] = dx[d];
          // omega = 4 C6 / (3 alpha^2)
          de_dalpha[mj] = d_alpha - 2.0 * d_omega * oj / aj;
          de_dc6[mj] = d_omega * oj / c6[mj];
          de_dr[mj] = d_r;
          de_dw[mj] = d_w;
        });
  }
}

// Bucket the centres handed over by member count (a counting sort, centres in order within a bucket) and queue
// every bucket, a chunk at a time.
static void enqueue(context& c, int n_centres, int n_members, const int* n_mem, const int* m_first, const int* todo,
                    const double* xm, const double* alpha, const double* c6, const double* r_vdw, const double* w, double beta,
                    double a_damp, bool gradients) {
  init(c);
  ensure_members(c, n_members > 0 ? n_members : 1);
  ensure_centres(c, n_centres > 0 ? n_centres : 1);
  c.n_centres = n_centres;
  c.n_members = n_members;
  c.gradients = gradients;
  gpuErrchk(hipEventRecord(c.started, c.stream));
  gpuErrchk(hipEventRecord(c.finished, c.stream));
  int max_nm = 0;
  for (int i = 0; i < n_centres; i++)
    if (todo[i] && n_mem[i] > max_nm)
      max_nm = n_mem[i];
  if (max_nm == 0)
    return;
  std::vector<int> count(max_nm + 2, 0);
  for (int i = 0; i < n_centres; i++)
    if (todo[i])
      count[n_mem[i] + 1]++;
  for (int nm = 1; nm <= max_nm + 1; nm++)
    count[nm] += count[nm - 1];
  std::vector<int> first(count.begin(), count.end());
  std::vector<int> order(count[max_nm + 1]);
  for (int i = 0; i < n_centres; i++)
    if (todo[i])
      order[count[n_mem[i]]++] = i;

  hipStream_t st = c.stream;
  gpuErrchk(hipMemcpyAsync(c.xm, xm, 3 * (size_t) n_members * sizeof(double), hipMemcpyHostToDevice, st));
  gpuErrchk(hipMemcpyAsync(c.alpha, alpha, (size_t) n_members * sizeof(double), hipMemcpyHostToDevice, st));
  gpuErrchk(hipMemcpyAsync(c.c6, c6, (size_t) n_members * sizeof(double), hipMemcpyHostToDevice, st));
  gpuErrchk(hipMemcpyAsync(c.r_vdw, r_vdw, (size_t) n_members * sizeof(double), hipMemcpyHostToDevice, st));
  gpuErrchk(hipMemcpyAsync(c.w, w, (size_t) n_members * sizeof(double), hipMemcpyHostToDevice, st));
  gpuErrchk(hipMemcpyAsync(c.m_first, m_first, (size_t) n_centres * sizeof(int), hipMemcpyHostToDevice, st));
  gpuErrchk(hipMemcpyAsync(c.order, order.data(), order.size() * sizeof(int), hipMemcpyHostToDevice, st));
  // pageable sources: the copies are staged before the calls return, so the vectors may go
  for (int nm = 1; nm <= max_nm; nm++) {
    const double bytes = 3.0 * 8.0 * (3.0 * nm) * (3.0 * nm);
    int chunk = (int) (MBD_NL_CHUNK_BYTES / bytes);
    chunk = chunk < 1 ? 1 : (chunk > MBD_NL_CHUNK ? MBD_NL_CHUNK : chunk);
    for (int b0 = first[nm]; b0 < first[nm + 1]; b0 += chunk) {
      const int batch = (first[nm + 1] - b0 < chunk) ? first[nm + 1] - b0 : chunk;
      solve_chunk(c, b0, batch, nm, beta, a_damp, gradients);
    }
  }
  gpuErrchk(hipEventRecord(c.finished, c.stream));
}

// The host arrays must stay put until wait() returns: the worker reads them.
static void launch(context& c, int n_centres, int n_members, const int* n_mem, const int* m_first, const int* todo,
                   const double* xm, const double* alpha, const double* c6, const double* r_vdw, const double* w, double beta,
                   double a_damp, bool gradients) {
  int device = 0;
  gpuErrchk(hipGetDevice(&device));
  c.worker = std::thread([=, &c]() {
    gpuErrchk(hipSetDevice(device));
    enqueue(c, n_centres, n_members, n_mem, m_first, todo, xm, alpha, c6, r_vdw, w, beta, a_damp, gradients);
  });
}

static void wait(context& c, double* energy, int* info, double* de_dx, double* de_dalpha, double* de_dc6, double* de_dr,
                 double* de_dw, double* device_seconds) {
  if (c.worker.joinable())
    c.worker.join();
  gpuErrchk(hipStreamSynchronize(c.stream));
  float ms = 0.0f;
  gpuErrchk(hipEventElapsedTime(&ms, c.started, c.finished));
  *device_seconds = 1.0e-3 * ms;
  if (c.n_centres == 0)
    return;
  gpuErrchk(hipMemcpy(energy, c.energy, (size_t) c.n_centres * sizeof(double), hipMemcpyDeviceToHost));
  gpuErrchk(hipMemcpy(info, c.info, (size_t) c.n_centres * sizeof(int), hipMemcpyDeviceToHost));
  if (!c.gradients || c.n_members == 0)
    return;
  gpuErrchk(hipMemcpy(de_dx, c.de_dx, 3 * c.n_members * sizeof(double), hipMemcpyDeviceToHost));
  gpuErrchk(hipMemcpy(de_dalpha, c.de_dalpha, c.n_members * sizeof(double), hipMemcpyDeviceToHost));
  gpuErrchk(hipMemcpy(de_dc6, c.de_dc6, c.n_members * sizeof(double), hipMemcpyDeviceToHost));
  gpuErrchk(hipMemcpy(de_dr, c.de_dr, c.n_members * sizeof(double), hipMemcpyDeviceToHost));
  gpuErrchk(hipMemcpy(de_dw, c.de_dw, c.n_members * sizeof(double), hipMemcpyDeviceToHost));
}

#endif // MBD_NL_DEVICE

} // namespace mbd_nl_gpu

extern "C" {

// 1 when this build can solve MBD-NL clusters on the device.
int mbd_nl_gpu_available() {
  return MBD_NL_DEVICE;
}

// Queues the clusters of the centres with todo[i] != 0 and returns. The arrays are mbd_nl_clusters_t's (m_first
// 0-based offsets into the member arrays); atomic units.
void mbd_nl_gpu_launch(int n_centres, int n_members, const int* n_mem, const int* m_first, const int* todo, const double* xm,
                       const double* alpha, const double* c6, const double* r_vdw, const double* w, double beta, double a_damp,
                       int do_gradients) {
#if MBD_NL_DEVICE
  mbd_nl_gpu::launch(mbd_nl_gpu::g_ctx, n_centres, n_members, n_mem, m_first, todo, xm, alpha, c6, r_vdw, w, beta, a_damp,
                     do_gradients != 0);
#else
  (void) n_centres, (void) n_members, (void) n_mem, (void) m_first, (void) todo, (void) xm, (void) alpha, (void) c6;
  (void) r_vdw, (void) w, (void) beta, (void) a_damp, (void) do_gradients;
#endif
}

// Waits for the queued clusters and copies the results down, full length: only the entries of the centres handed
// over, and of their members, hold results. device_seconds: the device's time on them, upload to last kernel.
void mbd_nl_gpu_wait(double* energy, int* info, double* de_dx, double* de_dalpha, double* de_dc6, double* de_dr, double* de_dw,
                     double* device_seconds) {
#if MBD_NL_DEVICE
  mbd_nl_gpu::wait(mbd_nl_gpu::g_ctx, energy, info, de_dx, de_dalpha, de_dc6, de_dr, de_dw, device_seconds);
#else
  (void) energy, (void) info, (void) de_dx, (void) de_dalpha, (void) de_dc6, (void) de_dr, (void) de_dw;
  *device_seconds = 0.0;
#endif
}

} // extern "C"
