// The three-body descriptor.
//
// Kept as .cc, and so compiled with $(CC) rather than $(CU), because it needs
// -std=c++20 for <numbers> and <bit>.
#include "gpu_common.h"
#include "gap_gpu.h"

#include <numbers>
#include <iostream>
#include <iomanip>
#include <bit>
#include <chrono>


//stupid thing needed to have 0 starting exponential printing, debug only to compare with fortran exponential notation.

class Double {
public:
  Double(double x) : value(x) {
  }
  const double value;
};

std::ostream& operator<<(std::ostream& stream, const Double& x) {
  // So that the log does not scream
  if (x.value == 0.) {
    stream << 0.;
    return stream;
  }

  int exponent = floor(log10(std::abs(x.value)));
  double base = x.value / pow(10, exponent);

  // Transform here
  //base /= 10;
  //exponent += 1;
  if (exponent < 0)
    stream << base << 'E' << std::setw(3) << std::setfill('0') << std::internal << exponent; // Change the format as needed
  else
    stream << base << "E+" << std::setw(2) << std::setfill('0') << exponent; // Change the format as needed

  return stream;
}

enum kern_type { exp_k, pol_k };

void hip_check_error(hipError_t err) {
  //  std::cout<< "reported error is " <<	hipGetErrorString(err) <<std::flush << std::endl;
}


// pref(1:n_sparse) = 2.d0 * delta**2 * alphas(1:n_sparse) * cutoff(1:n_sparse)
__global__ void eval_pref(double* __restrict__ pref, const double* __restrict__ alpha, const double delta,
                          const double* __restrict__ cutoff, const int size) {
  auto tid = blockIdx.x * blockDim.x + threadIdx.x;
  // for (auto i = 0; i<= size/blockDim.x;++i)
  // {
  //   auto idx = tid + i*blockDim.x;
  //   if (idx < size)
  //     pref[idx] = 2.0 * ( delta * delta ) * alpha[idx] * cutoff[idx];
  // }

  auto idx = tid; // + i*blockDim.x;
  if (idx < size) {
    pref[idx] = 2.0 * (delta * delta) * alpha[idx] * cutoff[idx];
  }
}

__global__ void add_init_energy(double* __restrict__ arr, const double value, const int size, const int i_beg) {
  auto tid = i_beg - 1 + blockIdx.x * blockDim.x + threadIdx.x;
  if (tid < size && tid > i_beg - 2)
    arr[tid] += value;
}


void setup_kappas(int* kappas_array, const int n_sites, const int* n_neigh) {
  kappas_array[0] = 0;
  for (int i = 1; i < n_sites; ++i) {
    kappas_array[i] = kappas_array[i - 1] + n_neigh[i - 1];
    //    printf("for i %d, k starts at %d \n",i,kappas_array[i]);
    //    fflush(stdout);
  }
  //  printf("all kappas done \n");
  //  fflush(stdout);
}

// ---- The three-body kernel ------------------------------------------------
// One warp per site, TG_3B_WARPS sites a block:
//  1. The lanes compact the site's neighbours j >= 2 of species sp1 or sp2 within
//     rcut, in order, into the warp's shared memory (near_neighbors in gap.f90).
//  2. Each pair of them with one neighbour of each species is a triplet: the
//     lanes split its sparse points, sum s0 and g0..g2 as site_triplets does, and
//     reduce the four over the warp.
//  3. The site's energy, centre force and virial sum in shared memory, the
//     virial over the block's warps before the atomics.
// A site with more than TG_3B_NEAR such neighbours reads them from global
// memory in the same order: slower, the same result.
#ifndef TG_3B_WARPS
#define TG_3B_WARPS 4
#endif
#ifndef TG_3B_NEAR
#define TG_3B_NEAR 32
#endif

#ifdef CUDA
__device__ __forceinline__ unsigned long long ballot_3b(const bool p) {
  return __ballot_sync(0xffffffffu, p);
}
__device__ __forceinline__ void syncwarp_3b() {
  __syncwarp();
}
__device__ __forceinline__ double xor_3b(const double v, const int m) {
  return __shfl_xor_sync(0xffffffffu, v, m, warpSize);
}
#else
__device__ __forceinline__ unsigned long long ballot_3b(const bool p) {
  return __ballot(p);
}
__device__ __forceinline__ void syncwarp_3b() {
  __builtin_amdgcn_wave_barrier();
}
__device__ __forceinline__ double xor_3b(const double v, const int m) {
  return __shfl_xor(v, m, warpSize);
}
#endif

// The sum over the warp, in every lane. The butterfly adds the same two
// operands in both lanes of a pair at every step, so all lanes hold the same
// bits.
__device__ __forceinline__ double warp_sum_3b(double v) {
  for (int m = warpSize / 2; m != 0; m >>= 1) {
    v += xor_3b(v, m);
  }
  return v;
}

// Triplet (i; j, k), r12, x12 to atom j3 and r13, x13 to atom k3, by the whole
// warp. Shared acc: virial [0:9], centre force [9:12], energy [12], this
// triplet's neighbour forces [13:19], which it adds atomically.
template <bool do_forces, kern_type type>
__device__ __forceinline__ void triplet_3b(const double r12, const double* x12, const int j3, const double r13, const double* x13,
                                           const int k3, const double rcut, const double buffer, const int n_sparse,
                                           const double* __restrict__ qs, const double* __restrict__ pref, const double is2_0,
                                           const double is2_1, const double is2_2, const int lane, double* forces, double* acc) {
  const double pi = 3.14159265358979323846264338327950288419716939;
  double x23[3];
#pragma unroll
  for (int l = 0; l < 3; ++l) {
    x23[l] = x13[l] - x12[l];
  }
  const double r23 = sqrt(x23[0] * x23[0] + x23[1] * x23[1] + x23[2] * x23[2]);

  const double q0 = r12 + r13;
  const double q1 = (r12 - r13) * (r12 - r13);
  const double q2 = r23;

  double s0 = 0.0;
  double g0 = 0.0;
  double g1 = 0.0;
  double g2 = 0.0;
  for (int s = lane; s < n_sparse; s += warpSize) {
    const double x0 = q0 - qs[s];
    const double x1 = q1 - qs[s + n_sparse];
    const double x2 = q2 - qs[s + 2 * n_sparse];
    const double d0 = x0 * is2_0;
    const double d1 = x1 * is2_1;
    const double d2 = x2 * is2_2;
    const double pr = pref[s];
    double kd;
    if constexpr (type == pol_k) {
      const double rr = sqrt(x0 * d0 + x1 * d1 + x2 * d2);
      const double omr = fmax(1.0 - rr, 0.0);
      const double o3 = omr * omr * omr;
      s0 += pr * (o3 * omr * (4.0 * rr + 1.0));
      kd = -20.0 * pr * o3;
    } else {
      // The exp kernel's derivative is minus the kernel.
      const double w = pr * exp(-0.5 * (x0 * d0 + x1 * d1 + x2 * d2));
      s0 += w;
      kd = -w;
    }
    if constexpr (do_forces) {
      g0 += kd * d0;
      g1 += kd * d1;
      g2 += kd * d2;
    }
  }
  s0 = warp_sum_3b(s0);

  // The cutoff functions, after the loop so that they are not live in it.
  double fcut12 = 1.0;
  double fcut13 = 1.0;
  if (!(r12 < rcut - buffer)) {
    fcut12 = (cospi((r12 - rcut + buffer) / buffer) + 1.0) / 2.0;
  }
  if (!(r13 < rcut - buffer)) {
    fcut13 = (cospi((r13 - rcut + buffer) / buffer) + 1.0) / 2.0;
  }
  const double fcut = fcut12 * fcut13;
  if (lane == 0) {
    acc[12] += fcut * s0;
  }

  if constexpr (do_forces) {
    g0 = warp_sum_3b(g0);
    g1 = warp_sum_3b(g1);
    g2 = warp_sum_3b(g2);

    // Lanes 0, 1, 2 take one Cartesian component l each, so that only one
    // component's scalars are live in a lane.
    if (lane < 3) {
      const int l = lane;
      const double x12l = l == 0 ? x12[0] : (l == 1 ? x12[1] : x12[2]);
      const double x13l = l == 0 ? x13[0] : (l == 1 ? x13[1] : x13[2]);
      const double x23l = l == 0 ? x23[0] : (l == 1 ? x23[1] : x23[2]);
      const double x12r = x12l / r12;
      const double x13r = x13l / r13;
      const double x23r = x23l / r23;
      double dfcut12 = 0.0;
      double dfcut13 = 0.0;
      if (!(r12 < rcut - buffer)) {
        dfcut12 = sinpi((r12 - rcut + buffer) / buffer) / 2.0 * pi / buffer * x12r;
      }
      if (!(r13 < rcut - buffer)) {
        dfcut13 = sinpi((r13 - rcut + buffer) / buffer) / 2.0 * pi / buffer * x13r;
      }
      const double dfcut = fcut12 * dfcut13 + fcut13 * dfcut12;
      const double c = 2.0 * (r12 - r13);
      // The sums over the sparse points of the old per-point terms: atom 1 is
      // the centre, atoms 2 and 3 the neighbours j and k.
      const double t1 = s0 * dfcut - fcut * (g0 * (x12r + x13r) + g1 * c * (x12r - x13r));
      const double t2 = -s0 * fcut13 * dfcut12 - fcut * (-g0 * x12r - g1 * c * x12r + g2 * x23r);
      const double t3 = -s0 * fcut12 * dfcut13 - fcut * (-g0 * x13r + g1 * c * x13r - g2 * x23r);
      acc[9 + l] -= t1;
      atomicAdd(&(forces[j3 * 3 + l]), -t2);
      atomicAdd(&(forces[k3 * 3 + l]), -t3);
      acc[13 + l] = -t2;
      acc[16 + l] = -t3;
    }
    syncwarp_3b();
    // The force on the centre does not enter the virial. Element (a, b) takes
    // the (l, kk) = (a, b) and (b, a) halves of each neighbour's term, as
    // before; lanes 0..8 take one element each.
    if (lane < 9) {
      const int ra = lane / 3;
      const int rb = lane % 3;
      const double x12a = ra == 0 ? x12[0] : (ra == 1 ? x12[1] : x12[2]);
      const double x12b = rb == 0 ? x12[0] : (rb == 1 ? x12[1] : x12[2]);
      const double x13a = ra == 0 ? x13[0] : (ra == 1 ? x13[1] : x13[2]);
      const double x13b = rb == 0 ? x13[0] : (rb == 1 ? x13[1] : x13[2]);
      double v = acc[lane];
      v += 0.5 * acc[13 + ra] * x12b;
      v += 0.5 * acc[13 + rb] * x12a;
      v += 0.5 * acc[16 + ra] * x13b;
      v += 0.5 * acc[16 + rb] * x13a;
      acc[lane] = v;
    }
    syncwarp_3b();
  }
}

// Set per architecture in the architecture makefile, e.g. CC += -DTG_3B_MAXNREG=80.
// __maxnreg__ needs CUDA 12.4.
#if defined(TG_3B_MAXNREG) && defined(CUDART_VERSION) && CUDART_VERSION >= 12040
#define TG_3B_REGCAP __maxnreg__(TG_3B_MAXNREG)
#else
#define TG_3B_REGCAP
#endif

template <bool do_forces, kern_type type>
__global__ void TG_3B_REGCAP kernel_3b(const int n_sparse, const int n_sites, const int n_sites0, const int sp0, const int sp1,
                                       const int sp2, const double* __restrict__ rjs, const double* __restrict__ xyz,
                                       const int* __restrict__ n_neigh, const int* __restrict__ species,
                                       const int* __restrict__ neighbors_list, const int* __restrict__ neighbor_species,
                                       const int* __restrict__ kappas_array, const double rcut, const double buffer,
                                       const double* __restrict__ sigma, const double* __restrict__ qs,
                                       const double* __restrict__ pref, double* energies, double* forces, double* virial,
                                       const int i_beg) {
  __shared__ double near_r[TG_3B_WARPS][TG_3B_NEAR];
  __shared__ double near_x[TG_3B_WARPS][3][TG_3B_NEAR];
  __shared__ int near_sp[TG_3B_WARPS][TG_3B_NEAR];
  __shared__ int near_at[TG_3B_WARPS][TG_3B_NEAR];
  __shared__ double acc_s[TG_3B_WARPS][19];

  const int warp = threadIdx.x / warpSize;
  const int lane = threadIdx.x % warpSize;
  const int site = blockIdx.x * TG_3B_WARPS + warp;
  const int i = i_beg - 1 + site;
  // Uniform over the warp, so the warp collectives below see every lane.
  const bool active = site < n_sites && species[i] == sp0;

  double* acc = acc_s[warp];
  if (lane < 13) {
    acc[lane] = 0.0;
  }
  syncwarp_3b();
  int i3 = 0;

  if (active) {
    const double is2_0 = 1.0 / (sigma[0] * sigma[0]);
    const double is2_1 = 1.0 / (sigma[1] * sigma[1]);
    const double is2_2 = 1.0 / (sigma[2] * sigma[2]);
    const int k0 = kappas_array[i];
    const int nn_i = n_neigh[i];
    i3 = (neighbors_list[k0] - 1) % n_sites0;

    // Step 1: the in-range neighbours j >= 2 (offset 1 on), in order.
    int nn = 0;
    for (int base = 1; base < nn_i; base += warpSize) {
      const int j = base + lane;
      const int k = k0 + j;
      bool p = false;
      double r = 0.0;
      int sp = 0;
      if (j < nn_i) {
        r = rjs[k];
        sp = neighbor_species[k];
        p = r < rcut && (sp == sp1 || sp == sp2);
      }
      const unsigned long long m = ballot_3b(p);
      if (p) {
        const int pos = nn + __popcll(m & ((1ull << lane) - 1ull));
        if (pos < TG_3B_NEAR) {
          near_r[warp][pos] = r;
          near_x[warp][0][pos] = xyz[3 * k];
          near_x[warp][1][pos] = xyz[3 * k + 1];
          near_x[warp][2][pos] = xyz[3 * k + 2];
          near_sp[warp][pos] = sp;
          near_at[warp][pos] = (neighbors_list[k] - 1) % n_sites0;
        }
      }
      nn += __popcll(m);
    }
    syncwarp_3b();

    // Step 2: the triplets, as pairs of that list.
    if (nn <= TG_3B_NEAR) {
      for (int a = 0; a < nn; ++a) {
        const int spa = near_sp[warp][a];
        const double r12 = near_r[warp][a];
        const double x12[3] = {near_x[warp][0][a], near_x[warp][1][a], near_x[warp][2][a]};
        const int j3 = near_at[warp][a];
        for (int b = a + 1; b < nn; ++b) {
          const int spb = near_sp[warp][b];
          if (!((spa == sp1 && spb == sp2) || (spa == sp2 && spb == sp1))) {
            continue;
          }
          const double x13[3] = {near_x[warp][0][b], near_x[warp][1][b], near_x[warp][2][b]};
          triplet_3b<do_forces, type>(r12, x12, j3, near_r[warp][b], x13, near_at[warp][b], rcut, buffer, n_sparse, qs, pref, is2_0,
                                      is2_1, is2_2, lane, forces, acc);
        }
      }
    } else {
      for (int j = 1; j < nn_i; ++j) {
        const int k = k0 + j;
        const int spa = neighbor_species[k];
        const double r12 = rjs[k];
        if (!(r12 < rcut && (spa == sp1 || spa == sp2))) {
          continue;
        }
        const double x12[3] = {xyz[3 * k], xyz[3 * k + 1], xyz[3 * k + 2]};
        const int j3 = (neighbors_list[k] - 1) % n_sites0;
        for (int j2 = j + 1; j2 < nn_i; ++j2) {
          const int k2 = k0 + j2;
          const int spb = neighbor_species[k2];
          const double r13 = rjs[k2];
          if (!(r13 < rcut && ((spa == sp1 && spb == sp2) || (spa == sp2 && spb == sp1)))) {
            continue;
          }
          const double x13[3] = {xyz[3 * k2], xyz[3 * k2 + 1], xyz[3 * k2 + 2]};
          triplet_3b<do_forces, type>(r12, x12, j3, r13, x13, (neighbors_list[k2] - 1) % n_sites0, rcut, buffer, n_sparse, qs, pref,
                                      is2_0, is2_1, is2_2, lane, forces, acc);
        }
      }
    }
    syncwarp_3b();
    if (lane == 0) {
      energies[i] += acc[12];
    }
  }

  // Step 3.
  if constexpr (do_forces) {
    if (active && lane == 0) {
#pragma unroll
      for (int l = 0; l < 3; ++l) {
        atomicAdd(&(forces[i3 * 3 + l]), acc[9 + l]);
      }
    }
    __syncthreads();
    if (threadIdx.x < 9) {
      double v = 0.0;
#pragma unroll
      for (int w = 0; w < TG_3B_WARPS; ++w) {
        v += acc_s[w][threadIdx.x];
      }
      if (v != 0.0) {
        atomicAdd(&virial[threadIdx.x], v);
      }
    }
  }
}


#if 0
__global__ void sanity_check(const double* rjs, const int* neighbors_list, const int n_atom_pairs){


  printf("rjs is:\n");
  for (int i=0; i < n_atom_pairs; ++i)
  {
    if (i%10 == 0) printf("\n");
    printf("%.16f ",rjs[i]);
  }
  printf("neighbors list is:\n");
  for (int i=0; i < n_atom_pairs; ++i)
  {
    if (i%10 == 0) printf("\n");
    printf("%d ",neighbors_list[i]);
  }
}
#endif

//    __global__ void sanity_check(const double* rjs, const int* neighbors_list, const int n_atom_pairs){
__global__ void sanity_check(const int n_sparse, const int n_sites, const int n_atom_pairs, const int n_sites0, const int sp0,
                             const int sp1, const int sp2, const double* alpha, const double delta, const double* cutoff,
                             //host arrays
                             const double* rjs, const double* xyz, const int* n_neigh, const int* species,
                             const int* neighbors_list, const int* neighbor_species, const int* kappas_array, const double rcut,
                             const double buffer,
                             //const double e0   ,
                             //device array
                             const double* sigma, const double* qs, const double* pref_d,
                             //output arrays
                             double* energies, double* forces, double* virial) {
  printf("alpha is:\n");
  for (int i = 0; i < n_sparse; ++i) {
    if (i % 10 == 0)
      printf("\n");
    printf("%.16f ", alpha[i]);
  }
  printf("\ncutoff is:\n");
  for (int i = 0; i < n_sparse; ++i) {
    if (i % 10 == 0)
      printf("\n");
    printf("%.16f ", cutoff[i]);
  }
  printf("\nrjs is:\n");
  for (int i = 0; i < n_atom_pairs; ++i) {
    if (i % 10 == 0)
      printf("\n");
    printf("%.16f ", rjs[i]);
  }
  printf("\nxyz is:\n");
  for (int i = 0; i < 3 * n_atom_pairs; ++i) {
    if (i % 10 == 0)
      printf("\n");
    printf("%.16f ", xyz[i]);
  }
  printf("\nn_neigh is:\n");
  for (int i = 0; i < n_sites; ++i) {
    if (i % 10 == 0)
      printf("\n");
    printf("%d ", n_neigh[i]);
  }
  printf("\nspecies is:\n");
  for (int i = 0; i < n_sites; ++i) {
    if (i % 10 == 0)
      printf("\n");
    printf("%d ", species[i]);
  }
  printf("\nneighbors list is:\n");
  for (int i = 0; i < n_atom_pairs; ++i) {
    if (i % 10 == 0)
      printf("\n");
    printf("%d ", neighbors_list[i]);
  }
  printf("\nneighbors species is:\n");
  for (int i = 0; i < n_atom_pairs; ++i) {
    if (i % 10 == 0)
      printf("\n");
    printf("%d ", neighbor_species[i]);
  }
  printf("\nkappas is:\n");
  for (int i = 0; i < n_sites; ++i) {
    if (i % 10 == 0)
      printf("\n");
    printf("%d ", kappas_array[i]);
  }
  printf("\nsigma is:\n");
  for (int i = 0; i < 3; ++i) {
    if (i % 10 == 0)
      printf("\n");
    printf("%.16f ", sigma[i]);
  }
  printf("\nqs is:\n");
  for (int i = 0; i < 3 * n_sparse; ++i) {
    if (i % 10 == 0)
      printf("\n");
    printf("%.16f ", qs[i]);
  }
  printf("\npref_d is:\n");
  for (int i = 0; i < n_sparse; ++i) {
    if (i % 10 == 0)
      printf("\n");
    printf("%.16f ", pref_d[i]);
  }
}

void setup_3bresult_arrays(void** energies, void** forces, void** virial, const hipStream_t s, const bool do_forces,
                           const int n_sites, const int n_sites0) {
  printf("inside setup: nsites is %d, nsites0 is %d\n", n_sites, n_sites0);
  if (do_forces) {
    //3 seems to be hardcoded in allocate(forces) in original turbogap code.
    hip_check_error(hipMallocAsync(forces, n_sites0 * 3 * sizeof(double), s));
    hip_check_error(hipMemsetAsync(forces, 0, n_sites0 * 3 * sizeof(double), s));
    hip_check_error(hipMallocAsync(virial, 9 * sizeof(double), s));
    hip_check_error(hipMemsetAsync(virial, 0, 9 * sizeof(double), s));
  }
  hip_check_error(hipMallocAsync(energies, n_sites * n_sites * sizeof(double), s));
  hip_check_error(hipMemsetAsync(energies, 0, n_sites * n_sites * sizeof(double), s));
  printf("allocated energies at address %p \n", energies);
  {
    //using scope to override "global" threads, since this values are only used for initialization.
    //    auto threads = n_sites  < 1024 ? n_sites : 1024;
    //    auto grids = n_sites < 1024 ? 1 : n_sites/1024 +1;
    //    init_energy<<<grids,threads,0,s>>>(energies, e0, n_sites*n_sites);

    // double * energies_h;
    // hipHostMalloc((void**)&energies_h, n_sites*sizeof(double));
    // hipMemcpyAsync(energies_h, energies, n_sites*sizeof(double),hipMemcpyDeviceToHost ,s);
    // hipDeviceSynchronize();
  }
}

void cleanup_3bresult_arrays(void** energy_d, void** forces_d, void** virials_d, void** energy_h, void** forces_h, void** virials_h,
                             const hipStream_t s, const bool do_forces, const int n_sites, const int n_sites0) {
  if (do_forces) {
    hip_check_error(hipMemcpyAsync(*forces_h, *forces_d, n_sites0 * 3 * sizeof(double), hipMemcpyDeviceToHost, s));
    hip_check_error(hipFreeAsync(forces_d, s));
    hip_check_error(hipMemcpyAsync(*virials_h, *virials_d, 9 * sizeof(double), hipMemcpyDeviceToHost, s));
    hip_check_error(hipFreeAsync(virials_d, s));
  }
  hip_check_error(hipMemcpyAsync(*energy_h, *energy_d, n_sites0 * sizeof(double), hipMemcpyDeviceToHost, s));
  hip_check_error(hipFreeAsync(energy_d, s));
}

__global__ void print_kappas(int* kappas_array_d, const int n_sites) {
  auto tid = blockIdx.x * blockDim.x + threadIdx.x;
  if (tid < n_sites)
    printf("tid %d has kappa %d\n", tid, kappas_array_d[tid]);
}


void create_kappas(int* kappas_array_d, int* n_neigh_host, const hipStream_t s, const int n_sites) {
  int* kappas_array_h;
  hip_check_error(hipHostMalloc((void**) &kappas_array_h, n_sites * sizeof(int)));

  setup_kappas(kappas_array_h, n_sites, n_neigh_host);

  hip_check_error(hipMemcpyAsync(kappas_array_d, kappas_array_h, n_sites * sizeof(int), hipMemcpyHostToDevice, s));
  hip_check_error(hipStreamSynchronize(s));
  hip_check_error(hipHostFree(kappas_array_h));
  //    auto threads = n_sites  < 1024 ? n_sites : 1024;
  //    auto grids = n_sites < 1024 ? 1 : n_sites/1024 +1;
  //    print_kappas<<<grids,threads,0,s>>>(kappas_array_d, n_sites);

  //  hip_check_error(hipStreamSynchronize(s));
}


void gpu_3b_cc_2nd_try(

    const int n_sparse, const int n_sites, const int n_atom_pairs, const int n_sites0, const int sp0, const int sp1, const int sp2,
    const double* alpha, const double delta, const double e0, const double* cutoff, const hipStream_t s,
    //host arrays
    const double* rjs, const double* xyz, const int* n_neigh, const int* species, const int* neighbors_list,
    const int* neighbor_species, const bool do_forces, const double rcut, const double buffer,
    //device array
    const double* sigma, const double* qs, const kern_type kernel_type, double* energies, double* forces, double* virial,
    const int i_beg, const int i_end, const int* kappas_array_d) {
  // By attribute: hipGetDeviceProperties fills the whole struct, slowly.
  int device_id;
  hip_check_error(hipGetDevice(&device_id));
  int warp_size = 32;
  hip_check_error(hipDeviceGetAttribute(&warp_size, hipDeviceAttributeWarpSize, device_id));

  // pref(1:n_sparse) = 2 delta^2 alphas cutoff, ordered on the stream before the kernel.
  double* pref_d;
  hip_check_error(hipMallocAsync((void**) &pref_d, n_sparse * sizeof(double), s));
  eval_pref<<<(n_sparse + 256 - 1) / 256, 256, 0, s>>>(pref_d, alpha, delta, cutoff, n_sparse);

  if (e0 != 0) {
    auto threads = n_sites < 1024 ? n_sites : 1024;
    auto grids = n_sites < 1024 ? 1 : n_sites / 1024 + 1;
    add_init_energy<<<grids, threads, 0, s>>>(energies, e0, i_end, i_beg);
  }

  const int n_local = i_end - i_beg + 1;
  if (n_local > 0) {
    const int grids = (n_local + TG_3B_WARPS - 1) / TG_3B_WARPS;
    const int threads = TG_3B_WARPS * warp_size;
// Raw: a warp per site sharing memory, which tg_parallel_for does not carry.
#define TG_3B_LAUNCH(F, K)                                                                                                         \
  kernel_3b<F, K><<<grids, threads, 0, s>>>(n_sparse, n_local, n_sites0, sp0, sp1, sp2, rjs, xyz, n_neigh, species,                \
                                            neighbors_list, neighbor_species, kappas_array_d, rcut, buffer, sigma, qs, pref_d,     \
                                            energies, forces, virial, i_beg)
    switch (kernel_type) {
    case exp_k:
      if (do_forces) {
        TG_3B_LAUNCH(true, exp_k);
      } else {
        TG_3B_LAUNCH(false, exp_k);
      }
      break;
    case pol_k:
      if (do_forces) {
        TG_3B_LAUNCH(true, pol_k);
      } else {
        TG_3B_LAUNCH(false, pol_k);
      }
      break;
    }
#undef TG_3B_LAUNCH
  }

  hip_check_error(hipFreeAsync(pref_d, s));
  // Kept so that the caller's 3b timer measures the kernel.
  hip_check_error(hipStreamSynchronize(s));
}
extern "C" {
void gpu_3b(const int n_sparse, const int n_sites, const int n_atom_pairs, const int n_sites0, const int sp0, const int sp1,
            const int sp2, const double* alpha, const double delta, const double e0, const double* cutoff, const hipStream_t* s,
            //host arrays
            const double* rjs, const double* xyz, const int* n_neigh, const int* species, const int* neighbors_list,
            const int* neighbor_species, const bool do_forces, const double rcut, const double buffer, const double* sigma,
            const double* qs, const char* str, const int i_beg,
            const int i_end, //not sure is really needed though. need to check with nsites.
            double* energy, double* forces, double* virials, const int* kappas_array_d) {
  kern_type k;
  if (!strcmp(str, "pol")) {
    k = pol_k;
    //      printf("calling pol_k\n");
  } else if (!strcmp(str, "exp")) {
    k = exp_k;
    //      printf("calling exp_k\n");
  } else {
    printf("kernel type is not recognized!\n");
  }
  gpu_3b_cc_2nd_try(n_sparse, n_sites, n_atom_pairs, n_sites0, sp0, sp1, sp2, alpha, delta, e0, cutoff, *s, rjs, xyz, n_neigh,
                    species, neighbors_list, neighbor_species, do_forces, rcut, buffer, sigma, qs, k, energy, forces, virials,
                    i_beg, i_end, kappas_array_d);
}


void create_kappas_cwrap(int* kappas_array_d, int* n_neigh_host, const hipStream_t* s, const int n_sites) {
  create_kappas(kappas_array_d, n_neigh_host, *s, n_sites);
}

//allocate and 0 init device arrays
void setup_3bresult_arrays_cwrap(void** energy_d, void** forces_d, void** virials_d, const hipStream_t* s, const bool do_forces,
                                 const int n_sites, const int n_sites0) {
  //    printf("################### begin C interface: setup 3b array #############\n");
  setup_3bresult_arrays(energy_d, forces_d, virials_d, *s, do_forces, n_sites, n_sites0);
  hip_check_error(hipDeviceSynchronize());
}

//copy back device to host, deallocate device
void cleanup_3bresult_arrays_cwrap(void** energy_d, void** forces_d, void** virials_d, void** energy_h, void** forces_h,
                                   void** virials_h, const hipStream_t* s, const bool do_forces, const int n_sites,
                                   const int n_sites0) {
  hip_check_error(hipDeviceSynchronize());
  //    printf("################### begin C interface: cleanup 3b array #############\n");
  cleanup_3bresult_arrays(energy_d, forces_d, virials_d, energy_h, forces_h, virials_h, *s, do_forces, n_sites, n_sites0);
}
}
