// rjs and xyz from the positions, by build_neighbors_list's orthorhombic minimum
// image operation for operation, so bit for bit. _rn intrinsics fuse nothing the
// host does not: x86-64 has no FMA; on aarch64 gfortran fuses d + t**2, as
// add_sq does with TG_HOST_FMA. With check, nothing is written and *mismatch
// counts the pairs differing from rjs_d / xyz_d in any bit.
#include "gap_gpu.h"
#include "gpu_backend.h"
#include "gpu_common.h"
#include "gpu_scan.h"

#define tpb 64
#define GEOM_LANES 32

// d + t**2 as the host forms it.
TG_INLINE_FUNCTION double add_sq(double d, double t) {
#ifdef TG_HOST_FMA
  return __fma_rn(t, t, d);
#else
  return __dadd_rn(d, __dmul_rn(t, t));
#endif
}

TG_INLINE_FUNCTION double geom_component(double rj, double ri, double l) {
  double t = __dsub_rn(rj, ri);
  if (fabs(t) < l) {
    if (t <= 0.0)
      t = __dadd_rn(t, l);
  } else {
    double r = fmod(t, l);
    if (r < 0.0)
      r = __dadd_rn(r, l);
    t = r;
  }
  if (t > l / 2.0)
    t = __dsub_rn(t, l);
  return t;
}

extern "C" void gpu_pair_geometry(int i_beg, int i_end, int* n_neigh_d, int* neighbors_list_d, double* positions_d, double lx,
                                  double ly, double lz, double* rjs_d, double* xyz_d, bool check, unsigned long long* mismatch_d,
                                  hipStream_t* stream) {
  if (i_end < i_beg)
    return;
  int n = i_end - i_beg + 1;
  int* first_d;
  gpuErrchk(hipMallocAsync((void**) &first_d, sizeof(int) * n, stream[0]));
  gpuErrchk(hipMemcpyAsync(first_d, n_neigh_d + i_beg - 1, sizeof(int) * n, hipMemcpyDeviceToDevice, stream[0]));
  inclusiveScan(first_d, n, stream);
  tg_parallel_for(
      "turbogap_pair_geometry_first", n, stream, TG_LAMBDA(const int t) { first_d[t] -= n_neigh_d[i_beg - 1 + t]; }, tpb);
  // GEOM_LANES lanes per site, neighbouring lanes on neighbouring pairs.
  tg_parallel_for_long(
      "turbogap_pair_geometry", (long long) n * GEOM_LANES, stream,
      TG_LAMBDA(const long long t) {
        const int tid = (int) (t / GEOM_LANES);
        const int lane = (int) (t % GEOM_LANES);
        const int i = i_beg - 1 + tid;
        const int nn = n_neigh_d[i];
        const long long k0 = first_d[tid];
        const double xi = positions_d[3 * (long long) i];
        const double yi = positions_d[3 * (long long) i + 1];
        const double zi = positions_d[3 * (long long) i + 2];
        unsigned long long bad = 0;
        for (int kk = lane; kk < nn; kk += GEOM_LANES) {
          const long long k = k0 + kk;
          double dx = 0.0, dy = 0.0, dz = 0.0, d = 0.0;
          if (kk > 0) {
            const long long j = neighbors_list_d[k] - 1;
            dx = geom_component(positions_d[3 * j], xi, lx);
            dy = geom_component(positions_d[3 * j + 1], yi, ly);
            dz = geom_component(positions_d[3 * j + 2], zi, lz);
            d = add_sq(add_sq(add_sq(0.0, dx), dy), dz);
            d = __dsqrt_rn(d);
          }
          if (check) {
            if (__double_as_longlong(d) != __double_as_longlong(rjs_d[k]) ||
                __double_as_longlong(dx) != __double_as_longlong(xyz_d[3 * k]) ||
                __double_as_longlong(dy) != __double_as_longlong(xyz_d[3 * k + 1]) ||
                __double_as_longlong(dz) != __double_as_longlong(xyz_d[3 * k + 2]))
              bad++;
          } else {
            rjs_d[k] = d;
            xyz_d[3 * k] = dx;
            xyz_d[3 * k + 1] = dy;
            xyz_d[3 * k + 2] = dz;
          }
        }
        if (check && bad)
          TG_ATOMIC_ADD(mismatch_d, bad);
      },
      tpb);
  gpuErrchk(hipFreeAsync(first_d, stream[0]));
}
