// build_neighbors_list's orthorhombic, not-small cell list built on the device
// entry for entry: the same binning (get_distance from the box centre, then
// 1 + modulo(int(x/(L + tol)*m), m)), the same cells with the skips for one or
// two along an axis, each cell's sites from the highest index down, and the same
// early-out distance test. Two passes: count, then fill once the host has sized
// the list. _rn intrinsics, with d + t**2 fused only where the host fuses it.
#include "gap_gpu.h"
#include "gpu_backend.h"
#include "gpu_common.h"
#include "gpu_scan.h"

#define tpb 64

namespace {
struct nl_ws {
  double* pos = nullptr;
  int* cell_of = nullptr;
  int* cell_count = nullptr;
  int* cell_start = nullptr;
  int* cell_atoms = nullptr;
  int* do_list = nullptr;
  int* species = nullptr;
  int* n_neigh = nullptr;
  int* start = nullptr;
  size_t cap_n = 0, cap_cells = 0;
  int n = 0, mx = 0, my = 0, mz = 0;
  double lx = 0, ly = 0, lz = 0, tol = 0, rcut = 0;
};
nl_ws ws;

void grow_all(int n, int n_cells, hipStream_t* stream) {
  if (ws.cap_n < (size_t) n || !ws.pos) {
    for (void* p : {(void*) ws.pos, (void*) ws.cell_of, (void*) ws.cell_atoms, (void*) ws.do_list, (void*) ws.species,
                    (void*) ws.n_neigh, (void*) ws.start})
      if (p)
        gpuErrchk(hipFreeAsync(p, stream[0]));
    ws.cap_n = n + n / 8 + 1;
    gpuErrchk(hipMallocAsync((void**) &ws.pos, sizeof(double) * 3 * ws.cap_n, stream[0]));
    gpuErrchk(hipMallocAsync((void**) &ws.cell_of, sizeof(int) * ws.cap_n, stream[0]));
    gpuErrchk(hipMallocAsync((void**) &ws.cell_atoms, sizeof(int) * ws.cap_n, stream[0]));
    gpuErrchk(hipMallocAsync((void**) &ws.do_list, sizeof(int) * ws.cap_n, stream[0]));
    gpuErrchk(hipMallocAsync((void**) &ws.species, sizeof(int) * ws.cap_n, stream[0]));
    gpuErrchk(hipMallocAsync((void**) &ws.n_neigh, sizeof(int) * ws.cap_n, stream[0]));
    gpuErrchk(hipMallocAsync((void**) &ws.start, sizeof(int) * ws.cap_n, stream[0]));
  }
  if (ws.cap_cells < (size_t) n_cells + 1 || !ws.cell_count) {
    for (void* p : {(void*) ws.cell_count, (void*) ws.cell_start})
      if (p)
        gpuErrchk(hipFreeAsync(p, stream[0]));
    ws.cap_cells = n_cells + 1 + n_cells / 8;
    gpuErrchk(hipMallocAsync((void**) &ws.cell_count, sizeof(int) * ws.cap_cells, stream[0]));
    gpuErrchk(hipMallocAsync((void**) &ws.cell_start, sizeof(int) * ws.cap_cells, stream[0]));
  }
}

// Fortran modulo for reals, as gfortran computes it (fmod, then up by p).
TG_INLINE_FUNCTION double f_modulo(double a, double p) {
  double r = fmod(a, p);
  if (r != 0.0 && r < 0.0)
    r = __dadd_rn(r, p);
  return r;
}
TG_INLINE_FUNCTION int i_modulo(int a, int p) {
  return ((a % p) + p) % p;
}

// get_distance([L/2, ...], x), its orthorhombic branch, plus L/2: one axis.
TG_INLINE_FUNCTION double centred(double x, double l) {
  const double h = l / 2.0;
  double d = f_modulo(__dsub_rn(x, h), l);
  if (d > l / 2.0)
    d = __dsub_rn(d, l);
  return __dadd_rn(d, h);
}

TG_INLINE_FUNCTION int bin_of(double c, double l, double tol, int m) {
  return (int) __dmul_rn(__ddiv_rn(c, __dadd_rn(l, tol)), (double) m);
}

// The candidate test of the host search: true and d set if k is a neighbour.
TG_INLINE_FUNCTION bool near_pair(const double* pi, const double* pk, double lx, double ly, double lz, double rcut) {
  const double L[3] = {lx, ly, lz};
  double d = 0.0;
  for (int m = 0; m < 3; m++) {
    double t = __dsub_rn(pk[m], pi[m]);
    if (fabs(t) < L[m]) {
      if (t <= 0.0)
        t = __dadd_rn(t, L[m]);
    } else {
      t = f_modulo(t, L[m]);
    }
    if (t > L[m] / 2.0)
      t = __dsub_rn(t, L[m]);
    if (fabs(t) >= rcut)
      return false;
#ifdef TG_HOST_FMA
    d = __fma_rn(t, t, d);
#else
    d = __dadd_rn(d, __dmul_rn(t, t));
#endif
  }
  return __dsqrt_rn(d) < rcut;
}

// cell_gaps and cell_offset_sq of src/neighbors.f90.
TG_INLINE_FUNCTION void cell_gaps(double x, int c, double w, int m, double* g) {
  if (m < 3) {
    g[0] = g[1] = 0.0;
  } else {
    g[0] = fmax(0.0, x - (c - 1) * w);
    g[1] = fmax(0.0, c * w - x);
  }
}
TG_INLINE_FUNCTION double offset_sq(const double* g, int o) {
  return o < 0 ? g[0] * g[0] : (o > 0 ? g[1] * g[1] : 0.0);
}

// Visit site i's candidates in the host's order; f(k) for each neighbour.
template <class F>
TG_INLINE_FUNCTION void for_neighbours(int i, const double* pos, const int* cell_start, const int* cell_atoms, int mx, int my,
                                       int mz, double lx, double ly, double lz, double tol, double rcut, F f) {
  const double* pi = pos + 3 * (long long) i;
  const double cx = centred(pi[0], lx), cy = centred(pi[1], ly), cz = centred(pi[2], lz);
  const int i2 = 1 + bin_of(cx, lx, tol, mx);
  const int j2 = 1 + bin_of(cy, ly, tol, my);
  const int k2 = 1 + bin_of(cz, lz, tol, mz);
  // The cell skip of the host search (see it): a cell every point of which is
  // at least rcut away holds no neighbour. It changes no entry, only which
  // cells are read, so it need not round as the host does; the slack covers it.
  double gx[2], gy[2], gz[2];
  cell_gaps(cx, i2, (lx + tol) / mx, mx, gx);
  cell_gaps(cy, j2, (ly + tol) / my, my, gy);
  cell_gaps(cz, k2, (lz + tol) / mz, mz, gz);
  const double skip_sq = (rcut + 1e-10) * (rcut + 1e-10);
  for (int k3 = k2 - 1; k3 <= k2 + 1; k3++) {
    if (mz == 1 && k3 != 1)
      continue;
    if (mz == 2 && k2 == 1 && k3 == 0)
      continue;
    if (mz == 2 && k2 == 2 && k3 == 3)
      continue;
    for (int j3 = j2 - 1; j3 <= j2 + 1; j3++) {
      if (my == 1 && j3 != 1)
        continue;
      if (my == 2 && j2 == 1 && j3 == 0)
        continue;
      if (my == 2 && j2 == 2 && j3 == 3)
        continue;
      for (int i3 = i2 - 1; i3 <= i2 + 1; i3++) {
        if (mx == 1 && i3 != 1)
          continue;
        if (mx == 2 && i2 == 1 && i3 == 0)
          continue;
        if (mx == 2 && i2 == 2 && i3 == 3)
          continue;
        if (offset_sq(gx, i3 - i2) + offset_sq(gy, j3 - j2) + offset_sq(gz, k3 - k2) >= skip_sq)
          continue;
        const int c = i_modulo(i3 - 1, mx) + i_modulo(j3 - 1, my) * mx + i_modulo(k3 - 1, mz) * mx * my;
        for (int p = cell_start[c + 1] - 1; p >= cell_start[c]; p--) {
          const int k = cell_atoms[p];
          if (k != i && near_pair(pi, pos + 3 * (long long) k, lx, ly, lz, rcut))
            f(k);
        }
      }
    }
  }
}
} // namespace

// Pass 1: the counts n_neigh (the site included, 0 where do_list is false) back
// to the host; returns the pair count.
extern "C" long long gpu_list_count(const double* positions_h, const int* do_list_h, const int* species_h, int n, double lx,
                                    double ly, double lz, int mx, int my, int mz, double tol, double rcut, int* n_neigh_h,
                                    hipStream_t* stream) {
  const int n_cells = mx * my * mz;
  grow_all(n, n_cells, stream);
  ws.n = n;
  ws.mx = mx;
  ws.my = my;
  ws.mz = mz;
  ws.lx = lx;
  ws.ly = ly;
  ws.lz = lz;
  ws.tol = tol;
  ws.rcut = rcut;
  double* pos = ws.pos;
  int* cell_of = ws.cell_of;
  int* cell_count = ws.cell_count;
  int* cell_start = ws.cell_start;
  int* cell_atoms = ws.cell_atoms;
  int* do_list = ws.do_list;
  int* n_neigh = ws.n_neigh;
  gpuErrchk(hipMemcpyAsync(pos, positions_h, sizeof(double) * 3 * (size_t) n, hipMemcpyHostToDevice, stream[0]));
  gpuErrchk(hipMemcpyAsync(do_list, do_list_h, sizeof(int) * (size_t) n, hipMemcpyHostToDevice, stream[0]));
  gpuErrchk(hipMemcpyAsync(ws.species, species_h, sizeof(int) * (size_t) n, hipMemcpyHostToDevice, stream[0]));
  gpuErrchk(hipMemsetAsync(cell_count, 0, sizeof(int) * (n_cells + 1), stream[0]));
  tg_parallel_for(
      "turbogap_list_bin", n, stream,
      TG_LAMBDA(const int i) {
        const double* p = pos + 3 * (long long) i;
        const int c = i_modulo(bin_of(centred(p[0], lx), lx, tol, mx), mx) +
                      i_modulo(bin_of(centred(p[1], ly), ly, tol, my), my) * mx +
                      i_modulo(bin_of(centred(p[2], lz), lz, tol, mz), mz) * mx * my;
        cell_of[i] = c;
        atomicAdd(&cell_count[c + 1], 1);
      },
      tpb);
  // cell_start = exclusive scan of the counts: cell_count[0] is 0, so the
  // inclusive scan of cell_count[0 .. n_cells] is it.
  gpuErrchk(hipMemcpyAsync(cell_start, cell_count, sizeof(int) * (n_cells + 1), hipMemcpyDeviceToDevice, stream[0]));
  inclusiveScan(cell_start, n_cells + 1, stream);
  gpuErrchk(hipMemsetAsync(cell_count, 0, sizeof(int) * (n_cells + 1), stream[0]));
  tg_parallel_for(
      "turbogap_list_fill_cells", n, stream,
      TG_LAMBDA(const int i) {
        const int c = cell_of[i];
        cell_atoms[cell_start[c] + atomicAdd(&cell_count[c], 1)] = i;
      },
      tpb);
  // Ascending within each cell (insertion sort: a few tens of sites each).
  tg_parallel_for(
      "turbogap_list_sort_cells", n_cells, stream,
      TG_LAMBDA(const int c) {
        for (int a = cell_start[c] + 1; a < cell_start[c + 1]; a++) {
          const int v = cell_atoms[a];
          int b = a - 1;
          while (b >= cell_start[c] && cell_atoms[b] > v) {
            cell_atoms[b + 1] = cell_atoms[b];
            b--;
          }
          cell_atoms[b + 1] = v;
        }
      },
      tpb);
  tg_parallel_for(
      "turbogap_list_count", n, stream,
      TG_LAMBDA(const int i) {
        if (!do_list[i]) {
          n_neigh[i] = 0;
          return;
        }
        int nn = 1;
        for_neighbours(i, pos, cell_start, cell_atoms, mx, my, mz, lx, ly, lz, tol, rcut, [&](int) { nn++; });
        n_neigh[i] = nn;
      },
      tpb);
  gpuErrchk(hipMemcpyAsync(n_neigh_h, n_neigh, sizeof(int) * (size_t) n, hipMemcpyDeviceToHost, stream[0]));
  gpuErrchk(hipStreamSynchronize(stream[0]));
  long long total = 0;
  for (int i = 0; i < n; i++)
    total += n_neigh_h[i];
  return total;
}

// Pass 2: the list (1-based sites, the site itself first) and neighbor_species
// into the caller's device buffers, which hold at least the pair count.
extern "C" void gpu_list_fill(int* neighbors_list_d, int* neighbor_species_d, hipStream_t* stream) {
  const int n = ws.n, mx = ws.mx, my = ws.my, mz = ws.mz;
  const double lx = ws.lx, ly = ws.ly, lz = ws.lz, tol = ws.tol, rcut = ws.rcut;
  const double* pos = ws.pos;
  const int* cell_start = ws.cell_start;
  const int* cell_atoms = ws.cell_atoms;
  const int* do_list = ws.do_list;
  const int* species = ws.species;
  int* start = ws.start;
  gpuErrchk(hipMemcpyAsync(start, ws.n_neigh, sizeof(int) * (size_t) n, hipMemcpyDeviceToDevice, stream[0]));
  inclusiveScan(start, n, stream);
  const int* n_neigh = ws.n_neigh;
  tg_parallel_for(
      "turbogap_list_fill", n, stream,
      TG_LAMBDA(const int i) {
        if (!do_list[i])
          return;
        long long q = start[i] - n_neigh[i];
        neighbors_list_d[q] = i + 1;
        neighbor_species_d[q] = species[i];
        q++;
        for_neighbours(i, pos, cell_start, cell_atoms, mx, my, mz, lx, ly, lz, tol, rcut, [&](int k) {
          neighbors_list_d[q] = k + 1;
          neighbor_species_d[q] = species[k];
          q++;
        });
      },
      tpb);
}
