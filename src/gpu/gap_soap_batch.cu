// One SOAP batch built on the device from its resident neighbour list, the host's
// prepare_gap_soap_batch array for array (compute_soap checks the first batch of
// each list). Each step is one of the host's loops:
//   central  species_supercell(1, site) == central_species, or that is 0
//   kept     a central site's pair with rjs < rcut_max to a descriptor species
//   numbers  central sites 1..n_sites in order, other atoms n_sites + 1, ... by
//            their first kept pair (atomicMin, then a scan): the host's counter
//   mask     species_multiplicity_supercell indexed by the site's place in the
//            batch, as assign_species_multiplicity_batch indexes it
// gpu_soap_batch_build returns the counts (one sync); gpu_soap_batch_take
// allocates the per-pair outputs, which the caller frees, and copies the per-site
// arrays to the host.
#include <climits>

#include "gap_gpu.h"
#include "gpu_backend.h"
#include "gpu_common.h"
#include "gpu_scan.h"

#define tpb 64

extern "C" void gpu_malloc_async(void** a_d, size_t Np, hipStream_t* stream);

namespace {
struct int_buf {
  int* p = nullptr;
  size_t cap = 0;
  int* need(size_t n, hipStream_t* stream) {
    if (cap < n || !p) {
      if (p)
        gpuErrchk(hipFreeAsync(p, stream[0]));
      cap = n + n / 8 + 1;
      gpuErrchk(hipMallocAsync((void**) &p, sizeof(int) * cap, stream[0]));
    }
    return p;
  }
};

struct batch_ws {
  int_buf off, ci2, site_of, kk2, fsc, o2i, firstk, numnc;
  int n = 0, P = 0;
  int counts[3] = {0, 0, 0}; // n_sites, n_atom_pairs, n_new
  const int* n_neigh_d = nullptr;
  const int* neighbors_list_d = nullptr;
  const double* rjs_d = nullptr;
  const double* xyz_d = nullptr;
  const int* sp_sc_d = nullptr;
  const int* mult_sc_d = nullptr;
  int ib0 = 0, jb0 = 0, max_mult = 0, n_total = 0, n_species = 0;
};
batch_ws ws;

TG_INLINE_FUNCTION int fold(int j, int n_total) {
  return (j - 1) % n_total + 1;
}
} // namespace

// ib, ie: the batch's sites (1-based, of the whole list); jb: its first pair
// (1-based); P: its pair count. Returns n_sites, n_atom_pairs, n_all_sites.
extern "C" void gpu_soap_batch_build(const int* n_neigh_d, const int* neighbors_list_d, const double* rjs_d, const double* xyz_d,
                                     const int* sp_sc_d, const int* mult_sc_d, int max_mult, int ib, int ie, int jb, int P,
                                     int n_total, int central_species, double rcut_max, int n_species, int* n_sites_out,
                                     int* n_pairs_out, int* n_all_out, hipStream_t* stream) {
  const int n = ie - ib + 1;
  const int ib0 = ib - 1, jb0 = jb - 1;
  ws.n = n;
  ws.P = P;
  ws.n_neigh_d = n_neigh_d;
  ws.neighbors_list_d = neighbors_list_d;
  ws.rjs_d = rjs_d;
  ws.xyz_d = xyz_d;
  ws.sp_sc_d = sp_sc_d;
  ws.mult_sc_d = mult_sc_d;
  ws.ib0 = ib0;
  ws.jb0 = jb0;
  ws.max_mult = max_mult;
  ws.n_total = n_total;
  ws.n_species = n_species;
  ws.counts[0] = ws.counts[1] = ws.counts[2] = 0;
  *n_sites_out = *n_pairs_out = *n_all_out = 0;
  if (n <= 0 || P <= 0)
    return;

  int* off = ws.off.need(n, stream);
  int* ci2 = ws.ci2.need(n, stream);
  int* site_of = ws.site_of.need(P, stream);
  int* kk2 = ws.kk2.need(P, stream);
  int* fsc = ws.fsc.need(P, stream);
  int* o2i = ws.o2i.need(n_total, stream);
  int* firstk = ws.firstk.need(n_total, stream);
  ws.numnc.need(n_total, stream);

  // Site offsets within the batch, and the central flags.
  gpuErrchk(hipMemcpyAsync(off, n_neigh_d + ib0, sizeof(int) * n, hipMemcpyDeviceToDevice, stream[0]));
  inclusiveScan(off, n, stream);
  tg_parallel_for(
      "turbogap_soap_batch_sites", n, stream,
      TG_LAMBDA(const int t) {
        off[t] -= n_neigh_d[ib0 + t];
        const int s1 = sp_sc_d[(long long) max_mult * (ib0 + t)];
        ci2[t] = (central_species == 0 || s1 == central_species) ? 1 : 0;
        const int nn = n_neigh_d[ib0 + t];
        for (int kk = 0; kk < nn; kk++)
          site_of[off[t] + kk] = t;
      },
      tpb);
  // Keep flags, scanned into the pairs' numbers.
  tg_parallel_for(
      "turbogap_soap_batch_keep", P, stream,
      TG_LAMBDA(const int p) {
        const int t = site_of[p];
        const int j3 = fold(neighbors_list_d[jb0 + p], n_total);
        kk2[p] = (ci2[t] && rjs_d[jb0 + p] < rcut_max && mult_sc_d[j3 - 1] > 0) ? 1 : 0;
      },
      tpb);
  inclusiveScan(ci2, n, stream);
  inclusiveScan(kk2, P, stream);
  // The central sites' numbers, by the atom each one is.
  gpuErrchk(hipMemsetAsync(o2i, 0, sizeof(int) * n_total, stream[0]));
  tg_parallel_for(
      "turbogap_soap_batch_o2i", n, stream,
      TG_LAMBDA(const int t) {
        if (ci2[t] - (t > 0 ? ci2[t - 1] : 0))
          o2i[fold(neighbors_list_d[jb0 + off[t]], n_total) - 1] = ci2[t];
      },
      tpb);
  // The first kept pair reaching each other atom, then the flags of those
  // firsts, scanned into the atoms' numbers.
  tg_parallel_for("turbogap_soap_batch_firstk_init", n_total, stream, TG_LAMBDA(const int a) { firstk[a] = INT_MAX; }, tpb);
  tg_parallel_for(
      "turbogap_soap_batch_firstk", P, stream,
      TG_LAMBDA(const int p) {
        if (!(kk2[p] - (p > 0 ? kk2[p - 1] : 0)) || p == off[site_of[p]])
          return;
        const int j3 = fold(neighbors_list_d[jb0 + p], n_total);
        if (o2i[j3 - 1] == 0)
          atomicMin(&firstk[j3 - 1], kk2[p]);
      },
      tpb);
  tg_parallel_for(
      "turbogap_soap_batch_firstflag", P, stream,
      TG_LAMBDA(const int p) {
        int f = 0;
        if ((kk2[p] - (p > 0 ? kk2[p - 1] : 0)) && p != off[site_of[p]]) {
          const int j3 = fold(neighbors_list_d[jb0 + p], n_total);
          f = (o2i[j3 - 1] == 0 && firstk[j3 - 1] == kk2[p]) ? 1 : 0;
        }
        fsc[p] = f;
      },
      tpb);
  inclusiveScan(fsc, P, stream);

  int h[3];
  gpuErrchk(hipMemcpyAsync(&h[0], ci2 + n - 1, sizeof(int), hipMemcpyDeviceToHost, stream[0]));
  gpuErrchk(hipMemcpyAsync(&h[1], kk2 + P - 1, sizeof(int), hipMemcpyDeviceToHost, stream[0]));
  gpuErrchk(hipMemcpyAsync(&h[2], fsc + P - 1, sizeof(int), hipMemcpyDeviceToHost, stream[0]));
  gpuErrchk(hipStreamSynchronize(stream[0]));
  ws.counts[0] = h[0];
  ws.counts[1] = h[1];
  ws.counts[2] = h[2];
  *n_sites_out = h[0];
  *n_pairs_out = h[1];
  *n_all_out = h[0] + h[2];
}

// The last batch's per-pair arrays allocated on the device (the caller frees
// them) and its per-site arrays copied to the host, in prepare_gap_soap_batch's
// layout; mask as bool, in_to_out_pairs only if i2o_pairs_b is given.
extern "C" void gpu_soap_batch_take(double** rjs_b, double** xyz_b, bool** mask_b, int** nl_b, int** i2o_pairs_b, int* n_neigh_h,
                                    int* species_h, int* species_mult_h, int* in_to_out_site_h, hipStream_t* stream) {
  const int n = ws.n, P = ws.P;
  const int n_sites = ws.counts[0], n_pairs = ws.counts[1];
  const int n_all = n_sites + ws.counts[2];
  *rjs_b = nullptr;
  *xyz_b = nullptr;
  *mask_b = nullptr;
  *nl_b = nullptr;
  if (i2o_pairs_b)
    *i2o_pairs_b = nullptr;
  if (n_sites == 0 || n_pairs == 0)
    return;
  const int n_species = ws.n_species, max_mult = ws.max_mult, n_total = ws.n_total;
  const int ib0 = ws.ib0, jb0 = ws.jb0;
  const int* n_neigh_d = ws.n_neigh_d;
  const int* neighbors_list_d = ws.neighbors_list_d;
  const double* rjs_d = ws.rjs_d;
  const double* xyz_d = ws.xyz_d;
  const int* sp_sc_d = ws.sp_sc_d;
  const int* mult_sc_d = ws.mult_sc_d;
  const int* off = ws.off.p;
  const int* ci2 = ws.ci2.p;
  const int* site_of = ws.site_of.p;
  const int* kk2 = ws.kk2.p;
  const int* fsc = ws.fsc.p;
  const int* o2i = ws.o2i.p;
  int* numnc = ws.numnc.p;

  double* rjs_o;
  double* xyz_o;
  bool* mask_o;
  int* nl_o;
  int* i2op = nullptr;
  gpu_malloc_async((void**) &rjs_o, sizeof(double) * (size_t) n_pairs, stream);
  gpu_malloc_async((void**) &xyz_o, sizeof(double) * 3 * (size_t) n_pairs, stream);
  gpu_malloc_async((void**) &mask_o, sizeof(bool) * (size_t) n_pairs * n_species, stream);
  gpu_malloc_async((void**) &nl_o, sizeof(int) * (size_t) n_pairs, stream);
  if (i2o_pairs_b)
    gpu_malloc_async((void**) &i2op, sizeof(int) * (size_t) n_pairs, stream);

  // The per-site arrays gathered into one device buffer, copied at once.
  const size_t n_site_ints = (size_t) n_sites * (2 + max_mult) + n_all;
  int* site_d;
  gpuErrchk(hipMallocAsync((void**) &site_d, sizeof(int) * n_site_ints, stream[0]));
  int* nn_d = site_d;
  int* sp_d = nn_d + n_sites;
  int* mu_d = sp_d + (size_t) n_sites * max_mult;
  int* io_d = mu_d + n_sites;

  // The other atoms' numbers, at their first pair, and their in_to_out_site.
  tg_parallel_for(
      "turbogap_soap_batch_numnc", P, stream,
      TG_LAMBDA(const int p) {
        if (fsc[p] - (p > 0 ? fsc[p - 1] : 0)) {
          const int j3 = fold(neighbors_list_d[jb0 + p], n_total);
          numnc[j3 - 1] = n_sites + fsc[p];
          io_d[n_sites + fsc[p] - 1] = j3;
        }
      },
      tpb);
  // Central sites: neighbour count, species, multiplicity, in_to_out_site.
  tg_parallel_for(
      "turbogap_soap_batch_site_out", n, stream,
      TG_LAMBDA(const int t) {
        if (!(ci2[t] - (t > 0 ? ci2[t - 1] : 0)))
          return;
        const int i2 = ci2[t] - 1;
        const int p0 = off[t], p1 = off[t] + n_neigh_d[ib0 + t] - 1;
        nn_d[i2] = kk2[p1] - (p0 > 0 ? kk2[p0 - 1] : 0);
        for (int m = 0; m < max_mult; m++)
          sp_d[(size_t) max_mult * i2 + m] = sp_sc_d[(long long) max_mult * (ib0 + t) + m];
        mu_d[i2] = mult_sc_d[ib0 + t];
        io_d[i2] = fold(neighbors_list_d[jb0 + p0], n_total);
      },
      tpb);
  // Kept pairs.
  tg_parallel_for(
      "turbogap_soap_batch_pairs", P, stream,
      TG_LAMBDA(const int p) {
        if (!(kk2[p] - (p > 0 ? kk2[p - 1] : 0)))
          return;
        const int q = kk2[p] - 1;
        const int t = site_of[p];
        const long long g = jb0 + p;
        const int j = neighbors_list_d[g];
        const int j3 = fold(j, n_total);
        rjs_o[q] = rjs_d[g];
        xyz_o[3 * (size_t) q] = xyz_d[3 * g];
        xyz_o[3 * (size_t) q + 1] = xyz_d[3 * g + 1];
        xyz_o[3 * (size_t) q + 2] = xyz_d[3 * g + 2];
        int nb;
        if (p == off[t])
          nb = ci2[t];
        else
          nb = o2i[j3 - 1] != 0 ? o2i[j3 - 1] : numnc[j3 - 1];
        nl_o[q] = nb;
        if (i2op)
          i2op[q] = p + 1;
        const int msc = mult_sc_d[t]; // the batch-local index, as the host has it
        for (int s = 0; s < n_species; s++) {
          bool m = false;
          for (int i3 = 0; i3 < msc; i3++)
            if (sp_sc_d[(long long) max_mult * (j - 1) + i3] == s + 1)
              m = true;
          mask_o[q + (size_t) n_pairs * s] = m;
        }
      },
      tpb);
  gpuErrchk(hipMemcpyAsync(n_neigh_h, nn_d, sizeof(int) * n_sites, hipMemcpyDeviceToHost, stream[0]));
  gpuErrchk(hipMemcpyAsync(species_h, sp_d, sizeof(int) * (size_t) n_sites * max_mult, hipMemcpyDeviceToHost, stream[0]));
  gpuErrchk(hipMemcpyAsync(species_mult_h, mu_d, sizeof(int) * n_sites, hipMemcpyDeviceToHost, stream[0]));
  gpuErrchk(hipMemcpyAsync(in_to_out_site_h, io_d, sizeof(int) * n_all, hipMemcpyDeviceToHost, stream[0]));
  gpuErrchk(hipStreamSynchronize(stream[0]));
  gpuErrchk(hipFreeAsync(site_d, stream[0]));
  *rjs_b = rjs_o;
  *xyz_b = xyz_o;
  *mask_b = mask_o;
  *nl_b = nl_o;
  if (i2o_pairs_b)
    *i2o_pairs_b = i2op;
}
