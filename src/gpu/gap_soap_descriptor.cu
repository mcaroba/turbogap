// The SOAP descriptor itself, formed from cnk: the power spectrum, its
// normalisation, the radial/azimuthal/polar derivatives and their conversion
// to Cartesian derivatives, plus the transposes those need.
// Partly converted. cuda_get_soap_p, _der_one and _index are flat maps and
// go through tg_parallel_for; the rest do not, and are left as <<<>>> launches
// on purpose:
//
//   cuda_get_soap_der_two_one
//       closes with a __shared__ TREE REDUCTION OVER DOUBLES. Kokkos would sum
//       the block in a different order and the result would move, so this one
//       is not merely unconverted -- it must not be converted without a
//       TeamPolicy reproducing this exact tree order. See gap_soap_forces.cu.
//   naive_transpose_soap_rad_azi_pol
//       __shared__ used as a transpose tile: shared data, one barrier, no
//       accumulation. TeamPolicy with team_scratch, no numerical hazard.
//   cuda_get_soap_der_two_two, _thr_one, _thr_two, cuda_soap_normalize,
//   cuda_get_derivatives_new_new
//       the block index is part of the addressing rather than a tiling of one
//       range. MDRangePolicy, or an explicit flattening. The last now runs
//       only for the TURBOGAP_DUMP_CNK dump: _der_one forms the same values.
//
// See docs/LAMMPS_KOKKOS.md.
#include "gpu_backend.h"
#include "gpu_common.h"
#include "gap_gpu.h"
#include "gpu_memory.h"

#include <cstddef>

#define tpb 64
#define tpb_get_soap_der_one 128
#define tpbcnk 64 // this is because k_max is 45???

//For tiled transpositions
constexpr std::size_t TRANSPOSE_TILE_DIM = 32;
constexpr std::size_t TRANSPOSE_BLOCK_ROWS = 8;

// Where (n, np, l) lands: .x the output column (-1 if skipped), .y the first
// multiplicity index of its m run. The order is the one the loops used to walk;
// each entry adds the kept ones of the rows n before it, counted once per row,
// to those before it in its own row.
static void cuda_get_soap_index(int2* index_d, bool* skip_soap_component_d, int n_max, int l_max, hipStream_t* stream) {
  int2* row_d;
  hipMallocAsync((void**) &row_d, sizeof(int2) * n_max, stream[0]);
  tg_parallel_for(
      "turbogap_soap_soap_index_rows", n_max, stream,
      TG_LAMBDA(const int r) {
        int n = r + 1;
        int counter = 0;
        int counter2 = 0;
        for (int np = n; np <= n_max; np++) {
          for (int l = 0; l <= l_max; l++) {
            if (!skip_soap_component_d[l + (l_max + 1) * (np - 1 + (n - 1) * n_max)]) {
              counter++;
              counter2 += l + 1;
            }
          }
        }
        row_d[r] = make_int2(counter, counter2);
      },
      tpb);
  tg_parallel_for(
      "turbogap_soap_soap_index", n_max * n_max * (l_max + 1), stream,
      TG_LAMBDA(const int s) {
        int l = s % (l_max + 1);
        int np = (s / (l_max + 1)) % n_max + 1;
        int n = s / (l_max + 1) / n_max + 1;
        if (np < n)
          return;
        if (skip_soap_component_d[s]) {
          index_d[s] = make_int2(-1, 0);
          return;
        }
        int counter = 0;
        int counter2 = 0;
        for (int r = 0; r < n - 1; r++) {
          counter += row_d[r].x;
          counter2 += row_d[r].y;
        }
        for (int np1 = n; np1 <= np; np1++) {
          for (int l1 = 0; l1 <= l_max; l1++) {
            if (np1 == np && l1 == l) {
              index_d[s] = make_int2(counter, counter2);
              return;
            }
            if (!skip_soap_component_d[l1 + (l_max + 1) * (np1 - 1 + (n - 1) * n_max)]) {
              counter++;
              counter2 += l1 + 1;
            }
          }
        }
      },
      tpb);
  hipFreeAsync(row_d, stream[0]);
}

// One thread per (site, n, l), then one per site for the norm, summed over the
// components in output order as before; one thread per site left most of the
// device idle.
static void cuda_get_soap_p(double* soap_d, double* sqrt_dot_p_d, double* multiplicity_array_d, hipDoubleComplex* cnk_d,
                            int2* index_d, int n_sites, int n_soap, int n_max, int l_max, hipStream_t* stream) {
  tg_parallel_for(
      "turbogap_soap_soap_p", n_sites * n_max * (l_max + 1), stream,
      TG_LAMBDA(const int t) {
        // The site slowest: a warp's (n, l) then read one site's cnk block
        // and write one site's row of soap_d.
        int l = t % (l_max + 1);
        int n = (t / (l_max + 1)) % n_max + 1;
        int i_site = t / (l_max + 1) / n_max;
        int k_max = 1 + l_max * (l_max + 1) / 2 + l_max;
        for (int np = n; np <= n_max; np++) {
          int2 idx = index_d[l + (l_max + 1) * (np - 1 + (n - 1) * n_max)];
          if (idx.x < 0)
            continue;
          double my_soap = 0.0;
          for (int m = 0; m <= l; m++) {
            int k = 1 + l * (l + 1) / 2 + m;
            hipDoubleComplex tmp_1_cnk_d = cnk_d[CNK_AT(i_site, k - 1, n - 1, n_max, k_max)];
            hipDoubleComplex tmp_2_cnk_d = cnk_d[CNK_AT(i_site, k - 1, np - 1, n_max, k_max)];
            my_soap += multiplicity_array_d[idx.y + m] * (tmp_1_cnk_d.x * tmp_2_cnk_d.x + tmp_1_cnk_d.y * tmp_2_cnk_d.y);
          }
          soap_d[idx.x + i_site * n_soap] = my_soap;
        }
      },
      tpb);
  tg_parallel_for(
      "turbogap_soap_sqrt_dot_p", n_sites, stream,
      TG_LAMBDA(const int i_site) {
        double my_sqrt_dot_p = 0.0;
        for (int c = 0; c < n_soap; c++) {
          double my_soap = soap_d[c + i_site * n_soap];
          my_sqrt_dot_p += my_soap * my_soap;
        }
        my_sqrt_dot_p = sqrt(my_sqrt_dot_p);
        if (my_sqrt_dot_p < 1.0e-5) {
          my_sqrt_dot_p = 1.0;
        }
        sqrt_dot_p_d[i_site] = my_sqrt_dot_p;
      },
      tpb);
}

extern "C" void gpu_get_sqrt_dot_p(double* sqrt_dot_d, double* soap_d, double* multiplicity_array_d, hipDoubleComplex* cnk_d,
                                   bool* skip_soap_component_d, int n_sites, int n_soap, int n_max, int l_max,
                                   hipStream_t* stream) {
  int2* index_d;
  hipMallocAsync((void**) &index_d, sizeof(int2) * n_max * n_max * (l_max + 1), stream[0]);
  cuda_get_soap_index(index_d, skip_soap_component_d, n_max, l_max, stream);
  cuda_get_soap_p(soap_d, sqrt_dot_d, multiplicity_array_d, cnk_d, index_d, n_sites, n_soap, n_max, l_max, stream);
  hipFreeAsync(index_d, stream[0]);
}


// cnk_rad_der and cnk_azi_der/cnk_pol_der of one pair, n and k, from the
// radial and angular expansion coefficients they are the product of. Spelled
// as the operations the stand-alone kernel compiled to, so that inlined into
// another kernel they cannot be contracted differently. The rounding
// intrinsics are device-only; Kokkos also compiles these for the host.
#if defined(__CUDA_ARCH__) || defined(__HIP_DEVICE_COMPILE__)
#define CNK_MUL(a, b) __dmul_rn(a, b)
#define CNK_FMA(a, b, c) __fma_rn(a, b, c)
#else
#define CNK_MUL(a, b) ((a) * (b))
#define CNK_FMA(a, b, c) fma(a, b, c)
#endif

TG_INLINE_FUNCTION hipDoubleComplex cnk_rad_der_of(hipDoubleComplex ang, hipDoubleComplex ang_rad_der, double rad, double rad_der,
                                                   double Pi) {
  hipDoubleComplex c;
  c.x = CNK_MUL(Pi, CNK_FMA(ang.x, rad_der, CNK_MUL(ang_rad_der.x, rad)));
  c.y = CNK_MUL(Pi, CNK_FMA(ang.y, rad_der, CNK_MUL(ang_rad_der.y, rad)));
  return c;
}

TG_INLINE_FUNCTION hipDoubleComplex cnk_ang_der_of(hipDoubleComplex ang_der, double rad, double Pi) {
  hipDoubleComplex c;
  c.x = CNK_MUL(Pi, CNK_MUL(ang_der.x, rad));
  c.y = CNK_MUL(Pi, CNK_MUL(ang_der.y, rad));
  return c;
}

// One thread per (pair, n, l) rather than per pair: one per pair left about ten
// warps on an SM and the kernel waited on its loads. Each output sums over m in
// the same order and with the same expression as before, so it is
// bit-identical; the n-side coefficients are loaded once per block of
// DER_ONE_NP np values instead of once per np. cnk_*_der are formed here from
// the expansion coefficients rather than read from arrays three times the
// size of the descriptor derivatives.
#define DER_ONE_NP 4

static void cuda_get_soap_der_one(double* multiplicity_array_d, double* trans_soap_rad_der_d, double* trans_soap_azi_der_d,
                                  double* trans_soap_pol_der_d, hipDoubleComplex* cnk_d, double* radial_exp_coeff_d,
                                  double* radial_exp_coeff_der_d, hipDoubleComplex* angular_exp_coeff_d,
                                  hipDoubleComplex* angular_exp_coeff_rad_der_d, hipDoubleComplex* angular_exp_coeff_azi_der_d,
                                  hipDoubleComplex* angular_exp_coeff_pol_der_d, double* rjs_d, double rcut_max, int* k2_i_site_d,
                                  int2* index_d, int n_sites, int n_atom_pairs, int k_max, int n_max, int l_max,
                                  hipStream_t* stream) {
  tg_parallel_for(
      "turbogap_soap_soap_der_one", n_atom_pairs * n_max * (l_max + 1), stream,
      TG_LAMBDA(const int t) {
        int k2 = t % n_atom_pairs;
        int l = (t / n_atom_pairs) % (l_max + 1);
        int n = t / n_atom_pairs / (l_max + 1) + 1;
        int i_site = k2_i_site_d[k2] - 1;
        int k0 = l * (l + 1) / 2;
        double Pi = 4.0 * acos(-1.0);
        bool in_cut = rjs_d[k2] < rcut_max;
        double rad_n = radial_exp_coeff_d[n - 1 + k2 * n_max];
        double rad_der_n = radial_exp_coeff_der_d[n - 1 + k2 * n_max];
        for (int np0 = n; np0 <= n_max; np0 += DER_ONE_NP) {
          int2 idx[DER_ONE_NP];
          double rad[DER_ONE_NP];
          double azi[DER_ONE_NP];
          double pol[DER_ONE_NP];
          double rad_np[DER_ONE_NP];
          double rad_der_np[DER_ONE_NP];
#pragma unroll
          for (int b = 0; b < DER_ONE_NP; b++) {
            int np = np0 + b;
            idx[b] = make_int2(-1, 0);
            rad_np[b] = 0;
            rad_der_np[b] = 0;
            if (np <= n_max) {
              idx[b] = index_d[l + (l_max + 1) * (np - 1 + (n - 1) * n_max)];
              rad_np[b] = radial_exp_coeff_d[np - 1 + k2 * n_max];
              rad_der_np[b] = radial_exp_coeff_der_d[np - 1 + k2 * n_max];
            }
            rad[b] = 0;
            azi[b] = 0;
            pol[b] = 0;
          }
          for (int m = 0; m <= l; m++) {
            int k = 1 + k0 + m;
            hipDoubleComplex zero = make_hipDoubleComplex(0.0, 0.0);
            hipDoubleComplex ang = angular_exp_coeff_d[k2 + n_atom_pairs * (k - 1)];
            hipDoubleComplex ang_rad = angular_exp_coeff_rad_der_d[k2 + n_atom_pairs * (k - 1)];
            hipDoubleComplex ang_azi = angular_exp_coeff_azi_der_d[k2 + n_atom_pairs * (k - 1)];
            hipDoubleComplex ang_pol = angular_exp_coeff_pol_der_d[k2 + n_atom_pairs * (k - 1)];
            hipDoubleComplex tmp_1_cnk_d = cnk_d[CNK_AT(i_site, k - 1, n - 1, n_max, k_max)];
            hipDoubleComplex tmp_1_cnk_rad_d = in_cut ? cnk_rad_der_of(ang, ang_rad, rad_n, rad_der_n, Pi) : zero;
            hipDoubleComplex tmp_1_cnk_azi_d = in_cut ? cnk_ang_der_of(ang_azi, rad_n, Pi) : zero;
            hipDoubleComplex tmp_1_cnk_pol_d = in_cut ? cnk_ang_der_of(ang_pol, rad_n, Pi) : zero;
#pragma unroll
            for (int b = 0; b < DER_ONE_NP; b++) {
              if (idx[b].x < 0)
                continue;
              int np = np0 + b;
              double mult = multiplicity_array_d[idx[b].y + m];
              hipDoubleComplex tmp_2_cnk_d = cnk_d[CNK_AT(i_site, k - 1, np - 1, n_max, k_max)];
              hipDoubleComplex tmp_2_cnk_rad_d = in_cut ? cnk_rad_der_of(ang, ang_rad, rad_np[b], rad_der_np[b], Pi) : zero;
              hipDoubleComplex tmp_2_cnk_azi_d = in_cut ? cnk_ang_der_of(ang_azi, rad_np[b], Pi) : zero;
              hipDoubleComplex tmp_2_cnk_pol_d = in_cut ? cnk_ang_der_of(ang_pol, rad_np[b], Pi) : zero;
              rad[b] += mult * (tmp_1_cnk_rad_d.x * tmp_2_cnk_d.x + tmp_1_cnk_rad_d.y * tmp_2_cnk_d.y +
                                tmp_1_cnk_d.x * tmp_2_cnk_rad_d.x + tmp_1_cnk_d.y * tmp_2_cnk_rad_d.y);
              azi[b] += mult * (tmp_1_cnk_azi_d.x * tmp_2_cnk_d.x + tmp_1_cnk_azi_d.y * tmp_2_cnk_d.y +
                                tmp_1_cnk_d.x * tmp_2_cnk_azi_d.x + tmp_1_cnk_d.y * tmp_2_cnk_azi_d.y);
              pol[b] += mult * (tmp_1_cnk_pol_d.x * tmp_2_cnk_d.x + tmp_1_cnk_pol_d.y * tmp_2_cnk_d.y +
                                tmp_1_cnk_d.x * tmp_2_cnk_pol_d.x + tmp_1_cnk_d.y * tmp_2_cnk_pol_d.y);
            }
          }
#pragma unroll
          for (int b = 0; b < DER_ONE_NP; b++) {
            if (idx[b].x < 0)
              continue;
            trans_soap_rad_der_d[k2 + idx[b].x * n_atom_pairs] = rad[b];
            trans_soap_azi_der_d[k2 + idx[b].x * n_atom_pairs] = azi[b];
            trans_soap_pol_der_d[k2 + idx[b].x * n_atom_pairs] = pol[b];
          }
        }
      },
      tpb);
}


__global__ void cuda_get_soap_der_two_one(double* soap_d, double* sqrt_dot_p_d, double* soap_rad_der_d, double* soap_azi_der_d,
                                          double* soap_pol_der_d, double* trans_soap_rad_der_d, double* trans_soap_azi_der_d,
                                          double* trans_soap_pol_der_d, double* tdotoprod_der_rad, double* tdotoprod_der_azi,
                                          double* tdotoprod_der_pol, int* k2_i_site_d, int n_sites, int n_atom_pairs, int n_soap,
                                          int k_max, int n_max, int l_max) {
  int k2 = blockIdx.x;
  int tid = threadIdx.x;
  int i_site = k2_i_site_d[k2] - 1;
  __shared__ double sh_soap_rad_der_dot[tpb];
  __shared__ double sh_soap_azi_der_dot[tpb];
  __shared__ double sh_soap_pol_der_dot[tpb];
  double this_dotprod_rad = 0.0;
  double this_dotprod_azi = 0.0;
  double this_dotprod_pol = 0.0;

  for (int s = tid; s < n_soap; s = s + tpb) {
    this_dotprod_rad += soap_d[s + i_site * n_soap] * soap_rad_der_d[s + k2 * n_soap];
    this_dotprod_azi += soap_d[s + i_site * n_soap] * soap_azi_der_d[s + k2 * n_soap];
    this_dotprod_pol += soap_d[s + i_site * n_soap] * soap_pol_der_d[s + k2 * n_soap];
  }
  sh_soap_rad_der_dot[tid] = this_dotprod_rad;
  sh_soap_azi_der_dot[tid] = this_dotprod_azi;
  sh_soap_pol_der_dot[tid] = this_dotprod_pol;
  __syncthreads();

  //reduction
  for (int s = tpb / 2; s > 0; s >>= 1) // s=s/2
  {
    if (tid < s) {
      sh_soap_rad_der_dot[tid] += sh_soap_rad_der_dot[tid + s];
      sh_soap_azi_der_dot[tid] += sh_soap_azi_der_dot[tid + s];
      sh_soap_pol_der_dot[tid] += sh_soap_pol_der_dot[tid + s];
    }
    __syncthreads();
  }
  for (int s = tid; s < n_soap; s = s + tpb) {
    tdotoprod_der_rad[s + k2 * n_soap] = sh_soap_rad_der_dot[0];
    tdotoprod_der_azi[s + k2 * n_soap] = sh_soap_azi_der_dot[0];
    tdotoprod_der_pol[s + k2 * n_soap] = sh_soap_pol_der_dot[0];
  }
}

__global__ void cuda_get_soap_der_two_two(double* soap_d, double* sqrt_dot_p_d, double* soap_rad_der_d, double* soap_azi_der_d,
                                          double* soap_pol_der_d, double* tdotoprod_der_rad, double* tdotoprod_der_azi,
                                          double* tdotoprod_der_pol, int* k2_i_site_d, int n_sites, int n_atom_pairs, int n_soap,
                                          int k_max, int n_max, int l_max) {
  int k2 = blockIdx.x;
  int tid = threadIdx.x;
  int i_site = k2_i_site_d[k2] - 1;
  double loc_sqrt_dot_p = sqrt_dot_p_d[i_site];
  for (int s = tid; s < n_soap; s = s + tpb) {
    double my_soap = soap_d[s + i_site * n_soap];

    double my_soap_rad_der = soap_rad_der_d[s + k2 * n_soap];
    double my_soap_azi_der = soap_azi_der_d[s + k2 * n_soap];
    double my_soap_pol_der = soap_pol_der_d[s + k2 * n_soap];

    double myprod_der_rad = tdotoprod_der_rad[s + k2 * n_soap];
    double myprod_der_azi = tdotoprod_der_azi[s + k2 * n_soap];
    double myprod_der_pol = tdotoprod_der_pol[s + k2 * n_soap];


    soap_rad_der_d[s + k2 * n_soap] =
        my_soap_rad_der / loc_sqrt_dot_p - my_soap / (loc_sqrt_dot_p * loc_sqrt_dot_p * loc_sqrt_dot_p) * myprod_der_rad;
    soap_azi_der_d[s + k2 * n_soap] =
        my_soap_azi_der / loc_sqrt_dot_p - my_soap / (loc_sqrt_dot_p * loc_sqrt_dot_p * loc_sqrt_dot_p) * myprod_der_azi;
    soap_pol_der_d[s + k2 * n_soap] =
        my_soap_pol_der / loc_sqrt_dot_p - my_soap / (loc_sqrt_dot_p * loc_sqrt_dot_p * loc_sqrt_dot_p) * myprod_der_pol;
  }
}


__global__ void cuda_get_soap_der_thr_one(double3* soap_cart_der_d, double* soap_rad_der_d, double* soap_azi_der_d,
                                          double* soap_pol_der_d, double* trig, double* rjs, int* k3_index, int n_sites,
                                          int n_atom_pairs, int n_soap, int k_max, int n_max, int l_max) {
  int k2 = blockIdx.x;
  int tid = threadIdx.x;
  int k3 = k3_index[k2] - 1;

  // gpu_soap_pair_trig's cos and sin of theta and phi
  double cos_t = trig[k2];
  double sin_t = trig[k2 + (long long) n_atom_pairs];
  double cos_f = trig[k2 + 2 * (long long) n_atom_pairs];
  double sin_f = trig[k2 + 3 * (long long) n_atom_pairs];
  double my_rj = rjs[k2];
  for (int s = tid; s < n_soap; s = s + tpb) {
    if (k3 != k2) {
      double my_soap_rad_der = soap_rad_der_d[s + k2 * n_soap];
      double my_soap_azi_der = soap_azi_der_d[s + k2 * n_soap];
      double my_soap_pol_der = soap_pol_der_d[s + k2 * n_soap];
      double3 my_soap_cart_der;
      my_soap_cart_der.x =
          sin_t * cos_f * my_soap_rad_der - cos_t * cos_f / my_rj * my_soap_pol_der - sin_f / my_rj * my_soap_azi_der;
      my_soap_cart_der.y =
          sin_t * sin_f * my_soap_rad_der - cos_t * sin_f / my_rj * my_soap_pol_der + cos_f / my_rj * my_soap_azi_der;
      my_soap_cart_der.z = cos_t * my_soap_rad_der + sin_t / my_rj * my_soap_pol_der;
      soap_cart_der_d[s + k2 * n_soap] = my_soap_cart_der;
    }
  }
}

__global__ void cuda_get_soap_der_thr_two(double3* soap_cart_der_d, double* soap_rad_der_d, double* soap_azi_der_d,
                                          double* soap_pol_der_d, int* n_neigh_d, int* i_k2_start_d, int* k2_i_site_d,
                                          int* k3_index_d, int n_sites, int n_atom_pairs, int n_soap, int k_max, int n_max,
                                          int l_max, int maxneigh) {
  int i_site = blockIdx.x;
  int tid = threadIdx.x;
  int my_start = i_k2_start_d[i_site] - 1;
  int k3 = my_start;
  int my_n_neigh = n_neigh_d[i_site];

  for (int s = tid; s < n_soap; s = s + tpb) {
    double3 loc_sum;
    loc_sum.x = 0, loc_sum.y = 0, loc_sum.z = 0;
    int k2 = my_start + 1;
    for (int j = 1; j < my_n_neigh; j++) {
      double3 my_soap_cart_der = soap_cart_der_d[s + k2 * n_soap];
      loc_sum.x -= my_soap_cart_der.x;
      loc_sum.y -= my_soap_cart_der.y;
      loc_sum.z -= my_soap_cart_der.z;
      k2++;
    }
    soap_cart_der_d[s + k3 * n_soap] = loc_sum;
  }
}


__global__ void naive_transpose_soap_rad_azi_pol(double* soap_rad_der_d, double* tran_soap_rad_der_d, int n_soap,
                                                 int n_atom_pairs) {
  // Handles bank conflicts too
  __shared__ double tile[TRANSPOSE_TILE_DIM][TRANSPOSE_TILE_DIM + 1];
  int x = blockIdx.x * TRANSPOSE_TILE_DIM + threadIdx.x;
  int y = blockIdx.y * TRANSPOSE_TILE_DIM + threadIdx.y;

  for (int j = 0; j < TRANSPOSE_TILE_DIM; j += TRANSPOSE_BLOCK_ROWS) {
    if (x < n_soap && (y + j) < n_atom_pairs) {
      tile[threadIdx.y + j][threadIdx.x] = soap_rad_der_d[(y + j) * n_soap + x];
    }
  }

  __syncthreads();

  x = blockIdx.y * TRANSPOSE_TILE_DIM + threadIdx.x;
  y = blockIdx.x * TRANSPOSE_TILE_DIM + threadIdx.y;
  for (int j = 0; j < TRANSPOSE_TILE_DIM; j += TRANSPOSE_BLOCK_ROWS) {
    if (x < n_atom_pairs && (y + j) < n_soap) {
      tran_soap_rad_der_d[(y + j) * n_atom_pairs + x] = tile[threadIdx.x][threadIdx.y + j];
    }
  }
}


extern "C" void gpu_get_soap_der(double* soap_d, double* sqrt_dot_d, double3* soap_cart_der_d, double* soap_rad_der_d,
                                 double* soap_azi_der_d, double* soap_pol_der_d, double* trig_d, double* rjs_d,
                                 double* multiplicity_array_d, hipDoubleComplex* cnk_d, double* radial_exp_coeff_d,
                                 double* radial_exp_coeff_der_d, hipDoubleComplex* angular_exp_coeff_d,
                                 hipDoubleComplex* angular_exp_coeff_rad_der_d, hipDoubleComplex* angular_exp_coeff_azi_der_d,
                                 hipDoubleComplex* angular_exp_coeff_pol_der_d, double rcut_max, int* n_neigh_d, int* i_k2_start_d,
                                 int* k2_i_site_d, int* k3_index_d, bool* skip_soap_component_d, int n_sites, int n_atom_pairs,
                                 int n_soap, int k_max, int n_max, int l_max, int maxneigh, hipStream_t* stream) {
  dim3 nblocks = dim3((n_atom_pairs - 1 + tpb) / tpb, 1, 1);
  dim3 nthreads = dim3(tpb, 1, 1);

  dim3 nblocks_get_soap_der_one = dim3((n_atom_pairs - 1 + tpb_get_soap_der_one) / tpb_get_soap_der_one, 1, 1);
  dim3 nthreads_get_soap_der_one = dim3(tpb_get_soap_der_one, 1, 1);
  //size_t mf, ma;
  //hipMemGetInfo(&mf, &ma);
  //printf("\n free: %zu total: %zu", mf, ma);
  double *tdotoprod_der_rad, *tdotoprod_der_azi, *tdotoprod_der_pol;
  hipMallocAsync((void**) &tdotoprod_der_rad, sizeof(double) * n_atom_pairs * n_soap, stream[0]);
  hipMallocAsync((void**) &tdotoprod_der_azi, sizeof(double) * n_atom_pairs * n_soap, stream[0]);
  hipMallocAsync((void**) &tdotoprod_der_pol, sizeof(double) * n_atom_pairs * n_soap, stream[0]);


  double *trans_soap_rad_der_d, *trans_soap_azi_der_d, *trans_soap_pol_der_d;
  hipMallocAsync((void**) &trans_soap_rad_der_d, sizeof(double) * n_atom_pairs * n_soap, stream[0]);
  hipMallocAsync((void**) &trans_soap_azi_der_d, sizeof(double) * n_atom_pairs * n_soap, stream[0]);
  hipMallocAsync((void**) &trans_soap_pol_der_d, sizeof(double) * n_atom_pairs * n_soap, stream[0]);


  int2* der_one_index_d;
  hipMallocAsync((void**) &der_one_index_d, sizeof(int2) * n_max * n_max * (l_max + 1), stream[0]);
  cuda_get_soap_index(der_one_index_d, skip_soap_component_d, n_max, l_max, stream);
  cuda_get_soap_der_one(multiplicity_array_d, trans_soap_rad_der_d, trans_soap_azi_der_d, trans_soap_pol_der_d, cnk_d,
                        radial_exp_coeff_d, radial_exp_coeff_der_d, angular_exp_coeff_d, angular_exp_coeff_rad_der_d,
                        angular_exp_coeff_azi_der_d, angular_exp_coeff_pol_der_d, rjs_d, rcut_max, k2_i_site_d, der_one_index_d,
                        n_sites, n_atom_pairs, k_max, n_max, l_max, stream);
  hipFreeAsync(der_one_index_d, stream[0]);

  dim3 transpose_block(TRANSPOSE_TILE_DIM, TRANSPOSE_BLOCK_ROWS, 1);
  dim3 transpose_grid((n_atom_pairs + TRANSPOSE_TILE_DIM - 1) / TRANSPOSE_TILE_DIM,
                      (n_soap + TRANSPOSE_TILE_DIM - 1) / TRANSPOSE_TILE_DIM, 1);

  naive_transpose_soap_rad_azi_pol<<<transpose_grid, transpose_block, 0, stream[0]>>>(trans_soap_rad_der_d, soap_rad_der_d,
                                                                                      n_atom_pairs, n_soap);

  naive_transpose_soap_rad_azi_pol<<<transpose_grid, transpose_block, 0, stream[0]>>>(trans_soap_azi_der_d, soap_azi_der_d,
                                                                                      n_atom_pairs, n_soap);

  naive_transpose_soap_rad_azi_pol<<<transpose_grid, transpose_block, 0, stream[0]>>>(trans_soap_pol_der_d, soap_pol_der_d,
                                                                                      n_atom_pairs, n_soap);

  cuda_get_soap_der_two_one<<<n_atom_pairs, nthreads, 0, stream[0]>>>(
      soap_d, sqrt_dot_d, soap_rad_der_d, soap_azi_der_d, soap_pol_der_d, trans_soap_rad_der_d, trans_soap_azi_der_d,
      trans_soap_pol_der_d, tdotoprod_der_rad, tdotoprod_der_azi, tdotoprod_der_pol, k2_i_site_d, n_sites, n_atom_pairs, n_soap,
      k_max, n_max, l_max);


  cuda_get_soap_der_two_two<<<n_atom_pairs, nthreads, 0, stream[0]>>>(
      soap_d, sqrt_dot_d, soap_rad_der_d, soap_azi_der_d, soap_pol_der_d,
      //trans_soap_rad_der_d, trans_soap_azi_der_d, trans_soap_pol_der_d,
      tdotoprod_der_rad, tdotoprod_der_azi, tdotoprod_der_pol, k2_i_site_d, n_sites, n_atom_pairs, n_soap, k_max, n_max, l_max);

  cuda_get_soap_der_thr_one<<<n_atom_pairs, nthreads, 0, stream[0]>>>(soap_cart_der_d, soap_rad_der_d, soap_azi_der_d,
                                                                      soap_pol_der_d, trig_d, rjs_d, k3_index_d, n_sites,
                                                                      n_atom_pairs, n_soap, k_max, n_max, l_max);
  cuda_get_soap_der_thr_two<<<n_sites, nthreads, 0, stream[0]>>>(soap_cart_der_d, soap_rad_der_d, soap_azi_der_d, soap_pol_der_d,
                                                                 n_neigh_d, i_k2_start_d, k2_i_site_d, k3_index_d, n_sites,
                                                                 n_atom_pairs, n_soap, k_max, n_max, l_max, maxneigh);
  hipFreeAsync(tdotoprod_der_rad, stream[0]);
  hipFreeAsync(tdotoprod_der_azi, stream[0]);
  hipFreeAsync(tdotoprod_der_pol, stream[0]);
  hipFreeAsync(trans_soap_rad_der_d, stream[0]);
  hipFreeAsync(trans_soap_azi_der_d, stream[0]);
  hipFreeAsync(trans_soap_pol_der_d, stream[0]);
  /* hipFreeAsync(trans_cnk_d,0); */
  /* hipFreeAsync(trans_cnk_rad_der_d,0);hipFreeAsync(trans_cnk_azi_der_d,0);hipFreeAsync(trans_cnk_pol_der_d,0); */

  // hipError_t code=hipDeviceSynchronize() ;
  // printf("\n %s \n", hipGetErrorString(code));
  // gpuErrchk( code );
  return;
}

__global__ void cuda_soap_normalize(double* soap_d, double* sqrt_dot_d, int n_soap, int n_sites) {
  int i_site = blockIdx.x;
  int tid = threadIdx.x;
  double my_sqrt_dot_p = sqrt_dot_d[i_site];
  for (int s = tid; s < n_soap; s = s + tpb) {
    double my_soap_final = soap_d[s + i_site * n_soap] / my_sqrt_dot_p;
    soap_d[s + i_site * n_soap] = my_soap_final;
  }
}
extern "C" void gpu_soap_normalize(double* soap_d, double* sqrt_dot_d, int n_soap, int n_sites, hipStream_t* stream) {
  cuda_soap_normalize<<<n_sites, tpb, 0, stream[0]>>>(soap_d, sqrt_dot_d, n_soap, n_sites);
}

// The 1-based site of each pair from each site's 0-based first pair, and the
// species mask from Fortran logicals: per-pair loops get_soap used to run.
extern "C" void gpu_soap_pair_site(int n_sites, int* k2_start_d, int* n_neigh_d, int* k2_i_site_d, hipStream_t* stream) {
  tg_parallel_for(
      "turbogap_soap_pair_site", n_sites, stream,
      TG_LAMBDA(const int i) {
        for (int k = k2_start_d[i]; k < k2_start_d[i] + n_neigh_d[i]; k++)
          k2_i_site_d[k] = i + 1;
      },
      tpb);
}

extern "C" void gpu_logical_to_bool(int* logical_d, bool* bool_d, int n, hipStream_t* stream) {
  tg_parallel_for("turbogap_soap_logical_to_bool", n, stream, TG_LAMBDA(const int k) { bool_d[k] = logical_d[k] != 0; }, tpb);
}

// The expansion of one batch, kept by get_soap in place of the descriptor
// derivatives, for gpu_soap_pair_contract. Everything but soap_d and the
// multiplicities was get_soap's and is freed by gpu_soap_expansion_release.
struct soap_expansion {
  double* soap_d;
  double* sqrt_dot_d;
  hipDoubleComplex* cnk_d;
  double* rad_d;
  double* rad_der_d;
  hipDoubleComplex* ang_d;
  hipDoubleComplex* ang_rad_d;
  hipDoubleComplex* ang_azi_d;
  hipDoubleComplex* ang_pol_d;
  double* rjs_d;
  double* trig_d;
  int* k2_i_site_d;
  int* k2_start_d;
  int* n_neigh_d;
  double* multiplicity_d;
  double* rl_d;
  int2* index_d;
  double* tab_d;
  double rcut_max;
  int n_sites;
  int n_pairs;
  int n_soap;
  int k_max;
  int n_max;
  int l_max;
};

static soap_expansion kept = {};

// With rl_d, ang_d's derivatives are null and gpu_soap_pair_contract forms them
// with tab_d(k_max, 5), pf = preflm, k = l(l+1)/2 + m, 0 where the condition fails:
//   al = 0.5 (l+m)(l-m+1) pf(l, m)/pf(l, m-1)      m >= 1
//   be = -0.5 pf(l, m)/pf(l, m+1), -1 x for m = 0   m < l
//   ga = 0.5 pf(l, m)/pf(l-1, m+1)                  1 <= m <= l-2
//   de = 0.5 (l+m-1)(l+m) pf(l, m)/pf(l-1, m-1)     m >= 1
//   gt = (l+m) pf(l, m)/pf(l-1, m)                  m < l
extern "C" void gpu_soap_keep_expansion(double* soap_d, double* sqrt_dot_d, hipDoubleComplex* cnk_d, double* rad_d,
                                        double* rad_der_d, hipDoubleComplex* ang_d, hipDoubleComplex* ang_rad_d,
                                        hipDoubleComplex* ang_azi_d, hipDoubleComplex* ang_pol_d, double* rl_d, double* preflm_d,
                                        double* rjs_d, double* trig_d, int* k2_i_site_d, int* k2_start_d, int* n_neigh_d,
                                        double* multiplicity_d, bool* skip_soap_component_d, double rcut_max, int n_sites,
                                        int n_pairs, int n_soap, int k_max, int n_max, int l_max, hipStream_t* stream) {
  kept = {};
  kept.soap_d = soap_d;
  kept.sqrt_dot_d = sqrt_dot_d;
  kept.cnk_d = cnk_d;
  kept.rad_d = rad_d;
  kept.rad_der_d = rad_der_d;
  kept.ang_d = ang_d;
  kept.ang_rad_d = ang_rad_d;
  kept.ang_azi_d = ang_azi_d;
  kept.ang_pol_d = ang_pol_d;
  kept.rjs_d = rjs_d;
  kept.trig_d = trig_d;
  kept.k2_i_site_d = k2_i_site_d;
  kept.k2_start_d = k2_start_d;
  kept.n_neigh_d = n_neigh_d;
  kept.multiplicity_d = multiplicity_d;
  kept.rl_d = rl_d;
  kept.rcut_max = rcut_max;
  kept.n_sites = n_sites;
  kept.n_pairs = n_pairs;
  kept.n_soap = n_soap;
  kept.k_max = k_max;
  kept.n_max = n_max;
  kept.l_max = l_max;
  hipMallocAsync((void**) &kept.index_d, sizeof(int2) * n_max * n_max * (l_max + 1), stream[0]);
  cuda_get_soap_index(kept.index_d, skip_soap_component_d, n_max, l_max, stream);
  if (rl_d) {
    hipMallocAsync((void**) &kept.tab_d, sizeof(double) * 5 * k_max, stream[0]);
    double* tab_d = kept.tab_d;
    tg_parallel_for(
        "turbogap_soap_contract_tables", l_max + 1, stream,
        TG_LAMBDA(const int l) {
          const double* pf = preflm_d;
          for (int m = 0; m <= l; m++) {
            int k = l * (l + 1) / 2 + m;
            tab_d[k] = m > 0 ? 0.5 * (l + m) * (l - m + 1) * pf[k] / pf[k - 1] : 0.0;
            tab_d[k + k_max] = m < l ? (m == 0 ? -1.0 : -0.5) * pf[k] / pf[k + 1] : 0.0;
            tab_d[k + 2 * k_max] = m > 0 && m + 1 <= l - 1 ? 0.5 * pf[k] / pf[k - l + 1] : 0.0;
            tab_d[k + 3 * k_max] = m > 0 ? 0.5 * (l + m - 1) * (l + m) * pf[k] / pf[k - l - 1] : 0.0;
            tab_d[k + 4 * k_max] = m < l ? (l + m) * pf[k] / pf[k - l] : 0.0;
          }
        },
        tpb);
  }
}

extern "C" void gpu_soap_expansion_release(hipStream_t* stream) {
  // All but index_d and tab_d came from gpu_malloc_async and leave its ledger here.
  void* owned[] = {kept.sqrt_dot_d, kept.cnk_d, kept.rad_d, kept.rad_der_d, kept.ang_d,       kept.ang_rad_d,  kept.ang_azi_d,
                   kept.ang_pol_d,  kept.rl_d,  kept.rjs_d, kept.trig_d,    kept.k2_i_site_d, kept.k2_start_d, kept.n_neigh_d};
  for (void* p : owned)
    if (p)
      cuda_free_async(&p, stream);
  if (kept.index_d)
    hipFreeAsync(kept.index_d, stream[0]);
  if (kept.tab_d)
    hipFreeAsync(kept.tab_d, stream[0]);
  kept = {};
}

// gpu_soap_pair_contract's per-(pair, n) sums with A's derivatives formed from A,
// e = exp(i phi), x = cos(t), s = sqrt(1-x^2): A_r(l, m) = c(l) A(l, m), summed
// per l. For x^2 <= 0.9 (contract_derived), as the host soap_contract:
//   A_a(l, m) = -i m A(l, m)/s
//   A_p(l, m) = [gt rho(l) A(l-1, m) - l x A(l, m)]/s (m >= 1), A_p(l, 0) = be e A(l, 1)
// Nearer the axis 1/s amplifies A's rounding, so contract_axis has no s:
//   A_p(l, m) = al e* A(l, m-1) + be e A(l, m+1)
//   A_a(l, m) = i rho(l) [ga e A(l-1, m+1) + de e* A(l-1, m-1)]
// LM >= 0 is l_max at compile time, for unrolling; -1 reads it from c.
struct contract_args {
  const hipDoubleComplex* H;
  const hipDoubleComplex* ang;
  const double* rl;
  const double* tab;
  const double* rad;
  const double* rad_der;
  const int* k2_i_site;
  double* part;
  int n_pairs;
  int n_max;
  int k_max;
  int l_max;
  // For contract_finish: distances, angles, cutoff, sign and the output.
  const double* rjs;
  const double* trig;
  double rcut_max;
  double sign;
  double* pair;
  // For contract_pairs_site: each site's 0-based first pair and pair count.
  const int* k2_start;
  const int* n_neigh;
  int n_sites;
  // For contract_site_nf, which forms the site's H itself: dE/dp (site-major),
  // the expansion coefficients, the component index and the multiplicities.
  const double* Gp;
  const hipDoubleComplex* cnk;
  const int2* index;
  const double* mult;
  int n_soap;
};

// ang, rl: the pair's A(k) at ang[ld * k] and record at rl[ld * x], from the
// arrays (ld = n_pairs) or a shared copy; hsite: its site's H(n, k), n fastest.
template <int LM>
TG_INLINE_FUNCTION void contract_derived(const contract_args& c, int k2, int n, const hipDoubleComplex* ang, const double* rl,
                                         long long ld, const hipDoubleComplex* hsite, double& p0, double& p1, double& p2) {
  const int l_max = LM >= 0 ? LM : c.l_max;
  const hipDoubleComplex* hi = hsite + (n - 1);
  const double* be = c.tab + c.k_max;
  const double* gt = c.tab + 4 * c.k_max;
  const int n_max = c.n_max;
  const double cph = rl[ld * (2 * l_max + 2)];
  const double sph = rl[ld * (2 * l_max + 3)];
  const double inv_s = rl[ld * (2 * l_max + 4)];
  const double x = rl[ld * (2 * l_max + 5)];
  double s_a = 0.0, s_c = 0.0;
  double q0x = 0.0, q0y = 0.0; // sum of be(l, 0) A(l, 1) H*(l, 0)
  double pa = 0.0, pp = 0.0;
#pragma unroll
  for (int l = 0; l <= l_max; l++) {
    const int k0 = l * (l + 1) / 2;
    hipDoubleComplex h = hi[n_max * k0];
    hipDoubleComplex a = ang[ld * k0];
    double p = a.x * h.x + a.y * h.y;
    if (l > 0) {
      hipDoubleComplex z = ang[ld * (k0 + 1)];
      q0x += be[k0] * (z.x * h.x + z.y * h.y);
      q0y += be[k0] * (z.y * h.x - z.x * h.y);
    }
    double p1 = 0.0, p4 = 0.0;
#pragma unroll
    for (int m = 1; m <= l; m++) {
      const int k = k0 + m;
      h = hi[n_max * k];
      a = ang[ld * k];
      p1 += a.x * h.x + a.y * h.y;
      pa += m * (a.y * h.x - a.x * h.y);
      if (m < l) {
        hipDoubleComplex a1 = ang[ld * (k - l)];
        p4 += gt[k] * (a1.x * h.x + a1.y * h.y);
      }
    }
    p += p1;
    s_a += p;
    s_c += rl[ld * l] * p;
    pp += rl[ld * (l_max + 1 + l)] * p4 - l * x * p1;
  }
  const double rad = c.rad[n - 1 + k2 * n_max];
  const double rad_der = c.rad_der[n - 1 + k2 * n_max];
  p0 = rad_der * s_a + rad * s_c;
  p1 = rad * (pa * inv_s);
  p2 = rad * (pp * inv_s + (cph * q0x - sph * q0y));
}

template <int LM>
TG_INLINE_FUNCTION void contract_derived(const contract_args& c, int k2, int n, const hipDoubleComplex* ang, const double* rl,
                                         long long ld, double& p0, double& p1, double& p2) {
  const int i = c.k2_i_site[k2] - 1;
  contract_derived<LM>(c, k2, n, ang, rl, ld, c.H + (long long) c.n_max * c.k_max * i, p0, p1, p2);
}
template <int LM>
TG_INLINE_FUNCTION void contract_derived(const contract_args& c, int k2, int n, double& p0, double& p1, double& p2) {
  contract_derived<LM>(c, k2, n, c.ang + k2, c.rl + k2, c.n_pairs, p0, p1, p2);
}

// As contract_derived, ang, rl and hsite from the arrays or a shared copy.
template <int LM>
TG_INLINE_FUNCTION void contract_axis(const contract_args& c, int k2, int n, const hipDoubleComplex* ang, const double* rl,
                                      long long ld, const hipDoubleComplex* hsite, double& p0, double& p1, double& p2) {
  const int l_max = LM >= 0 ? LM : c.l_max;
  const hipDoubleComplex* hi = hsite + (n - 1);
  const double* al = c.tab;
  const double* be = c.tab + c.k_max;
  const double* ga = c.tab + 2 * c.k_max;
  const double* de = c.tab + 3 * c.k_max;
  const int n_max = c.n_max;
  const double cph = rl[ld * (2 * l_max + 2)];
  const double sph = rl[ld * (2 * l_max + 3)];
  double s_a = 0.0, s_c = 0.0;
  double p1x = 0.0, p1y = 0.0, p2x = 0.0, p2y = 0.0; // A_p: e* and e parts
  double a1x = 0.0, a1y = 0.0, a2x = 0.0, a2y = 0.0; // A_a: e and e* parts
#pragma unroll
  for (int l = 0; l <= l_max; l++) {
    const int k0 = l * (l + 1) / 2;
    double p = 0.0;
    double u1x = 0.0, u1y = 0.0, u2x = 0.0, u2y = 0.0;
#pragma unroll
    for (int m = 0; m <= l; m++) {
      const int k = k0 + m;
      hipDoubleComplex h = hi[n_max * k];
      hipDoubleComplex a = ang[ld * k];
      p += a.x * h.x + a.y * h.y;
      if (m > 0) {
        // z H* for z = A(l, m-1), then A(l-1, m-1), A(l-1, m+1)
        hipDoubleComplex z = ang[ld * (k - 1)];
        p1x += al[k] * (z.x * h.x + z.y * h.y);
        p1y += al[k] * (z.y * h.x - z.x * h.y);
        z = ang[ld * (k - l - 1)];
        u2x += de[k] * (z.x * h.x + z.y * h.y);
        u2y += de[k] * (z.y * h.x - z.x * h.y);
        if (m + 1 <= l - 1) {
          z = ang[ld * (k - l + 1)];
          u1x += ga[k] * (z.x * h.x + z.y * h.y);
          u1y += ga[k] * (z.y * h.x - z.x * h.y);
        }
      }
      if (m < l) {
        hipDoubleComplex z = ang[ld * (k + 1)];
        p2x += be[k] * (z.x * h.x + z.y * h.y);
        p2y += be[k] * (z.y * h.x - z.x * h.y);
      }
    }
    s_a += p;
    s_c += rl[ld * l] * p;
    const double rho = rl[ld * (l_max + 1 + l)];
    a1x += rho * u1x;
    a1y += rho * u1y;
    a2x += rho * u2x;
    a2y += rho * u2y;
  }
  const double rad = c.rad[n - 1 + k2 * n_max];
  const double rad_der = c.rad_der[n - 1 + k2 * n_max];
  p0 = rad_der * s_a + rad * s_c;
  // Re(i e A1) + Re(i e* A2), Re(e* P1) + Re(e P2)
  p1 = rad * ((-sph * a1x - cph * a1y) + (sph * a2x - cph * a2y));
  p2 = rad * ((cph * p1x + sph * p1y) + (cph * p2x - sph * p2y));
}

template <int LM>
TG_INLINE_FUNCTION void contract_axis(const contract_args& c, int k2, int n, const hipDoubleComplex* ang, const double* rl,
                                      long long ld, double& p0, double& p1, double& p2) {
  const int i = c.k2_i_site[k2] - 1;
  contract_axis<LM>(c, k2, n, ang, rl, ld, c.H + (long long) c.n_max * c.k_max * i, p0, p1, p2);
}
template <int LM> TG_INLINE_FUNCTION void contract_axis(const contract_args& c, int k2, int n, double& p0, double& p1, double& p2) {
  contract_axis<LM>(c, k2, n, c.ang + k2, c.rl + k2, c.n_pairs, p0, p1, p2);
}

// The pair's sum over n and Cartesian conversion, as turbogap_soap_contract_pair
// does them from part, by the pair's n_max lanes: each gathers the n terms in
// order and the first writes. n_max must divide the warp.
TG_INLINE_FUNCTION void contract_finish(const contract_args& c, int k2, int n, double p0, double p1, double p2) {
#ifndef _KOKKOS
  const int n_max = c.n_max;
  const int lane = threadIdx.x & 31;
  const int base = lane & ~(n_max - 1);
  const unsigned mask = n_max == 32 ? 0xffffffffu : (((1u << n_max) - 1u) << base);
  const bool in = c.rjs[k2] < c.rcut_max;
  double f_rad = 0.0;
  double f_azi = 0.0;
  double f_pol = 0.0;
  for (int q = 0; q < n_max; q++) {
#ifdef CUDA
    const double a = __shfl_sync(mask, p0, q, n_max);
    const double b = __shfl_sync(mask, p1, q, n_max);
    const double d = __shfl_sync(mask, p2, q, n_max);
#else
    (void) mask;
    const double a = __shfl(p0, q, n_max);
    const double b = __shfl(p1, q, n_max);
    const double d = __shfl(p2, q, n_max);
#endif
    if (in) {
      f_rad += a;
      f_azi += b;
      f_pol += d;
    }
  }
  if (n != 1)
    return;
  if (in) {
    double Pi = 4.0 * acos(-1.0);
    f_rad *= Pi;
    f_azi *= Pi;
    f_pol *= Pi;
  }
  const long long np = c.n_pairs;
  double cos_t = c.trig[k2];
  double sin_t = c.trig[k2 + np];
  double cos_f = c.trig[k2 + 2 * np];
  double sin_f = c.trig[k2 + 3 * np];
  double rj = c.rjs[k2];
  const double sign = c.sign;
  c.pair[3 * k2] = sign * (sin_t * cos_f * f_rad - cos_t * cos_f / rj * f_pol - sin_f / rj * f_azi);
  c.pair[3 * k2 + 1] = sign * (sin_t * sin_f * f_rad - cos_t * sin_f / rj * f_pol + cos_f / rj * f_azi);
  c.pair[3 * k2 + 2] = sign * (cos_t * f_rad + sin_t / rj * f_pol);
#endif
}

TG_INLINE_FUNCTION void contract_store(const contract_args& c, int k2, int n, double p0, double p1, double p2) {
  const long long o = 3 * (n - 1 + (long long) c.n_max * k2);
  c.part[o] = p0;
  c.part[o + 1] = p1;
  c.part[o + 2] = p2;
}

#ifndef _KOKKOS
// The fused contraction with a block's CP_TPB / n_max pairs' A and rl entries
// copied to shared memory, neighbouring threads on neighbouring pairs: read
// straight, the pair-fastest arrays cost a cache line per entry. The (pair, n)
// lanes then run contract_derived or contract_axis (AXIS, pairs from the end of
// order) on the copy: the same bits.
#define CP_TPB 128
template <int LM, bool AXIS>
__global__ void __launch_bounds__(CP_TPB) contract_pairs_staged(contract_args c, const int* order, const int* counts) {
  extern __shared__ hipDoubleComplex cp_shared[];
  const int n_max = c.n_max;
  const int P = CP_TPB / n_max;
  const int l_max = LM >= 0 ? LM : c.l_max;
  const int k_max = c.k_max;
  const int n_rl = 2 * l_max + 6;
  const long long ld = c.n_pairs;
  const int count = AXIS ? counts[1] : counts[0];
  const int q0 = blockIdx.x * P;
  if (q0 >= count)
    return;
  hipDoubleComplex* sa = cp_shared;
  double* sr = (double*) (sa + (long long) k_max * P);
  for (int idx = threadIdx.x; idx < P * k_max; idx += CP_TPB) {
    const int p = idx % P, k = idx / P, q = q0 + p;
    if (q < count) {
      const int k2 = AXIS ? order[c.n_pairs - 1 - q] : order[q];
      sa[idx] = c.ang[k2 + ld * k];
    }
  }
  for (int idx = threadIdx.x; idx < P * n_rl; idx += CP_TPB) {
    const int p = idx % P, x = idx / P, q = q0 + p;
    if (q < count) {
      const int k2 = AXIS ? order[c.n_pairs - 1 - q] : order[q];
      sr[idx] = c.rl[k2 + ld * x];
    }
  }
  __syncthreads();
  const int p = threadIdx.x / n_max, n = threadIdx.x % n_max + 1, q = q0 + p;
  if (p < P && q < count) {
    const int k2 = AXIS ? order[c.n_pairs - 1 - q] : order[q];
    double p0, p1, p2;
    if (AXIS)
      contract_axis<LM>(c, k2, n, sa + p, sr + p, P, p0, p1, p2);
    else
      contract_derived<LM>(c, k2, n, sa + p, sr + p, P, p0, p1, p2);
    contract_finish(c, k2, n, p0, p1, p2);
  }
}
#endif

#ifndef _KOKKOS
// One block per site, so its H is fetched once: H in shared memory with the A
// and rl entries of CS_TPB / n_max of its pairs at a time. Each block lists its
// site's pairs of the AXIS form (1/s = 0 and x^2 > 0.9, the split order has) in
// no fixed order; each pair is computed on its own, the same bits.
#define CS_TPB 128
template <int LM, bool AXIS> __global__ void __launch_bounds__(CS_TPB) contract_pairs_site(contract_args c) {
  extern __shared__ hipDoubleComplex cs_shared[];
  __shared__ int n_list;
  const int n_max = c.n_max;
  const int P = CS_TPB / n_max;
  const int l_max = LM >= 0 ? LM : c.l_max;
  const int k_max = c.k_max;
  const int n_rl = 2 * l_max + 6;
  const long long ld = c.n_pairs;
  const int i = blockIdx.x;
  hipDoubleComplex* sh = cs_shared;
  hipDoubleComplex* sa = sh + (long long) n_max * k_max;
  double* sr = (double*) (sa + (long long) k_max * P);
  int* list = (int*) (sr + (long long) n_rl * P);
  const int first = c.k2_start[i], nn = c.n_neigh[i];
  const hipDoubleComplex* hg = c.H + (long long) n_max * k_max * i;
  for (int x = threadIdx.x; x < n_max * k_max; x += CS_TPB)
    sh[x] = hg[x];
  for (int w = 0; w < nn; w += CS_TPB) {
    if (threadIdx.x == 0)
      n_list = 0;
    __syncthreads();
    const int kk = w + threadIdx.x;
    if (kk < nn) {
      const int k2 = first + kk;
      const double inv_s = c.rl[k2 + ld * (2 * l_max + 4)];
      const double x = c.rl[k2 + ld * (2 * l_max + 5)];
      if ((inv_s == 0.0 && x * x > 0.9) == AXIS)
        list[atomicAdd(&n_list, 1)] = k2;
    }
    __syncthreads();
    const int m = n_list;
    for (int q0 = 0; q0 < m; q0 += P) {
      for (int idx = threadIdx.x; idx < P * k_max; idx += CS_TPB) {
        const int p = idx % P, k = idx / P;
        if (q0 + p < m)
          sa[idx] = c.ang[list[q0 + p] + ld * k];
      }
      for (int idx = threadIdx.x; idx < P * n_rl; idx += CS_TPB) {
        const int p = idx % P, x = idx / P;
        if (q0 + p < m)
          sr[idx] = c.rl[list[q0 + p] + ld * x];
      }
      __syncthreads();
      const int p = threadIdx.x / n_max, n = threadIdx.x % n_max + 1;
      if (p < P && q0 + p < m) {
        const int k2 = list[q0 + p];
        double p0, p1, p2;
        if (AXIS)
          contract_axis<LM>(c, k2, n, sa + p, sr + p, P, sh, p0, p1, p2);
        else
          contract_derived<LM>(c, k2, n, sa + p, sr + p, P, sh, p0, p1, p2);
        contract_finish(c, k2, n, p0, p1, p2);
      }
      __syncthreads();
    }
  }
}
#endif

#ifndef _KOKKOS
// The contraction with the sum over n first. The forms are linear in H, so a
// pair forms T(k) = sum_n rad(n) H(n, k) and U(k) = sum_n rad_der(n) H(n, k)
// once and runs the forms of contract_derived and contract_axis on them, one
// thread a pair, one block a site with its H shared. n inside k: the results
// differ from those kernels' by rounding. Only the n loop unrolls, which keeps
// rad and rad_der in registers; CN_TPB is about a site's pairs within the cutoff.
#define CN_TPB 64
struct nf_sums {
  double f_rad, f_azi, f_pol;
};

template <int LM, int NM>
TG_INLINE_FUNCTION void nf_tu(const contract_args& c, const double* r, const double* rd, const hipDoubleComplex* hk, double& tx,
                              double& ty, double& ux, double& uy) {
  const int n_max = NM > 0 ? NM : c.n_max;
  tx = 0.0;
  ty = 0.0;
  ux = 0.0;
  uy = 0.0;
#pragma unroll
  for (int n = 0; n < n_max; n++) {
    const hipDoubleComplex h = hk[n];
    tx += r[n] * h.x;
    ty += r[n] * h.y;
    ux += rd[n] * h.x;
    uy += rd[n] * h.y;
  }
}

template <int LM, int NM> TG_INLINE_FUNCTION nf_sums nf_derived(const contract_args& c, int k2, const hipDoubleComplex* sh) {
  const int l_max = LM >= 0 ? LM : c.l_max;
  const int n_max = NM > 0 ? NM : c.n_max;
  const long long ld = c.n_pairs;
  const hipDoubleComplex* ang = c.ang + k2;
  const double* rl = c.rl + k2;
  const double* be = c.tab + c.k_max;
  const double* gt = c.tab + 4 * c.k_max;
  const double* rp = c.rad + (long long) k2 * n_max;
  const double* rdp = c.rad_der + (long long) k2 * n_max;
  const double cph = rl[ld * (2 * l_max + 2)];
  const double sph = rl[ld * (2 * l_max + 3)];
  const double inv_s = rl[ld * (2 * l_max + 4)];
  const double x = rl[ld * (2 * l_max + 5)];
  double s_u = 0.0, s_c = 0.0;
  double q0x = 0.0, q0y = 0.0;
  double pa = 0.0, pp = 0.0;
  for (int l = 0; l <= l_max; l++) {
    const int k0 = l * (l + 1) / 2;
    double tx, ty, ux, uy;
    nf_tu<LM, NM>(c, rp, rdp, sh + n_max * k0, tx, ty, ux, uy);
    hipDoubleComplex a = ang[ld * k0];
    double p = a.x * tx + a.y * ty;
    s_u += a.x * ux + a.y * uy;
    if (l > 0) {
      const hipDoubleComplex z = ang[ld * (k0 + 1)];
      q0x += be[k0] * (z.x * tx + z.y * ty);
      q0y += be[k0] * (z.y * tx - z.x * ty);
    }
    double p1 = 0.0, p4 = 0.0;
    for (int m = 1; m <= l; m++) {
      const int k = k0 + m;
      nf_tu<LM, NM>(c, rp, rdp, sh + n_max * k, tx, ty, ux, uy);
      a = ang[ld * k];
      p1 += a.x * tx + a.y * ty;
      s_u += a.x * ux + a.y * uy;
      pa += m * (a.y * tx - a.x * ty);
      if (m < l) {
        const hipDoubleComplex a1 = ang[ld * (k - l)];
        p4 += gt[k] * (a1.x * tx + a1.y * ty);
      }
    }
    p += p1;
    s_c += rl[ld * l] * p;
    pp += rl[ld * (l_max + 1 + l)] * p4 - l * x * p1;
  }
  nf_sums o;
  o.f_rad = s_u + s_c;
  o.f_azi = pa * inv_s;
  o.f_pol = pp * inv_s + (cph * q0x - sph * q0y);
  return o;
}

template <int LM, int NM> TG_INLINE_FUNCTION nf_sums nf_axis(const contract_args& c, int k2, const hipDoubleComplex* sh) {
  const int l_max = LM >= 0 ? LM : c.l_max;
  const int n_max = NM > 0 ? NM : c.n_max;
  const long long ld = c.n_pairs;
  const hipDoubleComplex* ang = c.ang + k2;
  const double* rl = c.rl + k2;
  const double* al = c.tab;
  const double* be = c.tab + c.k_max;
  const double* ga = c.tab + 2 * c.k_max;
  const double* de = c.tab + 3 * c.k_max;
  const double* rp = c.rad + (long long) k2 * n_max;
  const double* rdp = c.rad_der + (long long) k2 * n_max;
  const double cph = rl[ld * (2 * l_max + 2)];
  const double sph = rl[ld * (2 * l_max + 3)];
  double s_u = 0.0, s_c = 0.0;
  double p1x = 0.0, p1y = 0.0, p2x = 0.0, p2y = 0.0;
  double a1x = 0.0, a1y = 0.0, a2x = 0.0, a2y = 0.0;
  for (int l = 0; l <= l_max; l++) {
    const int k0 = l * (l + 1) / 2;
    double p = 0.0;
    double u1x = 0.0, u1y = 0.0, u2x = 0.0, u2y = 0.0;
    for (int m = 0; m <= l; m++) {
      const int k = k0 + m;
      double tx, ty, ux, uy;
      nf_tu<LM, NM>(c, rp, rdp, sh + n_max * k, tx, ty, ux, uy);
      const hipDoubleComplex a = ang[ld * k];
      p += a.x * tx + a.y * ty;
      s_u += a.x * ux + a.y * uy;
      if (m > 0) {
        hipDoubleComplex z = ang[ld * (k - 1)];
        p1x += al[k] * (z.x * tx + z.y * ty);
        p1y += al[k] * (z.y * tx - z.x * ty);
        z = ang[ld * (k - l - 1)];
        u2x += de[k] * (z.x * tx + z.y * ty);
        u2y += de[k] * (z.y * tx - z.x * ty);
        if (m + 1 <= l - 1) {
          z = ang[ld * (k - l + 1)];
          u1x += ga[k] * (z.x * tx + z.y * ty);
          u1y += ga[k] * (z.y * tx - z.x * ty);
        }
      }
      if (m < l) {
        const hipDoubleComplex z = ang[ld * (k + 1)];
        p2x += be[k] * (z.x * tx + z.y * ty);
        p2y += be[k] * (z.y * tx - z.x * ty);
      }
    }
    s_c += rl[ld * l] * p;
    const double rho = rl[ld * (l_max + 1 + l)];
    a1x += rho * u1x;
    a1y += rho * u1y;
    a2x += rho * u2x;
    a2y += rho * u2y;
  }
  nf_sums o;
  o.f_rad = s_u + s_c;
  o.f_azi = (-sph * a1x - cph * a1y) + (sph * a2x - cph * a2y);
  o.f_pol = (cph * p1x + sph * p1y) + (cph * p2x - sph * p2y);
  return o;
}

// The Cartesian conversion of contract_finish, for a pair's complete sums.
TG_INLINE_FUNCTION void nf_write(const contract_args& c, int k2, nf_sums o) {
  const double Pi = 4.0 * acos(-1.0);
  const double f_rad = o.f_rad * Pi;
  const double f_azi = o.f_azi * Pi;
  const double f_pol = o.f_pol * Pi;
  const long long np = c.n_pairs;
  const double cos_t = c.trig[k2];
  const double sin_t = c.trig[k2 + np];
  const double cos_f = c.trig[k2 + 2 * np];
  const double sin_f = c.trig[k2 + 3 * np];
  const double rj = c.rjs[k2];
  const double sign = c.sign;
  c.pair[3LL * k2] = sign * (sin_t * cos_f * f_rad - cos_t * cos_f / rj * f_pol - sin_f / rj * f_azi);
  c.pair[3LL * k2 + 1] = sign * (sin_t * sin_f * f_rad - cos_t * sin_f / rj * f_pol + cos_f / rj * f_azi);
  c.pair[3LL * k2 + 2] = sign * (cos_t * f_rad + sin_t / rj * f_pol);
}

// A block lists its site's derived-form pairs from the front of list and the
// near-axis ones from the end, so a warp runs one form; pairs out of rcut are zero.
template <int LM, int NM> __global__ void __launch_bounds__(CN_TPB) contract_site_nf(contract_args c) {
  extern __shared__ hipDoubleComplex cn_shared[];
  __shared__ int n_der, n_axis;
  __shared__ int list[CN_TPB];
  const int n_max = NM > 0 ? NM : c.n_max;
  const int l_max = LM >= 0 ? LM : c.l_max;
  const int k_max = c.k_max;
  const long long ld = c.n_pairs;
  const int i = blockIdx.x;
  hipDoubleComplex* sh = cn_shared;
  const int first = c.k2_start[i], nn = c.n_neigh[i];
  // H(n, k) of the site, the sums of turbogap_soap_contract_h in its order.
  for (int x = threadIdx.x; x < n_max * k_max; x += CN_TPB) {
    const int n = x % n_max + 1, k0 = x / n_max;
    int l = 0;
    while ((l + 1) * (l + 2) / 2 <= k0)
      l++;
    const int m = k0 - l * (l + 1) / 2;
    hipDoubleComplex h = make_hipDoubleComplex(0.0, 0.0);
    for (int np = 1; np <= n_max; np++) {
      const int lo = n < np ? n : np;
      const int hi = n < np ? np : n;
      const int2 idx = c.index[l + (l_max + 1) * (hi - 1 + (lo - 1) * n_max)];
      if (idx.x < 0)
        continue;
      double wt = c.Gp[idx.x + (long long) c.n_soap * i] * c.mult[idx.y + m];
      if (n == np)
        wt *= 2.0;
      const hipDoubleComplex cc = c.cnk[CNK_AT(i, k0, np - 1, n_max, k_max)];
      h.x += wt * cc.x;
      h.y += wt * cc.y;
    }
    sh[x] = h;
  }
  for (int w = 0; w < nn; w += CN_TPB) {
    if (threadIdx.x == 0) {
      n_der = 0;
      n_axis = 0;
    }
    __syncthreads();
    const int kk = w + threadIdx.x;
    if (kk < nn) {
      const int k2 = first + kk;
      if (c.rjs[k2] < c.rcut_max) {
        const double inv_s = c.rl[k2 + ld * (2 * l_max + 4)];
        const double x = c.rl[k2 + ld * (2 * l_max + 5)];
        if (inv_s == 0.0 && x * x > 0.9)
          list[CN_TPB - 1 - atomicAdd(&n_axis, 1)] = k2;
        else
          list[atomicAdd(&n_der, 1)] = k2;
      } else {
        nf_sums o = {0.0, 0.0, 0.0};
        nf_write(c, k2, o);
      }
    }
    __syncthreads();
    if ((int) threadIdx.x < n_der) {
      const int k2 = list[threadIdx.x];
      nf_write(c, k2, nf_derived<LM, NM>(c, k2, sh));
    }
    if ((int) threadIdx.x < n_axis) {
      const int k2 = list[CN_TPB - 1 - threadIdx.x];
      nf_write(c, k2, nf_axis<LM, NM>(c, k2, sh));
    }
    __syncthreads();
  }
}

template <int LM, int NM> static void contract_pairs_nf(const contract_args& c, hipStream_t* stream) {
  const size_t shared = sizeof(hipDoubleComplex) * (size_t) c.n_max * c.k_max;
  // Raw: a cooperating block over shared memory.
  contract_site_nf<LM, NM><<<c.n_sites, CN_TPB, shared, stream[0]>>>(c);
}
#endif

// order[0, counts[0]) take 1/s, its last counts[1] the axis form. fused: the
// pairs are finished here (contract_finish) and part is not used.
template <int LM> static void contract_pairs(const contract_args& c, bool fused, hipStream_t* stream) {
  const int* order = (const int*) (c.rl + (long long) c.n_pairs * (2 * c.l_max + 6));
  const int* counts = order + c.n_pairs;
  const int n_max = c.n_max;
  const int n_pairs = c.n_pairs;
// Raw: cooperating blocks over shared memory; Kokkos builds take the flat kernels.
#ifndef _KOKKOS
  if (fused && CP_TPB % n_max == 0) {
    const int P = CP_TPB / n_max;
    const size_t shared = sizeof(hipDoubleComplex) * (size_t) c.k_max * P + sizeof(double) * (size_t) (2 * c.l_max + 6) * P;
    const int blocks = (n_pairs + P - 1) / P;
    if (blocks > 0) {
      if (CS_TPB % n_max == 0 && c.k2_start && c.n_sites > 0) {
        const int Ps = CS_TPB / n_max;
        const size_t shared_site = sizeof(hipDoubleComplex) * ((size_t) n_max * c.k_max + (size_t) c.k_max * Ps) +
                                   sizeof(double) * (size_t) (2 * c.l_max + 6) * Ps + sizeof(int) * CS_TPB;
        contract_pairs_site<LM, false><<<c.n_sites, CS_TPB, shared_site, stream[0]>>>(c);
      } else {
        contract_pairs_staged<LM, false><<<blocks, CP_TPB, shared, stream[0]>>>(c, order, counts);
      }
      // The near-axis pairs are few per site: a block per site would stage H
      // for little work.
      contract_pairs_staged<LM, true><<<blocks, CP_TPB, shared, stream[0]>>>(c, order, counts);
    }
    return;
  }
#endif
  tg_parallel_for_long(
      "turbogap_soap_contract_pair_n_rl", (long long) n_pairs * n_max, stream,
      TG_LAMBDA(const long long t) {
        if (t / n_max < counts[0]) {
          const int k2 = order[t / n_max], n = t % n_max + 1;
          double p0, p1, p2;
          contract_derived<LM>(c, k2, n, p0, p1, p2);
          if (fused)
            contract_finish(c, k2, n, p0, p1, p2);
          else
            contract_store(c, k2, n, p0, p1, p2);
        }
      },
      tpb);
  tg_parallel_for_long(
      "turbogap_soap_contract_pair_n_axis", (long long) n_pairs * n_max, stream,
      TG_LAMBDA(const long long t) {
        if (t / n_max < counts[1]) {
          const int k2 = order[n_pairs - 1 - t / n_max], n = t % n_max + 1;
          double p0, p1, p2;
          contract_axis<LM>(c, k2, n, p0, p1, p2);
          if (fused)
            contract_finish(c, k2, n, p0, p1, p2);
          else
            contract_store(c, k2, n, p0, p1, p2);
        }
      },
      tpb);
}

// pair_d(1:3, k) = sign * sum_s G(i, s) dq_s(i)/dr_k, i the site of pair k, for
// G(n_sites, n_soap) a gradient with respect to the normalised descriptor q.
// The same contraction as G against soap_cart_der, but dq/dr is never formed:
// G is carried back through the normalisation and the power spectrum to one
// complex vector per site and expansion coefficient, H(n, lm), and each pair
// then needs only its own coefficient derivatives against H.
extern "C" void gpu_soap_pair_contract(double* G_d, double sign, double* pair_d, hipStream_t* stream) {
  soap_expansion e = kept;
  int n_sites = e.n_sites;
  int n_pairs = e.n_pairs;
  int n_soap = e.n_soap;
  int k_max = e.k_max;
  int n_max = e.n_max;
  int l_max = e.l_max;

  // Through q = p/|p|: dE/dp = (G - q (q.G)) / |p|, site-major Gp(s, i) for
  // contract_h's row reads. 32 lanes per site form q.G in s order and share the
  // elements; the same expressions, the same bits.
  double* Gp_d;
  hipMallocAsync((void**) &Gp_d, sizeof(double) * n_sites * n_soap, stream[0]);
  tg_parallel_for_long(
      "turbogap_soap_contract_norm", (long long) n_sites * 32, stream,
      TG_LAMBDA(const long long t) {
        const int i = (int) (t / 32);
        const int lane = (int) (t % 32);
        // 32 terms loaded at a time, accumulated by every lane in s order
        // through shuffles: term by term, lane 0's walk.
        double qg = 0.0;
        for (int c = 0; c < n_soap; c += 32) {
          double a = 0.0;
          double b = 0.0;
          if (c + lane < n_soap) {
            a = e.soap_d[c + lane + i * n_soap];
            b = G_d[i + (c + lane) * n_sites];
          }
          const int m = (n_soap - c < 32) ? n_soap - c : 32;
          for (int r = 0; r < m; r++)
            qg += TG_SHFL(a, r) * TG_SHFL(b, r);
        }
        double inv = 1.0 / e.sqrt_dot_d[i];
        for (int s = lane; s < n_soap; s += 32)
          Gp_d[s + (long long) n_soap * i] = (G_d[i + s * n_sites] - e.soap_d[s + i * n_soap] * qg) * inv;
      },
      tpb);

  // Through p(n, np, l) = sum_m mult cnk(n).cnk(np): the diagonal is the
  // product of one coefficient with itself, so it carries twice. n fastest, so
  // that neighbouring threads write neighbouring H and share cnk and Gp.
#ifndef _KOKKOS
  const bool use_nf = e.rl_d && e.k2_start_d && n_sites > 0 && sizeof(hipDoubleComplex) * (size_t) n_max * k_max <= 40000;
#else
  const bool use_nf = false;
#endif
  hipDoubleComplex* H_d = nullptr;
  if (!use_nf)
    hipMallocAsync((void**) &H_d, sizeof(hipDoubleComplex) * n_sites * k_max * n_max, stream[0]);
  // One thread per (site, k, n), each H(n, k) summed over np in the same order,
  // for k_max / (l_max + 1) times the threads to hide the index -> Gp loads.
  if (!use_nf)
    tg_parallel_for_long(
        "turbogap_soap_contract_h", (long long) n_sites * n_max * k_max, stream,
        TG_LAMBDA(const long long t) {
          int n = (int) (t % n_max) + 1;
          int k0 = (int) ((t / n_max) % k_max);
          int i = (int) (t / n_max / k_max);
          int l = 0;
          while ((l + 1) * (l + 2) / 2 <= k0)
            l++;
          {
            int m = k0 - l * (l + 1) / 2;
            int k = k0 + 1;
            hipDoubleComplex h = make_hipDoubleComplex(0.0, 0.0);
            for (int np = 1; np <= n_max; np++) {
              int lo = n < np ? n : np;
              int hi = n < np ? np : n;
              int2 idx = e.index_d[l + (l_max + 1) * (hi - 1 + (lo - 1) * n_max)];
              if (idx.x < 0)
                continue;
              double w = Gp_d[idx.x + (long long) n_soap * i] * e.multiplicity_d[idx.y + m];
              if (n == np)
                w *= 2.0;
              hipDoubleComplex c = e.cnk_d[CNK_AT(i, k - 1, np - 1, n_max, k_max)];
              h.x += w * c.x;
              h.y += w * c.y;
            }
            H_d[n - 1 + n_max * (k - 1 + (long long) k_max * i)] = h;
          }
        },
        tpb);

  // Each pair's coefficient derivatives against H, one thread per (pair, n)
  // with n fastest so that rad and H are read contiguously across a warp; then
  // per pair, the sum over n in order and the Cartesian conversion of
  // cuda_get_soap_der_thr_one. The central pair is redone below.
  // Fused with rl_d and n_max dividing the warp: part is not formed.
#ifndef _KOKKOS
  const bool fused = e.rl_d && n_max <= 32 && (32 % n_max) == 0;
#else
  const bool fused = false;
#endif
  double* part_d = nullptr;
  bool finished = fused;
  if (use_nf)
    finished = true;
  if (!finished)
    hipMallocAsync((void**) &part_d, sizeof(double) * 3 * n_pairs * n_max, stream[0]);
  // With rl_d, A's derivatives are formed from A; otherwise they are read.
  if (e.rl_d) {
    contract_args c = {H_d,   e.ang_d, e.rl_d, e.tab_d, e.rad_d,  e.rad_der_d, e.k2_i_site_d, part_d, n_pairs,
                       n_max, k_max,   l_max,  e.rjs_d, e.trig_d, e.rcut_max,  sign,          pair_d};
    c.k2_start = e.k2_start_d;
    c.n_neigh = e.n_neigh_d;
    c.n_sites = n_sites;
    c.Gp = Gp_d;
    c.cnk = e.cnk_d;
    c.index = e.index_d;
    c.mult = e.multiplicity_d;
    c.n_soap = n_soap;
#ifndef _KOKKOS
    if (use_nf && l_max == 8 && n_max == 16)
      contract_pairs_nf<8, 16>(c, stream);
    else if (use_nf && l_max == 8 && n_max == 8)
      contract_pairs_nf<8, 8>(c, stream);
    else if (use_nf)
      contract_pairs_nf<-1, -1>(c, stream);
    else
#endif
      switch (l_max) {
      case 6:
        contract_pairs<6>(c, fused, stream);
        break;
      case 8:
        contract_pairs<8>(c, fused, stream);
        break;
      case 10:
        contract_pairs<10>(c, fused, stream);
        break;
      default:
        contract_pairs<-1>(c, fused, stream);
      }
  } else {
    tg_parallel_for_long(
        "turbogap_soap_contract_pair_n", (long long) n_pairs * n_max, stream,
        TG_LAMBDA(const long long t) {
          int n = t % n_max + 1;
          int k2 = t / n_max;
          int i = e.k2_i_site_d[k2] - 1;
          double rad = e.rad_d[n - 1 + k2 * n_max];
          double rad_der = e.rad_der_d[n - 1 + k2 * n_max];
          double f_rad = 0.0;
          double f_azi = 0.0;
          double f_pol = 0.0;
          for (int k = 1; k <= k_max; k++) {
            hipDoubleComplex h = H_d[n - 1 + n_max * (k - 1 + k_max * i)];
            hipDoubleComplex ang = e.ang_d[k2 + n_pairs * (k - 1)];
            hipDoubleComplex ang_rad = e.ang_rad_d[k2 + n_pairs * (k - 1)];
            hipDoubleComplex ang_azi = e.ang_azi_d[k2 + n_pairs * (k - 1)];
            hipDoubleComplex ang_pol = e.ang_pol_d[k2 + n_pairs * (k - 1)];
            f_rad += rad_der * (ang.x * h.x + ang.y * h.y) + rad * (ang_rad.x * h.x + ang_rad.y * h.y);
            f_azi += rad * (ang_azi.x * h.x + ang_azi.y * h.y);
            f_pol += rad * (ang_pol.x * h.x + ang_pol.y * h.y);
          }
          part_d[3 * t] = f_rad;
          part_d[3 * t + 1] = f_azi;
          part_d[3 * t + 2] = f_pol;
        },
        tpb);
  }
  if (!finished)
    tg_parallel_for(
        "turbogap_soap_contract_pair", n_pairs, stream,
        TG_LAMBDA(const int k2) {
          double f_rad = 0.0;
          double f_azi = 0.0;
          double f_pol = 0.0;
          if (e.rjs_d[k2] < e.rcut_max) {
            double Pi = 4.0 * acos(-1.0);
            for (int n = 0; n < n_max; n++) {
              f_rad += part_d[3 * (n + (long long) n_max * k2)];
              f_azi += part_d[3 * (n + (long long) n_max * k2) + 1];
              f_pol += part_d[3 * (n + (long long) n_max * k2) + 2];
            }
            f_rad *= Pi;
            f_azi *= Pi;
            f_pol *= Pi;
          }
          double cos_t = e.trig_d[k2];
          double sin_t = e.trig_d[k2 + (long long) n_pairs];
          double cos_f = e.trig_d[k2 + 2 * (long long) n_pairs];
          double sin_f = e.trig_d[k2 + 3 * (long long) n_pairs];
          double rj = e.rjs_d[k2];
          pair_d[3 * k2] = sign * (sin_t * cos_f * f_rad - cos_t * cos_f / rj * f_pol - sin_f / rj * f_azi);
          pair_d[3 * k2 + 1] = sign * (sin_t * sin_f * f_rad - cos_t * sin_f / rj * f_pol + cos_f / rj * f_azi);
          pair_d[3 * k2 + 2] = sign * (cos_t * f_rad + sin_t / rj * f_pol);
        },
        tpb);
  if (part_d)
    hipFreeAsync(part_d, stream[0]);

  // The central pair is minus the sum of the site's others, in their order.
  // One thread per site, four pairs' loads issued before their subtractions,
  // which stay in pair order. A warp per site repeats the work 32 times.
  tg_parallel_for(
      "turbogap_soap_contract_self", n_sites, stream,
      TG_LAMBDA(const int i) {
        const int k3 = e.k2_start_d[i];
        const int nn = e.n_neigh_d[i];
        const double* p = pair_d + 3LL * k3;
        double sx = 0.0;
        double sy = 0.0;
        double sz = 0.0;
        int j = 1;
        for (; j + 4 <= nn; j += 4) {
          const double x0 = p[3 * j], y0 = p[3 * j + 1], z0 = p[3 * j + 2];
          const double x1 = p[3 * j + 3], y1 = p[3 * j + 4], z1 = p[3 * j + 5];
          const double x2 = p[3 * j + 6], y2 = p[3 * j + 7], z2 = p[3 * j + 8];
          const double x3 = p[3 * j + 9], y3 = p[3 * j + 10], z3 = p[3 * j + 11];
          sx -= x0;
          sx -= x1;
          sx -= x2;
          sx -= x3;
          sy -= y0;
          sy -= y1;
          sy -= y2;
          sy -= y3;
          sz -= z0;
          sz -= z1;
          sz -= z2;
          sz -= z3;
        }
        for (; j < nn; j++) {
          sx -= p[3 * j];
          sy -= p[3 * j + 1];
          sz -= p[3 * j + 2];
        }
        pair_d[3LL * k3] = sx;
        pair_d[3LL * k3 + 1] = sy;
        pair_d[3LL * k3 + 2] = sz;
      },
      tpb);

  hipFreeAsync(Gp_d, stream[0]);
  if (H_d)
    hipFreeAsync(H_d, stream[0]);
}
// Two earlier versions of the derivative kernel (cuda_get_derivatives and
// cuda_get_derivatives_new) used to live here, inside a block comment and
// with their only call site commented out as well. They also wrote
// cnk_*_der_d with a different memory layout than the live kernel below and
// its consumer use, so they were a trap for anyone editing this path.
// Removed.
__global__ void cuda_get_derivatives_new_new(double* radial_exp_coeff_d, hipDoubleComplex* angular_exp_coeff_d,
                                             double* radial_exp_coeff_der_d, hipDoubleComplex* angular_exp_coeff_rad_der_d,
                                             hipDoubleComplex* angular_exp_coeff_azi_der_d,
                                             hipDoubleComplex* angular_exp_coeff_pol_der_d, hipDoubleComplex* cnk_rad_der_d,
                                             hipDoubleComplex* cnk_azi_der_d, hipDoubleComplex* cnk_pol_der_d, double* rjs_d,
                                             double rcut_max, int n_atom_pairs, int n_sites, int n_soap, int k_max, int n_max,
                                             int l_max) {
  int k2 = threadIdx.x + blockDim.x * blockIdx.x;
  int n = blockIdx.y + 1;
  int k = blockIdx.z + 1;
  double Pi = 4.0 * acos(-1.0);
  if (k2 < n_atom_pairs) {
    double my_rjs = rjs_d[k2];
    if (my_rjs < rcut_max) {
      double my_radial_exp_c;
      my_radial_exp_c = radial_exp_coeff_d[n - 1 + k2 * n_max];
      double my_radial_exp_c_der;
      my_radial_exp_c_der = radial_exp_coeff_der_d[n - 1 + k2 * n_max];
      //int k=1+l*(l+1)/2+m;
      hipDoubleComplex my_cnk_rad_der;
      hipDoubleComplex my_cnk_azi_der;
      hipDoubleComplex my_cnk_pol_der;
      hipDoubleComplex my_ang_exp_c;
      my_ang_exp_c = angular_exp_coeff_d[k2 + n_atom_pairs * (k - 1)]; //angular_exp_coeff_d[k-1+k2*k_max];
      hipDoubleComplex my_ang_exp_c_rad_der;
      my_ang_exp_c_rad_der = angular_exp_coeff_rad_der_d[k2 + (k - 1) * n_atom_pairs]; //angular_exp_coeff_rad_der_d[k-1+k2*k_max];
      hipDoubleComplex my_ang_exp_c_azi_der;
      my_ang_exp_c_azi_der = angular_exp_coeff_azi_der_d[k2 + (k - 1) * n_atom_pairs]; //angular_exp_coeff_azi_der_d[k-1+k2*k_max];
      hipDoubleComplex my_ang_exp_c_pol_der;
      my_ang_exp_c_pol_der = angular_exp_coeff_pol_der_d[k2 + (k - 1) * n_atom_pairs]; //angular_exp_coeff_pol_der_d[k-1+k2*k_max];

      my_cnk_rad_der = cnk_rad_der_of(my_ang_exp_c, my_ang_exp_c_rad_der, my_radial_exp_c, my_radial_exp_c_der, Pi);
      my_cnk_azi_der = cnk_ang_der_of(my_ang_exp_c_azi_der, my_radial_exp_c, Pi);
      my_cnk_pol_der = cnk_ang_der_of(my_ang_exp_c_pol_der, my_radial_exp_c, Pi);

      //i_site+n_sites*(i_k+i_n*k_max);
      cnk_rad_der_d[k2 + n_atom_pairs * (k - 1 + (n - 1) * k_max)] =
          my_cnk_rad_der; //cnk_rad_der_d[k-1+k_max*(n-1+k2*n_max)]=my_cnk_rad_der;
      cnk_azi_der_d[k2 + n_atom_pairs * (k - 1 + (n - 1) * k_max)] =
          my_cnk_azi_der; //cnk_azi_der_d[k-1+k_max*(n-1+k2*n_max)]=my_cnk_azi_der;
      cnk_pol_der_d[k2 + n_atom_pairs * (k - 1 + (n - 1) * k_max)] =
          my_cnk_pol_der; //cnk_pol_der_d[k-1+k_max*(n-1+k2*n_max)]=my_cnk_pol_der;
    }
  }
}


extern "C" void gpu_get_derivatives(double* radial_exp_coeff_d, hipDoubleComplex* angular_exp_coeff_d,
                                    double* radial_exp_coeff_der_d, hipDoubleComplex* angular_exp_coeff_rad_der_d,
                                    hipDoubleComplex* angular_exp_coeff_azi_der_d, hipDoubleComplex* angular_exp_coeff_pol_der_d,
                                    hipDoubleComplex* cnk_rad_der_d, hipDoubleComplex* cnk_azi_der_d,
                                    hipDoubleComplex* cnk_pol_der_d, double* rjs_d, double rcut_max, int n_atom_pairs, int n_sites,
                                    int n_soap, int k_max, int n_max, int l_max, hipStream_t* stream) {
  cuda_get_derivatives_new_new<<<dim3((n_atom_pairs + tpbcnk - 1) / tpbcnk, n_max, k_max), tpbcnk, 0, stream[0]>>>(
      radial_exp_coeff_d, angular_exp_coeff_d, radial_exp_coeff_der_d, angular_exp_coeff_rad_der_d, angular_exp_coeff_azi_der_d,
      angular_exp_coeff_pol_der_d, cnk_rad_der_d, cnk_azi_der_d, cnk_pol_der_d, rjs_d, rcut_max, n_atom_pairs, n_sites, n_soap,
      k_max, n_max, l_max);

  /*}
      hipEventRecord(stop);
      hipEventSynchronize(stop);
      milliseconds = 0.0;
      hipEventElapsedTime(&milliseconds, start, stop);
      printf("\n Time of the second kernel in s %f\n", milliseconds/1000.0);

      exit(0);*/
}
