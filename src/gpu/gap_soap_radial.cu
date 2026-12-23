// The soap_turbo radial expansion: poly3 and poly3gauss basis coefficients and
// their derivatives, plus the global scaling applied to them.
//
// This is the single most expensive kernel family in a GAP run.
#include "gpu_backend.h"
#include "gpu_common.h"
#include "gap_gpu.h"

#define tpb 64
#define mode_polynomial 1

// A note on why there is almost no pow() left in this file.
//
// nvcc does NOT fold pow(x, 2) into x * x, even with a literal exponent: the
// PTX for this translation unit carried 27 real calls to
// __internal_accurate_pow -- a log2, an exp2 and their correction terms, a few
// hundred FP64 instructions, to square a number. The 51 literal-exponent calls
// are now multiplies and pow(pi, 0.25) is sqrt(sqrt(pi)).
//
// Every replacement is PARENTHESISED. `1.0 / pow(x, 2)` written as
// `1.0 / x * x` is 1.0, because / and * have equal precedence and associate
// left. The unparenthesised version of this change built cleanly, ran, and put
// an 80% error in energy_soap; the regression suite is what found it.
//
// The four that remain cannot be done this way: pow(tmp1, amplitude_scaling)
// takes its exponent from a per-species input.


TG_INLINE_FUNCTION double N_a(double rcut, int a) {
  const int b = 2 * a + 5;
  return sqrt(rcut / static_cast<double>(b));
}


static void cuda_global_scaling(double* radial_exp_coeff_d, int* i_beg_d, int* i_end_d, double* global_scaling_d, int n_max,
                                int n_atom_pairs, int n_species, double* rcut_hard_d, int* k2_i_site_d, int* k2_start_d, int divide,
                                hipStream_t* stream) {
  tg_parallel_for(
      "turbogap_soap_global_scaling", n_atom_pairs, stream,
      TG_LAMBDA(const int i_ij) {
    //int i_site=k2_i_site_d[i_ij];
    //int k2start=k2_start_d[i_site-1];
    //if(i_ij!=k2start)
    {
      int i_one = 0;
      for (int i = 0; i < n_species; i++) {
    for (int ii = i_beg_d[i]; ii <= i_end_d[i]; ii++) {
      double loc_rad_exp_coeff =
          radial_exp_coeff_d[i_one + i_ij * n_max] *
          global_scaling_d[i]; //radial_exp_coeff_d[i_ij+i_one*size_radial_exp_coeff_two]*global_scaling_d[i];
      // The value and its radial derivative come out of the radial
      // kernels in different units (the derivative is with respect to
      // the reduced coordinate r/rcut_hard), hence the opposite powers
      // of sqrt(rcut_hard) here. Verified: forcing both to the same
      // factor makes cnk_rad_der far worse.
      if (divide == 0) {
        loc_rad_exp_coeff *= sqrt(rcut_hard_d[i]);
      }
      if (divide == 1) {
        loc_rad_exp_coeff *= 1.0 / sqrt(rcut_hard_d[i]);
      }
      radial_exp_coeff_d[i_one + i_ij * n_max] =
          loc_rad_exp_coeff; //radial_exp_coeff_d[i_ij+i_one*size_radial_exp_coeff_two]=loc_rad_exp_coeff;

      i_one++;
    }
      }
}
},
      tpb);
}


// cuda_poly3gauss_one used to be launched here. Its body had been commented
// out, so it read nothing, wrote nothing and only ran an empty loop nest.
// Removed along with the kernel; the real work is done by cuda_global_scaling
// below.

extern "C" void gpu_get_radial_exp_coeff_poly3gauss(double* radial_exp_coeff_d, double* radial_exp_coeff_der_d, int* i_beg_d,
                                                    int* i_end_d, double* global_scaling_d, int size_radial_exp_coeff_one,
                                                    int size_radial_exp_coeff_two, int n_species, bool c_do_derivatives,
                                                    int bintybint, double* rcut_hard_d, int* k2_i_site_d, int* k_2start_d,
                                                    hipStream_t* stream) {
  dim3 nblocks = dim3((size_radial_exp_coeff_two - 1 + tpb) / tpb, 1, 1);
  dim3 nthreads = dim3(tpb, 1, 1);
  int divide;
  divide = 0;
  cuda_global_scaling(radial_exp_coeff_d, i_beg_d, i_end_d, global_scaling_d, size_radial_exp_coeff_one, size_radial_exp_coeff_two,
                      n_species, rcut_hard_d, k2_i_site_d, k_2start_d, divide, stream);
  /* gpuErrchk( hipPeekAtLastError() );
       gpuErrchk( hipDeviceSynchronize() ); */
  if (c_do_derivatives) {
    divide = 1;
    cuda_global_scaling(radial_exp_coeff_der_d, i_beg_d, i_end_d, global_scaling_d, size_radial_exp_coeff_one,
                        size_radial_exp_coeff_two, n_species, rcut_hard_d, k2_i_site_d, k_2start_d, divide, stream);
  }
  /* gpuErrchk( hipPeekAtLastError() );
       gpuErrchk( hipDeviceSynchronize() );   */
}

// ---------------------------------------------------------------------------
// poly3gauss with interpolation_tables: per species block, a non-central pair's
// coefficients and derivatives depend on rjs alone, so each parameter set gets a
// table on RT_N+1 nodes over [0, rcut_hard], built by poly3gauss_pair_exact and
// read with a 4-point cubic Lagrange interpolant. An interval is used only if
// every row agrees at its midpoint to RT_TOL of the row's largest node value;
// the first and last intervals, rejected ones and central pairs (left zero) are
// exact. RT_SLOTS tables are cached and selected by key on the device
// (rt_select), with no host sync; one cache per process, on get_soap's stream.
// ---------------------------------------------------------------------------
#ifdef _KOKKOS
#define RT_FENCE() Kokkos::memory_fence()
#define RT_ATOMIC_MAX_U64(addr, val) Kokkos::atomic_max((addr), (val))
#else
#define RT_FENCE() __threadfence()
#define RT_ATOMIC_MAX_U64(addr, val) atomicMax((addr), (val))
#endif

namespace {
constexpr int RT_N = 8192;
constexpr int RT_SLOTS = 4;
constexpr double RT_TOL = 1.0e-8; // tighter, the exact derivative rows' roundoff fails intervals
// state_d entries
constexpr int RT_SEL = 0, RT_BUILD = 1, RT_NEXT = 2, RT_DONE = 3, RT_VALID = 4, RT_MISM = 4 + RT_SLOTS,
              RT_NSTATE = 4 + 2 * RT_SLOTS;

struct rt_cache_t {
  int cap = 0;                          // n_max the buffers hold; n_species <= n_max
  bool failed = false;                  // allocation failed once: exact path only
  double* tab_d = nullptr;              // RT_SLOTS x (RT_N+1) nodes x 2 n_max rows (exp, then der)
  unsigned char* ok_d = nullptr;        // RT_SLOTS x cap species x (RT_N+1) intervals
  double* key_d = nullptr;              // RT_SLOTS x rt_key_len(cap)
  int* state_d = nullptr;               // slot of this call, build flag, next victim, select counter,
                                        // slot valid and key mismatch flags (RT_SEL ...)
  double* mid_d = nullptr;              // RT_N midpoints x 2 n_max (build scratch)
  unsigned long long* rmax_d = nullptr; // 2 n_max row maxima over the nodes, as the bits of |value|
  double* tmp_d = nullptr;              // exact-routine scratch for 2 RT_N + 1 points
};
rt_cache_t rt_cache;
// interpolation_tables, from gpu_set_soap_radial_tables. Off: every pair exact.
bool rt_enabled = false;

inline long rt_key_len(int cap) {
  return 4 + 7L * cap + (long) cap * cap;
}
inline long rt_tab_stride(int cap) {
  return (long) (RT_N + 1) * 2 * cap;
}
inline long rt_ok_stride(int cap) {
  return (long) cap * (RT_N + 1);
}

void rt_free() {
  hipFree(rt_cache.tab_d);
  hipFree(rt_cache.ok_d);
  hipFree(rt_cache.key_d);
  hipFree(rt_cache.state_d);
  hipFree(rt_cache.mid_d);
  hipFree(rt_cache.rmax_d);
  hipFree(rt_cache.tmp_d);
  rt_cache = rt_cache_t();
}

// Buffers for n_max; false if there are none to be had (the caller then takes
// the exact path). Growing drops the cached tables.
bool rt_reserve(int n_max, hipStream_t* stream) {
  if (rt_cache.failed)
    return false;
  if (n_max <= rt_cache.cap)
    return true;
  if (rt_cache.cap > 0) {
    hipStreamSynchronize(stream[0]); // queued kernels may still read the old table
    rt_free();
  }
  const int cap = n_max;
  const long npts = 2L * RT_N + 1;
  bool ok = hipMalloc((void**) &rt_cache.tab_d, sizeof(double) * RT_SLOTS * rt_tab_stride(cap)) == hipSuccess &&
            hipMalloc((void**) &rt_cache.ok_d, RT_SLOTS * rt_ok_stride(cap)) == hipSuccess &&
            hipMalloc((void**) &rt_cache.key_d, sizeof(double) * RT_SLOTS * rt_key_len(cap)) == hipSuccess &&
            hipMalloc((void**) &rt_cache.state_d, sizeof(int) * RT_NSTATE) == hipSuccess &&
            hipMalloc((void**) &rt_cache.mid_d, sizeof(double) * RT_N * 2 * cap) == hipSuccess &&
            hipMalloc((void**) &rt_cache.rmax_d, sizeof(unsigned long long) * 2 * cap) == hipSuccess &&
            hipMalloc((void**) &rt_cache.tmp_d, sizeof(double) * npts * (3 * cap + 4)) == hipSuccess &&
            hipMemset(rt_cache.state_d, 0, sizeof(int) * RT_NSTATE) == hipSuccess;
  if (!ok) {
    (void) hipGetLastError();
    rt_free();
    rt_cache.failed = true;
    return false;
  }
  rt_cache.cap = cap;
  return true;
}

// The cubic Lagrange weights on nodes i-1, i, i+1, i+2 at x = i + t.
TG_INLINE_FUNCTION void rt_weights(double t, double& wm, double& w0, double& w1, double& w2) {
  wm = -t * (t - 1.0) * (t - 2.0) / 6.0;
  w0 = (t + 1.0) * (t - 1.0) * (t - 2.0) * 0.5;
  w1 = -(t + 1.0) * t * (t - 2.0) * 0.5;
  w2 = (t + 1.0) * t * (t - 1.0) / 6.0;
}

// The global scaling and the sqrt(rcut_hard) factors, in the order of
// operations of cuda_global_scaling.
TG_INLINE_FUNCTION double rt_scale(double v, double gs, double rcut_hard_in) {
  double w = v * gs;
  w *= sqrt(rcut_hard_in);
  return w;
}
TG_INLINE_FUNCTION double rt_scale_der(double v, double gs, double rcut_hard_in) {
  double w = v * gs;
  w *= 1.0 / sqrt(rcut_hard_in);
  return w;
}
} // namespace

// What the coefficients of a non-central poly3gauss pair depend on besides
// its distance; passed by value into the kernels.
struct p3g_params {
  int n_species, n_max, mode, radial_enhancement;
  const double *rcut_hard, *rcut_soft, *atom_sigma, *atom_sigma_scaling, *amplitude_scaling, *nf, *W;
  const int *alpha_max, *i_beg, *i_end;
};

// The exact coefficients of one non-central pair at rjs for species i_sp, rows
// i_beg..i_end of out and out_der, scaled by gs when scale. t1, t2 (alpha_max,
// + 2 with derivatives) and td (alpha_max) are its scratch.
TG_INLINE_FUNCTION void poly3gauss_pair_exact(double rjs, int i_sp, bool do_derivatives, const p3g_params& P, double* t1,
                                              double* t2, double* td, double* out, double* out_der, bool scale = false,
                                              double gs = 1.0) {
  const int n_max = P.n_max, mode = P.mode, radial_enhancement = P.radial_enhancement;
  const double *rcut_hard_d = P.rcut_hard, *rcut_soft_d = P.rcut_soft, *atom_sigma_d = P.atom_sigma;
  const double *atom_sigma_scaling_d = P.atom_sigma_scaling, *amplitude_scaling_d = P.amplitude_scaling, *nf_d = P.nf;
  const double* W_d = P.W;
  const int *alpha_max_d = P.alpha_max, *i_beg_d = P.i_beg, *i_end_d = P.i_end;
  int n, d, k;
  double ampli_tude, ampli_tude_der, C1, C2, W_exp, nf, atom_sigma_f, rj_f, sf2;
  double tmp1, tmp2, tmp3, tmp4, tmp5, tmp6, tmp7;
  double rcut_hard_in = rcut_hard_d[i_sp];
  int alpha_max = alpha_max_d[i_sp];
  int alpha_max_der = alpha_max;
  if (do_derivatives)
    alpha_max_der += 2;
  {
    double pi = acos(-1.0);
    double sq2 = sqrt(2.0);
    double rcut_soft_in = rcut_soft_d[i_sp];
    double rcut_soft = rcut_soft_in / rcut_hard_in;
    double rcut_hard = 1.0;
    double atom_sigma_in = atom_sigma_d[i_sp];
    double atom_sigma = atom_sigma_in / rcut_hard_in;
    double dr = 1.0 - rcut_soft_in / rcut_hard_in;
    double N_gauss = sqrt(2.0 / atom_sigma) / sqrt(sqrt(pi));
    double pref_f = 0.0;
    for (n = 0; n < alpha_max_der; n++) {
      t1[n] = 0.0;
      t2[n] = 0.0;
    }
    if (do_derivatives)
      for (n = 0; n < alpha_max; n++)
        td[n] = 0.0;
    double rj = rjs / rcut_hard_in;
    double atom_sigma_scaling = atom_sigma_scaling_d[i_sp];
    double atom_sigma_scaled = atom_sigma + atom_sigma_scaling * rj;
    double s2 = (atom_sigma_scaled * atom_sigma_scaled);
    double amplitude_scaling = amplitude_scaling_d[i_sp];
    tmp1 = 1.0 + rj * rj * (2.0 * rj - 3.0);
    tmp2 = atom_sigma_scaling / atom_sigma_scaled;
    tmp3 = 6.0 / atom_sigma_scaled * rj * (rj - 1.0);
    if (mode == mode_polynomial) {
      if (amplitude_scaling == 0.0) {
        ampli_tude = 1.0 / atom_sigma_scaled;
        ampli_tude_der = -atom_sigma_scaling / s2;
      } else if (tmp1 <= 1.e-10) {
        ampli_tude = 0.0;
        ampli_tude_der = 0.0;
      } else {
        if (amplitude_scaling == 1.0) {
          ampli_tude = 1.0 / atom_sigma_scaled * tmp1;
          ampli_tude_der = tmp3 - tmp2 * ampli_tude;
        } else {
          ampli_tude = 1.0 / atom_sigma_scaled * pow(tmp1, amplitude_scaling);
          // The trailing term is a product, matching the CPU:
          //   - atom_sigma_scaling/atom_sigma_scaled * amplitude
          // It was written as "- tmp2 - ampli_tude", subtracting the two
          // factors instead of multiplying them. Only this branch was
          // affected; the amplitude_scaling == 1 case above is correct.
          ampli_tude_der = amplitude_scaling * tmp3 * pow(tmp1, amplitude_scaling - 1.0) - tmp2 * ampli_tude;
        }
      }
    }
    tmp3 = rj + sqrt(2.0 / pi) * atom_sigma_scaled;
    tmp4 = sqrt(8.0 / pi) * atom_sigma_scaled;
    tmp5 = rj * rj + s2 + tmp4 * rj;
    if (radial_enhancement == 1) {
      ampli_tude_der = ampli_tude * (1.0 + sqrt(2.0 / pi) * atom_sigma_scaling) + ampli_tude_der * tmp3;
      ampli_tude = ampli_tude * tmp3;
    } else if (radial_enhancement == 2) {
      ampli_tude_der =
          ampli_tude * (2.0 * rj + 2.0 * atom_sigma_scaled * atom_sigma_scaling + tmp4 + sqrt(8.0 / pi) * rj * atom_sigma_scaling) +
          ampli_tude_der * tmp5;
      ampli_tude = ampli_tude * tmp5;
    }
    double I_n = 0.0;
    double N_n = 1.0;
    double N_np1 = N_a(rcut_hard, -2);
    double I_np1 = sqrt(pi / 2.0) * atom_sigma_scaled *
                   (erf((rcut_soft - rj) / sq2 / atom_sigma_scaled) - erf((-rj) / sq2 / atom_sigma_scaled)) / N_np1;
    double I_np2, N_np2;
    C1 = (rcut_hard_in == rcut_soft_in) ? 0.0 : s2 / dr * exp(-0.5 * ((rcut_soft - rj) * (rcut_soft - rj)) / s2);
    C2 = s2 / rcut_hard * exp(-0.5 * (rj * rj) / s2);
    for (n = -1; n <= alpha_max_der - 1; n++) {
      C1 = C1 * dr;
      C2 = C2 * rcut_hard;
      N_np2 = N_a(rcut_hard, n);
      I_np2 = s2 * double(n + 1) * N_n / N_np2 * I_n - N_np1 * (rj - rcut_hard) / N_np2 * I_np1 + C1 / N_np2 - C2 / N_np2;
      if (n > 0)
        t1[n - 1] = I_np2;
      N_n = N_np1;
      N_np1 = N_np2;
      I_n = I_np1;
      I_np1 = I_np2;
    }
    if (do_derivatives) {
      tmp1 = atom_sigma_scaling * (rj - rcut_hard) / atom_sigma_scaled;
      tmp2 = (rj - rcut_hard) / s2 * (tmp1 - 1.0);
      tmp3 = rcut_hard * (2.0 * tmp1 - 1.0) / s2;
      tmp4 = atom_sigma_scaling * rcut_hard * rcut_hard / (atom_sigma_scaled * atom_sigma_scaled * atom_sigma_scaled);
      tmp5 = t1[0];
      tmp6 = t1[1];
      for (n = 1; n <= alpha_max - 1; n++) {
        tmp7 = t1[n + 1];
        td[n - 1] = tmp2 * tmp5 + tmp3 * N_a(rcut_hard, n + 1) / N_a(rcut_hard, n) * tmp6 +
                    tmp4 * N_a(rcut_hard, n + 2) / N_a(rcut_hard, n) * tmp7;
        tmp5 = tmp6;
        tmp6 = tmp7;
      }
    }
    if (false || (rcut_soft - rj) < 4.0 * atom_sigma_scaled) {
      nf = nf_d[i_sp];
      tmp1 = dr * dr / nf / nf;
      atom_sigma_f = atom_sigma_scaled * dr / nf / sqrt(s2 + tmp1);
      rj_f = (s2 * rcut_soft + tmp1 * rj) / (s2 + tmp1);
      sf2 = (atom_sigma_f * atom_sigma_f);
      pref_f = exp(-0.5 * ((rcut_soft - rj) * (rcut_soft - rj)) / (s2 + tmp1));
      I_n = 0.0;
      N_n = 1.0;
      N_np1 = N_a(rcut_hard, -2);
      I_np1 = sqrt(pi / 2.0) * atom_sigma_f *
              (erf((rcut_hard - rj_f) / sq2 / atom_sigma_f) - erf((rcut_soft - rj_f) / sq2 / atom_sigma_f)) / N_np1;
      C2 = sf2 / dr * exp(-0.5 * ((rcut_soft - rj_f) * (rcut_soft - rj_f)) / sf2);
      for (n = -1; n <= alpha_max_der - 1; n++) {
        C2 *= dr;
        double N_np2 = N_a(rcut_hard, n);
        double I_np2 = sf2 * double(n + 1) * N_n / N_np2 * I_n - N_np1 * (rj_f - rcut_hard) / N_np2 * I_np1 - C2 / N_np2;
        if (n > 0)
          t2[n - 1] += I_np2;
        N_n = N_np1;
        N_np1 = N_np2;
        I_n = I_np1;
        I_np1 = I_np2;
      }
      if (do_derivatives) {
        double denom = s2 + tmp1;
        double der_pref_f = pref_f * ((rcut_soft - rj) / denom + ((rcut_soft - rj) * (rcut_soft - rj)) / (denom * denom) *
                                                                     atom_sigma_scaled * atom_sigma_scaling);
        double der_rjf_rj = (2.0 * atom_sigma_scaled * rcut_soft * atom_sigma_scaling + tmp1) / denom -
                            (s2 * rcut_soft + tmp1 * rj) * 2.0 * atom_sigma_scaled * atom_sigma_scaling / (denom * denom);
        double der_sjf_rj = atom_sigma_scaling * dr / nf / sqrt(denom) * (1.0 - (atom_sigma_scaled * atom_sigma_scaled) / denom);
        tmp2 = (rj_f - rcut_hard) / sf2 * (der_sjf_rj * (rj_f - rcut_hard) / atom_sigma_f - der_rjf_rj);
        tmp3 = rcut_hard / sf2 * (2.0 * der_sjf_rj * (rj_f - rcut_hard) / atom_sigma_f - der_rjf_rj);
        tmp4 = der_sjf_rj * rcut_hard * rcut_hard / (atom_sigma_f * atom_sigma_f * atom_sigma_f);
        tmp5 = t2[0];
        tmp6 = t2[1];
        for (n = 1; n <= alpha_max - 1; n++) {
          tmp7 = t2[n + 1];
          td[n - 1] += pref_f * (tmp2 * tmp5 + tmp3 * N_a(rcut_hard, n + 1) / N_a(rcut_hard, n) * tmp6 +
                                 tmp4 * N_a(rcut_hard, n + 2) / N_a(rcut_hard, n) * tmp7) +
                       der_pref_f * tmp5;
          tmp5 = tmp6;
          tmp6 = tmp7;
        }
      }
    }
    t1[alpha_max - 1] = 0.0;
    t2[alpha_max - 1] = 0.0;
    if (false || rj < 4.0 * (atom_sigma + atom_sigma_scaled)) {
      double sigma_star = sqrt((atom_sigma * atom_sigma) + s2);
      t1[alpha_max - 1] = exp(-0.5 * (rj * rj) / (sigma_star * sigma_star)) * sqrt(pi / 2.0) * atom_sigma_scaled * atom_sigma /
                          sigma_star * (1.0 + erf(atom_sigma / atom_sigma_scaled * rj / sq2 / sigma_star)) * N_gauss;
      if (do_derivatives)
        td[alpha_max - 1] =
            ((rj * rj) * atom_sigma_scaling / (atom_sigma_scaled * atom_sigma_scaled * atom_sigma_scaled) -
             rj / (sigma_star * sigma_star) +
             atom_sigma_scaling * (rj * rj) * (atom_sigma * atom_sigma * atom_sigma * atom_sigma) /
                 (atom_sigma_scaled * atom_sigma_scaled * atom_sigma_scaled) / (sigma_star * sigma_star * sigma_star * sigma_star) +
             atom_sigma_scaling * (atom_sigma * atom_sigma) / atom_sigma_scaled / (sigma_star * sigma_star) -
             2.0 * (rj * rj) * atom_sigma_scaling * (atom_sigma * atom_sigma) /
                 (atom_sigma_scaled * atom_sigma_scaled * atom_sigma_scaled) / (sigma_star * sigma_star)) *
                t1[alpha_max - 1] +
            (1. / s2 - 2.0 * rj * atom_sigma_scaling / (atom_sigma_scaled * atom_sigma_scaled * atom_sigma_scaled)) * s2 *
                (atom_sigma * atom_sigma) / (sigma_star * sigma_star) * sqrt(2.0 / atom_sigma) / sqrt(sqrt(pi)) *
                exp(-0.5 * (rj * rj) / (sigma_star * sigma_star) * (1.0 + (atom_sigma * atom_sigma) / s2)) +
            sqrt(2.0 / atom_sigma) / sqrt(sqrt(pi)) *
                exp(-0.5 * (rj * rj) / (sigma_star * sigma_star) * (1.0 + (atom_sigma * atom_sigma) / s2)) * atom_sigma_scaling /
                atom_sigma_scaled * rj * (atom_sigma * atom_sigma * atom_sigma * atom_sigma) /
                (sigma_star * sigma_star * sigma_star * sigma_star);
    }
    if (do_derivatives) {
      for (n = 0; n < alpha_max; n++)
        td[n] = ampli_tude * td[n] + ampli_tude_der * (t1[n] + pref_f * t2[n]);
      for (d = i_beg_d[i_sp]; d <= i_end_d[i_sp]; d++) {
        W_exp = 0.0;
        k = 0;
        for (n = i_beg_d[i_sp]; n <= i_end_d[i_sp]; n++) {
          W_exp += W_d[(n - 1) * n_max + d - 1] * td[k];
          k += 1;
        }
        out_der[d - 1] = scale ? rt_scale_der(W_exp, gs, rcut_hard_in) : W_exp;
      }
    }
    for (d = i_beg_d[i_sp]; d <= i_end_d[i_sp]; d++) {
      W_exp = 0.0;
      k = 0;
      for (n = i_beg_d[i_sp]; n <= i_end_d[i_sp]; n++) {
        W_exp += W_d[(n - 1) * n_max + d - 1] * (t1[k] + pref_f * t2[k]);
        k += 1;
      }
      out[d - 1] = scale ? rt_scale(ampli_tude * W_exp, gs, rcut_hard_in) : ampli_tude * W_exp;
    }
  }
}

// Entry i of the key of this call: n_species, n_max, mode, radial_enhancement,
// then per species alpha_max, rcut_hard, rcut_soft, atom_sigma,
// atom_sigma_scaling, amplitude_scaling, nf, then all of W.
TG_INLINE_FUNCTION double rt_key_value(int i, const p3g_params& P) {
  if (i < 4)
    return i == 0 ? (double) P.n_species : i == 1 ? (double) P.n_max : i == 2 ? (double) P.mode : (double) P.radial_enhancement;
  i -= 4;
  if (i < 7 * P.n_species) {
    int sp = i / 7;
    switch (i % 7) {
    case 0:
      return (double) P.alpha_max[sp];
    case 1:
      return P.rcut_hard[sp];
    case 2:
      return P.rcut_soft[sp];
    case 3:
      return P.atom_sigma[sp];
    case 4:
      return P.atom_sigma_scaling[sp];
    case 5:
      return P.amplitude_scaling[sp];
    default:
      return P.nf[sp];
    }
  }
  return P.W[i - 7 * P.n_species];
}

// Find this call's table slot, or claim one and raise the build flag. One
// thread per key entry compares it against every slot; the last thread to
// finish (the counter RT_DONE) picks the first valid slot without a mismatch.
static void rt_select(const p3g_params& P, hipStream_t* stream) {
  const double* key_d = rt_cache.key_d;
  int* state_d = rt_cache.state_d;
  unsigned long long* rmax_d = rt_cache.rmax_d;
  const long kstride = rt_key_len(rt_cache.cap);
  const int klen = (int) (4 + 7L * P.n_species + (long) P.n_max * P.n_max);
  tg_parallel_for(
      "turbogap_soap_radial_table_select", klen, stream,
      TG_LAMBDA(const int i) {
        double v = rt_key_value(i, P);
        for (int s = 0; s < RT_SLOTS; s++)
          if (!(key_d[s * kstride + i] == v))
            TG_ATOMIC_ADD(&state_d[RT_MISM + s], 1);
        RT_FENCE();
        if (TG_ATOMIC_FETCH_ADD(&state_d[RT_DONE], 1) != klen - 1)
          return;
        // The last thread: every other thread's mismatches are in.
        RT_FENCE();
        int sel = -1;
        for (int s = 0; s < RT_SLOTS; s++) {
          if (sel < 0 && state_d[RT_VALID + s] && TG_ATOMIC_FETCH_ADD(&state_d[RT_MISM + s], 0) == 0)
            sel = s;
          state_d[RT_MISM + s] = 0;
        }
        state_d[RT_DONE] = 0;
        int build = 0;
        if (sel < 0) {
          sel = state_d[RT_NEXT];
          state_d[RT_NEXT] = (sel + 1) % RT_SLOTS;
          state_d[RT_VALID + sel] = 1; // the key is written by the points kernel
          for (int r = 0; r < 2 * P.n_max; r++)
            rmax_d[r] = 0ULL;
          build = 1;
        }
        state_d[RT_SEL] = sel;
        state_d[RT_BUILD] = build;
      },
      tpb);
}

// Fill the selected slot when the build flag is up: the first kernel writes the
// key, the exact values at nodes and midpoints and each row's largest magnitude
// (atomicMax on a non-negative double's bits); the second checks each midpoint.
static void rt_build(const p3g_params& P, hipStream_t* stream) {
  const int cap = rt_cache.cap;
  const int* state_d = rt_cache.state_d;
  double* key_d = rt_cache.key_d;
  double* tab_d = rt_cache.tab_d;
  unsigned char* ok_d = rt_cache.ok_d;
  double* mid_d = rt_cache.mid_d;
  unsigned long long* rmax_d = rt_cache.rmax_d;
  double* tmp_d = rt_cache.tmp_d;
  const long kstride = rt_key_len(cap), tstride = rt_tab_stride(cap), ostride = rt_ok_stride(cap);
  const int klen = (int) (4 + 7L * P.n_species + (long) P.n_max * P.n_max);
  const int n_max = P.n_max, n_species = P.n_species;
  const int nrow = 2 * n_max;
  const int npts = 2 * RT_N + 1;
  const int ntemp = cap + 2;

  // Point q <= RT_N is node q; q = RT_N + 1 + m is the midpoint of interval m.
  tg_parallel_for(
      "turbogap_soap_radial_table_points", npts, stream,
      TG_LAMBDA(const int q) {
        if (!state_d[RT_BUILD])
          return;
        const int sel = state_d[RT_SEL];
        for (int i = q; i < klen; i += npts)
          key_d[sel * kstride + i] = rt_key_value(i, P);
        double* t1 = tmp_d + (long) q * ntemp;
        double* t2 = tmp_d + (long) npts * ntemp + (long) q * ntemp;
        double* td = tmp_d + 2L * npts * ntemp + (long) q * cap;
        double* out = (q <= RT_N) ? tab_d + sel * tstride + (long) q * nrow : mid_d + (long) (q - RT_N - 1) * nrow;
        for (int i_sp = 0; i_sp < n_species; i_sp++) {
          double h = P.rcut_hard[i_sp] / (double) RT_N;
          double r = (q <= RT_N) ? (double) q * h : ((double) (q - RT_N - 1) + 0.5) * h;
          poly3gauss_pair_exact(r, i_sp, true, P, t1, t2, td, out, out + n_max);
        }
        if (q <= RT_N)
          for (int row = 0; row < nrow; row++) {
            double a = fabs(out[row]);
            unsigned long long bits;
            memcpy(&bits, &a, sizeof(bits));
            RT_ATOMIC_MAX_U64(&rmax_d[row], bits);
          }
      },
      tpb);

  // Same interpolant as the pair kernel, at t = 1/2. A NaN or Inf in the
  // stencil or the exact value fails the <= test, so such an interval is
  // rejected too (a NaN row maximum rejects them all).
  tg_parallel_for(
      "turbogap_soap_radial_table_check", n_species * (RT_N + 1), stream,
      TG_LAMBDA(const int p) {
        if (!state_d[RT_BUILD])
          return;
        const double* tab = tab_d + state_d[RT_SEL] * tstride;
        int i_sp = p / (RT_N + 1), i = p % (RT_N + 1);
        bool good = i >= 1 && i <= RT_N - 2;
        if (good) {
          double wm, w0, w1, w2;
          rt_weights(0.5, wm, w0, w1, w2);
          const double* tb = tab + (long) (i - 1) * nrow;
          const double* ex = mid_d + (long) i * nrow;
          for (int d = P.i_beg[i_sp] - 1; good && d < P.i_end[i_sp]; d++) {
            for (int o = 0; o < nrow; o += n_max) {
              int row = d + o;
              double m;
              unsigned long long bits = rmax_d[row];
              memcpy(&m, &bits, sizeof(m));
              double y = wm * tb[row] + w0 * tb[nrow + row] + w1 * tb[2 * nrow + row] + w2 * tb[3 * nrow + row];
              good = good && fabs(y - ex[row]) <= RT_TOL * m;
            }
          }
        }
        ok_d[state_d[RT_SEL] * ostride + p] = good ? 1 : 0;
      },
      tpb);
}

// The table interval of a non-central pair at rjs <= rcut_hard, species i_sp,
// slot s, or -1 for the exact path. ok is false for RT_N - 1 and RT_N, so a used
// stencil stays on the table. Both pair kernels decide through this.
TG_INLINE_FUNCTION int rt_interval(double rjs, double rcut_hard_in, int s, const unsigned char* ok_d, long ostride, int i_sp,
                                   double& x) {
  if (s < 0)
    return -1;
  x = rjs * ((double) RT_N / rcut_hard_in);
  int iv = (int) x;
  if (iv > RT_N)
    iv = RT_N;
  return ok_d[s * ostride + (long) i_sp * (RT_N + 1) + iv] ? iv : -1;
}

// The exact pairs, a thread each, then the table entries, a thread per (pair,
// radial index) so that warps write whole columns. Both decide through
// rt_interval, so each entry is written once; central pairs stay zero.
static void kernel_get_radial_poly3gauss(int n_atom_pairs, bool* mask_d, double* rjs_d, int* k2_i_site_d, int* k2_start_d,
                                         int n_temp, bool do_derivatives, double* exp_coeff_d, double* exp_coeff_der_d,
                                         double* exp_coeff_temp1_d, double* exp_coeff_temp2_d, double* exp_coeff_der_temp_d,
                                         int n_temp_der, double* global_scaling_d, const p3g_params& P, bool use_table,
                                         hipStream_t* stream) {
  const int* state_d = rt_cache.state_d;
  const double* tab_d = rt_cache.tab_d;
  const unsigned char* ok_d = rt_cache.ok_d;
  const long tstride = use_table ? rt_tab_stride(rt_cache.cap) : 0;
  const long ostride = use_table ? rt_ok_stride(rt_cache.cap) : 0;
  const int n_max = P.n_max, n_species = P.n_species;
  // Separate launches: the exact role's registers would set the table role's occupancy.
  tg_parallel_for_long(
      "turbogap_soap_radial_poly3gauss_exact", (long long) n_atom_pairs, stream,
      TG_LAMBDA(const long long p) {
        const int s = use_table ? state_d[RT_SEL] : -1;
        {
          const int k_ij = (int) p;
          if (k_ij == k2_start_d[k2_i_site_d[k_ij] - 1])
            return;
          const double rjs = rjs_d[k_ij];
          double* out = exp_coeff_d + (long) k_ij * n_max;
          double* out_der = exp_coeff_der_d + (long) k_ij * n_max;
          for (int i_sp = 0; i_sp < n_species; i_sp++) {
            if (!mask_d[k_ij + (long) i_sp * n_atom_pairs])
              continue;
            const double rcut_hard_in = P.rcut_hard[i_sp];
            if (!(rjs <= rcut_hard_in))
              continue;
            double x;
            if (rt_interval(rjs, rcut_hard_in, s, ok_d, ostride, i_sp, x) >= 0)
              continue;
            poly3gauss_pair_exact(rjs, i_sp, do_derivatives, P, exp_coeff_temp1_d + (long) k_ij * n_temp,
                                  exp_coeff_temp2_d + (long) k_ij * n_temp, exp_coeff_der_temp_d + (long) k_ij * n_temp_der, out,
                                  out_der, true, global_scaling_d[i_sp]);
          }
          return;
        }
      },
      tpb);
  if (!use_table)
    return;
  tg_parallel_for_long(
      "turbogap_soap_radial_poly3gauss_table", (long long) n_atom_pairs * n_max, stream,
      TG_LAMBDA(const long long q) {
        const int s = state_d[RT_SEL];
        const int k_ij = (int) (q / n_max), d = (int) (q % n_max);
        if (k_ij == k2_start_d[k2_i_site_d[k_ij] - 1])
          return;
        int i_sp = 0;
        while (i_sp < n_species - 1 && d >= P.i_end[i_sp])
          i_sp++;
        if (!mask_d[k_ij + (long) i_sp * n_atom_pairs])
          return;
        const double rjs = rjs_d[k_ij], rcut_hard_in = P.rcut_hard[i_sp];
        if (!(rjs <= rcut_hard_in))
          return;
        double x;
        const int iv = rt_interval(rjs, rcut_hard_in, s, ok_d, ostride, i_sp, x);
        if (iv < 0)
          return;
        const int nrow = 2 * n_max;
        double wm, w0, w1, w2;
        rt_weights(x - (double) iv, wm, w0, w1, w2);
        const double* tb = tab_d + s * tstride + (long) (iv - 1) * nrow + d;
        const double gs = global_scaling_d[i_sp];
        exp_coeff_d[q] = rt_scale(wm * tb[0] + w0 * tb[nrow] + w1 * tb[2 * nrow] + w2 * tb[3 * nrow], gs, rcut_hard_in);
        if (do_derivatives) {
          tb += n_max;
          exp_coeff_der_d[q] = rt_scale_der(wm * tb[0] + w0 * tb[nrow] + w1 * tb[2 * nrow] + w2 * tb[3 * nrow], gs, rcut_hard_in);
        }
      },
      tpb);
}

extern "C" void gpu_set_soap_radial_tables(bool on) {
  rt_enabled = on;
}

// Applies the global scaling and sqrt(rcut_hard) factors too: get_soap skips
// gpu_get_radial_exp_coeff_poly3gauss for this basis.
extern "C" void gpu_radial_poly3gauss(int n_atom_pairs, int n_species, bool* mask_d, double* rjs_d, double* rcut_hard_d,
                                      int* k2_i_site_d, int* k2_start_d, int n_max, int n_temp, bool do_derivatives,
                                      double* exp_coeff_d, double* exp_coeff_der_d, double* rcut_soft_d, double* atom_sigma_d,
                                      double* exp_coeff_temp1_d, double* exp_coeff_temp2_d, double* exp_coeff_der_temp_d,
                                      int* i_beg, int* i_end, double* atom_sigma_scaling_d, int mode, int radial_enhancement,
                                      double* amplitude_scaling_d, int* alpha_max_d, double* nf_d, int n_temp_der, double* W_d,
                                      double* global_scaling_d, hipStream_t* stream) {
  p3g_params P;
  P.n_species = n_species;
  P.n_max = n_max;
  P.mode = mode;
  P.radial_enhancement = radial_enhancement;
  P.rcut_hard = rcut_hard_d;
  P.rcut_soft = rcut_soft_d;
  P.atom_sigma = atom_sigma_d;
  P.atom_sigma_scaling = atom_sigma_scaling_d;
  P.amplitude_scaling = amplitude_scaling_d;
  P.nf = nf_d;
  P.W = W_d;
  P.alpha_max = alpha_max_d;
  P.i_beg = i_beg;
  P.i_end = i_end;
  // Outside polynomial mode the exact routine leaves the amplitude unset, so
  // there is nothing well defined to tabulate.
  bool use_table = rt_enabled && mode == mode_polynomial && n_atom_pairs > 0 && rt_reserve(n_max, stream);
  if (use_table) {
    rt_select(P, stream);
    rt_build(P, stream);
  }
  kernel_get_radial_poly3gauss(n_atom_pairs, mask_d, rjs_d, k2_i_site_d, k2_start_d, n_temp, do_derivatives, exp_coeff_d,
                               exp_coeff_der_d, exp_coeff_temp1_d, exp_coeff_temp2_d, exp_coeff_der_temp_d, n_temp_der,
                               global_scaling_d, P, use_table, stream);
}

static void kernel_get_radial_poly3(int n_atom_pairs, int n_species, bool* mask_d, double* rjs_d, double* rcut_hard_d, int n_sites,
                                    int* n_neigh_d, int n_max, int n_temp, bool do_derivatives, double* exp_coeff_d,
                                    double* exp_coeff_der_d, double* rcut_soft_d, double* atom_sigma_d, double* exp_coeff_temp1_d,
                                    double* exp_coeff_temp2_d, double* exp_coeff_der_temp_d, int* i_beg_d, int* i_end_d,
                                    double* atom_sigma_scaling_d, int mode, int radial_enhancement, double* amplitude_scaling_d,
                                    int* alpha_max_d, double* nf_d, int n_temp_der, double* W_d, bool* do_central_d,
                                    double* central_weight_d, hipStream_t* stream) {
  tg_parallel_for(
      "turbogap_soap_radial_poly3", n_atom_pairs, stream,
      TG_LAMBDA(const int k_ij) {
        int n, d, k;
        double ampli_tude, ampli_tude_der, atom_sigma_scaled, amplitude_scaling, C1, C2, W_exp, nf, atom_sigma_f, rj_f, sf2;
        double tmp1, tmp2, tmp3, tmp4, tmp5, tmp6, tmp7;
        double rjs = rjs_d[k_ij];
        for (int i_sp = 0; i_sp < n_species; i_sp++) {
          if (mask_d[k_ij + i_sp * n_atom_pairs]) {
            double rcut_hard_in = rcut_hard_d[i_sp];
            if (rjs <= rcut_hard_in) {
              int alpha_max = alpha_max_d[i_sp];
              int alpha_max_der = alpha_max;
              if (do_derivatives)
                alpha_max_der += 2;
              int j = 0;
              int j1 = 0;
              for (n = 0; n < n_sites; n++) {
                j1 += n_neigh_d[n];
                if (k_ij < j1)
                  break;
                j = j1;
              }
              if (k_ij > j || do_central_d[i_sp]) {
                double pi = acos(-1.0);
                double sq2 = sqrt(2.0);
                double rcut_soft_in = rcut_soft_d[i_sp];
                double rcut_soft = rcut_soft_in / rcut_hard_in;
                double rcut_hard = 1.0;
                double atom_sigma_in = atom_sigma_d[i_sp];
                double atom_sigma = atom_sigma_in / rcut_hard_in;
                double dr = 1.0 - rcut_soft_in / rcut_hard_in;
                double pref_f = 0.0;
                for (n = 0; n < alpha_max_der; n++) {
                  exp_coeff_temp1_d[k_ij * n_temp + n] = 0.0;
                  exp_coeff_temp2_d[k_ij * n_temp + n] = 0.0;
                }
                if (do_derivatives)
                  for (n = 0; n < alpha_max; n++)
                    exp_coeff_der_temp_d[k_ij * n_temp_der + n] = 0.0;
                double rj = rjs / rcut_hard_in;
                double atom_sigma_scaling = atom_sigma_scaling_d[i_sp];
                double atom_sigma_scaled = atom_sigma + atom_sigma_scaling * rj;
                double s2 = (atom_sigma_scaled * atom_sigma_scaled);
                double amplitude_scaling = amplitude_scaling_d[i_sp];
                tmp1 = 1.0 + rj * rj * (2.0 * rj - 3.0);
                tmp2 = atom_sigma_scaling / atom_sigma_scaled;
                tmp3 = 6.0 / atom_sigma_scaled * rj * (rj - 1.0);
                if (mode == mode_polynomial) {
                  if (amplitude_scaling == 0.0) {
                    ampli_tude = 1.0 / atom_sigma_scaled;
                    ampli_tude_der = -atom_sigma_scaling / s2;
                  } else if (tmp1 <= 1.e-10) {
                    ampli_tude = 0.0;
                    ampli_tude_der = 0.0;
                  } else {
                    if (amplitude_scaling == 1.0) {
                      ampli_tude = 1.0 / atom_sigma_scaled * tmp1;
                      ampli_tude_der = tmp3 - tmp2 * ampli_tude;
                    } else {
                      ampli_tude = 1.0 / atom_sigma_scaled * pow(tmp1, amplitude_scaling);
                      ampli_tude_der = tmp3 * amplitude_scaling * pow(tmp1, amplitude_scaling - 1.0) - tmp2 * ampli_tude;
                    }
                  }
                }
                if (k_ij == j) {
                  ampli_tude = central_weight_d[i_sp] * ampli_tude;
                  ampli_tude_der = central_weight_d[i_sp] * ampli_tude_der;
                }
                tmp3 = rj + sqrt(2.0 / pi) * atom_sigma_scaled;
                tmp4 = sqrt(8.0 / pi) * atom_sigma_scaled;
                tmp5 = rj * rj + s2 + tmp4 * rj;
                if (radial_enhancement == 1) {
                  ampli_tude_der = ampli_tude * (1.0 + sqrt(2.0 / pi) * atom_sigma_scaling) + ampli_tude_der * tmp3;
                  ampli_tude = ampli_tude * tmp3;
                } else if (radial_enhancement == 2) {
                  ampli_tude_der = ampli_tude * (2.0 * rj + 2.0 * atom_sigma_scaled * atom_sigma_scaling + tmp4 +
                                                 sqrt(8.0 / pi) * rj * atom_sigma_scaling) +
                                   ampli_tude_der * tmp5;
                  ampli_tude = ampli_tude * tmp5;
                }
                double I_n = 0.0;
                double N_n = 1.0;
                double N_np1 = N_a(rcut_hard, -2);
                double I_np1 = sqrt(pi / 2.0) * atom_sigma_scaled *
                               (erf((rcut_soft - rj) / sq2 / atom_sigma_scaled) - erf((-rj) / sq2 / atom_sigma_scaled)) / N_np1;
                double I_np2, N_np2;
                C1 = (rcut_hard_in == rcut_soft_in) ? 0.0 : s2 / dr * exp(-0.5 * ((rcut_soft - rj) * (rcut_soft - rj)) / s2);
                C2 = s2 / rcut_hard * exp(-0.5 * (rj * rj) / s2);
                for (n = -1; n <= alpha_max_der; n++) {
                  C1 *= dr;
                  C2 *= rcut_hard;
                  N_np2 = N_a(rcut_hard, n);
                  I_np2 =
                      s2 * double(n + 1) * N_n / N_np2 * I_n - N_np1 * (rj - rcut_hard) / N_np2 * I_np1 + C1 / N_np2 - C2 / N_np2;
                  if (n > 0)
                    exp_coeff_temp1_d[k_ij * n_temp + n - 1] = I_np2;
                  N_n = N_np1;
                  N_np1 = N_np2;
                  I_n = I_np1;
                  I_np1 = I_np2;
                }
                if (do_derivatives) {
                  tmp1 = atom_sigma_scaling * (rj - rcut_hard) / atom_sigma_scaled;
                  tmp2 = (rj - rcut_hard) / s2 * (tmp1 - 1.0);
                  tmp3 = rcut_hard * (2.0 * tmp1 - 1.0) / s2;
                  tmp4 = atom_sigma_scaling * rcut_hard * rcut_hard / (atom_sigma_scaled * atom_sigma_scaled * atom_sigma_scaled);
                  tmp5 = exp_coeff_temp1_d[k_ij * n_temp];
                  tmp6 = exp_coeff_temp1_d[k_ij * n_temp + 1];
                  for (n = 1; n <= alpha_max - 1; n++) {
                    tmp7 = exp_coeff_temp1_d[k_ij * n_temp + n + 1];
                    exp_coeff_der_temp_d[k_ij * n_temp_der + n - 1] = tmp2 * tmp5 +
                                                                      tmp3 * N_a(rcut_hard, n + 1) / N_a(rcut_hard, n) * tmp6 +
                                                                      tmp4 * N_a(rcut_hard, n + 2) / N_a(rcut_hard, n) * tmp7;
                    tmp5 = tmp6;
                    tmp6 = tmp7;
                  }
                }
                if (false || (rcut_soft - rj) < 4.0 * atom_sigma_scaled) {
                  nf = nf_d[i_sp];
                  tmp1 = dr * dr / nf / nf;
                  atom_sigma_f = atom_sigma_scaled * dr / nf / sqrt(s2 + tmp1);
                  rj_f = (s2 * rcut_soft + tmp1 * rj) / (s2 + tmp1);
                  sf2 = (atom_sigma_f * atom_sigma_f);
                  pref_f = exp(-0.5 * ((rcut_soft - rj) * (rcut_soft - rj)) / (s2 + tmp1));
                  I_n = 0.0;
                  N_n = 1.0;
                  N_np1 = N_a(rcut_hard, -2);
                  I_np1 = sqrt(pi / 2.0) * atom_sigma_f *
                          (erf((rcut_hard - rj_f) / sq2 / atom_sigma_f) - erf((rcut_soft - rj_f) / sq2 / atom_sigma_f)) / N_np1;
                  C2 = sf2 / dr * exp(-0.5 * ((rcut_soft - rj_f) * (rcut_soft - rj_f)) / sf2);
                  for (n = -1; n <= alpha_max_der - 1; n++) {
                    C2 *= dr;
                    double N_np2 = N_a(rcut_hard, n);
                    double I_np2 =
                        sf2 * double(n + 1) * N_n / N_np2 * I_n - N_np1 * (rj_f - rcut_hard) / N_np2 * I_np1 - C2 / N_np2;
                    if (n > 0)
                      exp_coeff_temp2_d[k_ij * n_temp + n - 1] += I_np2;
                    N_n = N_np1;
                    N_np1 = N_np2;
                    I_n = I_np1;
                    I_np1 = I_np2;
                  }
                  if (do_derivatives) {
                    double denom = s2 + tmp1;
                    double der_pref_f =
                        pref_f * ((rcut_soft - rj) / denom +
                                  ((rcut_soft - rj) * (rcut_soft - rj)) / (denom * denom) * atom_sigma_scaled * atom_sigma_scaling);
                    double der_rjf_rj =
                        (2.0 * atom_sigma_scaled * rcut_soft * atom_sigma_scaling + tmp1) / denom -
                        (s2 * rcut_soft + tmp1 * rj) * 2.0 * atom_sigma_scaled * atom_sigma_scaling / (denom * denom);
                    double der_sjf_rj =
                        atom_sigma_scaling * dr / nf / sqrt(denom) * (1.0 - (atom_sigma_scaled * atom_sigma_scaled) / denom);

                    tmp2 = (rj_f - rcut_hard) / sf2 * (der_sjf_rj * (rj_f - rcut_hard) / atom_sigma_f - der_rjf_rj);
                    tmp3 = rcut_hard / sf2 * (2.0 * der_sjf_rj * (rj_f - rcut_hard) / atom_sigma_f - der_rjf_rj);
                    tmp4 = der_sjf_rj * rcut_hard * rcut_hard / (atom_sigma_f * atom_sigma_f * atom_sigma_f);
                    tmp5 = exp_coeff_temp2_d[k_ij * n_temp];
                    tmp6 = exp_coeff_temp2_d[k_ij * n_temp + 1];
                    for (n = 1; n <= alpha_max - 1; n++) {
                      tmp7 = exp_coeff_temp2_d[k_ij * n_temp + n + 1];
                      exp_coeff_der_temp_d[k_ij * n_temp_der + n - 1] +=
                          pref_f * (tmp2 * tmp5 + tmp3 * N_a(rcut_hard, n + 1) / N_a(rcut_hard, n) * tmp6 +
                                    tmp4 * N_a(rcut_hard, n + 2) / N_a(rcut_hard, n) * tmp7) +
                          der_pref_f * tmp5;
                      tmp5 = tmp6;
                      tmp6 = tmp7;
                    }
                  }
                }
                if (do_derivatives) {
                  for (n = 0; n < alpha_max; n++)
                    exp_coeff_der_temp_d[k_ij * n_temp_der + n] =
                        ampli_tude * exp_coeff_der_temp_d[k_ij * n_temp_der + n] +
                        ampli_tude_der * (exp_coeff_temp1_d[k_ij * n_temp + n] + pref_f * exp_coeff_temp2_d[k_ij * n_temp + n]);
                  for (d = i_beg_d[i_sp]; d <= i_end_d[i_sp]; d++) {
                    W_exp = 0.0;
                    k = 0;
                    for (n = i_beg_d[i_sp]; n <= i_end_d[i_sp]; n++) {
                      W_exp += W_d[(n - 1) * n_max + d - 1] * exp_coeff_der_temp_d[k_ij * n_temp_der + k];
                      k += 1;
                    }
                    exp_coeff_der_d[k_ij * n_max + d - 1] = W_exp;
                  }
                }
                for (d = i_beg_d[i_sp]; d <= i_end_d[i_sp]; d++) {
                  W_exp = 0.0;
                  k = 0;
                  for (n = i_beg_d[i_sp]; n <= i_end_d[i_sp]; n++) {
                    W_exp += W_d[(n - 1) * n_max + d - 1] *
                             (exp_coeff_temp1_d[k_ij * n_temp + k] + pref_f * exp_coeff_temp2_d[k_ij * n_temp + k]);
                    k += 1;
                  }
                  exp_coeff_d[k_ij * n_max + d - 1] = ampli_tude * W_exp;
                }
              }
            }
          }
        }
      },
      tpb);
}

extern "C" void gpu_radial_poly3(int n_atom_pairs, int n_species, bool* mask_d, double* rjs_d, double* rcut_hard_d, int n_sites,
                                 int* n_neigh_d, int n_max, int n_temp, bool do_derivatives, double* exp_coeff_d,
                                 double* exp_coeff_der_d, double* rcut_soft_d, double* atom_sigma_d, double* exp_coeff_temp1_d,
                                 double* exp_coeff_temp2_d, double* exp_coeff_der_temp_d, int* i_beg, int* i_end,
                                 double* atom_sigma_scaling_d, int mode, int radial_enhancement, double* amplitude_scaling_d,
                                 int* alpha_max_d, double* nf_d, int n_temp_der, double* W_d, bool* do_central_d,
                                 double* central_weight_d, hipStream_t* stream) {
  dim3 nblocks = dim3((n_atom_pairs - 1 + tpb) / tpb, 1, 1);
  dim3 nthreads = dim3(tpb, 1, 1);

  kernel_get_radial_poly3(n_atom_pairs, n_species, mask_d, rjs_d, rcut_hard_d, n_sites, n_neigh_d, n_max, n_temp, do_derivatives,
                          exp_coeff_d, exp_coeff_der_d, rcut_soft_d, atom_sigma_d, exp_coeff_temp1_d, exp_coeff_temp2_d,
                          exp_coeff_der_temp_d, i_beg, i_end, atom_sigma_scaling_d, mode, radial_enhancement, amplitude_scaling_d,
                          alpha_max_d, nf_d, n_temp_der, W_d, do_central_d, central_weight_d, stream);
}
