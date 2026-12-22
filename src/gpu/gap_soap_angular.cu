// The soap_turbo angular expansion: the associated Legendre arrays, the
// exp(i m phi) coefficients and their derivatives, and the cnk contraction of
// the radial and angular parts.
#include "gpu_backend.h"
#include "gpu_common.h"
#include "gap_gpu.h"

#define tpb 64
#define tpbcnk 64 // this is because k_max is 45???

// One thread per (site, n, k), n fastest: a warp then reads one site's
// radial coefficients contiguously and its angular ones as two broadcasts,
// where site-fastest put every lane of every load on its own cache line. Each
// output is the same sum, in the same order, as before.
#ifndef _KOKKOS
// The same sums, one block per site, its pairs staged CNK_CHUNK at a time in
// shared memory for every (n, k) output; each output adds its pairs in order.
#define CNK_CHUNK 32
#define CNK_THREADS 128
#define CNK_OUT 8
// A thread holds up to CNK_OUT outputs of one n (CNK_THREADS a multiple of
// n_max), so a pair's radial coefficient loads once for all; each output still
// adds its pairs in order.
__global__ void __launch_bounds__(CNK_THREADS)
    cnk_tiled(hipDoubleComplex* cnk_d, const double* rad, const hipDoubleComplex* ang, const int* n_neigh_d, const int* k2_start_d,
              int n_atom_pairs, int n_sites, int k_max, int n_max) {
  extern __shared__ double cnk_smem[];
  double* rad_s = cnk_smem;                                                     // [CNK_CHUNK][n_max]
  hipDoubleComplex* ang_s = (hipDoubleComplex*) (cnk_smem + CNK_CHUNK * n_max); // [CNK_CHUNK][k_max]
  const int i_site = blockIdx.x;
  const int n_out = n_max * k_max;
  const double pi = 4.0 * acos(-1.0);
  const int k2_0 = k2_start_d[i_site];
  const int nn = n_neigh_d[i_site];
  const int n = threadIdx.x % n_max;
  const int kq = threadIdx.x / n_max;    // this thread's first k
  const int kstep = CNK_THREADS / n_max; // and the step to its next
  int nq = 0;
  while (nq < CNK_OUT && kq + nq * kstep < k_max)
    nq++;
  hipDoubleComplex acc[CNK_OUT];
#pragma unroll
  for (int q = 0; q < CNK_OUT; q++) {
    acc[q].x = 0.0;
    acc[q].y = 0.0;
  }
  for (int c0 = 0; c0 < nn; c0 += CNK_CHUNK) {
    const int c = min(CNK_CHUNK, nn - c0);
    __syncthreads();
    for (int e = threadIdx.x; e < c * n_max; e += blockDim.x) {
      const int p = e / n_max, n1 = e % n_max;
      rad_s[p * n_max + n1] = rad[n1 + n_max * (long long) (k2_0 + c0 + p)];
    }
    for (int e = threadIdx.x; e < c * k_max; e += blockDim.x) {
      const int p = e % c, k = e / c;
      ang_s[p * k_max + k] = ang[(long long) (k2_0 + c0 + p) + (long long) n_atom_pairs * k];
    }
    __syncthreads();
    for (int p = 0; p < c; p++) {
      const double pr = pi * rad_s[p * n_max + n];
      const hipDoubleComplex* a = ang_s + p * k_max + kq;
#pragma unroll
      for (int q = 0; q < CNK_OUT; q++) {
        if (q < nq) {
          const hipDoubleComplex z = a[q * kstep];
          acc[q].x += pr * z.x;
          acc[q].y += pr * z.y;
        }
      }
    }
  }
  for (int q = 0; q < nq; q++)
    cnk_d[CNK_AT(i_site, kq + q * kstep, n, n_max, k_max)] = acc[q];
}
#endif

static void cuda_get_cnk_one_new_new(hipDoubleComplex* cnk_d, double* radial_exp_coeff_d, hipDoubleComplex* angular_exp_coeff_d,
                                     int* n_neigh_d, int* k2_start_d, int n_atom_pairs, int n_sites, int k_max, int n_max,
                                     int l_max, hipStream_t* stream) {
#ifndef _KOKKOS
  if (CNK_THREADS % n_max == 0 && n_max * k_max <= CNK_OUT * CNK_THREADS && n_sites > 0) {
    const size_t smem = sizeof(double) * CNK_CHUNK * n_max + sizeof(hipDoubleComplex) * CNK_CHUNK * k_max;
    // Raw: a cooperating block; Kokkos builds take the flat kernel.
    cnk_tiled<<<n_sites, CNK_THREADS, smem, stream[0]>>>(cnk_d, radial_exp_coeff_d, angular_exp_coeff_d, n_neigh_d, k2_start_d,
                                                         n_atom_pairs, n_sites, k_max, n_max);
    return;
  }
#endif
  tg_parallel_for_long(
      "turbogap_soap_cnk", (long long) n_sites * n_max * k_max, stream,
      TG_LAMBDA(const long long t) {
        const int n = t % n_max + 1;
        const int k = (t / n_max) % k_max + 1;
        const int i_site = t / n_max / k_max;
        double pi = 4.0 * acos(-1.0);
        int k2 = k2_start_d[i_site];
        int my_n_neigh = n_neigh_d[i_site];
        hipDoubleComplex loc_cnk;
        loc_cnk.x = 0.0;
        loc_cnk.y = 0.0;
        for (int j = 1; j <= my_n_neigh; j++) {
          k2++;
          double loc_rad_exp_coeff = radial_exp_coeff_d[n - 1 + n_max * (k2 - 1)];
          hipDoubleComplex loc_ang_exp_coeff = angular_exp_coeff_d[k2 - 1 + n_atom_pairs * (k - 1)];
          loc_cnk.x += pi * loc_rad_exp_coeff * loc_ang_exp_coeff.x;
          loc_cnk.y += pi * loc_rad_exp_coeff * loc_ang_exp_coeff.y;
        }
        cnk_d[CNK_AT(i_site, k - 1, n - 1, n_max, k_max)] = loc_cnk;
      },
      tpbcnk);
}

static void cuda_get_cnk_two(hipDoubleComplex* cnk_d, double* atom_sigma_r, double* atom_sigma_t, double* rcut_hard,
                             double* central_weight, int* species, int* i_beg, int* i_end, int radial_enhancement,
                             int* species_multiplicity, double* W, double* S, int n_sites, int k_max, int n_max, int size_species_1,
                             hipStream_t* stream) {
  tg_parallel_for(
      "turbogap_soap_cnk_two", n_sites, stream,
      TG_LAMBDA(const int i_site) {
        double pi = acos(-1.0);
        for (int k = 1; k <= species_multiplicity[i_site]; k++) {
          int j = species[i_site * size_species_1 + k - 1] - 1;
          double amplitude;
          double atom_sigma_r_j = atom_sigma_r[j];
          double atom_sigma_t_j = atom_sigma_t[j];
          double rcut_hard_j = rcut_hard[j];
          double central_weight_j = central_weight[j];
          if (radial_enhancement == 1) {
            amplitude = sqrt(2.0 / pi) * atom_sigma_r_j / rcut_hard_j;
          } else if (radial_enhancement == 2) {
            amplitude = (atom_sigma_r_j * atom_sigma_r_j) / (rcut_hard_j * rcut_hard_j);
          } else {
            amplitude = 1.0;
          }

          int i_beg_j = i_beg[j];
          int i_end_j = i_end[j];

          for (int n = i_beg_j; n <= i_end_j; n++) {
            double mmul_WS = 0.0;
            for (int d = i_beg_j; d <= i_end_j; d++) {
              mmul_WS += W[n - 1 + (d - 1) * n_max] * S[d - 1 + (i_end_j - 1) * n_max];
              if (isnan(W[n - 1 + (d - 1) * n_max])) {
                printf("W is nan %lf\n", W[n - 1 + (d - 1) * n_max]);
              }
              if (isnan(S[d - 1 + (i_end_j - 1) * n_max])) {
                printf("S is nan %lf\n", S[d - 1 + (i_end_j - 1) * n_max]);
              }
              /*if(n>n_max || d>n_max){
	      printf("%d %d %d %d\n", i_site, l, d, n_max);
	      }*/
            }
            hipDoubleComplex l_cnk = cnk_d[CNK_AT(i_site, 0, n - 1, n_max, k_max)];
            l_cnk.x += amplitude * central_weight_j * sqrt(4.0 * pi) * sqrt(sqrt(pi)) * sqrt(atom_sigma_r_j / 2.0) *
                       (rcut_hard_j * rcut_hard_j * rcut_hard_j) / (atom_sigma_t_j * atom_sigma_t_j) / atom_sigma_r_j * mmul_WS;
            cnk_d[CNK_AT(i_site, 0, n - 1, n_max, k_max)] = l_cnk;
          }
        }
      },
      tpb);
}

extern "C" void gpu_get_cnk(double* radial_exp_coeff_d, hipDoubleComplex* angular_exp_coeff_d, hipDoubleComplex* cnk_d,
                            int* n_neigh_d, int* k2_start_d, int n_sites, int n_atom_pairs, int n_soap, int k_max, int n_max,
                            int l_max, int bintybint, double* atom_sigma_r_d, double* atom_sigma_t_d, double* rcut_hard_d,
                            double* central_weight_d, int* species_d, int* i_beg_d, int* i_end_d, int radial_enhancement,
                            int* species_multiplicity_d, double* W_d, double* S_d, int size_species_1, hipStream_t* stream) {
  //hipMemsetAsync(cnk_d,0, k_max*n_max*n_sites*sizeof(hipDoubleComplex),stream[0]);
  /*hipEvent_t start, stop;
      hipEventCreate(&start);
      hipEventCreate(&stop);
      float milliseconds;
      hipEventRecord(start);
      for(int lll=1;lll<=1000;lll++){*/

  /*}
      hipEventRecord(stop);
      hipEventSynchronize(stop);
      milliseconds = 0.0;
      hipEventElapsedTime(&milliseconds, start, stop);
      printf("\n Time of the first kernel in s %f\n", milliseconds/1000.0);
     */

  dim3 nnth = dim3(tpbcnk, 1, 1); // each block does the inner loops over l and m in total k_max per block

  /*hipEventRecord(start);

      for(int lll=1;lll<=1000;lll++){*/
  cuda_get_cnk_one_new_new(cnk_d, radial_exp_coeff_d, angular_exp_coeff_d, n_neigh_d, k2_start_d, n_atom_pairs, n_sites, k_max,
                           n_max, l_max, stream);
  /*}
      hipEventRecord(stop);
      hipEventSynchronize(stop);
      milliseconds = 0.0;
      hipEventElapsedTime(&milliseconds, start, stop);
      printf("\n Time of the second kernel in s %f\n", milliseconds/1000.0);
      exit(0);*/
  if (bintybint == 1000) {
    dim3 nblocks = dim3((n_sites - 1 + tpb) / tpb, 1, 1);
    dim3 nthreads = dim3(tpb, 1, 1);
    cuda_get_cnk_two(cnk_d, atom_sigma_r_d, atom_sigma_t_d, rcut_hard_d, central_weight_d, species_d, i_beg_d, i_end_d,
                     radial_enhancement, species_multiplicity_d, W_d, S_d, n_sites, k_max, n_max, size_species_1, stream);
  }
}

// trig_d(k, 1:4) = (cos theta, sin theta, cos phi, sin phi), k fastest, for the
// expansion and the rotation back to Cartesian. From the pair vector, the poles as
// the neighbours list has them (|z| >= r: theta 0 or pi; the central pair 0) and
// phi = 0 where rho = 0, as on the host; without the vectors, from the angles.
extern "C" void gpu_soap_pair_trig(int n_atom_pairs, double* rjs_d, double* xyz_d, double* thetas_d, double* phis_d, double* trig_d,
                                   hipStream_t* stream) {
  const long long n = n_atom_pairs;
  if (xyz_d != nullptr) {
    tg_parallel_for(
        "turbogap_soap_pair_trig_xyz", n_atom_pairs, stream,
        TG_LAMBDA(const int k) {
          double x = xyz_d[3 * k];
          double y = xyz_d[3 * k + 1];
          double z = xyz_d[3 * k + 2];
          double d = rjs_d[k];
          double rho = sqrt(x * x + y * y);
          double ct, st, cf, sf;
          if (d == 0.0) {
            ct = 1.0;
            st = 0.0;
          } else if (fabs(z) >= d) {
            ct = z > 0.0 ? 1.0 : -1.0;
            st = 0.0;
          } else {
            ct = z / d;
            st = rho / d;
          }
          if (rho == 0.0) {
            cf = 1.0;
            sf = 0.0;
          } else {
            cf = x / rho;
            sf = y / rho;
          }
          trig_d[k] = ct;
          trig_d[k + n] = st;
          trig_d[k + 2 * n] = cf;
          trig_d[k + 3 * n] = sf;
        },
        tpb);
  } else {
    tg_parallel_for(
        "turbogap_soap_pair_trig_angles", n_atom_pairs, stream,
        TG_LAMBDA(const int k) {
          trig_d[k] = cos(thetas_d[k]);
          trig_d[k + n] = sin(thetas_d[k]);
          trig_d[k + 2 * n] = cos(phis_d[k]);
          trig_d[k + 3 * n] = sin(phis_d[k]);
        },
        tpb);
  }
}

static void cuda_get_plm_arrays_one(double* plm_array_global_d, int kmax, int lmax, double* cos_thetas_d, int n_atom_pairs,
                                    hipStream_t* stream) {
  tg_parallel_for(
      "turbogap_soap_plm_arrays_one", n_atom_pairs, stream,
      TG_LAMBDA(const int k_ij) {
        double x = cos_thetas_d[k_ij];
        // compute the first 6 polynomials to initialize the recursion series
        plm_array_global_d[k_ij] = 1.0;                                   //plm_array_global_d[  k_ij*kmax]=1.0;
        plm_array_global_d[k_ij + 1 * n_atom_pairs] = x;                  //plm_array_global_d[1+k_ij*kmax]=x;
        plm_array_global_d[k_ij + 2 * n_atom_pairs] = -sqrt(1.0 - x * x); // plm_array_global_d[2+k_ij*kmax]=-sqrt(1.0-x*x);
        plm_array_global_d[k_ij + 3 * n_atom_pairs] = 1.5 * x * x - 0.5;  //plm_array_global_d[3+k_ij*kmax]=1.5*x*x-0.5;
        plm_array_global_d[k_ij + 4 * n_atom_pairs] =
            -3.0 * x * sqrt(1.0 - x * x);                                //plm_array_global_d[4+k_ij*kmax]=-3.0*x*sqrt(1.0-x*x);
        plm_array_global_d[k_ij + 5 * n_atom_pairs] = 3.0 - 3.0 * x * x; //plm_array_global_d[5+k_ij*kmax]=3.0 -3.0*x*x;

        for (int l = 3; l <= lmax; l++) {
          int k = 0;
          for (int m = 0; m <= l - 2; m++) {
            k = 1 + l * (l + 1) / 2 + m;
            plm_array_global_d[k_ij + (k - 1) * n_atom_pairs] =
                ((2.0 * l - 1.0) * x * plm_array_global_d[k_ij + (k - l - 1) * n_atom_pairs] - //plm_array_global_d[k-1+k_ij*kmax]
                 (l - 1.0 + m) * plm_array_global_d[k_ij + (k - 2 * l + 1 - 1) * n_atom_pairs]) /
                (l - m);
          }
          k = k + 1;
          plm_array_global_d[k_ij + (k - 1) * n_atom_pairs] =
              x * (2.0 * l - 1.0) * plm_array_global_d[k_ij + (k - l - 1) * n_atom_pairs]; //plm_array_global_d[k-1+k_ij*kmax]
          k = k + 1;
          plm_array_global_d[k_ij + (k - 1) * n_atom_pairs] =
              -(2.0 * l - 1.0) * sqrt(1.0 - x * x) *
              plm_array_global_d[k_ij + (k - l - 1 - 1) * n_atom_pairs]; //plm_array_global_d[k-1+k_ij*kmax]
        }
      },
      tpb);
}

// cos_thetas_d: the first quarter of gpu_soap_pair_trig's trig_d.
extern "C" void gpu_get_plm_array_global(double* plm_array_global_d, int n_atom_pairs, int kmax, int lmax, double* cos_thetas_d,
                                         hipStream_t* stream) {
  dim3 nblocks = dim3((n_atom_pairs - 1 + tpb) / tpb, 1, 1);
  dim3 nthreads = dim3(tpb, 1, 1);
  cuda_get_plm_arrays_one(plm_array_global_d, kmax, lmax, cos_thetas_d, n_atom_pairs, stream);
}


static void cuda_get_exp_coeff_one(hipDoubleComplex* eimphi_global_d, double* rjs_d, double* trig_d, bool* mask_d,
                                   double* atom_sigma_in_d, double* atom_sigma_scaling_d, double rcut, int n_atom_pairs,
                                   int n_species, int lmax, int kmax, double* prefl_global_d, hipDoubleComplex* prefm_global_d,
                                   double* preflm_d, double* plm_array_global_d, hipDoubleComplex* exp_coeff_d,
                                   hipStream_t* stream) {
  tg_parallel_for(
      "turbogap_soap_exp_coeff_one", n_atom_pairs, stream,
      TG_LAMBDA(const int k_ij) {
        double xcut = 1.0e-7;
        double rj = rjs_d[k_ij];
        double cos_phi = trig_d[k_ij + 2 * (long long) n_atom_pairs];
        double sin_phi = trig_d[k_ij + 3 * (long long) n_atom_pairs];
        if (rj < rcut) {
          int i_sp = 1;
          for (i_sp = 1; i_sp <= n_species; i_sp++)
            if (mask_d[k_ij + (i_sp - 1) * n_atom_pairs])
              break;
          double atom_sigma = atom_sigma_in_d[i_sp - 1] + atom_sigma_scaling_d[i_sp - 1] * rj;
          double scaling = atom_sigma_scaling_d[i_sp - 1];
          double rjbysigma = rj / atom_sigma;
          double amplitude = (rcut * rcut) / (atom_sigma * atom_sigma);
          double x = rjbysigma;
          double x2 = x * x;
          double x4 = x2 * x2;
          double flm2, flm1, fl;
          double coeff1 = 2.0 * rj / atom_sigma * atom_sigma;
          double coeff2 = 1.0 - scaling * rj / atom_sigma;

          if (x > 0) {
            flm2 = fabs((1.0 - exp(-2.0 * x2)) / 2.0 / x2);
            flm1 = fabs((x2 - 1.0 + exp(-2.0 * x2) * (x2 + 1.0)) / 2.0 / x4);
          } else {
            flm2 = 1.0;
            flm1 = 0.0;
          }
          //  Complex exponential using Euler's formula and Chebyshev recursion
          double cosm2 = cos_phi;
          double cosphi2 = 2.0 * cosm2;
          double sinm2 = -sin_phi;
          double cosm1 = 1.0;
          double sinm1 = 0.0;
          hipDoubleComplex loc_prefm;
          loc_prefm.x = 1.0;
          loc_prefm.y = 0.0; // (1.d0, 0.d0)*
          prefm_global_d[k_ij] = loc_prefm;
          double ilexp = -500000; // no need for this, just makig sure the next lines were working

          double fact = 1.0;
          int k = 0;
          for (int l = 0; l <= lmax; l++) {
            if (l > 0)
              fact = fact * (2.0 * l + 1.0);
            if (l == 0) {
              if (x < xcut)
                ilexp = 1.0 - x2;
              else
                ilexp = flm2;
            } else if (l == 1) {
              if (x2 / 1000.0 < xcut)
                ilexp = (x2 - x4) / fact; //fact_array_d[l-1];
              else
                ilexp = flm1;
            } else {
              if (pow(x2, l) / fact * l < xcut)
                fl = pow(x2, l) / fact;
              else
                fl = fabs(flm2 - (2.0 * l - 1.0) / x2 * flm1);
              flm2 = flm1;
              flm1 = fl;
              ilexp = fl;
            }
            if (l > 0) {
              double cos0 = cosphi2 * cosm1 - cosm2;
              double sin0 = cosphi2 * sinm1 - sinm2;
              cosm2 = cosm1;
              sinm2 = sinm1;
              cosm1 = cos0;
              sinm1 = sin0;
              loc_prefm.x = cos0;
              loc_prefm.y = -sin0;
              prefm_global_d[k_ij + l * n_atom_pairs] = loc_prefm;
            }
            prefl_global_d[k_ij + l * n_atom_pairs] = ilexp;
            for (int m = 0; m <= l; m++) {
              hipDoubleComplex loc_emphi;
              hipDoubleComplex tmp_prefm = prefm_global_d[k_ij + m * n_atom_pairs];
              loc_emphi.x = ilexp * tmp_prefm.x;
              loc_emphi.y = ilexp * tmp_prefm.y;
              if (eimphi_global_d) // contract mode reads it nowhere
                eimphi_global_d[k_ij + k * n_atom_pairs] = loc_emphi;
              hipDoubleComplex loc_exp_coeff;
              loc_exp_coeff.x = amplitude * preflm_d[k] * plm_array_global_d[k_ij + k * n_atom_pairs] * loc_emphi.x;
              loc_exp_coeff.y = amplitude * preflm_d[k] * plm_array_global_d[k_ij + k * n_atom_pairs] * loc_emphi.y;
              exp_coeff_d[k_ij + k * n_atom_pairs] = loc_exp_coeff;
              //exp_coeff_d[k+k_ij*kmax]=loc_exp_coeff;// naive transpose
              k++;
            }
          }
        }
      },
      tpb);
}


/*__global__ void cuda_get_fact_array(double *fact_array_d, int lmax)
    {
    if(lmax>0){
    double fact=1.0;
    for(int l=1;l<=lmax; l++){
    fact=fact*(2.0*l+1.0);
    fact_array_d[l-1]=fact;
  //printf("%lf %d \n", fact, l);
  }
  }
  }
   */


static void cuda_get_exp_coeff_der_one(hipDoubleComplex* eimphi_global_d, double* rjs_d, bool* mask_d, double* atom_sigma_in_d,
                                       double* atom_sigma_scaling_d, double rcut, int n_atom_pairs, int n_species, int lmax,
                                       int kmax, double* prefl_global_d, hipDoubleComplex* prefm_global_d, double* preflm_d,
                                       double* prefl_global_der_d, double* plm_array_global_d, double* plm_array_global_der_d,
                                       hipDoubleComplex* exp_coeff_d, hipDoubleComplex* eimphi_rad_der_global_d,
                                       hipDoubleComplex* eimphi_azi_der_global_d, double* plm_array_div_sin,
                                       double* plm_array_der_mul_sin, hipDoubleComplex* exp_coeff_rad_der_d,
                                       hipDoubleComplex* exp_coeff_azi_der_d, hipDoubleComplex* exp_coeff_pol_der_d,
                                       hipStream_t* stream) {
  tg_parallel_for(
      "turbogap_soap_exp_coeff_der_one", n_atom_pairs, stream,
      TG_LAMBDA(const int k_ij) {
        double rj = rjs_d[k_ij];
        if (rj < rcut) {
          int i_sp = 1;
          for (i_sp = 1; i_sp <= n_species; i_sp++) {
            if (mask_d[k_ij + (i_sp - 1) * n_atom_pairs]) {
              break;
            }
          }
          double atom_sigma = atom_sigma_in_d[i_sp - 1] + atom_sigma_scaling_d[i_sp - 1] * rj;
          double scaling = atom_sigma_scaling_d[i_sp - 1];
          double amplitude = (rcut * rcut) / (atom_sigma * atom_sigma);
          /*double rjbysigma=rj/atom_sigma;
	  double x=rjbysigma;
	  double x2=x*x;
	  double x4=x2*x2;/
	  double flm2, flm1,fl; */

          double coeff1 = 2.0 * rj / (atom_sigma * atom_sigma);
          double coeff2 = 1.0 - scaling * rj / atom_sigma;
          //hipDoubleComplex  loc_prefm;
          //double ilexp=-500000;// no need for this, just makig sure the next lines were working


          int k = 0;

          double ilexp_der;

          for (int l = 0; l <= lmax; l++) {
            if (l == 0) {
              ilexp_der = coeff1 * (prefl_global_d[k_ij + n_atom_pairs] - prefl_global_d[k_ij]);
            } else {
              ilexp_der = (-coeff1 - (2.0 * l + 2.0) / rj) * prefl_global_d[k_ij + l * n_atom_pairs] +
                          coeff1 * prefl_global_d[k_ij + (l - 1) * n_atom_pairs];
            }
            if (rj < 1.0e-5) {
              ilexp_der = 0.0;
            }
            ilexp_der *= coeff2;
            prefl_global_der_d[k_ij + l * n_atom_pairs] = ilexp_der;
            for (int m = 0; m <= l; m++) {
              hipDoubleComplex loc_exp_coeff = exp_coeff_d[k_ij + k * n_atom_pairs];
              double loc_preflm = preflm_d[k];
              hipDoubleComplex loc_emphi = eimphi_global_d[k_ij + k * n_atom_pairs];
              hipDoubleComplex tmp_prefm = prefm_global_d[k_ij + m * n_atom_pairs];
              hipDoubleComplex loc_emphi_rad_der;
              loc_emphi_rad_der.x = ilexp_der * tmp_prefm.x;
              loc_emphi_rad_der.y = ilexp_der * tmp_prefm.y;
              eimphi_rad_der_global_d[k_ij + k * n_atom_pairs] = loc_emphi_rad_der;

              hipDoubleComplex loc_emphi_azi_der;
              loc_emphi_azi_der.x = -loc_emphi.y;
              loc_emphi_azi_der.y = loc_emphi.x;
              eimphi_azi_der_global_d[k_ij + k * n_atom_pairs] = loc_emphi_azi_der;

              hipDoubleComplex loc_e_c_rad_der, loc_e_c_azi_der, loc_e_c_pol_der;
              loc_e_c_rad_der.x = amplitude * loc_preflm * plm_array_global_d[k_ij + k * n_atom_pairs] * loc_emphi_rad_der.x -
                                  2.0 * atom_sigma_scaling_d[i_sp - 1] / atom_sigma * loc_exp_coeff.x;
              loc_e_c_rad_der.y = amplitude * loc_preflm * plm_array_global_d[k_ij + k * n_atom_pairs] * loc_emphi_rad_der.y -
                                  2.0 * atom_sigma_scaling_d[i_sp - 1] / atom_sigma * loc_exp_coeff.y;

              loc_e_c_azi_der.x = amplitude * loc_preflm * plm_array_div_sin[k_ij + k * n_atom_pairs] * loc_emphi_azi_der.x;
              loc_e_c_azi_der.y = amplitude * loc_preflm * plm_array_div_sin[k_ij + k * n_atom_pairs] * loc_emphi_azi_der.y;

              loc_e_c_pol_der.x = amplitude * loc_preflm * plm_array_der_mul_sin[k_ij + k * n_atom_pairs] * loc_emphi.x;
              loc_e_c_pol_der.y = amplitude * loc_preflm * plm_array_der_mul_sin[k_ij + k * n_atom_pairs] * loc_emphi.y;

              // exp_coeff_rad_der_d[k+k_ij*kmax]=loc_e_c_rad_der;
              // exp_coeff_azi_der_d[k+k_ij*kmax]=loc_e_c_azi_der;
              // exp_coeff_pol_der_d[k+k_ij*kmax]=loc_e_c_pol_der;

              exp_coeff_rad_der_d[k_ij + k * n_atom_pairs] = loc_e_c_rad_der;
              exp_coeff_azi_der_d[k_ij + k * n_atom_pairs] = loc_e_c_azi_der;
              exp_coeff_pol_der_d[k_ij + k * n_atom_pairs] = loc_e_c_pol_der;

              k++;
            }
          }
        }
      },
      tpb);
}


static void cuda_get_plm_arrays_der_one(double* plm_array_global_der_d, int kmax, int lmax, int n_atom_pairs,
                                        double* plm_array_div_sin, double* plm_array_der_mul_sin, hipStream_t* stream) {
  tg_parallel_for(
      "turbogap_soap_plm_arrays_der_one", n_atom_pairs, stream,
      TG_LAMBDA(const int k_ij) {
        double part1, part2;
        for (int l = 0; l <= lmax; l++) {
          for (int m = 0; m <= l; m++) {
            int k = 1 + l * (l + 1) / 2 + m;
            int k_l_mp1 = k + 1;
            int k_l_mm1 = k - 1;
            int k_temp = -5;
            //       If m = 0 then we are asking for P_l^{-1}, which is not defined. We need
            //      to rewrite in terms of P_l^1:
            if (m == 0) {
              // P_0^1=0
              if (l == 0) {
                part1 = 0.0;
                // P_l^{-1} = - (l-1)!/(l+1)! * P_l^1
              } else {
                k_temp = 1 + l * (l + 1) / 2 + 1;
                part1 = -0.5 * plm_array_global_der_d[k_ij + (k_temp - 1) * n_atom_pairs];
              }
            } else {
              part1 = 0.5 * (l + m) * (l - m + 1) * plm_array_global_der_d[k_ij + (k_l_mm1 - 1) * n_atom_pairs];
            }
            if (m == l) {
              part2 = 0.0;
            } else {
              part2 = -0.5 * plm_array_global_der_d[k_ij + (k_l_mp1 - 1) * n_atom_pairs];
            }
            plm_array_der_mul_sin[k_ij + (k - 1) * n_atom_pairs] = part1 + part2;
          }
        }
        for (int l = 0; l <= lmax; l++) {
          for (int m = 0; m <= l; m++) {
            int k = 1 + l * (l + 1) / 2 + m;
            if (m == 0) {
              plm_array_div_sin[k_ij + (k - 1) * n_atom_pairs] = 0.0;
            } else {
              int k_lp1_mp1 = 1 + (l + 1) * (l + 2) / 2 + m + 1;
              int k_lp1_mm1 = 1 + (l + 1) * (l + 2) / 2 + m - 1;
              part1 = 0.5 * (l - m + 1) * (l - m + 2) * plm_array_global_der_d[k_ij + (k_lp1_mm1 - 1) * n_atom_pairs];
              part2 = 0.5 * plm_array_global_der_d[k_ij + (k_lp1_mp1 - 1) * n_atom_pairs];
              plm_array_div_sin[k_ij + (k - 1) * n_atom_pairs] = part1 + part2;
            }
          }
        }
      },
      tpb);
}

// trig_d: gpu_soap_pair_trig's, of which cos and sin of phi are read here.
extern "C" void gpu_get_exp_coeff_array(hipDoubleComplex* eimphi_global_d, double* rjs_d, double* trig_d, bool* mask_d,
                                        double* atom_sigma_in_d, double* atom_sigma_scaling_d, double rcut, int n_atom_pairs,
                                        int n_species, int lmax, int kmax, double* prefl_global_d, double* plm_array_global_d,
                                        double* plm_array_global_der_d, double* prefl_global_der_d, double* preflm_d,
                                        hipDoubleComplex* exp_coeff_d, bool c_do_derivatives,
                                        hipDoubleComplex* eimphi_rad_der_global_d, hipDoubleComplex* eimphi_azi_der_global_d,
                                        double* plm_array_div_sin, double* plm_array_der_mul_sin,
                                        hipDoubleComplex* exp_coeff_rad_der_d, hipDoubleComplex* exp_coeff_azi_der_d,
                                        hipDoubleComplex* exp_coeff_pol_der_d, hipStream_t* stream) {
  dim3 nblocks = dim3((n_atom_pairs - 1 + tpb) / tpb, 1, 1);
  dim3 nthreads = dim3(tpb, 1, 1);

  hipDoubleComplex* prefm_global_d;

  gpuErrchk(hipMallocAsync(&prefm_global_d, n_atom_pairs * (lmax + 1) * sizeof(hipDoubleComplex), stream[0]));

  cuda_get_exp_coeff_one(eimphi_global_d, rjs_d, trig_d, mask_d, atom_sigma_in_d, atom_sigma_scaling_d, rcut, n_atom_pairs,
                         n_species, lmax, kmax, prefl_global_d, prefm_global_d, preflm_d, plm_array_global_d, exp_coeff_d,
                         stream); //, fact_array_d);


  if (c_do_derivatives) {
    cuda_get_plm_arrays_der_one(plm_array_global_der_d, kmax, lmax, n_atom_pairs, plm_array_div_sin, plm_array_der_mul_sin, stream);


    cuda_get_exp_coeff_der_one(eimphi_global_d, rjs_d, mask_d, atom_sigma_in_d, atom_sigma_scaling_d, rcut, n_atom_pairs, n_species,
                               lmax, kmax, prefl_global_d, prefm_global_d, preflm_d, prefl_global_der_d, plm_array_global_d,
                               plm_array_global_der_d, exp_coeff_d, eimphi_rad_der_global_d, eimphi_azi_der_global_d,
                               plm_array_div_sin, plm_array_der_mul_sin, exp_coeff_rad_der_d, exp_coeff_azi_der_d,
                               exp_coeff_pol_der_d, stream);
  }

  /*size_t free, total;
      hipMemGetInfo(& free, & total);
      counter++;
      printf("\nFree memory %zu, from %zu in iteration %d\n", free/1024/1024, total/1024/1024, counter); */
  gpuErrchk(hipFreeAsync(prefm_global_d, stream[0]));
}


// The per-pair record gpu_soap_pair_contract forms A's derivatives from: rl is
// (2 lmax + 6, n_atom_pairs), pair fastest, then int order[n_atom_pairs] and two
// counters zeroed on entry. Rows: l, c(l) = prefl_der(l)/prefl(l) - 2 scaling/sigma
// (A_r = c A); lmax+1+l, rho(l) = prefl(l)/prefl(l-1), 0 for l = 0; 2 lmax+2 and +3,
// cos and sin(phi); 2 lmax+4, 1/s for x^2 <= 0.9, else 0; 2 lmax+5, x = cos(theta).
// order puts pairs out of rcut (all zeros) and with 1/s first, near-axis pairs last.
// s is the Plm's sqrt(1 - x^2), not trig_d's sin(theta).
static void cuda_get_contract_rl(double* rl, double* rjs_d, double* trig_d, bool* mask_d, double* atom_sigma_in_d,
                                 double* atom_sigma_scaling_d, double rcut, int n_atom_pairs, int n_species, int lmax,
                                 double* prefl_global_d, hipStream_t* stream) {
  tg_parallel_for(
      "turbogap_soap_contract_rl", n_atom_pairs, stream,
      TG_LAMBDA(const int k_ij) {
        const long long ld = n_atom_pairs;
        int* order = (int*) (rl + ld * (2 * lmax + 6));
        int* counts = order + n_atom_pairs;
        double rj = rjs_d[k_ij];
        if (!(rj < rcut)) {
          for (int r = 0; r < 2 * lmax + 6; r++)
            rl[k_ij + ld * r] = 0.0;
          order[TG_ATOMIC_FETCH_ADD(&counts[0], 1)] = k_ij;
          return;
        }
        rl[k_ij + ld * (2 * lmax + 2)] = trig_d[k_ij + 2 * ld];
        rl[k_ij + ld * (2 * lmax + 3)] = trig_d[k_ij + 3 * ld];
        double x = trig_d[k_ij];
        bool pole = x * x > 0.9;
        rl[k_ij + ld * (2 * lmax + 4)] = pole ? 0.0 : 1.0 / sqrt(1.0 - x * x);
        rl[k_ij + ld * (2 * lmax + 5)] = x;
        if (pole)
          order[n_atom_pairs - 1 - TG_ATOMIC_FETCH_ADD(&counts[1], 1)] = k_ij;
        else
          order[TG_ATOMIC_FETCH_ADD(&counts[0], 1)] = k_ij;
        int i_sp = 1;
        for (i_sp = 1; i_sp <= n_species; i_sp++)
          if (mask_d[k_ij + (i_sp - 1) * n_atom_pairs])
            break;
        double atom_sigma = atom_sigma_in_d[i_sp - 1] + atom_sigma_scaling_d[i_sp - 1] * rj;
        double scaling = atom_sigma_scaling_d[i_sp - 1];
        double coeff1 = 2.0 * rj / (atom_sigma * atom_sigma);
        double coeff2 = 1.0 - scaling * rj / atom_sigma;
        double sig_fac = 2.0 * scaling / atom_sigma;
        double plm1 = 0.0;
        double pl = prefl_global_d[k_ij];
        for (int l = 0; l <= lmax; l++) {
          double plp1 = l < lmax ? prefl_global_d[k_ij + (l + 1) * ld] : 0.0;
          double ilexp_der;
          if (l == 0)
            ilexp_der = coeff1 * (plp1 - pl);
          else
            ilexp_der = (-coeff1 - (2.0 * l + 2.0) / rj) * pl + coeff1 * plm1;
          if (rj < 1.0e-5)
            ilexp_der = 0.0;
          ilexp_der *= coeff2;
          rl[k_ij + ld * l] = (pl != 0.0 ? ilexp_der / pl : 0.0) - sig_fac;
          rl[k_ij + ld * (lmax + 1 + l)] = plm1 != 0.0 ? pl / plm1 : 0.0;
          plm1 = pl;
          pl = plp1;
        }
      },
      tpb);
}

// cuda_get_plm_arrays_one, cuda_get_exp_coeff_one and cuda_get_contract_rl for
// one pair in one thread, the Plm, exp(-i m phi) and radial factors in its own
// arrays instead of device ones; the same expressions. LM >= 0 is l_max at
// compile time; -1 reads it from the arguments, up to EXPC_LMAX.
#define EXPC_LMAX 12
template <int LM>
static void exp_contract_fused(double* rjs_d, double* trig_d, bool* mask_d, double* atom_sigma_in_d, double* atom_sigma_scaling_d,
                               double rcut, int n_atom_pairs, int n_species, int lmax_in, double* preflm_d,
                               hipDoubleComplex* exp_coeff_d, double* rl, hipStream_t* stream) {
  tg_parallel_for(
      "turbogap_soap_exp_contract", n_atom_pairs, stream,
      TG_LAMBDA(const int k_ij) {
        const int lmax = LM >= 0 ? LM : lmax_in;
        const int LC = LM >= 0 ? LM : EXPC_LMAX;
        const long long ld = n_atom_pairs;
        int* order = (int*) (rl + ld * (2 * lmax + 6));
        int* counts = order + n_atom_pairs;
        const double rj = rjs_d[k_ij];
        if (!(rj < rcut)) {
          for (int r = 0; r < 2 * lmax + 6; r++)
            rl[k_ij + ld * r] = 0.0;
          order[TG_ATOMIC_FETCH_ADD(&counts[0], 1)] = k_ij;
          return;
        }
        double plm[(LC + 1) * (LC + 2) / 2 < 6 ? 6 : (LC + 1) * (LC + 2) / 2];
        double prefl[LC + 1];
        hipDoubleComplex prefm[LC + 1];
        // cuda_get_plm_arrays_one
        {
          const double x = trig_d[k_ij];
          plm[0] = 1.0;
          plm[1] = x;
          plm[2] = -sqrt(1.0 - x * x);
          plm[3] = 1.5 * x * x - 0.5;
          plm[4] = -3.0 * x * sqrt(1.0 - x * x);
          plm[5] = 3.0 - 3.0 * x * x;
#pragma unroll
          for (int l = 3; l <= lmax; l++) {
            int k = 0;
#pragma unroll
            for (int m = 0; m <= l - 2; m++) {
              k = 1 + l * (l + 1) / 2 + m;
              plm[k - 1] = ((2.0 * l - 1.0) * x * plm[k - l - 1] - (l - 1.0 + m) * plm[k - 2 * l + 1 - 1]) / (l - m);
            }
            k = k + 1;
            plm[k - 1] = x * (2.0 * l - 1.0) * plm[k - l - 1];
            k = k + 1;
            plm[k - 1] = -(2.0 * l - 1.0) * sqrt(1.0 - x * x) * plm[k - l - 1 - 1];
          }
        }
        int i_sp = 1;
        for (i_sp = 1; i_sp <= n_species; i_sp++)
          if (mask_d[k_ij + (i_sp - 1) * n_atom_pairs])
            break;
        const double atom_sigma = atom_sigma_in_d[i_sp - 1] + atom_sigma_scaling_d[i_sp - 1] * rj;
        const double scaling = atom_sigma_scaling_d[i_sp - 1];
        const double cos_phi = trig_d[k_ij + 2 * ld];
        const double sin_phi = trig_d[k_ij + 3 * ld];
        // cuda_get_exp_coeff_one
        {
          double xcut = 1.0e-7;
          double rjbysigma = rj / atom_sigma;
          double amplitude = (rcut * rcut) / (atom_sigma * atom_sigma);
          double x = rjbysigma;
          double x2 = x * x;
          double x4 = x2 * x2;
          double flm2, flm1, fl;
          if (x > 0) {
            flm2 = fabs((1.0 - exp(-2.0 * x2)) / 2.0 / x2);
            flm1 = fabs((x2 - 1.0 + exp(-2.0 * x2) * (x2 + 1.0)) / 2.0 / x4);
          } else {
            flm2 = 1.0;
            flm1 = 0.0;
          }
          double cosm2 = cos_phi;
          double cosphi2 = 2.0 * cosm2;
          double sinm2 = -sin_phi;
          double cosm1 = 1.0;
          double sinm1 = 0.0;
          hipDoubleComplex loc_prefm;
          loc_prefm.x = 1.0;
          loc_prefm.y = 0.0;
          prefm[0] = loc_prefm;
          double ilexp = -500000;
          double fact = 1.0;
          int k = 0;
#pragma unroll
          for (int l = 0; l <= lmax; l++) {
            if (l > 0)
              fact = fact * (2.0 * l + 1.0);
            if (l == 0) {
              if (x < xcut)
                ilexp = 1.0 - x2;
              else
                ilexp = flm2;
            } else if (l == 1) {
              if (x2 / 1000.0 < xcut)
                ilexp = (x2 - x4) / fact;
              else
                ilexp = flm1;
            } else {
              if (pow(x2, l) / fact * l < xcut)
                fl = pow(x2, l) / fact;
              else
                fl = fabs(flm2 - (2.0 * l - 1.0) / x2 * flm1);
              flm2 = flm1;
              flm1 = fl;
              ilexp = fl;
            }
            if (l > 0) {
              double cos0 = cosphi2 * cosm1 - cosm2;
              double sin0 = cosphi2 * sinm1 - sinm2;
              cosm2 = cosm1;
              sinm2 = sinm1;
              cosm1 = cos0;
              sinm1 = sin0;
              loc_prefm.x = cos0;
              loc_prefm.y = -sin0;
              prefm[l] = loc_prefm;
            }
            prefl[l] = ilexp;
#pragma unroll
            for (int m = 0; m <= l; m++) {
              hipDoubleComplex loc_emphi;
              hipDoubleComplex tmp_prefm = prefm[m];
              loc_emphi.x = ilexp * tmp_prefm.x;
              loc_emphi.y = ilexp * tmp_prefm.y;
              hipDoubleComplex loc_exp_coeff;
              loc_exp_coeff.x = amplitude * preflm_d[k] * plm[k] * loc_emphi.x;
              loc_exp_coeff.y = amplitude * preflm_d[k] * plm[k] * loc_emphi.y;
              exp_coeff_d[k_ij + k * ld] = loc_exp_coeff;
              k++;
            }
          }
        }
        // cuda_get_contract_rl
        rl[k_ij + ld * (2 * lmax + 2)] = cos_phi;
        rl[k_ij + ld * (2 * lmax + 3)] = sin_phi;
        double x = trig_d[k_ij];
        bool pole = x * x > 0.9;
        rl[k_ij + ld * (2 * lmax + 4)] = pole ? 0.0 : 1.0 / sqrt(1.0 - x * x);
        rl[k_ij + ld * (2 * lmax + 5)] = x;
        if (pole)
          order[n_atom_pairs - 1 - TG_ATOMIC_FETCH_ADD(&counts[1], 1)] = k_ij;
        else
          order[TG_ATOMIC_FETCH_ADD(&counts[0], 1)] = k_ij;
        double coeff1 = 2.0 * rj / (atom_sigma * atom_sigma);
        double coeff2 = 1.0 - scaling * rj / atom_sigma;
        double sig_fac = 2.0 * scaling / atom_sigma;
        double plm1 = 0.0;
        double pl = prefl[0];
#pragma unroll
        for (int l = 0; l <= lmax; l++) {
          double plp1 = l < lmax ? prefl[l + 1] : 0.0;
          double ilexp_der;
          if (l == 0)
            ilexp_der = coeff1 * (plp1 - pl);
          else
            ilexp_der = (-coeff1 - (2.0 * l + 2.0) / rj) * pl + coeff1 * plm1;
          if (rj < 1.0e-5)
            ilexp_der = 0.0;
          ilexp_der *= coeff2;
          rl[k_ij + ld * l] = (pl != 0.0 ? ilexp_der / pl : 0.0) - sig_fac;
          rl[k_ij + ld * (lmax + 1 + l)] = plm1 != 0.0 ? pl / plm1 : 0.0;
          plm1 = pl;
          pl = plp1;
        }
      },
      tpb);
}

// For gpu_soap_pair_contract: A bitwise as gpu_get_exp_coeff_array forms it, and
// the record rl in place of its derivatives; trig_d is gpu_soap_pair_trig's. Up to
// l_max = EXPC_LMAX one kernel that needs neither prefl_global_d nor
// plm_array_global_d, which may be null; beyond, three, on arrays made here.
extern "C" void gpu_get_exp_coeff_contract(double* rjs_d, double* trig_d, bool* mask_d, double* atom_sigma_in_d,
                                           double* atom_sigma_scaling_d, double rcut, int n_atom_pairs, int n_species, int lmax,
                                           int kmax, double* prefl_global_d, double* plm_array_global_d, double* preflm_d,
                                           hipDoubleComplex* exp_coeff_d, double* rl_d, hipStream_t* stream) {
  gpuErrchk(
      hipMemsetAsync((int*) (rl_d + (2 * lmax + 6) * (long long) n_atom_pairs) + n_atom_pairs, 0, 2 * sizeof(int), stream[0]));
  if (lmax >= 2 && lmax <= EXPC_LMAX) {
    switch (lmax) {
    case 6:
      exp_contract_fused<6>(rjs_d, trig_d, mask_d, atom_sigma_in_d, atom_sigma_scaling_d, rcut, n_atom_pairs, n_species, lmax,
                            preflm_d, exp_coeff_d, rl_d, stream);
      break;
    case 8:
      exp_contract_fused<8>(rjs_d, trig_d, mask_d, atom_sigma_in_d, atom_sigma_scaling_d, rcut, n_atom_pairs, n_species, lmax,
                            preflm_d, exp_coeff_d, rl_d, stream);
      break;
    default:
      exp_contract_fused<-1>(rjs_d, trig_d, mask_d, atom_sigma_in_d, atom_sigma_scaling_d, rcut, n_atom_pairs, n_species, lmax,
                             preflm_d, exp_coeff_d, rl_d, stream);
    }
    return;
  }
  double* prefl_own = nullptr;
  double* plm_own = nullptr;
  if (!prefl_global_d) {
    gpuErrchk(hipMallocAsync(&prefl_own, (size_t) n_atom_pairs * (lmax + 1) * sizeof(double), stream[0]));
    prefl_global_d = prefl_own;
  }
  if (!plm_array_global_d) {
    gpuErrchk(hipMallocAsync(&plm_own, (size_t) n_atom_pairs * kmax * sizeof(double), stream[0]));
    plm_array_global_d = plm_own;
  }
  cuda_get_plm_arrays_one(plm_array_global_d, kmax, lmax, trig_d, n_atom_pairs, stream);
  hipDoubleComplex* prefm_global_d;
  gpuErrchk(hipMallocAsync(&prefm_global_d, n_atom_pairs * (lmax + 1) * sizeof(hipDoubleComplex), stream[0]));
  cuda_get_exp_coeff_one(nullptr, rjs_d, trig_d, mask_d, atom_sigma_in_d, atom_sigma_scaling_d, rcut, n_atom_pairs, n_species, lmax,
                         kmax, prefl_global_d, prefm_global_d, preflm_d, plm_array_global_d, exp_coeff_d, stream);
  cuda_get_contract_rl(rl_d, rjs_d, trig_d, mask_d, atom_sigma_in_d, atom_sigma_scaling_d, rcut, n_atom_pairs, n_species, lmax,
                       prefl_global_d, stream);
  gpuErrchk(hipFreeAsync(prefm_global_d, stream[0]));
  if (prefl_own)
    gpuErrchk(hipFreeAsync(prefl_own, stream[0]));
  if (plm_own)
    gpuErrchk(hipFreeAsync(plm_own, stream[0]));
}
