// The GAP side of the GPU backend: 2b, 3b and soap_turbo.
//
// Grouped by descriptor, in the order a prediction uses them --
//   radial + angular -> cnk -> descriptor -> forces
// with 2b, 3b and the prediction arithmetic alongside.

#ifndef TURBOGAP_GAP_GPU_H
#define TURBOGAP_GAP_GPU_H

#include "gpu_common.h"

// cnk_d(n, k, i_site), n fastest and the site slowest: a site's coefficients
// are one contiguous n_max * k_max block, as H is (gpu_soap_pair_contract).
#define CNK_AT(i, k0, n0, n_max, k_max) ((n0) + (long long) (n_max) * ((k0) + (long long) (k_max) * (i)))

extern "C" {

// ---- gap_predict.cu
void gpu_kernels_pow(double* a, double* b, double zeta, int size, hipStream_t* stream);
void gpu_axpc(double* a, double dccc, double e0, int size, hipStream_t* stream);
void cuda_matvect_kernels(double* kernels_d, double* alphas_d, int n_sites, int n_sparse, hipStream_t* stream);
void cuda_matvect_qs(double* qs_d, double* qs_copy_d, double* alphas_d, int n_soap, int n_sparse, hipStream_t* stream);
void gpu_zero_trunc(double* v, int* n_floored_d, int size, hipStream_t* stream);
void gpu_zero_trunc_der(double* Qss_d, const double* v, int n_sites, int n_soap, hipStream_t* stream);

// ---- gap_soap_radial.cu
void gpu_set_soap_radial_tables(bool on);
void gpu_get_radial_exp_coeff_poly3gauss(double* radial_exp_coeff_d, double* radial_exp_coeff_der_d, int* i_beg_d, int* i_end_d,
                                         double* global_scaling_d, int size_radial_exp_coeff_one, int size_radial_exp_coeff_two,
                                         int n_species, bool c_do_derivatives, int bintybint, double* rcut_hard_d, int* k2_i_site_d,
                                         int* k_2start_d, hipStream_t* stream);
void gpu_radial_poly3gauss(int n_atom_pairs, int n_species, bool* mask_d, double* rjs_d, double* rcut_hard_d, int* k2_i_site_d,
                           int* k2_start_d, int n_max, int n_temp, bool do_derivatives, double* exp_coeff_d,
                           double* exp_coeff_der_d, double* rcut_soft_d, double* atom_sigma_d, double* exp_coeff_temp1_d,
                           double* exp_coeff_temp2_d, double* exp_coeff_der_temp_d, int* i_beg, int* i_end,
                           double* atom_sigma_scaling_d, int mode, int radial_enhancement, double* amplitude_scaling_d,
                           int* alpha_max_d, double* nf_d, int n_temp_der, double* W_d, double* global_scaling_d,
                           hipStream_t* stream);
void gpu_radial_poly3(int n_atom_pairs, int n_species, bool* mask_d, double* rjs_d, double* rcut_hard_d, int n_sites,
                      int* n_neigh_d, int n_max, int n_temp, bool do_derivatives, double* exp_coeff_d, double* exp_coeff_der_d,
                      double* rcut_soft_d, double* atom_sigma_d, double* exp_coeff_temp1_d, double* exp_coeff_temp2_d,
                      double* exp_coeff_der_temp_d, int* i_beg, int* i_end, double* atom_sigma_scaling_d, int mode,
                      int radial_enhancement, double* amplitude_scaling_d, int* alpha_max_d, double* nf_d, int n_temp_der,
                      double* W_d, bool* do_central_d, double* central_weight_d, hipStream_t* stream);

// ---- gap_soap_radial_operator.cu
void gpu_radial_poly3operator(int n_atom_pairs, int n_species, bool* mask_d, double* rjs_d, double* rcut_hard_d,
                              double* rcut_soft_d, double* atom_sigma_d, double* atom_sigma_scaling_d, double* amplitude_scaling_d,
                              double* central_weight_d, int* alpha_max_d, int* i_beg_d, int* i_end_d, int* k2_start_d,
                              int* k2_i_site_d, double* A_d, double* W_d, int n_max, int max_alpha, int mode,
                              int radial_enhancement, bool do_derivatives, double* exp_coeff_d, double* exp_coeff_der_d,
                              hipStream_t* stream);

// ---- gap_soap_angular.cu
void gpu_get_cnk(double* radial_exp_coeff_d, hipDoubleComplex* angular_exp_coeff_d, hipDoubleComplex* cnk_d, int* n_neigh_d,
                 int* k2_start_d, int n_sites, int n_atom_pairs, int n_soap, int k_max, int n_max, int l_max, int bintybint,
                 double* atom_sigma_r_d, double* atom_sigma_t_d, double* rcut_hard_d, double* central_weight_d, int* species_d,
                 int* i_beg_d, int* i_end_d, int radial_enhancement, int* species_multiplicity_d, double* W_d, double* S_d,
                 int size_species_1, hipStream_t* stream);
void gpu_soap_pair_trig(int n_atom_pairs, double* rjs_d, double* xyz_d, double* thetas_d, double* phis_d, double* trig_d,
                        hipStream_t* stream);
void gpu_get_plm_array_global(double* plm_array_global_d, int n_atom_pairs, int kmax, int lmax, double* cos_thetas_d,
                              hipStream_t* stream);
void gpu_get_exp_coeff_array(hipDoubleComplex* eimphi_global_d, double* rjs_d, double* trig_d, bool* mask_d,
                             double* atom_sigma_in_d, double* atom_sigma_scaling_d, double rcut, int n_atom_pairs, int n_species,
                             int lmax, int kmax, double* prefl_global_d, double* plm_array_global_d, double* plm_array_global_der_d,
                             double* prefl_global_der_d, double* preflm_d, hipDoubleComplex* exp_coeff_d, bool c_do_derivatives,
                             hipDoubleComplex* eimphi_rad_der_global_d, hipDoubleComplex* eimphi_azi_der_global_d,
                             double* plm_array_div_sin, double* plm_array_der_mul_sin, hipDoubleComplex* exp_coeff_rad_der_d,
                             hipDoubleComplex* exp_coeff_azi_der_d, hipDoubleComplex* exp_coeff_pol_der_d, hipStream_t* stream);
void gpu_get_exp_coeff_contract(double* rjs_d, double* trig_d, bool* mask_d, double* atom_sigma_in_d, double* atom_sigma_scaling_d,
                                double rcut, int n_atom_pairs, int n_species, int lmax, int kmax, double* prefl_global_d,
                                double* plm_array_global_d, double* preflm_d, hipDoubleComplex* exp_coeff_d, double* rl_d,
                                hipStream_t* stream);

// ---- gap_soap_descriptor.cu
void gpu_get_sqrt_dot_p(double* sqrt_dot_d, double* soap_d, double* multiplicity_array_d, hipDoubleComplex* cnk_d,
                        bool* skip_soap_component_d, int n_sites, int n_soap, int n_max, int l_max, hipStream_t* stream);
void gpu_get_soap_der(double* soap_d, double* sqrt_dot_d, double3* soap_cart_der_d, double* soap_rad_der_d, double* soap_azi_der_d,
                      double* soap_pol_der_d, double* trig_d, double* rjs_d, double* multiplicity_array_d, hipDoubleComplex* cnk_d,
                      double* radial_exp_coeff_d, double* radial_exp_coeff_der_d, hipDoubleComplex* angular_exp_coeff_d,
                      hipDoubleComplex* angular_exp_coeff_rad_der_d, hipDoubleComplex* angular_exp_coeff_azi_der_d,
                      hipDoubleComplex* angular_exp_coeff_pol_der_d, double rcut_max, int* n_neigh_d, int* i_k2_start_d,
                      int* k2_i_site_d, int* k3_index_d, bool* skip_soap_component_d, int n_sites, int n_atom_pairs, int n_soap,
                      int k_max, int n_max, int l_max, int maxneigh, hipStream_t* stream);
void gpu_soap_normalize(double* soap_d, double* sqrt_dot_d, int n_soap, int n_sites, hipStream_t* stream);
void gpu_soap_keep_expansion(double* soap_d, double* sqrt_dot_d, hipDoubleComplex* cnk_d, double* rad_d, double* rad_der_d,
                             hipDoubleComplex* ang_d, hipDoubleComplex* ang_rad_d, hipDoubleComplex* ang_azi_d,
                             hipDoubleComplex* ang_pol_d, double* rl_d, double* preflm_d, double* rjs_d, double* trig_d,
                             int* k2_i_site_d, int* k2_start_d, int* n_neigh_d, double* multiplicity_d, bool* skip_soap_component_d,
                             double rcut_max, int n_sites, int n_pairs, int n_soap, int k_max, int n_max, int l_max,
                             hipStream_t* stream);
void gpu_soap_expansion_release(hipStream_t* stream);
void gpu_soap_pair_site(int n_sites, int* k2_start_d, int* n_neigh_d, int* k2_i_site_d, hipStream_t* stream);
void gpu_logical_to_bool(int* logical_d, bool* bool_d, int n, hipStream_t* stream);
void gpu_soap_pair_contract(double* G_d, double sign, double* pair_d, hipStream_t* stream);
void gpu_get_derivatives(double* radial_exp_coeff_d, hipDoubleComplex* angular_exp_coeff_d, double* radial_exp_coeff_der_d,
                         hipDoubleComplex* angular_exp_coeff_rad_der_d, hipDoubleComplex* angular_exp_coeff_azi_der_d,
                         hipDoubleComplex* angular_exp_coeff_pol_der_d, hipDoubleComplex* cnk_rad_der_d,
                         hipDoubleComplex* cnk_azi_der_d, hipDoubleComplex* cnk_pol_der_d, double* rjs_d, double rcut_max,
                         int n_atom_pairs, int n_sites, int n_soap, int k_max, int n_max, int l_max, hipStream_t* stream);

// ---- gap_soap_forces.cu
void gpu_pair_indices(int n_sites, int n_sites0, int* pair_start_d, int* neighbors_list_d, int* l_index_d, int* j2_index_d,
                      hipStream_t* stream);
void gpu_final_soap_forces_virial(int n_sites, double* Qss_d, int n_soap, int* l_index_d, int* j2_index_d, double3* soap_der_d,
                                  double3* xyz_d, double* virial_d, int n_sites0, double* forces_d, int n_pairs,
                                  hipStream_t* stream);
void gpu_local_property_derivatives(int n_sites, double* Qss_d, int n_soap, int* l_index_d, double3* soap_der_d,
                                    double* local_property_cart_der_d, int n_pairs, hipStream_t* stream);
void gpu_soap_dipole(int n_sites, double* Qss_d, int n_soap, int* beg_index_d, double3* soap_der_d, double* dipoles_d,
                     hipStream_t* stream);

// ---- gap_2b.cu
void gpu_get_2b_all(int i_beg, int i_end, int n_pairs, int n_desc, int* desc_int_d, double* desc_real_d, double* alphas_d,
                    double* cutoff_d, double* Qs_d, double* gh_d, double buffer, int* n_neigh_d, int* species_d,
                    int* neighbor_species_d, double* rjs_d, double* xyz_d, bool do_forces, double* energies_d, double* forces_d,
                    double* virial_d, hipStream_t* stream);
void gpu_get_core_pot_all(int i_beg, int i_end, int n_pairs, int n_desc, int* desc_int_d, double* desc_real_d, double* x_d,
                          double* V_d, double* dVdx2_d, int* n_neigh_d, int* species_d, int* neighbor_species_d, double* rjs_d,
                          double* xyz_d, bool do_forces, double* energies_d, double* forces_d, double* virial_d,
                          hipStream_t* stream);

// ---- gap_3b.cc
void gpu_3b(const int n_sparse, const int n_sites, const int n_atom_pairs, const int n_sites0, const int sp0, const int sp1,
            const int sp2, const double* alpha, const double delta, const double e0, const double* cutoff, const hipStream_t* s,
            const double* rjs, const double* xyz, const int* n_neigh, const int* species, const int* neighbors_list,
            const int* neighbor_species, const bool do_forces, const double rcut, const double buffer, const double* sigma,
            const double* qs, const char* str, const int i_beg,
            const int i_end, //not sure is really needed though. need to check with nsites.
            double* energy, double* forces, double* virials, const int* kappas_array_d);


// ---- gap_mbd.cu
void mbd_gpu_init();
void mbd_gpu_site(int tid, int n_atoms, int n_pairs, int n_freq, int n_order, int i0, double d, double sR, double Bohr,
                  double rcut_mbd, double rcut_mbd2, double r_buf_ij, const int* n_neigh, const int* neigh, const int* p_mbd,
                  const double* omegas, const double* a_mbd, const double* o_mbd, const double* r0_scs, const double* xyz0,
                  const double* pcut, const double* a_in, const double* r0_in, const double* t_lr_sym, double* integrand,
                  double* pol);
void mbd_gpu_force(int tid, int c3, const double* da, const double* dO, const double* dr0, double* dot_2b, double* virial_2b,
                   double* damped_2b, double* dt_lr_sym);
} // extern "C"

#endif // TURBOGAP_GAP_GPU_H
