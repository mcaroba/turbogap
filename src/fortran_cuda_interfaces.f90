
! rm build/gpu_memory.o ; nvcc -arch=sm_70 -c src/gpu/gpu_memory.cu ; make clean; make -B
! rm build/gpu_memory.o ; nvcc -arch=sm_70 -c src/gpu/gpu_memory.cu ; make clean; make -B
!  srun  --time=00:10:00 --partition=gputest --account=project_2000634 --nodes=1 --ntasks-per-node=4  --cpus-per-task=1 --gres=gpu:a100:4  ../turbogap_dev/bin/turbogap md
! gnupot
!plot "< paste trajectory_out.xyz_64k_oiriginal trajectory_out.xyz | awk 'NR>2{print $5,$13}'", x
MODULE F_B_C

   INTERFACE
      subroutine gpu_malloc_async(a_d, n, gpu_stream) bind(C, name="gpu_malloc_async")
         use iso_c_binding
         implicit none
         type(c_ptr) :: a_d
         type(c_ptr) :: gpu_stream
         integer(c_size_t), value :: n
      end subroutine

      subroutine gpu_memset_async(a_d, valuetoset, n, gpu_stream) bind(C, name="cuda_memset_async")
         use iso_c_binding
         implicit none
         type(c_ptr), value :: a_d
         type(c_ptr) :: gpu_stream
         integer(c_size_t), value :: n
         integer(c_int), value :: valuetoset
      end subroutine

      subroutine gpu_malloc_all_blocking(a_d, n) bind(C, name="cuda_malloc_all_blocking")
         use iso_c_binding
         implicit none
         type(c_ptr) :: a_d
         integer(c_size_t), value :: n
      end subroutine

      subroutine gpu_device_reset() bind(C, name="cuda_device_reset")
         use iso_c_binding
         implicit none
      end subroutine
      subroutine gpu_free(a_d) bind(C, name="cuda_free")
         use iso_c_binding
         implicit none
         type(c_ptr) :: a_d
      end subroutine

      subroutine gpu_free_async(a_d, gpu_stream) bind(C, name="cuda_free_async")
         use iso_c_binding
         implicit none
         type(c_ptr) :: a_d
         type(c_ptr) :: gpu_stream
      end subroutine

      subroutine cpy_htod(a, a_d, n, gpu_stream) bind(C, name="cuda_cpy_htod")
         use iso_c_binding
         implicit none
         type(c_ptr), value :: a_d
         type(c_ptr), value :: a
         type(c_ptr) :: gpu_stream
         integer(c_size_t), value :: n
      end subroutine

      subroutine cpy_htod_blocking(a, a_d, n) bind(C, name="cuda_cpy_htod_blocking")
         use iso_c_binding
         implicit none
         type(c_ptr), value :: a_d
         type(c_ptr), value :: a
         integer(c_size_t), value :: n
      end subroutine

      subroutine cpy_dtod(b_d, a_d, n, gpu_stream) bind(C, name="cuda_cpy_dtod")
         use iso_c_binding
         implicit none
         type(c_ptr), value :: a_d
         type(c_ptr), value :: b_d
         type(c_ptr) :: gpu_stream
         integer(c_size_t), value :: n
      end subroutine

      subroutine cpy_dtoh(a_d, a, n, gpu_stream) bind(C, name="cuda_cpy_dtoh")
         use iso_c_binding
         implicit none
         type(c_ptr), value :: a_d
         type(c_ptr), value :: a
         type(c_ptr) :: gpu_stream
         integer(c_size_t), value :: n
      end subroutine

      subroutine cpy_dtoh_event(a_d, a, n, gpu_stream) bind(C, name="cuda_cpy_dtoh_event")
         use iso_c_binding
         implicit none
         type(c_ptr), value :: a_d
         type(c_ptr), value :: a
         type(c_ptr) :: gpu_stream
         integer(c_size_t), value :: n
      end subroutine

      subroutine cpy_dtoh_blocking(a_d, a, n) bind(C, name="cuda_cpy_dtoh_blocking")
         use iso_c_binding
         implicit none
         type(c_ptr), value :: a_d
         type(c_ptr), value :: a
         integer(c_size_t), value :: n
      end subroutine
      subroutine gpu_vector_fill_curand(a_d, n, c) bind(C, name="GPU_fill_rand")
         use iso_c_binding
         implicit none
         type(c_ptr), value :: a_d
         integer(c_int), value :: n
         integer(c_int), value :: c
      end subroutine

      subroutine create_cublas_handle(cubhandle, gpu_stream) bind(C, name="create_cublas_handle")
         use iso_c_binding
         implicit none
         type(c_ptr) :: cubhandle
         type(c_ptr) :: gpu_stream
      end subroutine

      subroutine destroy_cublas_handle(cubhandle, gpu_stream) bind(C, name="destroy_cublas_handle")
         use iso_c_binding
         implicit none
         type(c_ptr) :: cubhandle
         type(c_ptr) :: gpu_stream
      end subroutine

      subroutine gpu_dgemm_n_n(m, n, k, alpha, A, lda, B, ldb, beta, C, ldc, cubhandle) bind(C, name="gpu_dgemm_n_n")
         use iso_c_binding
         implicit none
         type(c_ptr), value :: cubhandle
         integer(c_int), value :: m
         integer(c_int), value :: n
         integer(c_int), value :: k
         integer(c_int), value :: lda
         integer(c_int), value :: ldb
         integer(c_int), value :: ldc
         real(c_double), value :: alpha
         real(c_double), value :: beta
         type(c_ptr), value :: A
         type(c_ptr), value :: B
         type(c_ptr), value :: C
         ! real(c_double), device, dimension(lda,*) :: A
         ! real(c_double), device, dimension(ldb,*) :: B
         ! real(c_double), device, dimension(ldc,*) :: C
      end subroutine

      subroutine gpu_blas_mmul_t_n(cubhandle, Qs_d, soap_d, kernels_d, &
                                   n_sparse, n_soap, n_sites) bind(C, name="gpu_blas_mmul_t_n")
         use iso_c_binding
         implicit none
         type(c_ptr), value :: cubhandle
         type(c_ptr), value :: kernels_d
         type(c_ptr), value :: Qs_d
         type(c_ptr), value :: soap_d
         integer(c_int), value :: n_sparse
         integer(c_int), value :: n_soap
         integer(c_int), value :: n_sites
      end subroutine

      subroutine gpu_blas_mmul_n_t(cubhandle, kernels_der_d, Qs_copy_d, Qss_d, n_sparse, &
                                   n_soap, n_sites, cdelta) bind(C, name="gpu_blas_mmul_n_t")
         use iso_c_binding
         implicit none
         type(c_ptr), value :: cubhandle
         type(c_ptr), value :: kernels_der_d
         type(c_ptr), value :: Qs_copy_d
         type(c_ptr), value :: Qss_d
         integer(c_int), value :: n_sparse
         integer(c_int), value :: n_soap
         integer(c_int), value :: n_sites
         real(c_double), value :: cdelta
      end subroutine

      subroutine gpu_blas_mvmul_n(cubhandle, A, B, C, nAx, nAy) bind(C, name="gpu_blas_mvmul_n")
         use iso_c_binding
         implicit none
         type(c_ptr), value :: cubhandle
         type(c_ptr), value :: A
         type(c_ptr), value :: B
         type(c_ptr), value :: C
         integer(c_int), value :: nAx
         integer(c_int), value :: nAy
      end subroutine

      subroutine gpu_kernels_pow(A, B, zeta, N, gpu_stream) bind(C, name="gpu_kernels_pow")
         use iso_c_binding
         implicit none
         type(c_ptr), value :: A
         type(c_ptr), value :: B
         type(c_ptr) :: gpu_stream
         integer(c_int), value :: N
         real(c_double), value :: zeta
      end subroutine

      subroutine gpu_kernels_pow2(A, B, zeta, C, zeta2, N, gpu_stream) bind(C, name="gpu_kernels_pow2")
         use iso_c_binding
         implicit none
         type(c_ptr), value :: A
         type(c_ptr), value :: B
         type(c_ptr), value :: C
         type(c_ptr) :: gpu_stream
         integer(c_int), value :: N
         real(c_double), value :: zeta
         real(c_double), value :: zeta2
      end subroutine

      subroutine gpu_zero_trunc(V, n_floored, N, gpu_stream) bind(C, name="gpu_zero_trunc")
         use iso_c_binding
         implicit none
         type(c_ptr), value :: V
         type(c_ptr), value :: n_floored
         type(c_ptr) :: gpu_stream
         integer(c_int), value :: N
      end subroutine

      subroutine gpu_zero_trunc_der(Qss, V, n_sites, n_soap, gpu_stream) bind(C, name="gpu_zero_trunc_der")
         use iso_c_binding
         implicit none
         type(c_ptr), value :: Qss
         type(c_ptr), value :: V
         type(c_ptr) :: gpu_stream
         integer(c_int), value :: n_sites
         integer(c_int), value :: n_soap
      end subroutine

      subroutine gpu_axpe(A, dccc, e0, N, gpu_stream) bind(C, name="gpu_axpc")
         use iso_c_binding
         implicit none
         type(c_ptr), value :: A
         type(c_ptr) :: gpu_stream
         integer(c_int), value :: N
         real(c_double), value :: dccc
         real(c_double), value :: e0
      end subroutine

      subroutine gpu_set_soap_radial_tables(on) bind(C, name="gpu_set_soap_radial_tables")
         use iso_c_binding
         logical(c_bool), value :: on
      end subroutine gpu_set_soap_radial_tables

      subroutine gpu_set_device(my_rank) bind(C, name="cuda_set_device")
         use iso_c_binding
         integer(c_int), value :: my_rank
      end subroutine

      subroutine gpu_matvect(kernels_der_d, alphas_d, n_sites, n_sparse, gpu_stream) bind(C, name="cuda_matvect_kernels")
         use iso_c_binding
         type(c_ptr), value :: kernels_der_d
         type(c_ptr), value :: alphas_d
         type(c_ptr) :: gpu_stream
         integer(c_int), value :: n_sites
         integer(c_int), value :: n_sparse
      end subroutine

      subroutine gpu_pair_indices(n_sites, n_sites0, pair_start_d, neighbors_list_d, l_index_d, j2_index_d, gpu_stream) &
         bind(C, name="gpu_pair_indices")
         use iso_c_binding
         integer(c_int), value :: n_sites
         integer(c_int), value :: n_sites0
         type(c_ptr), value :: pair_start_d
         type(c_ptr), value :: neighbors_list_d
         type(c_ptr), value :: l_index_d
         type(c_ptr), value :: j2_index_d
         type(c_ptr) :: gpu_stream
      end subroutine

      subroutine gpu_soap_accumulate(n_sites, n_all, i2o_d, energies_d, forces_d, virial_d, acc_e_d, acc_f_d, &
                                     acc_v_d, gpu_stream) bind(C, name="gpu_soap_accumulate")
         use iso_c_binding
         integer(c_int), value :: n_sites
         integer(c_int), value :: n_all
         type(c_ptr), value :: i2o_d
         type(c_ptr), value :: energies_d
         type(c_ptr), value :: forces_d
         type(c_ptr), value :: virial_d
         type(c_ptr), value :: acc_e_d
         type(c_ptr), value :: acc_f_d
         type(c_ptr), value :: acc_v_d
         type(c_ptr) :: gpu_stream
      end subroutine

      subroutine gpu_final_soap_forces_virial(n_sites, &
                                              Qss_d, n_soap, l_index_d, j2_index_d, &
                                              soap_der_d, &
                                              xyz_d, virial_d, &
                                              n_sites0, &
                                              forces_d, &
                                              n_pairs, gpu_stream) &
         bind(C, name="gpu_final_soap_forces_virial")
         use iso_c_binding
         type(c_ptr), value :: Qss_d
         type(c_ptr), value :: l_index_d
         type(c_ptr), value :: forces_d
         type(c_ptr), value :: soap_der_d
         type(c_ptr), value :: xyz_d
         type(c_ptr), value :: virial_d
         type(c_ptr), value :: j2_index_d
         type(c_ptr) :: gpu_stream
         integer(c_int), value :: n_sites
         integer(c_int), value :: n_soap
         integer(c_int), value :: n_sites0
         integer(c_int), value :: n_pairs
      end subroutine

      subroutine gpu_local_property_derivatives(n_sites, &
                                                Qss_d, n_soap, l_index_d, &
                                                soap_der_d, &
                                                local_property_cart_der_d, &
                                                n_pairs, gpu_stream) &
         bind(C, name="gpu_local_property_derivatives")
         use iso_c_binding
         type(c_ptr), value :: Qss_d
         type(c_ptr), value :: l_index_d
         type(c_ptr), value :: local_property_cart_der_d
         type(c_ptr), value :: soap_der_d
         type(c_ptr) :: gpu_stream
         integer(c_int), value :: n_sites
         integer(c_int), value :: n_soap
         integer(c_int), value :: n_pairs
      end subroutine

      subroutine gpu_soap_dipole(n_sites, &
                                 Qss_d, n_soap, beg_index_d, &
                                 soap_der_d, &
                                 dipoles_d, gpu_stream) &
         bind(C, name="gpu_soap_dipole")
         use iso_c_binding
         type(c_ptr), value :: Qss_d
         type(c_ptr), value :: beg_index_d
         type(c_ptr), value :: dipoles_d
         type(c_ptr), value :: soap_der_d
         type(c_ptr) :: gpu_stream
         integer(c_int), value :: n_sites
         integer(c_int), value :: n_soap
      end subroutine

      subroutine gpu_get_sqrt_dot_p(sqrt_dot_d, soap_d, multiplicity_array_d, &
                                    cnk_d, skip_soap_component_d, &
                                    n_sites, n_soap, n_max, l_max, gpu_stream) &
         bind(C, name="gpu_get_sqrt_dot_p")
         use iso_c_binding
         type(c_ptr), value :: cnk_d
         type(c_ptr), value :: skip_soap_component_d
         type(c_ptr) :: gpu_stream
         type(c_ptr), value :: sqrt_dot_d
         type(c_ptr), value :: soap_d
         type(c_ptr), value :: multiplicity_array_d
         integer(c_int), value :: n_sites
         integer(c_int), value :: n_soap
         integer(c_int), value :: n_max
         integer(c_int), value :: l_max
      end subroutine

      subroutine gpu_get_soap_der(soap_d, sqrt_dot_d, soap_cart_der_d, &
                                  soap_rad_der_d, soap_azi_der_d, soap_pol_der_d, &
                                  trig_d, rjs_d, &
                                  multiplicity_array_d, &
                                  cnk_d, radial_exp_coeff_d, radial_exp_coeff_der_d, angular_exp_coeff_d, &
                                  angular_exp_coeff_rad_der_d, angular_exp_coeff_azi_der_d, angular_exp_coeff_pol_der_d, &
                                  rcut_max, &
                                  n_neigh_d, i_k2_start_d, k2_i_site_d, k3_index_d, skip_soap_component_d, &
                                  n_sites, n_atom_pairs, n_soap, k_max, n_max, l_max, maxneigh, gpu_stream) &
         bind(C, name="gpu_get_soap_der")
         use iso_c_binding
         type(c_ptr), value :: sqrt_dot_d
         type(c_ptr), value :: soap_d
         type(c_ptr), value :: soap_cart_der_d
         type(c_ptr) :: gpu_stream
         type(c_ptr), value :: soap_rad_der_d
         type(c_ptr), value :: soap_azi_der_d
         type(c_ptr), value :: soap_pol_der_d
         type(c_ptr), value :: trig_d
         type(c_ptr), value :: rjs_d
         type(c_ptr), value :: n_neigh_d
         type(c_ptr), value :: i_k2_start_d
         type(c_ptr), value :: k2_i_site_d
         type(c_ptr), value :: k3_index_d
         type(c_ptr), value :: skip_soap_component_d
         type(c_ptr), value :: cnk_d
         type(c_ptr), value :: radial_exp_coeff_d
         type(c_ptr), value :: radial_exp_coeff_der_d
         type(c_ptr), value :: angular_exp_coeff_d
         type(c_ptr), value :: angular_exp_coeff_rad_der_d
         type(c_ptr), value :: angular_exp_coeff_azi_der_d
         type(c_ptr), value :: angular_exp_coeff_pol_der_d
         real(c_double), value :: rcut_max
         type(c_ptr), value :: multiplicity_array_d
         integer(c_int), value :: n_sites
         integer(c_int), value :: n_atom_pairs
         integer(c_int), value :: n_soap
         integer(c_int), value :: k_max
         integer(c_int), value :: n_max
         integer(c_int), value :: l_max
         integer(c_int), value :: maxneigh
      end subroutine

      subroutine gpu_soap_normalize(soap_d, sqrt_dot_d, n_soap, n_sites, gpu_stream) &
         bind(C, name="gpu_soap_normalize")
         use iso_c_binding
         type(c_ptr), value :: sqrt_dot_d
         type(c_ptr), value :: soap_d
         type(c_ptr) :: gpu_stream
         integer(c_int), value :: n_sites
         integer(c_int), value :: n_soap
      end subroutine

      subroutine gpu_soap_keep_expansion(soap_d, sqrt_dot_d, cnk_d, rad_d, rad_der_d, &
                                         ang_d, ang_rad_d, ang_azi_d, ang_pol_d, rl_d, preflm_d, &
                                         rjs_d, trig_d, &
                                         k2_i_site_d, k2_start_d, n_neigh_d, multiplicity_d, skip_soap_component_d, &
                                         rcut_max, n_sites, n_pairs, n_soap, k_max, n_max, l_max, gpu_stream) &
         bind(C, name="gpu_soap_keep_expansion")
         use iso_c_binding
         type(c_ptr), value :: soap_d
         type(c_ptr), value :: sqrt_dot_d
         type(c_ptr), value :: cnk_d
         type(c_ptr), value :: rad_d
         type(c_ptr), value :: rad_der_d
         type(c_ptr), value :: ang_d
         type(c_ptr), value :: ang_rad_d
         type(c_ptr), value :: ang_azi_d
         type(c_ptr), value :: ang_pol_d
         type(c_ptr), value :: rl_d
         type(c_ptr), value :: preflm_d
         type(c_ptr), value :: rjs_d
         type(c_ptr), value :: trig_d
         type(c_ptr), value :: k2_i_site_d
         type(c_ptr), value :: k2_start_d
         type(c_ptr), value :: n_neigh_d
         type(c_ptr), value :: multiplicity_d
         type(c_ptr), value :: skip_soap_component_d
         real(c_double), value :: rcut_max
         integer(c_int), value :: n_sites
         integer(c_int), value :: n_pairs
         integer(c_int), value :: n_soap
         integer(c_int), value :: k_max
         integer(c_int), value :: n_max
         integer(c_int), value :: l_max
         type(c_ptr) :: gpu_stream
      end subroutine

!     trig_d(1:n_atom_pairs, 1:4) = cos and sin of theta, cos and sin of phi:
!     from xyz_d (3 x n_atom_pairs) with rjs_d when xyz_d is not null, else
!     from thetas_d and phis_d.
      subroutine gpu_soap_pair_trig(n_atom_pairs, rjs_d, xyz_d, thetas_d, phis_d, trig_d, gpu_stream) &
         bind(C, name="gpu_soap_pair_trig")
         use iso_c_binding
         integer(c_int), value :: n_atom_pairs
         type(c_ptr), value :: rjs_d
         type(c_ptr), value :: xyz_d
         type(c_ptr), value :: thetas_d
         type(c_ptr), value :: phis_d
         type(c_ptr), value :: trig_d
         type(c_ptr) :: gpu_stream
      end subroutine

      subroutine gpu_soap_pair_site(n_sites, k2_start_d, n_neigh_d, k2_i_site_d, gpu_stream) &
         bind(C, name="gpu_soap_pair_site")
         use iso_c_binding
         integer(c_int), value :: n_sites
         type(c_ptr), value :: k2_start_d
         type(c_ptr), value :: n_neigh_d
         type(c_ptr), value :: k2_i_site_d
         type(c_ptr) :: gpu_stream
      end subroutine

      subroutine gpu_logical_to_bool(logical_d, bool_d, n, gpu_stream) bind(C, name="gpu_logical_to_bool")
         use iso_c_binding
         type(c_ptr), value :: logical_d
         type(c_ptr), value :: bool_d
         integer(c_int), value :: n
         type(c_ptr) :: gpu_stream
      end subroutine

      subroutine gpu_soap_expansion_release(gpu_stream) bind(C, name="gpu_soap_expansion_release")
         use iso_c_binding
         type(c_ptr) :: gpu_stream
      end subroutine

      subroutine gpu_get_derivatives(radial_exp_coeff_d, angular_exp_coeff_d, radial_exp_coeff_der_d, &
                                     angular_exp_coeff_rad_der_d, angular_exp_coeff_azi_der_d, angular_exp_coeff_pol_der_d, &
                                     cnk_rad_der_d, cnk_azi_der_d, cnk_pol_der_d, &
                                     rjs_d, &
                                     rcut_max, &
                                     n_atom_pairs, n_sites, n_soap, k_max, n_max, l_max, gpu_stream) &
         bind(C, name="gpu_get_derivatives")
         use iso_c_binding
         type(c_ptr), value :: rjs_d
         type(c_ptr) :: gpu_stream
         type(c_ptr), value :: radial_exp_coeff_d
         type(c_ptr), value :: angular_exp_coeff_d
         type(c_ptr), value :: radial_exp_coeff_der_d
         type(c_ptr), value :: angular_exp_coeff_rad_der_d
         type(c_ptr), value :: angular_exp_coeff_azi_der_d
         type(c_ptr), value :: angular_exp_coeff_pol_der_d
         type(c_ptr), value :: cnk_rad_der_d
         type(c_ptr), value :: cnk_azi_der_d
         type(c_ptr), value :: cnk_pol_der_d
         real(c_double), value :: rcut_max
         integer(c_int), value :: n_atom_pairs
         integer(c_int), value :: n_sites
         integer(c_int), value :: n_soap
         integer(c_int), value :: k_max
         integer(c_int), value :: n_max
         integer(c_int), value :: l_max
      end subroutine

      subroutine gpu_get_cnk(radial_exp_coeff_d, angular_exp_coeff_d, &
                             cnk_d, &
                             n_neigh_d, k2_start_d, &
                             n_sites, n_atom_pairs, n_soap, k_max, n_max, l_max, &
                             bintybint, &
                             atom_sigma_r_d, atom_sigma_t_d, rcut_hard_d, &
                             central_weight_d, species_d, i_beg_d, i_end_d, &
                             radial_enhancement, species_multiplicity_d, &
                             W_d, S_d, size_species_1, gpu_stream) &
         bind(C, name="gpu_get_cnk")
         use iso_c_binding
         type(c_ptr), value :: n_neigh_d
         type(c_ptr), value :: k2_start_d
         type(c_ptr) :: gpu_stream
         type(c_ptr), value :: radial_exp_coeff_d
         type(c_ptr), value :: angular_exp_coeff_d
         type(c_ptr), value :: cnk_d
         integer(c_int), value :: n_sites
         integer(c_int), value :: n_atom_pairs
         integer(c_int), value :: n_soap
         integer(c_int), value :: k_max
         integer(c_int), value :: n_max
         integer(c_int), value :: l_max
         integer(c_int), value :: bintybint
         integer(c_int), value :: radial_enhancement
         integer(c_int), value :: size_species_1
         type(c_ptr), value :: rcut_hard_d
         type(c_ptr), value :: species_multiplicity_d
         type(c_ptr), value :: atom_sigma_r_d
         type(c_ptr), value :: atom_sigma_t_d
         type(c_ptr), value :: central_weight_d
         type(c_ptr), value :: species_d
         type(c_ptr), value :: i_beg_d
         type(c_ptr), value :: i_end_d
         type(c_ptr), value :: W_d
         type(c_ptr), value :: S_d
      end subroutine

!     cos_thetas_d: gpu_soap_pair_trig's trig_d, whose first n_atom_pairs
!     values are cos(theta)
      subroutine gpu_get_plm_array_global(plm_array_global_d, n_atom_pairs, kmax, &
                                          lmax, cos_thetas_d, gpu_stream) &
         bind(C, name="gpu_get_plm_array_global")
         use iso_c_binding
         type(c_ptr), value :: plm_array_global_d
         type(c_ptr), value :: cos_thetas_d
         type(c_ptr) :: gpu_stream
         integer(c_int), value :: n_atom_pairs
         integer(c_int), value :: kmax
         integer(c_int), value :: lmax
      end subroutine

!     trig_d: gpu_soap_pair_trig's cos and sin of theta and phi
      subroutine gpu_get_exp_coeff_contract(rjs_d, trig_d, &
                                            mask_d, atom_sigma_in_d, atom_sigma_scaling_d, &
                                            rcut, n_atom_pairs, n_species, lmax, kmax, &
                                            prefl_array_global_d, plm_array_global_d, &
                                            preflm_d, exp_coeff_d, rl_d, gpu_stream) &
         bind(C, name="gpu_get_exp_coeff_contract")
         use iso_c_binding
         type(c_ptr), value :: rjs_d
         type(c_ptr), value :: trig_d
         type(c_ptr), value :: mask_d
         type(c_ptr), value :: atom_sigma_in_d
         type(c_ptr), value :: atom_sigma_scaling_d
         real(c_double), value :: rcut
         integer(c_int), value :: n_atom_pairs
         integer(c_int), value :: n_species
         integer(c_int), value :: lmax
         integer(c_int), value :: kmax
         type(c_ptr), value :: prefl_array_global_d
         type(c_ptr), value :: plm_array_global_d
         type(c_ptr), value :: preflm_d
         type(c_ptr), value :: exp_coeff_d
         type(c_ptr), value :: rl_d
         type(c_ptr) :: gpu_stream
      end subroutine

      subroutine gpu_get_exp_coeff_array(eimphi_global_d, &
                                         rjs_d, trig_d, &
                                         mask_d, atom_simga_in_d, atom_simga_scaling_d, &
                                         rcut, n_atom_piars, n_spceies, lmax, kmax, &
                                         prefl_array_global_d, plm_array_global_d, &
                                         plm_array_der_global_d, &
                                         prefl_array_global_der_d, &
                                         preflm_d, exp_coeff_d, &
                                         c_do_derivatives, &
                                         eimphi_rad_der_global_d, eimphi_azi_der_global_d, &
                                         plm_array_div_sin_d, plm_array_der_mul_sin_d, &
                                         exp_coeff_rad_der_d, exp_coeff_azi_der_d, exp_coeff_pol_der_d, &
                                         gpu_stream) &
         bind(C, name="gpu_get_exp_coeff_array")
         use iso_c_binding
         type(c_ptr), value :: eimphi_global_d
         type(c_ptr), value :: rjs_d
         type(c_ptr), value :: trig_d
         type(c_ptr), value :: mask_d
         type(c_ptr), value :: exp_coeff_d
         type(c_ptr) :: gpu_stream
         type(c_ptr), value :: atom_simga_in_d
         type(c_ptr), value :: atom_simga_scaling_d
         type(c_ptr), value :: prefl_array_global_der_d
         integer(c_int), value :: n_atom_piars
         integer(c_int), value :: n_spceies
         integer(c_int), value :: lmax
         integer(c_int), value :: kmax
         real(c_double), value :: rcut
         type(c_ptr), value :: eimphi_rad_der_global_d
         type(c_ptr), value :: eimphi_azi_der_global_d
         type(c_ptr), value :: preflm_d
         type(c_ptr), value :: prefl_array_global_d
         type(c_ptr), value :: plm_array_global_d
         type(c_ptr), value :: plm_array_der_global_d
         logical(c_bool), value :: c_do_derivatives
         type(c_ptr), value :: exp_coeff_rad_der_d
         type(c_ptr), value :: exp_coeff_azi_der_d
         type(c_ptr), value :: exp_coeff_pol_der_d
         type(c_ptr), value :: plm_array_div_sin_d
         type(c_ptr), value :: plm_array_der_mul_sin_d
      end subroutine

      subroutine gpu_get_radial_exp_coeff_poly3gauss(radial_exp_coeff_d, radial_exp_coeff_der_d, &
                                                     i_beg_d, i_end_d, &
                                                     global_scaling_d, &
                                                     size_radial_exp_coeff_one, size_radial_exp_coeff_two, n_species, &
                                                     c_do_derivatives, bintybint, &
                                                     rcut_hard_d, &
                                                     k2_i_site_d, k_2start_d, &
                                                     gpu_stream) &
         bind(C, name="gpu_get_radial_exp_coeff_poly3gauss")
         use iso_c_binding
         type(c_ptr), value :: radial_exp_coeff_d
         type(c_ptr), value :: radial_exp_coeff_der_d
         type(c_ptr), value :: i_beg_d
         type(c_ptr), value :: i_end_d
         type(c_ptr), value :: global_scaling_d
         type(c_ptr), value :: rcut_hard_d
         type(c_ptr), value :: k2_i_site_d
         type(c_ptr), value :: k_2start_d
         type(c_ptr) :: gpu_stream
         integer(c_int), value :: size_radial_exp_coeff_one
         integer(c_int), value :: size_radial_exp_coeff_two
         integer(c_int), value :: n_species
         integer(c_int), value :: bintybint
         logical(c_bool), value :: c_do_derivatives
      end subroutine

      subroutine gpu_radial_poly3gauss(n_atom_pairs, n_species, mask_d, rjs_d, rcut_hard_d, k2_i_site_d, k2_start_d, &
                                       n_max, &
                                       ntemp, do_derivatives, exp_coeff_d, exp_coeff_der_d, rcut_soft_d, atom_sigma_d, &
                                       exp_coeff_temp1_d, exp_coeff_temp2_d, exp_coeff_der_temp_d, i_beg, i_end, &
                                       atom_sigma_scaling_d, mode, radial_enhancement, amplitude_scaling_d, alpha_max_d, &
                                       nf_d, ntemp_der_d, W_d, global_scaling_d, gpu_stream) &
         bind(C, name="gpu_radial_poly3gauss")
         use iso_c_binding
         type(c_ptr), value :: mask_d
         type(c_ptr), value :: rjs_d
         type(c_ptr), value :: rcut_hard_d
         type(c_ptr), value :: k2_i_site_d
         type(c_ptr), value :: k2_start_d
         type(c_ptr), value :: exp_coeff_d
         type(c_ptr), value :: exp_coeff_der_d
         type(c_ptr), value :: rcut_soft_d
         type(c_ptr), value :: atom_sigma_d
         type(c_ptr), value :: exp_coeff_temp1_d
         type(c_ptr), value :: exp_coeff_temp2_d
         type(c_ptr), value :: exp_coeff_der_temp_d
         type(c_ptr), value :: i_beg
         type(c_ptr), value :: i_end
         type(c_ptr), value :: atom_sigma_scaling_d
         type(c_ptr), value :: amplitude_scaling_d
         type(c_ptr), value :: alpha_max_d
         type(c_ptr), value :: nf_d
         type(c_ptr), value :: W_d
         type(c_ptr), value :: global_scaling_d
         type(c_ptr) :: gpu_stream
         integer(c_int), value :: n_atom_pairs
         integer(c_int), value :: n_species
         integer(c_int), value :: ntemp
         integer(c_int), value :: n_max
         integer(c_int), value :: mode
         integer(c_int), value :: radial_enhancement
         integer(c_int), value :: ntemp_der_d
         logical(c_bool), value :: do_derivatives
      end subroutine

      subroutine gpu_radial_poly3operator(n_atom_pairs, n_species, mask_d, rjs_d, rcut_hard_d, rcut_soft_d, &
                                          atom_sigma_d, atom_sigma_scaling_d, amplitude_scaling_d, central_weight_d, &
                                          alpha_max_d, i_beg, i_end, k2_start_d, k2_i_site_d, A_d, W_d, n_max, &
                                          max_alpha, mode, radial_enhancement, do_derivatives, exp_coeff_d, &
                                          exp_coeff_der_d, gpu_stream) &
         bind(C, name="gpu_radial_poly3operator")
         use iso_c_binding
         type(c_ptr), value :: mask_d
         type(c_ptr), value :: rjs_d
         type(c_ptr), value :: rcut_hard_d
         type(c_ptr), value :: rcut_soft_d
         type(c_ptr), value :: atom_sigma_d
         type(c_ptr), value :: atom_sigma_scaling_d
         type(c_ptr), value :: amplitude_scaling_d
         type(c_ptr), value :: central_weight_d
         type(c_ptr), value :: alpha_max_d
         type(c_ptr), value :: i_beg
         type(c_ptr), value :: i_end
         type(c_ptr), value :: k2_start_d
         type(c_ptr), value :: k2_i_site_d
         type(c_ptr), value :: A_d
         type(c_ptr), value :: W_d
         type(c_ptr), value :: exp_coeff_d
         type(c_ptr), value :: exp_coeff_der_d
         type(c_ptr) :: gpu_stream
         integer(c_int), value :: n_atom_pairs
         integer(c_int), value :: n_species
         integer(c_int), value :: n_max
         integer(c_int), value :: max_alpha
         integer(c_int), value :: mode
         integer(c_int), value :: radial_enhancement
         logical(c_bool), value :: do_derivatives
      end subroutine

      subroutine gpu_radial_poly3(n_atom_pairs, n_species, mask_d, rjs_d, rcut_hard_d, n_sites, n_neigh_d, n_max, &
                                  ntemp, do_derivatives, exp_coeff_d, exp_coeff_der_d, rcut_soft_d, atom_sigma_d, &
                                  exp_coeff_temp1_d, exp_coeff_temp2_d, exp_coeff_der_temp_d, i_beg, i_end, &
                                  atom_sigma_scaling_d, mode, radial_enhancement, amplitude_scaling_d, alpha_max_d, &
                                  nf_d, ntemp_der_d, W_d, do_central_d, central_weight_d, gpu_stream) &
         bind(C, name="gpu_radial_poly3")
         use iso_c_binding
         type(c_ptr), value :: mask_d
         type(c_ptr), value :: rjs_d
         type(c_ptr), value :: rcut_hard_d
         type(c_ptr), value :: n_neigh_d
         type(c_ptr), value :: exp_coeff_d
         type(c_ptr), value :: exp_coeff_der_d
         type(c_ptr), value :: rcut_soft_d
         type(c_ptr), value :: atom_sigma_d
         type(c_ptr), value :: exp_coeff_temp1_d
         type(c_ptr), value :: exp_coeff_temp2_d
         type(c_ptr), value :: exp_coeff_der_temp_d
         type(c_ptr), value :: i_beg
         type(c_ptr), value :: i_end
         type(c_ptr), value :: atom_sigma_scaling_d
         type(c_ptr), value :: amplitude_scaling_d
         type(c_ptr), value :: alpha_max_d
         type(c_ptr), value :: nf_d
         type(c_ptr), value :: W_d
         type(c_ptr), value :: do_central_d
         type(c_ptr), value :: central_weight_d
         type(c_ptr) :: gpu_stream
         integer(c_int), value :: n_atom_pairs
         integer(c_int), value :: n_species
         integer(c_int), value :: n_sites
         integer(c_int), value :: ntemp
         integer(c_int), value :: n_max
         integer(c_int), value :: mode
         integer(c_int), value :: radial_enhancement
         integer(c_int), value :: ntemp_der_d
         logical(c_bool), value :: do_derivatives
      end subroutine

      function gpu_list_count(positions_h, do_list_h, species_h, n, lx, ly, lz, mx, my, mz, tol, rcut, n_neigh_h, &
                              gpu_stream) bind(C, name="gpu_list_count") result(total)
         use iso_c_binding
         type(c_ptr), value :: positions_h
         type(c_ptr), value :: do_list_h
         type(c_ptr), value :: species_h
         integer(c_int), value :: n
         real(c_double), value :: lx
         real(c_double), value :: ly
         real(c_double), value :: lz
         integer(c_int), value :: mx
         integer(c_int), value :: my
         integer(c_int), value :: mz
         real(c_double), value :: tol
         real(c_double), value :: rcut
         type(c_ptr), value :: n_neigh_h
         type(c_ptr) :: gpu_stream
         integer(c_long_long) :: total
      end function

      subroutine gpu_list_fill(neighbors_list_d, neighbor_species_d, gpu_stream) bind(C, name="gpu_list_fill")
         use iso_c_binding
         type(c_ptr), value :: neighbors_list_d
         type(c_ptr), value :: neighbor_species_d
         type(c_ptr) :: gpu_stream
      end subroutine

      subroutine gpu_soap_batch_build(n_neigh_d, neighbors_list_d, rjs_d, xyz_d, sp_sc_d, mult_sc_d, max_mult, &
                                      ib, ie, jb, n_pairs_in, n_total, central_species, rcut_max, n_species, &
                                      n_sites_out, n_pairs_out, n_all_out, gpu_stream) bind(C, name="gpu_soap_batch_build")
         use iso_c_binding
         type(c_ptr), value :: n_neigh_d
         type(c_ptr), value :: neighbors_list_d
         type(c_ptr), value :: rjs_d
         type(c_ptr), value :: xyz_d
         type(c_ptr), value :: sp_sc_d
         type(c_ptr), value :: mult_sc_d
         integer(c_int), value :: max_mult
         integer(c_int), value :: ib
         integer(c_int), value :: ie
         integer(c_int), value :: jb
         integer(c_int), value :: n_pairs_in
         integer(c_int), value :: n_total
         integer(c_int), value :: central_species
         real(c_double), value :: rcut_max
         integer(c_int), value :: n_species
         integer(c_int) :: n_sites_out
         integer(c_int) :: n_pairs_out
         integer(c_int) :: n_all_out
         type(c_ptr) :: gpu_stream
      end subroutine

      subroutine gpu_soap_batch_take(rjs_b, xyz_b, mask_b, nl_b, i2o_pairs_b, n_neigh_h, species_h, species_mult_h, &
                                     in_to_out_site_h, gpu_stream) bind(C, name="gpu_soap_batch_take")
         use iso_c_binding
         type(c_ptr) :: rjs_b
         type(c_ptr) :: xyz_b
         type(c_ptr) :: mask_b
         type(c_ptr) :: nl_b
         type(c_ptr), value :: i2o_pairs_b
         type(c_ptr), value :: n_neigh_h
         type(c_ptr), value :: species_h
         type(c_ptr), value :: species_mult_h
         type(c_ptr), value :: in_to_out_site_h
         type(c_ptr) :: gpu_stream
      end subroutine

      subroutine gpu_pair_geometry(i_beg, i_end, n_neigh_d, neighbors_list_d, positions_d, lx, ly, lz, rjs_d, xyz_d, &
                                   check, mismatch_d, gpu_stream) bind(C, name="gpu_pair_geometry")
         use iso_c_binding
         integer(c_int), value :: i_beg
         integer(c_int), value :: i_end
         type(c_ptr), value :: n_neigh_d
         type(c_ptr), value :: neighbors_list_d
         type(c_ptr), value :: positions_d
         real(c_double), value :: lx
         real(c_double), value :: ly
         real(c_double), value :: lz
         type(c_ptr), value :: rjs_d
         type(c_ptr), value :: xyz_d
         logical(c_bool), value :: check
         type(c_ptr), value :: mismatch_d
         type(c_ptr) :: gpu_stream
      end subroutine

      subroutine gpu_get_2b_all(i_beg, i_end, n_pairs, n_desc, desc_int_d, desc_real_d, alphas_d, cutoff_d, Qs_d, &
                                gh_d, buffer, n_neigh_d, species_d, neighbor_species_d, rjs_d, xyz_d, do_forces, energies_d, &
                                forces_d, virial_d, gpu_stream) &
         bind(C, name="gpu_get_2b_all")
         use iso_c_binding
         integer(c_int), value :: i_beg
         integer(c_int), value :: i_end
         integer(c_int), value :: n_pairs
         integer(c_int), value :: n_desc
         type(c_ptr), value :: desc_int_d
         type(c_ptr), value :: desc_real_d
         type(c_ptr), value :: alphas_d
         type(c_ptr), value :: cutoff_d
         type(c_ptr), value :: Qs_d
         type(c_ptr), value :: gh_d
         real(c_double), value :: buffer
         type(c_ptr), value :: n_neigh_d
         type(c_ptr), value :: species_d
         type(c_ptr), value :: neighbor_species_d
         type(c_ptr), value :: rjs_d
         type(c_ptr), value :: xyz_d
         logical(c_bool), value :: do_forces
         type(c_ptr), value :: energies_d
         type(c_ptr), value :: forces_d
         type(c_ptr), value :: virial_d
         type(c_ptr) :: gpu_stream
      end subroutine

      subroutine gpu_get_core_pot_all(i_beg, i_end, n_pairs, n_desc, desc_int_d, desc_real_d, x_d, V_d, dVdx2_d, &
                                      n_neigh_d, species_d, neighbor_species_d, rjs_d, xyz_d, do_forces, energies_d, &
                                      forces_d, virial_d, gpu_stream) &
         bind(C, name="gpu_get_core_pot_all")
         use iso_c_binding
         integer(c_int), value :: i_beg
         integer(c_int), value :: i_end
         integer(c_int), value :: n_pairs
         integer(c_int), value :: n_desc
         type(c_ptr), value :: desc_int_d
         type(c_ptr), value :: desc_real_d
         type(c_ptr), value :: x_d
         type(c_ptr), value :: V_d
         type(c_ptr), value :: dVdx2_d
         type(c_ptr), value :: n_neigh_d
         type(c_ptr), value :: species_d
         type(c_ptr), value :: neighbor_species_d
         type(c_ptr), value :: rjs_d
         type(c_ptr), value :: xyz_d
         logical(c_bool), value :: do_forces
         type(c_ptr), value :: energies_d
         type(c_ptr), value :: forces_d
         type(c_ptr), value :: virial_d
         type(c_ptr) :: gpu_stream
      end subroutine

      subroutine get_orthonormalization_matrix_poly3_gpu(alpha_max, S, W, handle, stream) bind(C,name="get_orthonormalization_matrix_poly3")
         use iso_c_binding
         type(c_ptr), value :: S
         type(c_ptr), value :: W
         type(c_ptr) :: handle
         type(c_ptr) :: stream
         integer(c_int), value :: alpha_max
      end subroutine

      subroutine get_orthonormalization_matrix_poly3gauss_gpu(alpha_max, atom_sigma_in, rcut_hard_in, S, W,handle,stream) bind(C,name="get_orthonormalization_matrix_poly3gauss")
         use iso_c_binding
         type(c_ptr), value :: S
         type(c_ptr), value :: W
         type(c_ptr) :: handle
         type(c_ptr) :: stream
         integer(c_int), value :: alpha_max
         real(c_double), value :: atom_sigma_in
         real(c_double), value :: rcut_hard_in
      end subroutine

      subroutine orthonormalization_copy_to_global_matrix(src, dest,src_rowsize, dest_start, dest_rowsize, stream) bind(C,name="copy_to_global_matrix")
         use iso_c_binding
         type(c_ptr), value :: src
         type(c_ptr), value :: dest
         type(c_ptr) :: stream
         integer(c_int), value :: src_rowsize
         integer(c_int), value :: dest_start
         integer(c_int), value :: dest_rowsize
      end subroutine

      subroutine gpu_3b(n_sparse, n_sites, n_atom_pairs, n_sites0, sp0, sp1, sp2, alpha, delta, e0, cutoff, stream, rjs, xyz, n_neigh, species, neighbors_list, neighbor_species, do_forces, rcut,buffer, sigma,qs,str,i_beg, i_end, energy_d, forces_d, virials_d, kappas_array_d) bind(C,name="gpu_3b")
         use iso_c_binding
         implicit none
         type(c_ptr), value :: alpha
         type(c_ptr), value :: cutoff
         type(c_ptr) :: stream
         integer(c_int), value :: n_sparse
         integer(c_int), value :: n_sites
         integer(c_int), value :: n_atom_pairs
         integer(c_int), value :: n_sites0
         integer(c_int), value :: sp0
         integer(c_int), value :: sp1
         integer(c_int), value :: sp2
         integer(c_int), value :: i_beg
         integer(c_int), value :: i_end
         real(c_double), value :: delta
         real(c_double), value :: e0
         real(c_double), value :: rcut
         real(c_double), value :: buffer
         type(c_ptr), value :: rjs
         type(c_ptr), value :: xyz
         type(c_ptr), value :: n_neigh
         type(c_ptr), value :: species
         type(c_ptr), value :: neighbors_list
         type(c_ptr), value :: neighbor_species
         type(c_ptr), value :: sigma
         type(c_ptr), value :: qs
         type(c_ptr), value :: energy_d
         type(c_ptr), value :: forces_d
         type(c_ptr), value :: virials_d
         type(c_ptr), value :: kappas_array_d
         logical(c_bool), value :: do_forces
         character(kind=c_char), dimension(*) :: str
      end subroutine

      subroutine gpu_create_kappas(kappas_array_d, n_neigh_host, stream, n_sites) bind(C, name="create_kappas_cwrap")
         use iso_c_binding
         implicit none
         type(c_ptr), value :: kappas_array_d
         type(c_ptr), value :: n_neigh_host
         type(c_ptr) :: stream
         integer(c_int), value :: n_sites
      end subroutine

      subroutine gpu_setup_3bresult_arrays(energy_3b_d, forces_3b_d, virials_3b_d,stream,do_forces, n_sites, n_sites0) bind(C,name="setup_3bresult_arrays_cwrap")
         use iso_c_binding
         implicit none
         type(c_ptr) :: energy_3b_d
         type(c_ptr) :: forces_3b_d
         type(c_ptr) :: virials_3b_d
         type(c_ptr) :: stream
         logical(c_bool), value :: do_forces
         integer(c_int), value :: n_sites
         integer(c_int), value :: n_sites0
      end subroutine

      subroutine gpu_cleanup_3bresult_arrays(energy_3b_d, forces_3b_d, virials_3b_d,energy_3b_h,forces_3b_h,virials_3b_h,stream,do_forces, n_sites, n_sites0) bind(C,name="cleanup_3bresult_arrays_cwrap")
         use iso_c_binding
         implicit none
         type(c_ptr) :: energy_3b_d
         type(c_ptr) :: forces_3b_d
         type(c_ptr) :: virials_3b_d
         type(c_ptr) :: energy_3b_h
         type(c_ptr) :: forces_3b_h
         type(c_ptr) :: virials_3b_h
         type(c_ptr) :: stream
         logical(c_bool), value :: do_forces
         integer(c_int), value :: n_sites
         integer(c_int), value :: n_sites0
      end subroutine

      subroutine gpu_device_sync() bind(C, name="gpu_device_sync")
         use iso_c_binding
         implicit none
      end subroutine gpu_device_sync

      subroutine gpu_stream_sync(stream) bind(C, name="gpu_stream_sync")
         use iso_c_binding
         implicit none
         type(c_ptr) :: stream
      end subroutine gpu_stream_sync

      subroutine gpu_meminfo() bind(C, name="gpu_meminfo")
         use iso_c_binding
         implicit none
      end subroutine

!     The device memory ledger in src/gpu/gpu_memory.cu. gpu_meminfo above prints the
!     device's own free/total and nothing else; these also report what THIS rank
!     has asked for, which is the quantity the batching keywords control.
      subroutine gpu_mem_report(label) bind(C, name="gpu_mem_report")
         use iso_c_binding
         implicit none
         character(kind=c_char), dimension(*) :: label
      end subroutine

!     Bytes. Every argument is written; pass all four.
      subroutine gpu_mem_stats(dev_free, dev_total, live, peak) bind(C, name="gpu_mem_stats")
         use iso_c_binding
         implicit none
         integer(c_size_t) :: dev_free
         integer(c_size_t) :: dev_total
         integer(c_size_t) :: live
         integer(c_size_t) :: peak
      end subroutine

!     Tell the C side what the input asked for, so an out-of-memory abort can
!     name the keyword that fixes it and its current value.
      subroutine gpu_mem_set_hint(max_gb, n_batches) bind(C, name="gpu_mem_set_hint")
         use iso_c_binding
         implicit none
         real(c_double), value :: max_gb
         integer(c_int), value :: n_batches
      end subroutine

!     Visible devices. cuda_set_device assigns them round-robin, so this is what
!     says how many ranks share one card's memory.
      integer(c_int) function gpu_device_count() bind(C, name="gpu_device_count")
         use iso_c_binding
         implicit none
      end function

!     The card this rank drives, as a number equal across the ranks sharing it.
      integer(c_int) function gpu_device_pci_key() bind(C, name="gpu_device_pci_key")
         use iso_c_binding
         implicit none
      end function

      subroutine gpu_check_error() bind(C, name="gpu_check_error")
         use iso_c_binding
         implicit none
      end subroutine

      subroutine gpu_inclusive_scan_int(size, array_d, stream) bind(C, name="gpu_inclusive_scan_int")
         use iso_c_binding
         integer(c_int), value :: size
         type(c_ptr), value :: array_d
         type(c_ptr) :: stream
      end subroutine

      subroutine gpu_get_electrostatics_nk(i_beg, i_end, n_pairs, &
                                           n_neigh_d, n_neigh_index_d, rjs_d, xyz_d, r_cut, &
                                           nk_out_d, nk_flags_d, nk_flags_sum_d, stream) bind(C, name="gpu_get_electrostatics_nk")
         use iso_c_binding
         implicit none
         integer(c_int), value :: i_beg
         integer(c_int), value :: i_end
         integer(c_int), value :: n_pairs
         type(c_ptr), value :: n_neigh_d
         type(c_ptr), value :: rjs_d
         type(c_ptr), value :: xyz_d
         type(c_ptr), value :: nk_flags_d
         type(c_ptr), value :: nk_flags_sum_d
         type(c_ptr), value :: n_neigh_index_d
         real(c_double), value :: r_cut
         type(c_ptr), value :: nk_out_d
         type(c_ptr) :: stream
      end subroutine gpu_get_electrostatics_nk

      subroutine gpu_set_electrostatics_k_index(i_beg, i_end, n_pairs, n_sites0, neighbors_list_d, &
                                                rjs_d, xyz_d, &
                                                charges_d, &
                                                neighbor_charges_index_d, &
                                                charge_gradients_d, charge_gradients_index_d, &
                                                k_index_d, j2_index_d, rjs_index_d, xyz_k_d, &
                                                nk_sum_flags_d, stream) bind(C, name="gpu_set_electrostatics_k_index")
         use iso_c_binding
         implicit none
         integer(c_int), value :: i_beg
         integer(c_int), value :: i_end
         integer(c_int), value :: n_sites0
         integer(c_int), value :: n_pairs
         type(c_ptr), value :: neighbors_list_d
         type(c_ptr), value :: xyz_d
         type(c_ptr), value :: rjs_d
         type(c_ptr), value :: charge_gradients_d
         type(c_ptr), value :: charge_gradients_index_d
         type(c_ptr), value :: k_index_d
         type(c_ptr), value :: j2_index_d
         type(c_ptr), value :: rjs_index_d
         type(c_ptr), value :: xyz_k_d
         type(c_ptr), value :: nk_sum_flags_d
         type(c_ptr), value :: charges_d
         type(c_ptr), value :: neighbor_charges_index_d
         type(c_ptr) :: stream
      end subroutine gpu_set_electrostatics_k_index

      subroutine gpu_get_electrostatics_energies( &
         i_beg, &
         nk_max, &
         energies_d, &
         forces_d, &
         virial_d, &
         phi_sum_d, &
         j2_index_d, &
         n_sites, &
         this_n_sites, &
         this_n_pairs, &
         n_neigh_index_d, &
         charges_d, &
         charge_gradients_d, &
         neighbor_charges_index_d, &
         rjs_index_d, &
         xyz_k_d, &
         dsf_alpha, &
         rcut, &
         rcut_in, &
         rcut_width, &
         pair_energy_rcut, &
         pair_energy_rcut_der, &
         do_cosine_damping, &
         do_forces, &
         stream) bind(C, name="gpu_get_electrostatics_energies")
         use iso_c_binding
         implicit none
         integer(c_int), value :: this_n_sites
         integer(c_int), value :: n_sites
         integer(c_int), value :: this_n_pairs
         integer(c_int), value :: i_beg
         integer(c_int), value :: nk_max
         type(c_ptr), value :: charges_d
         type(c_ptr), value :: neighbor_charges_index_d
         type(c_ptr), value :: xyz_k_d
         type(c_ptr), value :: charge_gradients_d
         type(c_ptr), value :: rjs_index_d
         type(c_ptr), value :: energies_d
         type(c_ptr), value :: n_neigh_index_d
         type(c_ptr), value :: forces_d
         type(c_ptr), value :: j2_index_d
         type(c_ptr), value :: virial_d !
         type(c_ptr), value :: phi_sum_d
         logical(c_bool), value :: do_forces
         logical(c_bool), value :: do_cosine_damping
         type(c_ptr) :: stream
         real(c_double), value :: dsf_alpha
         real(c_double), value :: pair_energy_rcut
         real(c_double), value :: pair_energy_rcut_der
         real(c_double), value :: rcut
         real(c_double), value :: rcut_in
         real(c_double), value :: rcut_width
      end subroutine gpu_get_electrostatics_energies

      subroutine gpu_get_pair_distribution_nk(i_beg, i_end, n_pairs, n_sites0, neighbors_list_d, &
                                              n_neigh_d, neighbor_species_d, &
                                              species_d, rjs_d, xyz_d, r_min, r_max, r_cut, &
                                              buffer, &
                    nk_out_d, nk_flags_d, nk_flags_sum_d, species_1, species_2, stream) bind(C, name="gpu_get_pair_distribution_nk")
         use iso_c_binding
         implicit none
         integer(c_int), value :: i_beg
         integer(c_int), value :: i_end
         integer(c_int), value :: n_sites0
         integer(c_int), value :: species_1
         integer(c_int), value :: species_2
         integer(c_int), value :: n_pairs
         type(c_ptr), value :: neighbors_list_d
         type(c_ptr), value :: n_neigh_d
         type(c_ptr), value :: neighbor_species_d
         type(c_ptr), value :: species_d
         type(c_ptr), value :: rjs_d
         type(c_ptr), value :: xyz_d
         type(c_ptr), value :: nk_flags_d
         type(c_ptr), value :: nk_flags_sum_d
         real(c_double), value :: r_min
         real(c_double), value :: r_max
         real(c_double), value :: buffer
         real(c_double), value :: r_cut
         type(c_ptr), value :: nk_out_d
         type(c_ptr) :: stream
      end subroutine gpu_get_pair_distribution_nk

      subroutine gpu_set_pair_distribution_k_index(i_beg, i_end, n_pairs, n_sites0, neighbors_list_d, &
           rjs_d, xyz_d, k_index_d, j2_index_d, rjs_index_d,  xyz_k_d, nk_flags_d,  nk_sum_flags_d, stream)  bind(C,name="gpu_set_pair_distribution_k_index")
         use iso_c_binding
         implicit none
         integer(c_int), value :: i_beg
         integer(c_int), value :: i_end
         integer(c_int), value :: n_sites0
         integer(c_int), value :: n_pairs
         type(c_ptr), value :: neighbors_list_d
         type(c_ptr), value :: xyz_d
         type(c_ptr), value :: rjs_d
         type(c_ptr), value :: nk_flags_d
         type(c_ptr), value :: k_index_d
         type(c_ptr), value :: j2_index_d
         type(c_ptr), value :: rjs_index_d
         type(c_ptr), value :: xyz_k_d
         type(c_ptr), value :: nk_sum_flags_d
         type(c_ptr) :: stream
      end subroutine gpu_set_pair_distribution_k_index

      subroutine gpu_setup_matrix_forces(i_beg, i_end, n_pairs, n_sites0, neighbors_list_d, &
              xyz_all_d, k_index_d, j2_index_d, xyz_k_d, nk_flags_d, nk_flags_sum_d, stream) bind(C, name="gpu_setup_matrix_forces")
         use iso_c_binding
         implicit none
         integer(c_int), value :: i_beg
         integer(c_int), value :: i_end
         integer(c_int), value :: n_sites0
         integer(c_int), value :: n_pairs
         type(c_ptr), value :: neighbors_list_d
         type(c_ptr), value :: xyz_all_d
         type(c_ptr), value :: nk_flags_d
         type(c_ptr), value :: nk_flags_sum_d
         type(c_ptr), value :: k_index_d
         type(c_ptr), value :: j2_index_d
         type(c_ptr), value :: xyz_k_d
         type(c_ptr) :: stream
      end subroutine gpu_setup_matrix_forces

      subroutine gpu_xrd_pair_forces(nk, n_samples, w_d, pdf_der_d, c_factor, xyz_k_d, fi_d, stream) &
         bind(C, name="gpu_xrd_pair_forces")
         use iso_c_binding
         integer(c_int), value :: nk
         integer(c_int), value :: n_samples
         type(c_ptr), value :: w_d
         type(c_ptr), value :: pdf_der_d
         real(c_double), value :: c_factor
         type(c_ptr), value :: xyz_k_d
         type(c_ptr), value :: fi_d
         type(c_ptr) :: stream
      end subroutine gpu_xrd_pair_forces

      subroutine gpu_xrd_weights(n_samples_sf, n_samples, S_d, residual_d, f_d, w_d, stream) &
         bind(C, name="gpu_xrd_weights")
         use iso_c_binding
         integer(c_int), value :: n_samples_sf
         integer(c_int), value :: n_samples
         type(c_ptr), value :: S_d
         type(c_ptr), value :: residual_d
         type(c_ptr), value :: f_d
         type(c_ptr), value :: w_d
         type(c_ptr) :: stream
      end subroutine gpu_xrd_weights

      subroutine gpu_exp_force_virial_collection(n_k, n_sites, forces0, energy_scale, fi, &
                                                 j2_list, virial, xyz, stream) bind(C, name="gpu_exp_force_virial_collection")

         use iso_c_binding
         implicit none
         integer(c_int), value :: n_k
!        Length of forces0 in atoms. The deterministic gather behind this call
!        buckets the pairs by their destination atom, so it needs the range.
         integer(c_int), value :: n_sites
         real(c_double), value :: energy_scale
         type(c_ptr), value :: forces0
         type(c_ptr), value :: xyz
         type(c_ptr), value :: virial
         type(c_ptr), value :: j2_list
         type(c_ptr), value :: fi
         type(c_ptr) :: stream
      end subroutine gpu_exp_force_virial_collection

!     The windowed pdf and its forces: src/gpu/mad_pdf.cu, src/gpu/mad_xrd.cu.
      subroutine gpu_pdf_tag_pairs(n_sites_b, n_pairs_b, n_neigh_d, species_d, neighbor_species_d, rjs_d, &
                                   n_species, r_lo, r_hi, chan_d, stream) bind(C, name="gpu_pdf_tag_pairs")
         use iso_c_binding
         implicit none
         integer(c_int), value :: n_sites_b
         integer(c_int), value :: n_pairs_b
         type(c_ptr), value :: n_neigh_d
         type(c_ptr), value :: species_d
         type(c_ptr), value :: neighbor_species_d
         type(c_ptr), value :: rjs_d
         integer(c_int), value :: n_species
         real(c_double), value :: r_lo
         real(c_double), value :: r_hi
         type(c_ptr), value :: chan_d
         type(c_ptr) :: stream
      end subroutine gpu_pdf_tag_pairs

      subroutine gpu_pdf_compact_pairs(n_pairs_b, n_sites0, n_channels, chan_d, neighbors_list_d, rjs_d, xyz_d, &
                                       r_out, xyz_out, j2_out, chan_out, off_h, n_sites_b, n_neigh_d, seg_out, stream) &
         bind(C, name="gpu_pdf_compact_pairs")
         use iso_c_binding
         implicit none
         integer(c_int), value :: n_pairs_b
         integer(c_int), value :: n_sites0
         integer(c_int), value :: n_channels
         type(c_ptr), value :: chan_d
         type(c_ptr), value :: neighbors_list_d
         type(c_ptr), value :: rjs_d
         type(c_ptr), value :: xyz_d
         type(c_ptr), value :: r_out
         type(c_ptr), value :: xyz_out
         type(c_ptr), value :: j2_out
         type(c_ptr), value :: chan_out
         integer(c_int) :: off_h(*)
         integer(c_int), value :: n_sites_b
         type(c_ptr), value :: n_neigh_d
         type(c_ptr), value :: seg_out
         type(c_ptr) :: stream
      end subroutine gpu_pdf_compact_pairs

      subroutine gpu_pdf_window_kde(n_channels, off_h, n_samples, r_min, dr, kde_sigma, kde_cut, x_d, dV_d, r_d, &
                                    pdf_factor, pdf_out_d, stream) bind(C, name="gpu_pdf_window_kde")
         use iso_c_binding
         implicit none
         integer(c_int), value :: n_channels
         integer(c_int) :: off_h(*)
         integer(c_int), value :: n_samples
         real(c_double), value :: r_min
         real(c_double), value :: dr
         real(c_double), value :: kde_sigma
         real(c_double), value :: kde_cut
         type(c_ptr), value :: x_d
         type(c_ptr), value :: dV_d
         type(c_ptr), value :: r_d
         real(c_double), value :: pdf_factor
         type(c_ptr), value :: pdf_out_d
         type(c_ptr) :: stream
      end subroutine gpu_pdf_window_kde

      subroutine gpu_xrd_window_weights(n_samples_sf, n_samples, channel, S_d, residual_d, f_d, dV_d, fac, w_d, stream) &
         bind(C, name="gpu_xrd_window_weights")
         use iso_c_binding
         implicit none
         integer(c_int), value :: n_samples_sf
         integer(c_int), value :: n_samples
         integer(c_int), value :: channel
         type(c_ptr), value :: S_d
         type(c_ptr), value :: residual_d
         type(c_ptr), value :: f_d
         type(c_ptr), value :: dV_d
         real(c_double), value :: fac
         type(c_ptr), value :: w_d
         type(c_ptr) :: stream
      end subroutine gpu_xrd_window_weights

      subroutine gpu_xrd_window_forces(n_k, n_sites, n_samples, r_min, dr, kde_sigma, kde_cut, x_d, w_d, r_d, xyz_d, &
                                       chan_d, n_channels, n_sites_b, i_off, seg_d, forces_d, virial_d, stream) &
         bind(C, name="gpu_xrd_window_forces")
         use iso_c_binding
         implicit none
         integer(c_int), value :: n_k
         integer(c_int), value :: n_sites
         integer(c_int), value :: n_samples
         real(c_double), value :: r_min
         real(c_double), value :: dr
         real(c_double), value :: kde_sigma
         real(c_double), value :: kde_cut
         type(c_ptr), value :: x_d
         type(c_ptr), value :: w_d
         type(c_ptr), value :: r_d
         type(c_ptr), value :: xyz_d
         type(c_ptr), value :: chan_d
         integer(c_int), value :: n_channels
         integer(c_int), value :: n_sites_b
         integer(c_int), value :: i_off
         type(c_ptr), value :: seg_d
         type(c_ptr), value :: forces_d
         type(c_ptr), value :: virial_d
         type(c_ptr) :: stream
      end subroutine gpu_xrd_window_forces

!     The batched pdf's pairs built on the device: src/gpu/mad_pdf.cu.
      function gpu_pdf_cells_build(n, pos, species, lx, ly, lz, rcut, stream) result(cells) &
         bind(C, name="gpu_pdf_cells_build")
         use iso_c_binding
         implicit none
         integer(c_int), value :: n
         type(c_ptr), value :: pos
         type(c_ptr), value :: species
         real(c_double), value :: lx
         real(c_double), value :: ly
         real(c_double), value :: lz
         real(c_double), value :: rcut
         type(c_ptr) :: stream
         type(c_ptr) :: cells
      end function gpu_pdf_cells_build

      subroutine gpu_pdf_cells_count(cells, site_beg, n_site, counts, stream) bind(C, name="gpu_pdf_cells_count")
         use iso_c_binding
         implicit none
         type(c_ptr), value :: cells
         integer(c_int), value :: site_beg
         integer(c_int), value :: n_site
         integer(c_int) :: counts(*)
         type(c_ptr) :: stream
      end subroutine gpu_pdf_cells_count

      subroutine gpu_pdf_cells_fill(cells, site_beg, n_site, n_neigh, n_pairs, n_neigh_d, species_d, neighbors_list_d, &
                                    neighbor_species_d, rjs_d, xyz_d, stream) bind(C, name="gpu_pdf_cells_fill")
         use iso_c_binding
         implicit none
         type(c_ptr), value :: cells
         integer(c_int), value :: site_beg
         integer(c_int), value :: n_site
         integer(c_int) :: n_neigh(*)
         integer(c_int), value :: n_pairs
         type(c_ptr) :: n_neigh_d
         type(c_ptr) :: species_d
         type(c_ptr) :: neighbors_list_d
         type(c_ptr) :: neighbor_species_d
         type(c_ptr) :: rjs_d
         type(c_ptr) :: xyz_d
         type(c_ptr) :: stream
      end subroutine gpu_pdf_cells_fill

      subroutine gpu_pdf_cells_free(cells, stream) bind(C, name="gpu_pdf_cells_free")
         use iso_c_binding
         implicit none
         type(c_ptr), value :: cells
         type(c_ptr) :: stream
      end subroutine gpu_pdf_cells_free

      subroutine gpu_print_pointer_int(p) bind(C&
           &, name="gpu_print_pointer_int")
         use iso_c_binding
         implicit none
         type(c_ptr), value :: p
      end subroutine gpu_print_pointer_int

      subroutine gpu_print_pointer_double(p) bind(C&
           &, name="gpu_print_pointer_double")
         use iso_c_binding
         implicit none
         type(c_ptr), value :: p
      end subroutine gpu_print_pointer_double

      subroutine gpu_get_pair_distribution_and_ders(pair_distribution_d, pair_distribution_der_d, &
           n_k, n_samples, kde_sigma, x_d, dV_d, rjs_d, pdf_factor, der_factor, stream) bind(C&
           &, name="gpu_get_pair_distribution_and_ders")
         use iso_c_binding
         implicit none
         integer(c_int), value :: n_k
         integer(c_int), value :: n_samples
         real(c_double), value :: kde_sigma
         real(c_double), value :: pdf_factor
         real(c_double), value :: der_factor
         type(c_ptr), value :: pair_distribution_d
         type(c_ptr), value :: pair_distribution_der_d
         type(c_ptr), value :: x_d
         type(c_ptr), value :: dV_d
         type(c_ptr), value :: rjs_d
         type(c_ptr) :: stream
      end subroutine gpu_get_pair_distribution_and_ders

      subroutine gpu_get_pair_distribution_only(pair_distribution_d, &
           n_k, n_samples, kde_sigma, x_d, dV_d, rjs_d, pdf_factor, der_factor, stream) bind(C&
           &, name="gpu_get_pair_distribution_only")
         use iso_c_binding
         implicit none
         integer(c_int), value :: n_k
         integer(c_int), value :: n_samples
         real(c_double), value :: kde_sigma
         real(c_double), value :: pdf_factor
         real(c_double), value :: der_factor
         type(c_ptr), value :: pair_distribution_d
         type(c_ptr), value :: x_d
         type(c_ptr), value :: dV_d
         type(c_ptr), value :: rjs_d
         type(c_ptr) :: stream
      end subroutine gpu_get_pair_distribution_only

      subroutine gpu_get_pair_distribution_only_falloc( &
          pair_distribution_d, &
          pdf_to_reduce, &
           n_k, &
           n_samples, &
           kde_sigma, &
           x_d, &
           dV_d, &
           rjs_d, &
           pdf_factor, &
           der_factor, &
           stream) bind(C&
           &, name="gpu_get_pair_distribution_only_falloc")
         use iso_c_binding
         implicit none
         integer(c_int), value :: n_k
         integer(c_int), value :: n_samples
         real(c_double), value :: kde_sigma
         real(c_double), value :: pdf_factor
         real(c_double), value :: der_factor
         type(c_ptr), value :: pair_distribution_d
         type(c_ptr), value :: x_d
         type(c_ptr), value :: dV_d
         type(c_ptr), value :: rjs_d
         type(c_ptr), value :: pdf_to_reduce
         type(c_ptr) :: stream
      end subroutine gpu_get_pair_distribution_only_falloc

      subroutine gpu_get_pair_distribution_der_only(pair_distribution_der_d, &
           n_k, n_samples, kde_sigma, x_d, dV_d, rjs_d, pdf_factor, der_factor, stream) bind(C&
           &, name="gpu_get_pair_distribution_der_only")
         use iso_c_binding
         implicit none
         integer(c_int), value :: n_k
         integer(c_int), value :: n_samples
         real(c_double), value :: kde_sigma
         real(c_double), value :: pdf_factor
         real(c_double), value :: der_factor
         type(c_ptr), value :: pair_distribution_der_d
         type(c_ptr), value :: x_d
         type(c_ptr), value :: dV_d
         type(c_ptr), value :: rjs_d
         type(c_ptr) :: stream
      end subroutine gpu_get_pair_distribution_der_only

      subroutine  gpu_set_pair_distribution_k_index_only(n_pairs, k_index_d, nk_sum_flags_d, stream )bind(C,name="gpu_set_pair_distribution_k_index_only")
         use iso_c_binding
         implicit none
         integer(c_int), value :: n_pairs
         type(c_ptr), value :: k_index_d
         type(c_ptr), value :: nk_sum_flags_d
         type(c_ptr) :: stream
      end subroutine gpu_set_pair_distribution_k_index_only

      subroutine  gpu_set_pair_distribution_j2_only(n_pairs, n_sites, neighbors_list_d, j2_d, nk_sum_flags_d, stream )bind(C,name="gpu_set_pair_distribution_j2_only")
         use iso_c_binding
         implicit none
         integer(c_int), value :: n_pairs
         integer(c_int), value :: n_sites
         type(c_ptr), value :: j2_d
         type(c_ptr), value :: nk_sum_flags_d
         type(c_ptr), value :: neighbors_list_d
         type(c_ptr) :: stream
      end subroutine gpu_set_pair_distribution_j2_only

      subroutine  gpu_set_pair_distribution_rjs_only(n_pairs, rjs, rjs_d, nk_sum_flags_d, stream )bind(C,name="gpu_set_pair_distribution_rjs_only")
         use iso_c_binding
         implicit none
         integer(c_int), value :: n_pairs
         type(c_ptr), value :: rjs_d
         type(c_ptr), value :: nk_sum_flags_d
         type(c_ptr), value :: rjs
         type(c_ptr) :: stream
      end subroutine gpu_set_pair_distribution_rjs_only

      subroutine  gpu_set_pair_distribution_xyz_only(n_pairs, xyz, xyz_d, nk_sum_flags_d, stream )bind(C,name="gpu_set_pair_distribution_xyz_only")
         use iso_c_binding
         implicit none
         integer(c_int), value :: n_pairs
         type(c_ptr), value :: xyz_d
         type(c_ptr), value :: nk_sum_flags_d
         type(c_ptr), value :: xyz
         type(c_ptr) :: stream
      end subroutine gpu_set_pair_distribution_xyz_only

      function host_alloc(s) bind(c, name='host_alloc')
         use iso_c_binding
         implicit none
         type(c_ptr) :: host_alloc
         integer(c_size_t), value :: s
      end function host_alloc

      subroutine host_free(p) bind(c, name='host_free')
         use iso_c_binding
         implicit none
         type(c_ptr), intent(in), value :: p
      end subroutine host_free

      subroutine cpy_htoh_pinned(s, d, size) bind(c, name='cpy_htoh_pinned')
         use iso_c_binding
         implicit none
         integer(c_size_t), value :: size
         type(c_ptr), value :: s
         type(c_ptr), value :: d
      end subroutine cpy_htoh_pinned

!      subroutine gpu_2b(n_sparse, n_sites, sp1, sp2, alpha, delta, cutoff, stream, rjs, xyz, n_neigh, species, neighbor_species, do_forces, rcut,buffer, sigma,qs,n_neigh_host) bind(C,name="gpu_2b")
!        use iso_c_binding
!        implicit none
!        type(c_ptr),value :: alpha, cutoff
!        type(c_ptr) :: stream
!        integer(c_int),value :: n_sparse, n_sites, sp1, sp2
!        real(c_double),value :: delta, rcut,buffer,sigma
!        type(c_ptr),value :: rjs,xyz,n_neigh,species,neighbor_species,qs,n_neigh_host
!        logical(c_bool), value :: do_forces
!      end subroutine

!     MBD (gap_mbd.cu): one site's energy series, then its 2b force pass per c3,
!     on the calling host thread's stream.
      subroutine mbd_gpu_init() bind(C, name="mbd_gpu_init")
      end subroutine mbd_gpu_init

      subroutine mbd_gpu_site(tid, n_atoms, n_pairs, n_freq, n_order, i0, d, sR, Bohr, rcut_mbd, rcut_mbd2, &
                              r_buf_ij, n_neigh, neigh, p_mbd, omegas, a_mbd, o_mbd, r0_scs, xyz0, pcut, a_in, &
                              r0_in, t_lr_sym, integrand, pol) &
         bind(C, name="mbd_gpu_site")
         use iso_c_binding
         integer(c_int), value :: tid
         integer(c_int), value :: n_atoms
         integer(c_int), value :: n_pairs
         integer(c_int), value :: n_freq
         integer(c_int), value :: n_order
         integer(c_int), value :: i0
         real(c_double), value :: d
         real(c_double), value :: sR
         real(c_double), value :: Bohr
         real(c_double), value :: rcut_mbd
         real(c_double), value :: rcut_mbd2
         real(c_double), value :: r_buf_ij
         integer(c_int), intent(in) :: n_neigh(*)
         integer(c_int), intent(in) :: neigh(*)
         integer(c_int), intent(in) :: p_mbd(*)
         real(c_double), intent(in) :: omegas(*)
         real(c_double), intent(in) :: a_mbd(*)
         real(c_double), intent(in) :: o_mbd(*)
         real(c_double), intent(in) :: r0_scs(*)
         real(c_double), intent(in) :: xyz0(*)
         real(c_double), intent(in) :: pcut(*)
         real(c_double), intent(in) :: a_in(*)
         real(c_double), intent(in) :: r0_in(*)
         real(c_double), intent(in) :: t_lr_sym(*)
         real(c_double), intent(inout) :: integrand(*)
         real(c_double), intent(inout) :: pol(*)
      end subroutine mbd_gpu_site

      subroutine mbd_gpu_force(tid, c3, da, dO, dr0, dot_2b, virial_2b, damped_2b, dt_lr_sym) &
         bind(C, name="mbd_gpu_force")
         use iso_c_binding
         integer(c_int), value :: tid
         integer(c_int), value :: c3
         real(c_double), intent(in) :: da(*)
         real(c_double), intent(in) :: dO(*)
         real(c_double), intent(in) :: dr0(*)
         real(c_double), intent(inout) :: dot_2b(*)
         real(c_double), intent(inout) :: virial_2b(*)
         real(c_double), intent(inout) :: damped_2b(*)
         real(c_double), intent(inout) :: dt_lr_sym(*)
      end subroutine mbd_gpu_force

!     MBD-NL (gap_mbd_nl.cu): the clusters of mbd_nl_clusters_t on the device, queued by launch, collected by wait.
      function mbd_nl_gpu_available() bind(C, name="mbd_nl_gpu_available")
         use iso_c_binding
         integer(c_int) :: mbd_nl_gpu_available
      end function mbd_nl_gpu_available

      subroutine mbd_nl_gpu_launch(n_centres, n_members, n_mem, m_first, todo, xm, alpha, c6, r_vdw, w, beta, a_damp, &
                                   do_gradients) bind(C, name="mbd_nl_gpu_launch")
         use iso_c_binding
         integer(c_int), value :: n_centres
         integer(c_int), value :: n_members
         integer(c_int), intent(in) :: n_mem(*)
         integer(c_int), intent(in) :: m_first(*)
         integer(c_int), intent(in) :: todo(*)
         real(c_double), intent(in) :: xm(*)
         real(c_double), intent(in) :: alpha(*)
         real(c_double), intent(in) :: c6(*)
         real(c_double), intent(in) :: r_vdw(*)
         real(c_double), intent(in) :: w(*)
         real(c_double), value :: beta
         real(c_double), value :: a_damp
         integer(c_int), value :: do_gradients
      end subroutine mbd_nl_gpu_launch

      subroutine mbd_nl_gpu_wait(energy, info, de_dx, de_dalpha, de_dc6, de_dr, de_dw, device_seconds) &
         bind(C, name="mbd_nl_gpu_wait")
         use iso_c_binding
         real(c_double), intent(inout) :: energy(*)
         integer(c_int), intent(inout) :: info(*)
         real(c_double), intent(inout) :: de_dx(*)
         real(c_double), intent(inout) :: de_dalpha(*)
         real(c_double), intent(inout) :: de_dc6(*)
         real(c_double), intent(inout) :: de_dr(*)
         real(c_double), intent(inout) :: de_dw(*)
         real(c_double), intent(out) :: device_seconds
      end subroutine mbd_nl_gpu_wait

   END INTERFACE
END MODULE F_B_C

! subroutine gpu_malloc_double(a_d,n) bind(C,name="cuda_malloc_double")
!   use iso_c_binding
!   implicit none
!   type(c_ptr) :: a_d
!   integer(c_int),value :: n
! end subroutine

! subroutine one_for_all(soap, kernels, kernels_copy, Qs, energies, &
!       delta, zeta, e0, &
!       n_sites, n_soap, n_sparse, &
!       size_kernels, size_soap, size_Qs, size_alphas, size_energies) &
!       bind(C, name="wrappers_all")
!   use iso_c_binding
!   implicit none
!   type(c_ptr), value :: soap, kernels,kernels_copy, Qs, energies
!   real(c_double), value :: delta, zeta, e0
!   integer(c_int), value :: n_sites, n_soap, n_sparse
!   integer(c_int), value :: size_kernels, size_soap, size_Qs, size_alphas, size_energies
! end subroutine

! subroutine gpu_soap_energies_forces_virial(n_neigh_d,n_sites,maxnn, &
!                                         Qss_d,n_soap,neighbors_beg_d, &
!                                         soap_der_d, &
!                                         xyz_d, virial_d, &
!                                         neighbors_list_d, n_sites0, forces_d, &
!                                         cuhandle, kernels_der_d, Qs_copy_d, &
!                                         n_sparse, cdelta_force, &
!                                         alphas_d, &
!                                         kernels_d, mzetam, size_kernels, &
!                                         do_forces, &
!                                         energies_d, cdelta_ene, e0,  size_energies, &
!                                         Qs_d, size_Qs, &
!                                         kernels_copy_d, &
!                                         zeta, &
!                                         soap_d ) &
!             bind(C,name="gpu_soap_energies_forces_virial")
!   use iso_c_binding
!   type(c_ptr), value :: Qss_d, n_neigh_d,neighbors_beg_d, neighbors_list_d
!   type(c_ptr), value :: forces_d, soap_der_d, xyz_d, virial_d
!   integer(c_int), value :: n_sites,n_soap,maxnn, n_sites0, size_energies
!   type(c_ptr), value :: cuhandle,kernels_der_d, Qs_copy_d, alphas_d, kernels_d
!   type(c_ptr), value :: energies_d, Qs_d, kernels_copy_d, soap_d
!   integer(c_int),value :: n_sparse, size_kernels, size_Qs
!   logical, value:: do_forces
!   real(c_double), value :: cdelta_ene, cdelta_force, mzetam, e0, zeta
! end subroutine

! subroutine cpy_double_htod(a,a_d,n) bind(C,name="cuda_cpy_double_htod")
!   use iso_c_binding
!   implicit none
!   type(c_ptr),value :: a_d,a
!   integer(c_int),value :: n
! end subroutine

! subroutine cpy_double_complex_htod(a,a_d,n) bind(C,name="cuda_cpy_double_complex_htod")
!   use iso_c_binding
!   implicit none
!   type(c_ptr),value :: a_d,a
!   integer(c_int),value :: n
! end subroutine

! subroutine cpy_int_htod(a,a_d,n) bind(C,name="cuda_cpy_int_htod")
!   use iso_c_binding
!   implicit none
!   type(c_ptr),value :: a_d,a
!   integer(c_int),value :: n
! end subroutine

! subroutine cpy_bool_htod(a,a_d,n) bind(C,name="cuda_cpy_bool_htod")
!   use iso_c_binding
!   implicit none
!   type(c_ptr),value :: a_d,a
!   integer(c_int),value :: n
! end subroutine

! subroutine cpy_double_dtod(b_d,a_d,n) bind(C,name="cuda_cpy_double_dtod")
!   use iso_c_binding
!   implicit none
!   type(c_ptr),value :: a_d,b_d
!   integer(c_int),value :: n
! end subroutine

! subroutine cpy_bool_dtoh(a_d,a,n) bind(C,name="cuda_cpy_bool_dtoh")
!   use iso_c_binding
!   implicit none
!   type(c_ptr),value :: a_d,a
!   integer(c_int),value :: n
! end subroutine

! subroutine cpy_double_dtoh(a_d,a,n) bind(C,name="cuda_cpy_double_dtoh")
!   use iso_c_binding
!   implicit none
!   type(c_ptr),value :: a_d,a
!   integer(c_int),value :: n
! end subroutine

! subroutine cpy_double_complex_dtoh(a_d,a,n) bind(C,name="cuda_cpy_double_complex_dtoh")
!   use iso_c_binding
!   implicit none
!   type(c_ptr),value :: a_d,a
!   integer(c_int),value :: n
! end subroutine

! subroutine gpu_malloc_double_complex(a_d,n) bind(C,name="cuda_malloc_double_complex")
!   use iso_c_binding
!   implicit none
!     type(c_ptr) :: a_d
!     integer(c_int),value :: n
! end subroutine

! subroutine gpu_malloc_int(a_d,n) bind(C,name="cuda_malloc_int")
!   use iso_c_binding
!   implicit none
!     type(c_ptr) :: a_d
!     integer(c_int),value :: n
! end subroutine

! subroutine gpu_malloc_bool(a_d,n) bind(C,name="cuda_malloc_bool")
!   use iso_c_binding
!   implicit none
!     type(c_ptr) :: a_d
!     integer(c_int),value :: n
! end subroutine

! gpu_var_mod / gpu_var_int_mod / gpu_var_double_mod were removed here.
!
! They wrapped a device pointer in a class with type-bound galloc/gfree, but no
! instance was ever created: every declaration of gpu_var_int_class or
! gpu_var_double_class in the tree was commented out, and the three modules were
! `use`d by turbogap.f90 and exp_interface.f90 without a single reference. Device
! buffers are allocated directly with gpu_malloc_async / gpu_free_async.
!
! The class also carried a real defect that could not be fixed without changing
! its interface: malloc() took a stream and dealloc() did not, so the latter had
! to call the blocking gpu_free on a pointer from the async pool. Deleting the
! class removes the last such mismatch in the tree -- see
! tools/gpu_check_alloc_pairs.py.

! module gpu_variables was removed here too. It held gpu_neigh and gpu_exp,
! containers of the gpu_var classes above, plus allocate/deallocate/check
! helpers for them. Nothing `use`d the module and nothing declared either type;
! the gpu_neigh_storage_type that electrostatics, exp_interface and gpu_context
! do use is a different type with a similar name.
