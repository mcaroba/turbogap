! HND XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX
! HND X
! HND X   TurboGAP
! HND X
! HND X   TurboGAP is copyright (c) 2019-2023, Miguel A. Caro and others
! HND X
! HND X   TurboGAP is published and distributed under the
! HND X      Academic Software License v1.0 (ASL)
! HND X
! HND X   This file, gap.f90, is copyright (c) 2019-2022, Miguel A. Caro
! HND X
! HND X   TurboGAP is distributed in the hope that it will be useful for non-commercial
! HND X   academic research, but WITHOUT ANY WARRANTY; without even the implied
! HND X   warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
! HND X   ASL for more details.
! HND X
! HND X   You should have received a copy of the ASL along with this program
! HND X   (e.g. in a LICENSE.md file); if not, you can write to the original
! HND X   licensor, Miguel Caro (mcaroba@gmail.com). The ASL is also published at
! HND X   http://github.com/gabor1/ASL
! HND X
! HND X   When using this software, please cite the following reference:
! HND X
! HND X   Miguel A. Caro. Phys. Rev. B 100, 024112 (2019)
! HND X
! HND XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX

module gap

   use kinds
   use threads, only: threads_in_use

   use splines
   use gap_2b_sums, only: interpolation_tables_on, tab2b, tab2b_get, gauss_sums_2b, gauss_sums_2b_tab
#ifdef _GPU
   use F_B_C
   use iso_c_binding
!  The default stream and cuBLAS handle come from gpu_context, not from the
!  argument list. The driver passes the GLOBAL ones here -- the SOAP loop is
!  not OpenMP-parallel, unlike the exp and estat batch loops -- so the names
!  are unchanged and the bodies below are untouched. Same trick as
!  gap_backend_gpu's ten buffers.
   use gpu_context, only: cublas_handle, gpu_stream
   use mpi

!  The pair->site index for the SOAP path. It is BUILT here and consumed by
!  local_properties, and until now it was allocated here and freed in
!  gap_interface -- split ownership across two modules. Now it is allocated and
!  released in one place, and reached from outside through soap_l_index_d()
!  rather than by being passed back out of the argument list.
!
!  It is private because n_neigh_d, soap_d and l_index_d are each declared in
!  several modules here (7, 4 and 4 respectively) and gap.f90 has no default
!  private, so publishing module state under those names collides on use.
   type(c_ptr) :: l_index_d

!  The sparse-set arrays for the descriptor currently being evaluated. They
!  were uploaded and released by the DRIVER, two levels above the only code
!  that reads them, and passed down through get_gap_soap purely to reach here.
!  soap_backend_begin/end take over that lifetime so neither the driver nor
!  get_gap_soap names a device pointer for them.
   type(c_ptr) :: alphas_d
   type(c_ptr) :: Qs_d

   private :: cublas_handle, gpu_stream, l_index_d, alphas_d, Qs_d

contains

   subroutine soap_backend_begin(hypers)
!     Upload the sparse set for one descriptor. Pairs with soap_backend_end.
      use types, only: soap_turbo
      implicit none
      type(soap_turbo), intent(in), target :: hypers
      integer(c_size_t) :: st

      st = hypers%n_sparse*sizeof(hypers%nf(1))
      call gpu_malloc_async(alphas_d, st, gpu_stream)
      call cpy_htod(c_loc(hypers%alphas), alphas_d, st, gpu_stream)

      st = hypers%n_sparse*hypers%dim*sizeof(hypers%nf(1))
      call gpu_malloc_async(Qs_d, st, gpu_stream)
      call cpy_htod(c_loc(hypers%Qs), Qs_d, st, gpu_stream)
   end subroutine soap_backend_begin

   subroutine soap_backend_end()
!     Release what soap_backend_begin uploaded.
      implicit none
      call gpu_free_async(alphas_d, gpu_stream)
      call gpu_free_async(Qs_d, gpu_stream)
   end subroutine soap_backend_end

   function soap_l_index_d() result(ptr)
!     The pair->site index built by get_soap_energy_and_forces, for the
!     local-properties path that consumes it. A function rather than public
!     module state, so the name cannot collide on use.
      implicit none
      type(c_ptr) :: ptr
      ptr = l_index_d
   end function soap_l_index_d

   subroutine soap_backend_release()
!     Release what the SOAP path allocated. Pairs with the allocation in
!     get_soap_energy_and_forces; gap_interface used to do this by hand.
      implicit none
      call gpu_free_async(l_index_d, gpu_stream)
   end subroutine soap_backend_release

   subroutine get_soap_energy_and_forces(n_sparse, soap, soap_der, delta, zeta0, e0, &
        n_neigh, neighbors_list, xyz, do_forces, do_timing, &
        energies, forces, virial, solo_time_soap, soap_d, &
        soap_der_d, n_neigh_d,&
        & n_pairs, xyz_dev, neighbors_list_dev, acc_d, in_to_out_site)
      !   soap(1:n_soap, 1:n_sites)

      !use mpi
      implicit none

      integer(c_int), intent(in) :: n_sparse
      !   real(c_double), intent(in),target :: soap(:,:), soap_der(:,:,:), alphas(:), delta, Qs(:,:), e0, zeta0, xyz(:,:)
      real(c_double), intent(in), target :: soap(:, :)
      real(c_double), intent(in), target :: soap_der(:, :, :)
      real(c_double), intent(in), target :: delta
      real(c_double), intent(in), target :: e0
      real(c_double), intent(in), target :: zeta0
      real(c_double), intent(in), target :: xyz(:, :)
      real(c_double), intent(out):: energies(:)
      real(c_double), intent(out):: forces(:, :)
      real(c_double), intent(out):: virial(1:3, 1:3)
      real(c_double), allocatable, target :: tmp_energies(:)
      real(c_double), allocatable, target :: tmp_forces(:, :)
      real(c_double), allocatable, target :: tmp_virial(:, :)
      integer(c_int), intent(in), target :: n_neigh(:)
      integer(c_int), intent(in), target :: neighbors_list(:)
      logical, intent(in) :: do_forces
      logical, intent(in) :: do_timing
      real(c_double), allocatable, target :: kernels(:, :)
      real(c_double), allocatable, target :: kernels_der(:, :)
      real(c_double), allocatable, target :: Qss(:, :)
      real(c_double), allocatable, target :: Qs_copy(:, :)
      real(c_double), allocatable, target :: this_Qss(:)
      real(c_double), allocatable, target :: kernels_copy(:, :)
      real(c_double), allocatable, target :: this_force_h(:, :)
      real(c_double) :: time1
      real(c_double) :: time2
      real(c_double) :: time3
      real(c_double) :: energies_time
      real(c_double) :: forces_time
      real(c_double) :: this_force(1:3)
      real(c_double) :: zeta
      real(c_double) :: cdelta_ene
      real(c_double) :: cdelta_force
      real(c_double) :: mzetam
      integer(c_int) :: n_sites
      integer(c_int) :: n_soap
      integer(c_int) :: i
      integer(c_int) :: k
      integer(c_int) :: zeta_int
      integer(c_int) :: n_sites0
      integer(c_int) :: k1
      integer(c_int) :: k2
      logical :: is_zeta_int = .false.
      !   type(c_ptr) :: kernels_copy_d, kernels_d, Qs_d, energies_d, alphas_d
      type(c_ptr) :: kernels_copy_d
      type(c_ptr) :: kernels_d
      type(c_ptr) :: energies_d
      type(c_ptr) :: kernels_der_d
      type(c_ptr) :: Qss_d
      type(c_ptr) :: Qs_copy_d !
      type(c_ptr) :: this_Qss_d
      integer(c_int) :: size_kernels
      integer(c_int) :: size_soap
      integer(c_int) :: size_Qs
      integer(c_int) :: size_alphas
      integer(c_int) :: size_energies
      integer(c_int) :: size_xyz
      integer(c_int) :: n1xyz
      integer(c_int) :: n2xyz
      integer(c_int) :: n1forces
      integer(c_int) :: n2forces
      integer(c_int) :: n1virial
      integer(c_int) :: n2virial
      integer(c_int) :: size_forces
      integer(c_int) :: size_virial
      integer(c_int) :: size_soap_der
      integer(c_int) :: n1soap_der
      integer(c_int) :: n2soap_der
      integer(c_int) :: n3soap_der
      integer(c_int) :: rank
      integer(c_int) :: ierr
      integer(c_int), intent(inout) :: n_pairs
      integer(c_int), allocatable, target :: pair_start(:)
      type(c_ptr) :: virial_d
      type(c_ptr) :: n_neigh_d
      type(c_ptr) :: this_force_d
      type(c_ptr) :: j2_index_d
      type(c_ptr) :: pair_start_d
      type(c_ptr) :: xyz_d
!     xyz already on the device, the caller's: not uploaded here and not freed
      type(c_ptr), intent(in), optional :: xyz_dev
!     The batch's neighbours list already on the device (a batch built there);
!     neighbors_list is then not read. The caller keeps and frees it.
      type(c_ptr), intent(in), optional :: neighbors_list_dev
!     The evaluation's energy, force and virial totals on the device: the batch
!     is added into them through in_to_out_site, and energies and forces are unset.
      type(c_ptr), intent(in), optional :: acc_d(1:3)
      integer, intent(in), target, optional :: in_to_out_site(:)
      type(c_ptr) :: neighbors_list_d
      type(c_ptr) :: forces_d
      type(c_ptr) :: i2o_d
      logical :: on_dev_acc
      real(dp), intent(inout) :: solo_time_soap
      type(c_ptr), intent(inout) :: soap_der_d
      type(c_ptr), intent(inout) :: soap_d
      real(dp) :: ttt(2)
      integer(c_size_t) :: st_alphas
      integer(c_size_t) :: st_Qs
      integer(c_size_t) :: st_kernels
      integer(c_size_t) :: st_energies
      integer(c_size_t) :: st_soap
      integer(c_size_t) :: st_n_pairs
      integer(c_size_t) :: st_xyz
      integer(c_size_t) :: st_forces
      integer(c_size_t) :: st_virial
      integer(c_size_t) :: st_neigh

#ifdef _MPIF90
      ttt(1) = MPI_Wtime()
#else
      call cpu_time(ttt(1))
#endif

      cdelta_ene = delta*delta
      if (dabs(zeta0 - dfloat(int(zeta0))) < 1.d-5) then
         is_zeta_int = .true.
         zeta_int = int(zeta0)
         zeta = dfloat(zeta_int)
      else
         zeta = zeta0
      end if

      !   Energies
      if (do_timing) then
         call cpu_time(time1)
         time3 = time1
      end if

      n_soap = size(soap, 1)
      n_sites = size(soap, 2)
      n_sites0 = size(forces, 2)

!     Host shadows for sizeof only: the kernels live on the device. At full
!     size, zeroing them cost about 1 GB of memset per step on 300k atoms.
      allocate (kernels(1:1, 1:1))
      allocate (kernels_copy(1:1, 1:1))

      size_kernels = n_sites*n_sparse
      size_soap = n_soap*n_sites
      size_Qs = n_soap*n_sparse

      size_energies = n_sites

      st_kernels = size_kernels*(sizeof(kernels(1, 1)))
      st_Qs = size_Qs*(sizeof(e0))
      st_energies = size_energies*(sizeof(energies(1)))

      call gpu_malloc_async(kernels_d, st_kernels, gpu_stream)
      call gpu_malloc_async(kernels_copy_d, st_kernels, gpu_stream)
      call gpu_malloc_async(energies_d, st_energies, gpu_stream)

      call gpu_blas_mmul_t_n(cublas_handle, Qs_d, soap_d, kernels_d, n_sparse, n_soap, n_sites)
!     With forces, kernels^(zeta-1) in the same pass as kernels^zeta.
      mzetam = zeta - 1
      if (do_forces) then
         call gpu_malloc_async(kernels_der_d, st_kernels, gpu_stream)
         call gpu_kernels_pow2(kernels_d, kernels_copy_d, zeta, kernels_der_d, mzetam, size_kernels, gpu_stream)
      else
         call gpu_kernels_pow(kernels_d, kernels_copy_d, zeta, size_kernels, gpu_stream)
      end if
      call gpu_blas_mvmul_n(cublas_handle, kernels_copy_d, alphas_d, energies_d, n_sites, n_sparse)

      call gpu_axpe(energies_d, cdelta_ene, e0, size_energies, gpu_stream)

      allocate (tmp_energies(1:n_sites))
      energies = 0.d0
      on_dev_acc = present(acc_d) .and. present(in_to_out_site)
      i2o_d = c_null_ptr
      if (on_dev_acc) then
         call gpu_malloc_async(i2o_d, int(max(1, size(in_to_out_site)), c_size_t)*c_int, gpu_stream)
         if (size(in_to_out_site) > 0) call cpy_htod(c_loc(in_to_out_site), i2o_d, &
                                                     int(size(in_to_out_site), c_size_t)*c_int, gpu_stream)
      end if

      if (do_forces) then

         st_soap = size_soap*sizeof(Qss(1, 1))

         call gpu_malloc_async(Qss_d, st_soap, gpu_stream)
         call gpu_malloc_async(Qs_copy_d, st_Qs, gpu_stream)

         call cpy_dtod(Qs_d, Qs_copy_d, st_Qs, gpu_stream)

         if (n_sites < n_soap) then
            call gpu_matvect(kernels_der_d, alphas_d, n_sites, n_sparse, gpu_stream)
         else
            call gpu_matvect(Qs_copy_d, alphas_d, n_soap, n_sparse, gpu_stream)
         end if

         cdelta_force = -zeta*delta**2
         call gpu_blas_mmul_n_t(cublas_handle, kernels_der_d, Qs_copy_d, Qss_d, n_sparse, &
                                n_soap, n_sites, cdelta_force)

!        Each pair's site and the atom it lands on, formed on the device from
!        the site offsets: walking every pair here held the device idle.
         allocate (pair_start(1:n_sites + 1))
         pair_start(1) = 0
         do i = 1, n_sites
            pair_start(i + 1) = pair_start(i) + n_neigh(i)
         end do
         n_pairs = pair_start(n_sites + 1)
         st_n_pairs = n_pairs*sizeof(n_pairs)
         call gpu_malloc_async(l_index_d, st_n_pairs, gpu_stream)
         call gpu_malloc_async(j2_index_d, st_n_pairs, gpu_stream)
         if (present(neighbors_list_dev)) then
            neighbors_list_d = neighbors_list_dev
         else
            call gpu_malloc_async(neighbors_list_d, st_n_pairs, gpu_stream)
            call cpy_htod(c_loc(neighbors_list), neighbors_list_d, st_n_pairs, gpu_stream)
         end if
         st_neigh = (n_sites + 1)*sizeof(n_pairs)
         call gpu_malloc_async(pair_start_d, st_neigh, gpu_stream)
         call cpy_htod(c_loc(pair_start), pair_start_d, st_neigh, gpu_stream)
         call gpu_pair_indices(n_sites, n_sites0, pair_start_d, neighbors_list_d, l_index_d, j2_index_d, gpu_stream)
         call gpu_free_async(pair_start_d, gpu_stream)
         if (.not. present(neighbors_list_dev)) call gpu_free_async(neighbors_list_d, gpu_stream)

         virial = 0.d0
!        Unset for the device totals: the caller reads neither it nor energies.
         if (.not. on_dev_acc) forces = 0.d0

         n1xyz = size(xyz, 1)
         n2xyz = size(xyz, 2)
         size_xyz = n1xyz*n2xyz

         n1forces = size(forces, 1)
         n2forces = size(forces, 2)
         size_forces = n1forces*n2forces

         if (on_dev_acc) then
            allocate (tmp_forces(1:3, 1:1))
         else
            allocate (tmp_forces(1:n1forces, 1:n2forces))
         end if
         allocate (tmp_virial(1:3, 1:3))

         n1virial = size(virial, 1)
         n2virial = size(virial, 2)
         size_virial = n1virial*n2virial

         n1soap_der = size(soap_der, 1)
         n2soap_der = size(soap_der, 2)
         n3soap_der = size(soap_der, 3)
         size_soap_der = n1soap_der*n2soap_der*n3soap_der

         if (present(xyz_dev)) then
            xyz_d = xyz_dev
         else
            st_xyz = size_xyz*sizeof(xyz(1, 1))
            call gpu_malloc_async(xyz_d, st_xyz, gpu_stream)
            call cpy_htod(c_loc(xyz), xyz_d, st_xyz, gpu_stream)
         end if

         st_forces = size_forces*sizeof(forces(1, 1))
         call gpu_malloc_async(forces_d, st_forces, gpu_stream)

         st_virial = size_virial*sizeof(virial(1, 1))
         call gpu_malloc_async(virial_d, st_virial, gpu_stream)

         call gpu_final_soap_forces_virial(n_sites, &
                                           Qss_d, n_soap, l_index_d, j2_index_d, &
                                           soap_der_d, &
                                           xyz_d, virial_d, &
                                           n_sites0, &
                                           forces_d, &
                                           n_pairs, gpu_stream)

         if (on_dev_acc) then
            call gpu_soap_accumulate(n_sites, n2forces, i2o_d, energies_d, forces_d, virial_d, acc_d(1), acc_d(2), &
                                     acc_d(3), gpu_stream)
         else
            call cpy_dtoh(forces_d, c_loc(tmp_forces), st_forces, gpu_stream)
            call cpy_dtoh(virial_d, c_loc(tmp_virial), st_virial, gpu_stream)
         end if

      end if

      if (on_dev_acc) then
         if (.not. do_forces) call gpu_soap_accumulate(n_sites, 0, i2o_d, energies_d, c_null_ptr, c_null_ptr, &
                                                       acc_d(1), acc_d(2), acc_d(3), gpu_stream)
         call gpu_free_async(i2o_d, gpu_stream)
      else
         call cpy_dtoh(energies_d, c_loc(tmp_energies), st_energies, gpu_stream)
      end if

      if (do_timing) then
         call cpu_time(time2)
         forces_time = time2 - time1
      end if

      ! Now moving deallocation outside of routine so that local properties can use them.

      call gpu_free_async(kernels_der_d, gpu_stream)
      call gpu_free_async(Qss_d, gpu_stream)
      call gpu_free_async(Qs_copy_d, gpu_stream)
      if (.not. present(xyz_dev)) call gpu_free_async(xyz_d, gpu_stream)
      call gpu_free_async(kernels_d, gpu_stream)
      call gpu_free_async(kernels_copy_d, gpu_stream)

      if (do_forces) then
         call gpu_free_async(j2_index_d, gpu_stream)
         call gpu_free_async(forces_d, gpu_stream)
         call gpu_free_async(virial_d, gpu_stream)
      end if

      call gpu_free_async(energies_d, gpu_stream)

      if (.not. on_dev_acc) then
         energies = tmp_energies
         if (do_forces) then
            forces = tmp_forces
            virial = tmp_virial
         end if
      end if

      deallocate (kernels, kernels_copy, tmp_energies)

      if (do_forces) then
         deallocate (tmp_forces, tmp_virial, pair_start)
      end if

#ifdef _MPIF90
      ttt(2) = MPI_Wtime()
#else
      call cpu_time(ttt(2))
#endif

      ttt(2) = MPI_Wtime()
      solo_time_soap = solo_time_soap + ttt(2) - ttt(1)

   end subroutine get_soap_energy_and_forces

   subroutine get_soap_dipole(n_sparse, soap, delta, zeta0, n_neigh, dipoles, energies, &
                              soap_d, soap_der_d)
      !   Local dipoles from a dipole GAP, on the device.
      !
      !   The model is a GAP whose local "energy" E_i is a fictitious scalar,
      !   fitted so that its derivative with respect to the central atom's OWN
      !   position is the local dipole:
      !
      !       mu_i = dE_i/dr_i   and   mu = sum_i mu_i
      !
      !   Everything up to Qss is identical to get_soap_energy_and_forces; the
      !   two differences are the sign (mu is a gradient, not a force, so the
      !   prefactor is +zeta*delta**2 rather than -zeta*delta**2) and the fact
      !   that only the SELF pair of each site is contracted rather than every
      !   pair scattered onto neighbours. soap_turbo builds that self pair as
      !   -sum_{j/=1} of the neighbour terms, which is exactly d(soap_i)/d(r_i),
      !   and build_neighbors_list puts it first for every site -- so the pair
      !   index wanted for site i is neighbors_beg(i).
      !
      !   E_i is returned too, because the kernel matrix it needs has already
      !   been formed here. It is a fitting artefact with no physical meaning:
      !   it is reported as energy_dipole and must never be added to the total
      !   energy, and its gradient must never be added to the forces.

      implicit none

      integer(c_int), intent(in) :: n_sparse
      real(c_double), intent(in), target :: soap(:, :)
      real(c_double), intent(in), target :: delta
      real(c_double), intent(in), target :: zeta0
      integer(c_int), intent(in), target :: n_neigh(:)
      real(c_double), intent(out), target :: dipoles(:, :)
      real(c_double), intent(out), target :: energies(:)
      type(c_ptr), intent(inout) :: soap_d
      type(c_ptr), intent(inout) :: soap_der_d

      real(c_double), allocatable, target :: kernels(:, :)
      real(c_double) :: zeta
      real(c_double) :: cdelta_ene
      real(c_double) :: cdelta_dipole
      real(c_double) :: mzetam
      integer(c_int) :: n_sites
      integer(c_int) :: n_soap
      integer(c_int) :: i
      integer(c_int) :: j
      integer(c_int) :: l
      integer(c_int) :: zeta_int
      integer(c_int) :: size_kernels
      integer(c_int) :: size_soap
      integer(c_int) :: size_Qs
      integer(c_int) :: size_energies
      logical :: is_zeta_int = .false.
      type(c_ptr) :: kernels_d
      type(c_ptr) :: kernels_copy_d
      type(c_ptr) :: kernels_der_d
      type(c_ptr) :: energies_d
      type(c_ptr) :: Qss_d
      type(c_ptr) :: Qs_copy_d
      type(c_ptr) :: dipoles_d
      type(c_ptr) :: beg_index_d
      integer(c_int), allocatable, target :: beg_index(:)
      integer(c_size_t) :: st_kernels
      integer(c_size_t) :: st_Qs
      integer(c_size_t) :: st_energies
      integer(c_size_t) :: st_soap
      integer(c_size_t) :: st_dipoles
      integer(c_size_t) :: st_beg_index

      n_soap = size(soap, 1)
      n_sites = size(soap, 2)

      dipoles = 0.d0
      energies = 0.d0
      if (n_sites == 0) then
         return
      end if

      cdelta_ene = delta*delta
      if (dabs(zeta0 - dfloat(int(zeta0))) < 1.d-5) then
         is_zeta_int = .true.
         zeta_int = int(zeta0)
         zeta = dfloat(zeta_int)
      else
         zeta = zeta0
      end if

!     Host shadow for sizeof only; the kernels live on the device.
      allocate (kernels(1:1, 1:1))

      size_kernels = n_sites*n_sparse
      size_soap = n_soap*n_sites
      size_Qs = n_soap*n_sparse
      size_energies = n_sites

      st_kernels = size_kernels*(sizeof(kernels(1, 1)))
      st_Qs = size_Qs*(sizeof(delta))
      st_energies = size_energies*(sizeof(energies(1)))
      st_soap = size_soap*(sizeof(delta))
      st_dipoles = 3*n_sites*(sizeof(delta))

      call gpu_malloc_async(kernels_d, st_kernels, gpu_stream)
      call gpu_malloc_async(kernels_copy_d, st_kernels, gpu_stream)
      call gpu_malloc_async(energies_d, st_energies, gpu_stream)

      !   The fictitious energy, formed from the same kernel matrix the dipole needs
      call gpu_blas_mmul_t_n(cublas_handle, Qs_d, soap_d, kernels_d, n_sparse, n_soap, n_sites)
      call gpu_kernels_pow(kernels_d, kernels_copy_d, zeta, size_kernels, gpu_stream)
      call gpu_blas_mvmul_n(cublas_handle, kernels_copy_d, alphas_d, energies_d, n_sites, n_sparse)
      call gpu_axpe(energies_d, cdelta_ene, 0.d0, size_energies, gpu_stream)
      call cpy_dtoh(energies_d, c_loc(energies), st_energies, gpu_stream)

      !   Qss, exactly as for the forces but for the sign
      call gpu_malloc_async(kernels_der_d, st_kernels, gpu_stream)
      call gpu_malloc_async(Qss_d, st_soap, gpu_stream)
      call gpu_malloc_async(Qs_copy_d, st_Qs, gpu_stream)
      call cpy_dtod(Qs_d, Qs_copy_d, st_Qs, gpu_stream)

      mzetam = zeta - 1
      call gpu_kernels_pow(kernels_d, kernels_der_d, mzetam, size_kernels, gpu_stream)

      if (n_sites < n_soap) then
         call gpu_matvect(kernels_der_d, alphas_d, n_sites, n_sparse, gpu_stream)
      else
         call gpu_matvect(Qs_copy_d, alphas_d, n_soap, n_sparse, gpu_stream)
      end if

      !   Plus, not minus: a dipole is a gradient, where a force is its negative
      cdelta_dipole = zeta*delta**2
      call gpu_blas_mmul_n_t(cublas_handle, kernels_der_d, Qs_copy_d, Qss_d, n_sparse, &
                             n_soap, n_sites, cdelta_dipole)

      !   Site -> its own self pair. This is neighbors_beg, and it is the only
      !   pair index the dipole needs, so the kernel runs over n_sites blocks
      !   rather than n_pairs.
      allocate (beg_index(1:n_sites))
      l = 0
      do i = 1, n_sites
         beg_index(i) = l + 1
         do j = 1, n_neigh(i)
            l = l + 1
         end do
      end do
      st_beg_index = n_sites*sizeof(beg_index(1))
      call gpu_malloc_async(beg_index_d, st_beg_index, gpu_stream)
      call cpy_htod(c_loc(beg_index), beg_index_d, st_beg_index, gpu_stream)

      call gpu_malloc_async(dipoles_d, st_dipoles, gpu_stream)
      call gpu_soap_dipole(n_sites, Qss_d, n_soap, beg_index_d, soap_der_d, dipoles_d, gpu_stream)
      call cpy_dtoh(dipoles_d, c_loc(dipoles), st_dipoles, gpu_stream)

      call gpu_free_async(dipoles_d, gpu_stream)
      call gpu_free_async(beg_index_d, gpu_stream)
      call gpu_free_async(kernels_der_d, gpu_stream)
      call gpu_free_async(Qss_d, gpu_stream)
      call gpu_free_async(Qs_copy_d, gpu_stream)
      call gpu_free_async(kernels_d, gpu_stream)
      call gpu_free_async(kernels_copy_d, gpu_stream)
      call gpu_free_async(energies_d, gpu_stream)

      deallocate (kernels, beg_index)

   end subroutine get_soap_dipole

#else
   use soap_turbo_desc, only: soap_contract

!  The sparse set for the descriptor currently being evaluated. It is POINTED
!  at, never copied: Qs feeds a dgemm and is n_sparse x dim, so a copy per
!  descriptor per step would be real time. soap_backend_begin associates them
!  and soap_backend_end nullifies.
!
!  They keep the names the dummy arguments had, so the body of
!  get_soap_energy_and_forces is untouched -- the same trick gap_backend_gpu
!  uses for its ten buffers. Private, because these are common names and
!  gap.f90 has no default private, so publishing them collides on use.
   real(dp), pointer :: alphas(:) => null()
   real(dp), pointer :: Qs(:, :) => null()
   private :: alphas, Qs

!  get_soap_energy_and_forces's kernels, kernels_der and Qss, megabytes each
!  and needed several times a step: kept, only grown. Not used in parallel regions.
   real(dp), allocatable, target :: kernels_buf(:)
   real(dp), allocatable, target :: kernels_der_buf(:)
   real(dp), allocatable, target :: Qss_buf(:)
   private :: kernels_buf, kernels_der_buf, Qss_buf

!  The sparse set's zero pattern, from build_zero_plan: sparse points zero in
!  the same components form a group whose dgemm skips them. Kernel columns are in
!  plan order: column c holds sparse point perm(c), col is the inverse.
   type zero_group
      integer :: c0 = 0
      integer :: c1 = 0
      integer :: nc = 0
      logical :: leading = .false.
      integer, allocatable :: comp(:)
      real(dp), allocatable :: Qg(:, :)
   end type zero_group
   type zero_plan
      real(dp), pointer :: Qs_src(:, :) => null()
      integer :: n_soap = 0
      integer :: n_sparse = 0
      integer :: n0 = 0
      integer :: n_groups = 0
      integer, allocatable :: perm(:)
      integer, allocatable :: col(:)
      real(dp), allocatable :: Qp(:, :)
      type(zero_group), allocatable :: g(:)
   end type zero_plan
!  One plan per descriptor, found by the address of its Qs; past max_zero_plans none.
   integer, parameter :: max_zero_plans = 16
   type(zero_plan), target :: zero_plans(1:max_zero_plans)
   integer :: n_zero_plans = 0
   type(zero_plan), pointer :: zplan => null()
   private :: zero_group, zero_plan, max_zero_plans, zero_plans, n_zero_plans, zplan

contains

   subroutine grow_buffer(buf, n)
!     Make buf hold at least n elements. The contents are not kept.
      implicit none
      real(dp), allocatable, intent(inout) :: buf(:)
      integer, intent(in) :: n

      if (allocated(buf)) then
         if (size(buf) >= n) return
         deallocate (buf)
      end if
      allocate (buf(1:n))
   end subroutine grow_buffer

   subroutine soap_backend_begin(hypers)
!     Point at one descriptor's sparse set. The GPU branch's version of this
!     uploads it to the device instead; the driver calls the same name on both.
      use types, only: soap_turbo
      implicit none
      type(soap_turbo), intent(in), target :: hypers
      integer :: k

      alphas => hypers%alphas
      Qs => hypers%Qs
      zplan => null()
      do k = 1, n_zero_plans
         if (associated(zero_plans(k)%Qs_src, Qs)) then
            if (zero_plans(k)%n_soap == size(Qs, 1) .and. zero_plans(k)%n_sparse == size(Qs, 2)) then
               zplan => zero_plans(k)
               exit
            end if
         end if
      end do
      if (.not. associated(zplan) .and. n_zero_plans < max_zero_plans) then
         n_zero_plans = n_zero_plans + 1
         zplan => zero_plans(n_zero_plans)
         call build_zero_plan(Qs, zplan)
      end if
   end subroutine soap_backend_begin

   subroutine soap_backend_end()
      implicit none
      nullify (alphas)
      nullify (Qs)
      nullify (zplan)
   end subroutine soap_backend_end

   subroutine build_zero_plan(Qs_src, p)
!     Group the sparse points by their exactly zero components, which add
!     nothing to a kernel or to Qss. A group needs min_points points and a
!     quarter of its components zero; only the first max_patterns patterns count.
      implicit none
      real(dp), pointer, intent(in) :: Qs_src(:, :)
      type(zero_plan), intent(inout) :: p
      integer, parameter :: max_patterns = 32
      integer, parameter :: min_points = 64
      logical, allocatable :: zmask(:, :)
      integer, allocatable :: pat(:)
      integer :: npat(0:max_patterns)
      integer :: gid(0:max_patterns)
      integer :: rep(1:max_patterns)
      integer :: n_soap
      integer :: n_sparse
      integer :: nrep
      integer :: nz
      integer :: l
      integer :: r
      integer :: k
      integer :: c
      integer :: g
      integer :: ng
      integer :: nc

      n_soap = size(Qs_src, 1)
      n_sparse = size(Qs_src, 2)
      p%Qs_src => Qs_src
      p%n_soap = n_soap
      p%n_sparse = n_sparse
      p%n_groups = 0
      p%n0 = n_sparse

      allocate (zmask(1:n_soap, 1:max_patterns), pat(1:n_sparse))
      pat = 0
      nrep = 0
      do l = 1, n_sparse
         nz = count(Qs_src(:, l) == 0.d0)
         if (4*nz < n_soap .or. nz == n_soap) cycle
         do r = 1, nrep
            if (all((Qs_src(:, l) == 0.d0) .eqv. zmask(:, r))) exit
         end do
         if (r > nrep) then
            if (nrep == max_patterns) cycle
            nrep = nrep + 1
            zmask(:, nrep) = Qs_src(:, l) == 0.d0
         end if
         pat(l) = r
      end do

      npat = 0
      do l = 1, n_sparse
         npat(pat(l)) = npat(pat(l)) + 1
      end do
      gid = 0
      ng = 0
      do r = 1, nrep
         if (npat(r) >= min_points) then
            ng = ng + 1
            gid(r) = ng
            rep(ng) = r
         end if
      end do
      if (ng == 0) return

      p%n_groups = ng
      allocate (p%perm(1:n_sparse), p%col(1:n_sparse), p%g(1:ng))
      c = 0
      do l = 1, n_sparse
         if (gid(pat(l)) == 0) then
            c = c + 1
            p%perm(c) = l
         end if
      end do
      p%n0 = c
      do g = 1, ng
         p%g(g)%c0 = c + 1
         do l = 1, n_sparse
            if (gid(pat(l)) == g) then
               c = c + 1
               p%perm(c) = l
            end if
         end do
         p%g(g)%c1 = c
      end do
      do c = 1, n_sparse
         p%col(p%perm(c)) = c
      end do

      allocate (p%Qp(1:n_soap, 1:p%n0))
      do c = 1, p%n0
         p%Qp(:, c) = Qs_src(:, p%perm(c))
      end do
      do g = 1, ng
         associate (gr => p%g(g))
            nc = count(.not. zmask(:, rep(g)))
            gr%nc = nc
            allocate (gr%comp(1:nc), gr%Qg(1:nc, gr%c0:gr%c1))
            gr%comp = pack([(k, k=1, n_soap)],.not. zmask(:, rep(g)))
            gr%leading = all(gr%comp == [(k, k=1, nc)])
            do c = gr%c0, gr%c1
               gr%Qg(:, c) = Qs_src(gr%comp, p%perm(c))
            end do
         end associate
      end do
      deallocate (zmask, pat)
   end subroutine build_zero_plan

   subroutine int_pow_array(x, n, y)
!     x**n by libgcc's __powidf2 square-and-multiply, as gfortran forms it for
!     a runtime n, bit for bit, but with the element loops inside so they vectorise.
      implicit none
      real(dp), intent(in), contiguous :: x(:)
      integer, intent(in) :: n
      real(dp), intent(out), contiguous :: y(:)
      real(dp), allocatable :: t(:)
      integer :: m
      integer :: i
      integer :: ns

      ns = size(x)
      m = abs(n)
      if (iand(m, 1) == 1) then
         y(1:ns) = x(1:ns)
      else
         y(1:ns) = 1.d0
      end if
      if (m > 1) then
         allocate (t(1:ns))
         t(1:ns) = x(1:ns)
         do
            m = m/2
            if (m == 0) exit
            do i = 1, ns
               t(i) = t(i)*t(i)
            end do
            if (iand(m, 1) == 1) then
               do i = 1, ns
                  y(i) = y(i)*t(i)
               end do
            end if
         end do
         deallocate (t)
      end if
      if (n < 0) y(1:ns) = 1.d0/y(1:ns)
   end subroutine int_pow_array

   subroutine kernel_powers_rows(n_sites, n_sparse, n_der, i0, i1, zeta_int, kernels, alphas, &
                                 do_der, scale_der, energies, kernels_der, col, der_in_col)
!     soap_kernel_powers for rows i0..i1 and zeta_int <= 6, with int_pow_array's
!     products written out (x**5 = x*((x*x)*(x*x))): the same bits, one loop over
!     the rows per sparse point. s = 1 without scale_der; multiplying by it is exact.
!     col: sparse point l's kernels are in column col(l), its kernels_der too if der_in_col.
      implicit none
      integer, intent(in) :: n_sites
      integer, intent(in) :: n_sparse
      integer, intent(in) :: n_der
      integer, intent(in) :: i0
      integer, intent(in) :: i1
      integer, intent(in) :: zeta_int
      real(dp), intent(in) :: kernels(1:n_sites, 1:n_sparse)
      real(dp), intent(in) :: alphas(1:n_sparse)
      logical, intent(in) :: do_der
      logical, intent(in) :: scale_der
      real(dp), intent(inout) :: energies(1:n_sites)
      real(dp), intent(inout) :: kernels_der(1:n_der, 1:n_sparse)
      integer, intent(in), optional :: col(1:n_sparse)
      logical, intent(in), optional :: der_in_col
      real(dp) :: a
      real(dp) :: s
      real(dp) :: x
      real(dp) :: x2
      real(dp) :: x4
      integer :: i
      integer :: l
      integer :: kc
      integer :: dc
      logical :: dcol

      dcol = .false.
      if (present(der_in_col)) dcol = der_in_col
      energies(i0:i1) = 0.d0
      do l = 1, n_sparse
         kc = l
         if (present(col)) kc = col(l)
         dc = l
         if (dcol) dc = kc
         a = alphas(l)
         s = 1.d0
         if (scale_der) s = a
         select case (zeta_int)
         case (1)
            do i = i0, i1
               energies(i) = energies(i) + kernels(i, kc)*a
            end do
            if (do_der) then
               do i = i0, i1
                  kernels_der(i, dc) = s
               end do
            end if
         case (2)
            if (do_der) then
               do i = i0, i1
                  x = kernels(i, kc)
                  energies(i) = energies(i) + (x*x)*a
                  kernels_der(i, dc) = x*s
               end do
            else
               do i = i0, i1
                  x = kernels(i, kc)
                  energies(i) = energies(i) + (x*x)*a
               end do
            end if
         case (3)
            if (do_der) then
               do i = i0, i1
                  x = kernels(i, kc)
                  x2 = x*x
                  energies(i) = energies(i) + (x*x2)*a
                  kernels_der(i, dc) = x2*s
               end do
            else
               do i = i0, i1
                  x = kernels(i, kc)
                  energies(i) = energies(i) + (x*(x*x))*a
               end do
            end if
         case (4)
            if (do_der) then
               do i = i0, i1
                  x = kernels(i, kc)
                  x2 = x*x
                  energies(i) = energies(i) + (x2*x2)*a
                  kernels_der(i, dc) = (x*x2)*s
               end do
            else
               do i = i0, i1
                  x = kernels(i, kc)
                  x2 = x*x
                  energies(i) = energies(i) + (x2*x2)*a
               end do
            end if
         case (5)
            if (do_der) then
               do i = i0, i1
                  x = kernels(i, kc)
                  x2 = x*x
                  x4 = x2*x2
                  energies(i) = energies(i) + (x*x4)*a
                  kernels_der(i, dc) = x4*s
               end do
            else
               do i = i0, i1
                  x = kernels(i, kc)
                  x2 = x*x
                  energies(i) = energies(i) + (x*(x2*x2))*a
               end do
            end if
         case (6)
            if (do_der) then
               do i = i0, i1
                  x = kernels(i, kc)
                  x2 = x*x
                  x4 = x2*x2
                  energies(i) = energies(i) + (x2*x4)*a
                  kernels_der(i, dc) = (x*x4)*s
               end do
            else
               do i = i0, i1
                  x = kernels(i, kc)
                  x2 = x*x
                  energies(i) = energies(i) + (x2*(x2*x2))*a
               end do
            end if
         end select
      end do
   end subroutine kernel_powers_rows

   subroutine soap_kernel_powers(n_sites, n_sparse, zeta_int, kernels, alphas, do_der, &
                                 scale_der, energies, n_der, kernels_der, col, der_in_col)
!     energies(i) = sum_l kernels(i, l)**zeta_int*alphas(l) and, with do_der,
!     kernels_der = kernels**(zeta_int - 1) [*alphas with scale_der] in one pass:
!     the bits of int_pow_array and matmul. Threads split sites only.
!     col and der_in_col as in kernel_powers_rows: zeta_int <= 6 only.
      implicit none
      integer, intent(in) :: n_sites
      integer, intent(in) :: n_sparse
      integer, intent(in) :: zeta_int
      integer, intent(in) :: n_der
      real(dp), intent(in) :: kernels(1:n_sites, 1:n_sparse)
      real(dp), intent(in) :: alphas(1:n_sparse)
      logical, intent(in) :: do_der
      logical, intent(in) :: scale_der
      real(dp), intent(out) :: energies(1:n_sites)
      real(dp), intent(inout) :: kernels_der(1:n_der, 1:n_sparse)
      integer, intent(in), optional :: col(1:n_sparse)
      logical, intent(in), optional :: der_in_col
!     Rows per block: of the general powers, and of kernel_powers_rows.
      integer, parameter :: nb = 128
      integer, parameter :: nbw = 1024
      real(dp) :: t(1:nb)
      real(dp) :: ya(1:nb)
      real(dp) :: yb(1:nb)
      real(dp) :: e(1:nb)
      integer :: i0
      integer :: nc
      integer :: i
      integer :: l
      integer :: ma
      integer :: mb
      integer :: mb0

      if (zeta_int <= 6) then
         !$omp parallel do default(none) schedule(static) &
         !$omp shared(n_sites, n_sparse, n_der, zeta_int, kernels, alphas, do_der, scale_der, &
         !$omp energies, kernels_der, col, der_in_col) &
         !$omp private(i0)
         do i0 = 1, n_sites, nbw
            call kernel_powers_rows(n_sites, n_sparse, n_der, i0, min(i0 + nbw - 1, n_sites), &
                                    zeta_int, kernels, alphas, do_der, scale_der, energies, &
                                    kernels_der, col, der_in_col)
         end do
         !$omp end parallel do
         return
      end if
      if (do_der) then
         mb0 = zeta_int - 1
      else
         mb0 = 0
      end if
      !$omp parallel do default(none) schedule(static) &
      !$omp shared(n_sites, n_sparse, zeta_int, mb0, kernels, alphas, do_der, scale_der, &
      !$omp energies, kernels_der) &
      !$omp private(i0, nc, i, l, ma, mb, t, ya, yb, e)
      do i0 = 1, n_sites, nb
         nc = min(nb, n_sites - i0 + 1)
         e(1:nc) = 0.d0
         do l = 1, n_sparse
            ma = zeta_int
            mb = mb0
            do i = 1, nc
               t(i) = kernels(i0 + i - 1, l)
            end do
            if (iand(ma, 1) == 1) then
               ya(1:nc) = t(1:nc)
            else
               ya(1:nc) = 1.d0
            end if
            if (iand(mb, 1) == 1) then
               yb(1:nc) = t(1:nc)
            else
               yb(1:nc) = 1.d0
            end if
!           mb < ma, so ma runs out last.
            do
               ma = ma/2
               mb = mb/2
               if (ma == 0) exit
               do i = 1, nc
                  t(i) = t(i)*t(i)
               end do
               if (iand(ma, 1) == 1) then
                  do i = 1, nc
                     ya(i) = ya(i)*t(i)
                  end do
               end if
               if (iand(mb, 1) == 1) then
                  do i = 1, nc
                     yb(i) = yb(i)*t(i)
                  end do
               end if
            end do
            do i = 1, nc
               e(i) = e(i) + ya(i)*alphas(l)
            end do
            if (do_der) then
               if (scale_der) then
                  do i = 1, nc
                     kernels_der(i0 + i - 1, l) = yb(i)*alphas(l)
                  end do
               else
                  do i = 1, nc
                     kernels_der(i0 + i - 1, l) = yb(i)
                  end do
               end if
            end if
         end do
         energies(i0:i0 + nc - 1) = e(1:nc)
      end do
      !$omp end parallel do
   end subroutine soap_kernel_powers

   subroutine get_soap_energy_and_forces(soap, soap_der, delta, zeta0, e0, &
                                         n_neigh, neighbors_list, xyz, do_forces, do_timing, &
                                         energies, forces, virial, contract)
!   soap(1:n_soap, 1:n_sites)

      implicit none

      real(dp), intent(in) :: soap(:, :)
      real(dp), intent(in) :: soap_der(:, :, :)
      real(dp), intent(in) :: delta
      real(dp), intent(in) :: e0
      real(dp), intent(in) :: zeta0
      real(dp), intent(in) :: xyz(:, :)
      real(dp), intent(out) :: energies(:)
      real(dp), intent(out) :: forces(:, :)
      real(dp), intent(out) :: virial(1:3, 1:3)
      integer, intent(in) :: n_neigh(:)
      integer, intent(in) :: neighbors_list(:)
      logical, intent(in) :: do_forces
      logical, intent(in) :: do_timing
!     The pair forces from soap_contract, against the expansion get_soap kept,
!     instead of against soap_der, which is then not read.
      logical, intent(in), optional :: contract
      logical :: use_contract
      real(dp), pointer, contiguous :: kernels(:, :)
      real(dp), pointer, contiguous :: kernels_der(:, :)
      real(dp), pointer, contiguous :: Qss(:, :)
      real(dp), allocatable :: Qs_copy(:, :)
      real(dp), allocatable :: this_Qss(:)
      real(dp), allocatable :: kernels_copy(:, :)
      real(dp), allocatable :: pair_force(:, :)
      integer, allocatable :: l_first(:)
      real(dp) :: time1
      real(dp) :: time2
      real(dp) :: time3
      real(dp) :: energies_time
      real(dp) :: forces_time
      real(dp) :: zeta
      real(dp) :: this_force(1:3)
      integer :: n_sites
      integer :: n_sparse
      integer :: n_soap
      integer :: i
      integer :: j
      integer :: k
      integer :: l
      integer :: j2
      integer :: zeta_int
      integer :: n_sites0
      integer :: k1
      integer :: k2
      logical :: is_zeta_int = .false.
      logical :: fused
      logical :: split
      logical :: der_split
      integer :: g
      integer :: ng
      real(dp), allocatable :: Sg(:, :)
      real(dp), allocatable :: Qtmp(:, :)
      real(dp) :: no_der(1:1)
!    integer, allocatable :: neighbors_beg(:), neighbors_end(:)

      use_contract = .false.
      if (present(contract)) use_contract = contract

      if (dabs(zeta0 - dfloat(int(zeta0))) < 1.d-5) then
         is_zeta_int = .true.
         zeta_int = int(zeta0)
         zeta = dfloat(zeta_int)
      else
         zeta = zeta0
      end if

!   Energies
      if (do_timing) then
         call cpu_time(time1)
         time3 = time1
      end if
      n_sparse = size(alphas)
      n_soap = size(soap, 1)
      n_sites = size(soap, 2)
      n_sites0 = size(forces, 2)

!   Positive integer zeta: energies and kernels_der (scaled by alphas when the
!   force dgemm wants it) in one pass, without kernels_copy.
      fused = is_zeta_int .and. zeta_int >= 1
!   With a zero plan the kernels are in plan order, each group from its nonzero
!   components only (build_zero_plan).
      split = .false.
      if (fused .and. zeta_int <= 6 .and. associated(zplan)) then
         split = zplan%n_groups > 0 .and. associated(zplan%Qs_src, Qs)
      end if
      der_split = split .and. do_forces .and. n_sites < n_soap

!   No clearing before a dgemm with beta = 0: it writes every element.
      call grow_buffer(kernels_buf, n_sites*n_sparse)
      kernels(1:n_sites, 1:n_sparse) => kernels_buf(1:n_sites*n_sparse)
      if (n_sites > 0 .and. split) then
         if (zplan%n0 > 0) then
            call dgemm("t", "n", n_sites, zplan%n0, n_soap, 1.d0, soap, n_soap, zplan%Qp, n_soap, &
                       0.d0, kernels, n_sites)
         end if
         do g = 1, zplan%n_groups
            associate (gr => zplan%g(g))
               ng = gr%c1 - gr%c0 + 1
               if (gr%leading) then
                  call dgemm("t", "n", n_sites, ng, gr%nc, 1.d0, soap, n_soap, gr%Qg, gr%nc, 0.d0, &
                             kernels(:, gr%c0:gr%c1), n_sites)
               else
                  allocate (Sg(1:gr%nc, 1:n_sites))
                  Sg = soap(gr%comp, 1:n_sites)
                  call dgemm("t", "n", n_sites, ng, gr%nc, 1.d0, Sg, gr%nc, gr%Qg, gr%nc, 0.d0, &
                             kernels(:, gr%c0:gr%c1), n_sites)
                  deallocate (Sg)
               end if
            end associate
         end do
      else if (n_sites > 0) then
         call dgemm("t", "n", n_sites, n_sparse, n_soap, 1.d0, soap, n_soap, Qs, n_soap, 0.d0, &
                    kernels, n_sites)
      end if
      if (do_forces) then
         call grow_buffer(kernels_der_buf, n_sites*n_sparse)
         kernels_der(1:n_sites, 1:n_sparse) => kernels_der_buf(1:n_sites*n_sparse)
      end if
      if (split) then
         if (do_forces) then
            call soap_kernel_powers(n_sites, n_sparse, zeta_int, kernels, alphas, .true., &
                                    n_sites < n_soap, energies, n_sites, kernels_der, &
                                    zplan%col, der_split)
         else
            call soap_kernel_powers(n_sites, n_sparse, zeta_int, kernels, alphas, .false., &
                                    .false., energies, 0, no_der, zplan%col, .false.)
         end if
      else if (fused) then
         if (do_forces) then
            call soap_kernel_powers(n_sites, n_sparse, zeta_int, kernels, alphas, .true., &
                                    n_sites < n_soap, energies, n_sites, kernels_der)
         else
            call soap_kernel_powers(n_sites, n_sparse, zeta_int, kernels, alphas, .false., &
                                    .false., energies, 0, no_der)
         end if
      else if (is_zeta_int) then
!   We copy the kernels because it makes the matmul() operation (WHICH SHOULD BY THE WAY BE WRITTEN
!   USING LAPACK ROUTINES) a lot faster
         allocate (kernels_copy(1:n_sites, 1:n_sparse))
         !$omp parallel do default(none) schedule(static) shared(n_sparse, kernels, kernels_copy, zeta_int) private(l)
         do l = 1, n_sparse
            call int_pow_array(kernels(:, l), zeta_int, kernels_copy(:, l))
         end do
         !$omp end parallel do
         energies = matmul(kernels_copy, alphas)
         deallocate (kernels_copy)
      else
         allocate (kernels_copy(1:n_sites, 1:n_sparse))
         kernels_copy = kernels**zeta
         energies = matmul(kernels_copy, alphas)
         deallocate (kernels_copy)
      end if
      energies = delta**2*energies + e0
      if (do_timing) then
         call cpu_time(time2)
         energies_time = time2 - time1
      end if

!   Forces
      if (do_forces) then
         if (do_timing) then
            call cpu_time(time1)
         end if
         call grow_buffer(Qss_buf, n_sites*n_soap)
         Qss(1:n_sites, 1:n_soap) => Qss_buf(1:n_sites*n_soap)
         allocate (this_Qss(1:n_soap))

!        Each element is its own, so the sparse points run in parallel.
         if (.not. fused) then
            if (is_zeta_int) then
               !$omp parallel do default(none) schedule(static) shared(n_sparse, kernels, kernels_der, zeta_int) private(l)
               do l = 1, n_sparse
                  call int_pow_array(kernels(:, l), zeta_int - 1, kernels_der(:, l))
               end do
               !$omp end parallel do
            else
               kernels_der = kernels**(zeta - 1.d0)
            end if
         end if
!        alphas scale the smaller of kernels_der and Qs; Qs only through a copy.
         if (n_sites < n_soap) then
            if (.not. fused) then
               !$omp parallel do default(none) schedule(static) shared(n_sparse, kernels_der, alphas) private(l)
               do l = 1, n_sparse
                  kernels_der(:, l) = kernels_der(:, l)*alphas(l)
               end do
               !$omp end parallel do
            end if
            if (n_sites > 0 .and. der_split) then
!              kernels_der is in plan order: the full points against Qp, then
!              each group against its nonzero components, added into Qss.
               if (zplan%n0 > 0) then
                  call dgemm("n", "t", n_sites, n_soap, zplan%n0, -zeta*delta**2, kernels_der, &
                             n_sites, zplan%Qp, n_soap, 0.d0, Qss, n_sites)
               else
                  Qss = 0.d0
               end if
               do g = 1, zplan%n_groups
                  associate (gr => zplan%g(g))
                     ng = gr%c1 - gr%c0 + 1
                     if (gr%leading) then
                        call dgemm("n", "t", n_sites, gr%nc, ng, -zeta*delta**2, &
                                   kernels_der(:, gr%c0:gr%c1), n_sites, gr%Qg, gr%nc, 1.d0, &
                                   Qss, n_sites)
                     else
                        allocate (Qtmp(1:n_sites, 1:gr%nc))
                        call dgemm("n", "t", n_sites, gr%nc, ng, -zeta*delta**2, &
                                   kernels_der(:, gr%c0:gr%c1), n_sites, gr%Qg, gr%nc, 0.d0, &
                                   Qtmp, n_sites)
                        do k = 1, gr%nc
                           Qss(:, gr%comp(k)) = Qss(:, gr%comp(k)) + Qtmp(:, k)
                        end do
                        deallocate (Qtmp)
                     end if
                  end associate
               end do
            else if (n_sites > 0) then
               call dgemm("n", "t", n_sites, n_soap, n_sparse, -zeta*delta**2, kernels_der, n_sites, &
                          Qs, n_soap, 0.d0, Qss, n_sites)
            end if
         else
            allocate (Qs_copy(1:n_soap, 1:n_sparse))
            !$omp parallel do default(none) schedule(static) shared(n_sparse, Qs, Qs_copy, alphas) private(l)
            do l = 1, n_sparse
               Qs_copy(:, l) = Qs(:, l)*alphas(l)
            end do
            !$omp end parallel do
            if (n_sites > 0) then
               call dgemm("n", "t", n_sites, n_soap, n_sparse, -zeta*delta**2, kernels_der, n_sites, &
                          Qs_copy, n_soap, 0.d0, Qss, n_sites)
            end if
            deallocate (Qs_copy)
         end if

! EXPERIMENTAL CODE
!      call cpu_time(time1)
!      allocate( neighbors_beg(1:n_sites) )
!      allocate( neighbors_end(1:n_sites) )
!      l = 0
!      do i = 1, n_sites
!        neighbors_beg(i) = l + 1
!        do j = 1, n_neigh(i)
!          l = l + 1
!        end do
!        neighbors_end(i) = l
!      end do
! END EXPERIMENTAL CODE

         virial = 0.d0
         forces = 0.d0
!        The per-pair dot products are independent and are most of the cost;
!        the sums into forces and virial stay serial, in pair order, so the
!        result does not depend on the thread count.
         allocate (l_first(1:n_sites))
         allocate (pair_force(1:3, 1:sum(n_neigh(1:n_sites))))
         l = 0
         do i = 1, n_sites
            l_first(i) = l
            l = l + n_neigh(i)
         end do
         if (use_contract) then
            call soap_contract(soap, Qss, 1.d0, pair_force)
         else
            !$omp parallel do default(none) schedule(dynamic, 16) &
            !$omp shared(n_sites, n_neigh, l_first, Qss, n_soap, soap_der, pair_force) &
            !$omp private(i, j, k, l, this_Qss)
            do i = 1, n_sites
               this_Qss = Qss(i, 1:n_soap)
               l = l_first(i)
               do j = 1, n_neigh(i)
                  l = l + 1
                  do k = 1, 3
                     pair_force(k, l) = dot_product(this_Qss, soap_der(k, :, l))
                  end do
               end do
            end do
            !$omp end parallel do
         end if
         l = 0
         do i = 1, n_sites
            do j = 1, n_neigh(i)
               l = l + 1
               j2 = mod(neighbors_list(l) - 1, n_sites0) + 1
               do k = 1, 3
                  this_force(k) = pair_force(k, l)
                  forces(k, j2) = forces(k, j2) + this_force(k)
               end do
!         This is a many body potential, so there's no factor of 1/2 here
!          virial = virial + dot_product( this_force(1:3), xyz(1:3,l) )
               do k1 = 1, 3
                  do k2 = 1, 3
                     virial(k1, k2) = virial(k1, k2) + 0.5d0*(this_force(k1)*xyz(k2, l) + this_force(k2)*xyz(k1, l))
                  end do
               end do
            end do
         end do
         deallocate (l_first, pair_force)

! EXPERIMENTAL CODE
!      deallocate( neighbors_beg, neighbors_end )
!      call cpu_time(time2)
!      write(*,*) time2-time1
! END EXPERIMENTAL CODE

         if (do_timing) then
            call cpu_time(time2)
            forces_time = time2 - time1
         end if
      end if

!   Wrap it up
      nullify (kernels)
      if (do_forces) then
         nullify (kernels_der, Qss)
         deallocate (this_Qss)
      end if

      if (do_timing) then
         call cpu_time(time2)
         write (*, *) '                                       |'
         write (*, *) 'Prediction timings (SOAP):             |'
         write (*, *) '                                       |'
         write (*, '(A, F7.3, A)') '  *) Energy prediction: ', energies_time, ' seconds |'
         if (do_forces) then
            write (*, '(A, F7.3, A)') '  *) Forces prediction: ', forces_time, ' seconds |'
         end if
         write (*, '(A, F8.3, A)') '  *) Total prediction: ', time2 - time3, ' seconds |'
         write (*, *) '                                       |'
         write (*, *) '.......................................|'
      end if

   end subroutine

   subroutine get_soap_dipole(soap, soap_cart_der, delta, zeta0, n_neigh, do_timing, dipoles, energies)
!   Local dipoles from a dipole GAP.
!
!   The model is a GAP whose local "energy" E_i is a fictitious scalar, fitted so
!   that its derivative with respect to the central atom's OWN position is the
!   local dipole:
!
!       mu_i = dE_i/dr_i   and   mu = sum_i mu_i
!
!   This is the same quantity get_soap_energy_and_forces already contracts, with
!   two differences: the sign (mu is a gradient, not a force, so the prefactor is
!   +zeta*delta**2 rather than -zeta*delta**2), and the fact that only the SELF
!   pair of each site is wanted rather than the scatter over all its neighbors.
!   soap_turbo builds that self pair as -sum_{j/=1} of the neighbor terms, which
!   is exactly d(soap_i)/d(r_i), and the neighbor list puts it first for every
!   site (see build_neighbors_list).
!
!   E_i itself is returned too, because the kernel matrix it needs has already
!   been formed here. It is a fitting artefact with no physical meaning: it is
!   reported as energy_dipole and must never be added to the total energy, and
!   its gradient must never be added to the forces.
!
!   soap(1:n_soap, 1:n_sites), dipoles(1:3, 1:n_sites)

      implicit none

      real(dp), intent(in) :: soap(:, :)
      real(dp), intent(in) :: soap_cart_der(:, :, :)
      real(dp), intent(in) :: delta
      real(dp), intent(in) :: zeta0
      integer, intent(in) :: n_neigh(:)
      logical, intent(in) :: do_timing
      real(dp), intent(out) :: dipoles(:, :)
      real(dp), intent(out) :: energies(:)
      real(dp), allocatable :: kernels(:, :)
      real(dp), allocatable :: kernels_copy(:, :)
      real(dp), allocatable :: kernels_der(:, :)
      real(dp), allocatable :: Qss(:, :)
      real(dp), allocatable :: Qs_copy(:, :)
      real(dp) :: time1
      real(dp) :: time2
      real(dp) :: zeta
      integer :: n_sites
      integer :: n_sparse
      integer :: n_soap
      integer :: i
      integer :: k
      integer :: l
      integer :: zeta_int
      logical :: is_zeta_int = .false.

      if (do_timing) then
         call cpu_time(time1)
      end if

      if (dabs(zeta0 - dfloat(int(zeta0))) < 1.d-5) then
         is_zeta_int = .true.
         zeta_int = int(zeta0)
         zeta = dfloat(zeta_int)
      else
         zeta = zeta0
      end if

      n_sparse = size(alphas)
      n_soap = size(soap, 1)
      n_sites = size(soap, 2)

      dipoles = 0.d0
      energies = 0.d0
      if (n_sites == 0) then
         return
      end if

      allocate (kernels(1:n_sites, 1:n_sparse))
      kernels = 0.d0
      call dgemm("t", "n", n_sites, n_sparse, n_soap, 1.d0, soap, n_soap, Qs, n_soap, 0.d0, &
                 kernels, n_sites)

!   The fictitious energy, taken before the alphas are folded into kernels_der
!   below. No e0: a dipole model has no reference energy to speak of.
      allocate (kernels_copy(1:n_sites, 1:n_sparse))
      if (is_zeta_int) then
         kernels_copy = kernels**zeta_int
      else
         kernels_copy = kernels**zeta
      end if
      energies = delta**2*matmul(kernels_copy, alphas)
      deallocate (kernels_copy)

      allocate (kernels_der(1:n_sites, 1:n_sparse))
      allocate (Qss(1:n_sites, 1:n_soap))
      Qss = 0.d0
      allocate (Qs_copy(1:n_soap, 1:n_sparse))
      Qs_copy = Qs

      if (is_zeta_int) then
         kernels_der = kernels**(zeta_int - 1)
      else
         kernels_der = kernels**(zeta - 1.d0)
      end if
!   Fold the alphas into whichever of the two factors is cheaper, exactly as
!   get_soap_energy_and_forces does
      if (n_sites < n_soap) then
         do i = 1, n_sites
            kernels_der(i, :) = kernels_der(i, :)*alphas(:)
         end do
      else
         do i = 1, n_soap
            Qs_copy(i, :) = Qs(i, :)*alphas(:)
         end do
      end if

      call dgemm("n", "t", n_sites, n_soap, n_sparse, zeta*delta**2, kernels_der, n_sites, &
                 Qs_copy, n_soap, 0.d0, Qss, n_sites)

      l = 0
      do i = 1, n_sites
!       j = 1 is the central atom itself, so soap_cart_der(:,:,l) here is
!       d(soap_i)/d(r_i). The remaining n_neigh(i)-1 pairs are skipped.
         l = l + 1
         do k = 1, 3
            dipoles(k, i) = dot_product(Qss(i, 1:n_soap), soap_cart_der(k, :, l))
         end do
         l = l + n_neigh(i) - 1
      end do

      deallocate (kernels, kernels_der, Qs_copy, Qss)

      if (do_timing) then
         call cpu_time(time2)
         write (*, *) '                                       |'
         write (*, '(A, F7.3, A)') '  *) Dipole prediction: ', time2 - time1, ' seconds |'
         write (*, *) '.......................................|'
      end if

   end subroutine

   subroutine get_soap_dipole_weights(soap, soap_cart_der, delta, zeta0, n_neigh, w, V)
!   The model-side half of a dipole gradient.
!
!   mu_i = w_i . dq/dr_i with w_i = dE_i/dq, so
!
!     d mu_ia / d r_jb = sum_de (d2E_i/dq_d dq_e)(dq_d/dr_ia)(dq_e/dr_jb)   [A]
!                      + sum_d (dE_i/dq_d)(d2 q_d/dr_ia dr_jb)              [B]
!
!   This routine returns what both terms need. w is term B's weight vector, to
!   be handed to get_soap_central_hessian as its vecs argument. V is term A,
!   pre-contracted.
!
!   Term A is the one that has to be written carefully. For the dot_product
!   covariance,
!
!     d2E_i/dq_d dq_e = zeta(zeta-1) delta^2 sum_s alpha_s k_s^(zeta-2) q_sd q_se
!
!   so term A is sum_s beta_s (q_s . dq/dr_ia)(q_s . dq/dr_jb). Evaluated as
!   written that needs the sparse-space projection of EVERY pair's derivative,
!   which is n_sparse times the cost of the force contraction and is what makes
!   a naive dipole gradient unaffordable. But the first factor depends only on
!   the site, so folding the sparse sum into
!
!     V_a(i) = sum_s beta_s (q_s . dq/dr_ia) q_s
!
!   leaves term A = V_a . dq/dr_jb: three descriptor-space vectors per site,
!   built once, and 9*n_soap per pair afterwards -- the same order as the
!   forces, and linear in the number of pairs.
!
!   zeta = 1 has no term A at all (the kernel is linear in q); it returns V = 0
!   rather than going through k^(-1).
!
!   soap(1:n_soap, 1:n_sites), w(1:n_soap, 1:n_sites), V(1:n_soap, 1:3, 1:n_sites)

      implicit none

      real(dp), intent(in) :: soap(:, :)
      real(dp), intent(in) :: soap_cart_der(:, :, :)
      real(dp), intent(in) :: delta
      real(dp), intent(in) :: zeta0
      integer, intent(in) :: n_neigh(:)
      real(dp), intent(out) :: w(:, :)
      real(dp), intent(out) :: V(:, :, :)
      real(dp), allocatable :: kernels(:, :)
      real(dp) :: zeta
      real(dp) :: beta
      real(dp) :: gsa(1:3)
      integer :: n_sites
      integer :: n_sparse
      integer :: n_soap
      integer :: i
      integer :: s
      integer :: k
      integer :: a
      integer :: zeta_int
      logical :: is_zeta_int

      is_zeta_int = .false.
      if (dabs(zeta0 - dfloat(int(zeta0))) < 1.d-5) then
         is_zeta_int = .true.
         zeta_int = int(zeta0)
         zeta = dfloat(zeta_int)
      else
         zeta = zeta0
      end if

      n_sparse = size(alphas)
      n_soap = size(soap, 1)
      n_sites = size(soap, 2)

      w = 0.d0
      V = 0.d0
      if (n_sites == 0) then
         return
      end if

      allocate (kernels(1:n_sites, 1:n_sparse))
      kernels = 0.d0
      call dgemm("t", "n", n_sites, n_sparse, n_soap, 1.d0, soap, n_soap, Qs, n_soap, 0.d0, &
                 kernels, n_sites)

      do i = 1, n_sites
         do s = 1, n_sparse
            if (is_zeta_int) then
               beta = zeta*delta**2*alphas(s)*kernels(i, s)**(zeta_int - 1)
            else
               beta = zeta*delta**2*alphas(s)*kernels(i, s)**(zeta - 1.d0)
            end if
            w(1:n_soap, i) = w(1:n_soap, i) + beta*Qs(1:n_soap, s)
         end do
      end do

      if (dabs(zeta - 1.d0) < 1.d-10) then
         deallocate (kernels)
         return
      end if

!   V_a(i). j = 1 is the self pair, so soap_cart_der(:,:,k) there is dq/dr_i.
      k = 0
      do i = 1, n_sites
         k = k + 1
         do s = 1, n_sparse
            if (is_zeta_int) then
               beta = zeta*(zeta - 1.d0)*delta**2*alphas(s)*kernels(i, s)**(zeta_int - 2)
            else
               beta = zeta*(zeta - 1.d0)*delta**2*alphas(s)*kernels(i, s)**(zeta - 2.d0)
            end if
            do a = 1, 3
               gsa(a) = dot_product(Qs(1:n_soap, s), soap_cart_der(a, 1:n_soap, k))
            end do
            do a = 1, 3
               V(1:n_soap, a, i) = V(1:n_soap, a, i) + (beta*gsa(a))*Qs(1:n_soap, s)
            end do
         end do
         k = k + n_neigh(i) - 1
      end do

      deallocate (kernels)

   end subroutine

   subroutine assemble_soap_dipole_gradient(V, soap_cart_der, hess, n_neigh, dipole_der)
!   The two halves put together.
!
!     dipole_der(a, b, k2) = d mu_ia / d r_jb   for pair k2 = (site i, neighbour j)
!
!   with V from get_soap_dipole_weights and hess from get_soap_central_hessian
!   called with vecs = w from the same routine. For k2 the self pair the block
!   returned is d mu_ia / d r_ib, the central atom's own.
!
!   The caller's sequence is:
!
!       soap_hessian_enabled = .true.
!       call get_soap(..., soap, soap_cart_der)
!       call get_soap_dipole_weights(soap, soap_cart_der, delta, zeta, n_neigh, w, V)
!       call get_soap_central_hessian(..., soap, 1, w, hess)
!       call assemble_soap_dipole_gradient(V, soap_cart_der, hess, n_neigh, dipole_der)
!
!   and it needs soap_radial_legacy_filter = .false., because the radial second
!   derivatives do.
!
!   A rigid translation cannot change a dipole, so the blocks of one site sum to
!   zero for each (a,b). That holds term by term here, which makes it a cheap
!   check on the caller's pair indexing rather than on the physics.

      implicit none

      real(dp), intent(in) :: V(:, :, :)
      real(dp), intent(in) :: soap_cart_der(:, :, :)
      real(dp), intent(in) :: hess(:, :, :, :)
      integer, intent(in) :: n_neigh(:)
      real(dp), intent(out) :: dipole_der(:, :, :)
      integer :: n_sites
      integer :: n_soap
      integer :: i
      integer :: j
      integer :: k
      integer :: a
      integer :: b

      n_soap = size(V, 1)
      n_sites = size(V, 3)

      k = 0
      do i = 1, n_sites
         do j = 1, n_neigh(i)
            k = k + 1
            do b = 1, 3
               do a = 1, 3
                  dipole_der(a, b, k) = dot_product(V(1:n_soap, a, i), soap_cart_der(b, 1:n_soap, k)) &
                                        + hess(a, b, 1, k)
               end do
            end do
         end do
      end do

   end subroutine

   subroutine accumulate_dmu_dr(V, soap_cart_der, hess, n_neigh, neighbors_list, n_sites0, dmu_dr)
!   d(total dipole)/d(atom position), accumulated per atom.
!
!     dmu_dr(a, b, j) = d mu_a / d r_jb,     mu = sum_i mu_i
!
!   This is the form a MAD IR force wants. The per-pair blocks are never
!   stored: (3,3,n_atom_pairs) is 52 MB for 7000 atoms and grows with the
!   system, whereas the scatter target is 9*n_atoms -- half a megabyte at the
!   same size, and it does not care how many neighbours each atom has.
!
!   The force then costs one contraction with a single 3-vector,
!   f_jb = -sum_a lambda_a dmu_dr(a,b,j), which is why lambda does not have to
!   be known before the descriptor pass. Contracting it in earlier would make
!   the Hessian pass about three times cheaper, but it would force either a
!   second get_soap pass per step or a one-step-lagged lambda, and neither is
!   worth it against half a megabyte.
!
!   Accumulates rather than assigns, so several dipole descriptors, or several
!   batches of sites, can add into the same array. Zero it before the first
!   call.
!
!   V and hess come from get_soap_dipole_weights and get_soap_central_hessian.

      implicit none

      real(dp), intent(in) :: V(:, :, :)
      real(dp), intent(in) :: soap_cart_der(:, :, :)
      real(dp), intent(in) :: hess(:, :, :, :)
      integer, intent(in) :: n_neigh(:)
      integer, intent(in) :: neighbors_list(:)
      integer, intent(in) :: n_sites0
      real(dp), intent(inout) :: dmu_dr(:, :, :)
      integer :: n_sites
      integer :: n_soap
      integer :: i
      integer :: j
      integer :: k
      integer :: a
      integer :: b
      integer :: j2

      n_soap = size(V, 1)
      n_sites = size(V, 3)

      k = 0
      do i = 1, n_sites
         do j = 1, n_neigh(i)
            k = k + 1
!           the atom this pair points at, folded back into the primitive cell
            j2 = mod(neighbors_list(k) - 1, n_sites0) + 1
            do b = 1, 3
               do a = 1, 3
                  dmu_dr(a, b, j2) = dmu_dr(a, b, j2) &
                                     + dot_product(V(1:n_soap, a, i), soap_cart_der(b, 1:n_soap, k)) &
                                     + hess(a, b, 1, k)
               end do
            end do
         end do
      end do

   end subroutine

   subroutine accumulate_mu_weighted_force(wsite, V, soap_cart_der, hess, n_neigh, &
                                           neighbors_list, n_sites0, in_to_out_site, force)
!   The MAD IR force when the weight is already known: a per-site 3-vector
!   contracted against the local dipole gradient as the descriptor is walked.
!
!     force(b, j) += sum_i sum_a wsite(a, i) d mu_ia / d r_jb
!
!   This is what an EXTENDED-LAGRANGIAN bias wants (mad_ir_xl.f90, equation 3),
!   and it is a different shape of calculation from accumulate_dmu_dr's even
!   though it walks the same pairs. There, the weight lambda is a function of
!   the dipole of the current configuration, so it cannot exist until the
!   descriptor pass is over, and the pass has to leave behind the whole
!   (3,3,n_atoms) tensor for lambda to meet later. Here the weight is
!   w_i = sum_k g x_{k,i}, a dynamical variable carried in from the previous
!   step, so it is known BEFORE the pass and is contracted inside it. Nothing
!   of size 9*n_atoms is ever formed, and there is 3*n_atoms rather than
!   9*n_atoms to reduce across ranks.
!
!   It is also cheaper by about a factor of three in the term that dominates.
!   Contracting the weight into V first,
!
!     Vw(:, i) = sum_a wsite(a, i) V(:, a, i)
!
!   turns the three dot products of length n_soap that accumulate_dmu_dr does
!   per (pair, direction) into one. The Hessian term does not compress the same
!   way -- hess carries both indices -- but it is a 3x3 contraction rather than
!   an n_soap one.
!
!   THE WEIGHT IS INDEXED BY GLOBAL ATOM, THE DESCRIPTOR BY BATCH SITE. wsite
!   is (3, n_atoms) in the caller's numbering and in_to_out_site maps this
!   batch's local site index to it, exactly as the dipole accumulation above
!   does for local_dipoles0. Getting this wrong gives a force that is the right
!   size and attached to the wrong atoms.
!
!   Accumulates rather than assigns, so several dipole descriptors, or several
!   batches, add into the same array. force is the run's force array and is
!   already non-zero: this ADDS the bias to it.

      implicit none

      real(dp), intent(in) :: wsite(:, :)
      real(dp), intent(in) :: V(:, :, :)
      real(dp), intent(in) :: soap_cart_der(:, :, :)
      real(dp), intent(in) :: hess(:, :, :, :)
      integer, intent(in) :: n_neigh(:)
      integer, intent(in) :: neighbors_list(:)
      integer, intent(in) :: n_sites0
      integer, intent(in) :: in_to_out_site(:)
      real(dp), intent(inout) :: force(:, :)
      real(dp), allocatable :: Vw(:, :)
      real(dp) :: wi(1:3), acc
      integer :: n_sites, n_soap, i, i2, j, k, a, b, j2

      n_soap = size(V, 1)
      n_sites = size(V, 3)

      allocate (Vw(1:n_soap, 1:n_sites))
      do i = 1, n_sites
         i2 = in_to_out_site(i)
         Vw(1:n_soap, i) = wsite(1, i2)*V(1:n_soap, 1, i) &
                           + wsite(2, i2)*V(1:n_soap, 2, i) &
                           + wsite(3, i2)*V(1:n_soap, 3, i)
      end do

      k = 0
      do i = 1, n_sites
         i2 = in_to_out_site(i)
         wi(1:3) = wsite(1:3, i2)
         do j = 1, n_neigh(i)
            k = k + 1
!           the atom this pair points at, folded back into the primitive cell
            j2 = mod(neighbors_list(k) - 1, n_sites0) + 1
            j2 = in_to_out_site(j2)
            do b = 1, 3
               acc = dot_product(Vw(1:n_soap, i), soap_cart_der(b, 1:n_soap, k))
               do a = 1, 3
                  acc = acc + wi(a)*hess(a, b, 1, k)
               end do
               force(b, j2) = force(b, j2) + acc
            end do
         end do
      end do

      deallocate (Vw)

   end subroutine

#endif
   subroutine get_2b_energy_and_forces(rjs, xyz, alphas, cutoff, rcut, buffer, delta, sigma, e0, Qs, &
                                       n_neigh, do_forces, do_timing, species, neighbor_species, &
                                       species1, species2, species_types, energies, forces, virial)

      implicit none

      real(dp), intent(in) :: rjs(:)
      real(dp), intent(in) :: xyz(:, :)
      real(dp), intent(in) :: alphas(:)
      real(dp), intent(in) :: cutoff(:)
      real(dp), intent(in) :: delta
      real(dp), intent(in) :: sigma
      real(dp), intent(in) :: e0
      real(dp), intent(in) :: Qs(:)
      real(dp), intent(in) :: rcut
      real(dp), intent(in) :: buffer
      integer, intent(in) :: n_neigh(:)
      integer, intent(in) :: species(:)
      integer, intent(in) :: neighbor_species(:)
      character*8, intent(in) :: species_types(:)
      character*8, intent(in) :: species1
      character*8, intent(in) :: species2
      logical, intent(in) :: do_forces
      logical, intent(in) :: do_timing

      real(dp), intent(out) :: energies(:)
      real(dp), intent(out) :: forces(:, :)
      real(dp), intent(out) :: virial(1:3, 1:3)

      real(dp), pointer, contiguous :: gh(:, :)
      real(dp), target, save :: null_gh(1:2, 0:0) = 0.d0
      real(dp) :: tab_inv_h
      integer :: tab_n
      integer :: it
      logical :: use_tab

!     Pairs whose forces are held at once: 3 doubles each.
      integer, parameter :: block_pairs = 4096
      real(dp), allocatable :: pforce(:, :)
      real(dp), allocatable :: pref(:)
      real(dp) :: time1
      real(dp) :: time2
      real(dp) :: fcut
      real(dp) :: pi
      real(dp) :: dfcut
      real(dp) :: this_force(1:3)
      real(dp) :: e_site
      real(dp) :: inv_s2
      real(dp) :: r
      real(dp) :: fscal
      real(dp), allocatable :: rb(:)
      real(dp), allocatable :: gs(:)
      real(dp), allocatable :: hs(:)
      integer, allocatable :: kb(:)
      integer, allocatable :: k_first(:)
      integer :: n_sparse
      integer :: i
      integer :: j
      integer :: k
      integer :: n_sites
      integer :: n_atom_pairs
      integer :: sp1
      integer :: sp2
      integer :: n_sites0
      integer :: k1
      integer :: k2
      integer :: ib
      integer :: ie
      integer :: k0
      integer :: c
      integer :: m
      integer :: b
      real(dp) :: v
      logical, allocatable :: active(:)

      if (do_timing) then
         call cpu_time(time1)
      end if

      pi = dacos(-1.d0)

      n_sparse = size(alphas)
      n_sites = size(n_neigh)
      n_atom_pairs = size(rjs)
      n_sites0 = size(forces, 2)

!   Map species to index. A species of the potential that the input does not
!   list matches no atom: 0, which no species id equals, so the term adds
!   nothing. Left unset, it took whatever the stack held.
      sp1 = 0
      sp2 = 0
      do i = 1, size(species_types)
         if (species1 == species_types(i)) then
            sp1 = i
            exit
         end if
      end do
      do i = 1, size(species_types)
         if (species2 == species_types(i)) then
            sp2 = i
            exit
         end if
      end do

      allocate (k_first(1:n_sites))
      k = 0
      do i = 1, n_sites
         k_first(i) = k
         k = k + n_neigh(i)
      end do

!   A pair adds fcut*G to the energy and -2*xyz/r*(fcut*H/sigma**2 + dfcut*G)
!   to the force, G and H as in gap_2b_sums.
      allocate (pref(1:n_sparse))
      pref(1:n_sparse) = delta**2*alphas(1:n_sparse)*cutoff(1:n_sparse)
      inv_s2 = 1.d0/sigma**2

!   gh is shared in the parallel regions below, so it is associated even unused.
      use_tab = .false.
      gh => null_gh
      tab_n = 0
      tab_inv_h = 0.d0
      if (interpolation_tables_on) then
         call tab2b_get(rcut, delta, sigma, alphas, cutoff, Qs, it)
         use_tab = tab2b(it)%ok
         gh => tab2b(it)%gh
         tab_n = tab2b(it)%n
         tab_inv_h = tab2b(it)%inv_h
      end if

!   A site's pairs within the cutoff are summed together (gauss_sums_2b).
      m = max(1, maxval(n_neigh))
      allocate (rb(1:m), gs(1:m), hs(1:m), kb(1:m))

      energies = e0

!   Energy only. A site sums only its own pairs, so sites run in parallel.
!   The sums are kept in scalars: inside the parallel region energies is reached
!   through a pointer the compiler cannot prove unaliased, and summing into it
!   there stops the loop over s being vectorised, which changes the last digits.
      if (.not. do_forces) then
         !$omp parallel do default(none) schedule(dynamic, 64) &
         !$omp shared(n_sites, n_neigh, k_first, species, neighbor_species, sp1, sp2, rjs, rcut, buffer, pi, &
         !$omp        n_sparse, pref, inv_s2, Qs, energies, use_tab, tab_n, tab_inv_h, gh) &
         !$omp private(i, j, k, fcut, e_site, r, m, b, rb, gs, hs, kb)
         do i = 1, n_sites
            if (species(i) /= sp1 .and. species(i) /= sp2) then
               cycle
            end if
            m = 0
            k = k_first(i) + 1
            do j = 2, n_neigh(i)
               k = k + 1
               if ((species(i) == sp1 .and. neighbor_species(k) == sp2) .or. &
                   (species(i) == sp2 .and. neighbor_species(k) == sp1)) then
                  continue
               else
                  cycle
               end if
               if (rjs(k) < rcut) then
                  m = m + 1
                  kb(m) = k
                  rb(m) = rjs(k)
               end if
            end do
            if (m == 0) then
               cycle
            end if
            if (use_tab) then
               call gauss_sums_2b_tab(m, rb, tab_n, tab_inv_h, gh, gs, hs)
            else
               call gauss_sums_2b(n_sparse, m, rb, Qs, pref, inv_s2, gs, hs)
            end if
            e_site = energies(i)
            do b = 1, m
               r = rb(b)
               if (r < rcut - buffer) then
                  fcut = 1.d0
               else
                  fcut = (dcos(pi*(r - rcut + buffer)/buffer) + 1.d0)/2.d0
               end if
               e_site = e_site + fcut*gs(b)
            end do
            energies(i) = e_site
         end do
         !$omp end parallel do
      end if

!   Energies and forces. A pair adds to its own site only, so sites run in
!   parallel. The virial is one sum over every pair, and each of its nine
!   components is a running sum of its own: a block of sites at a time, each
!   pair's force is formed in parallel, then each component is summed by one
!   thread in pair order, with the same expression as the serial loop, so the
!   result does not depend on the thread count. With one thread the virial is
!   summed as the forces are formed.
      if (do_forces) then
         forces = 0.d0
         virial = 0.d0
         if (threads_in_use() == 1) then
            do i = 1, n_sites
               if (species(i) /= sp1 .and. species(i) /= sp2) then
                  cycle
               end if
               m = 0
               k = k_first(i) + 1
               do j = 2, n_neigh(i)
                  k = k + 1
                  if ((species(i) == sp1 .and. neighbor_species(k) == sp2) .or. &
                      (species(i) == sp2 .and. neighbor_species(k) == sp1)) then
                     continue
                  else
                     cycle
                  end if
                  if (rjs(k) < rcut) then
                     m = m + 1
                     kb(m) = k
                     rb(m) = rjs(k)
                  end if
               end do
               if (m == 0) then
                  cycle
               end if
               if (use_tab) then
                  call gauss_sums_2b_tab(m, rb, tab_n, tab_inv_h, gh, gs, hs)
               else
                  call gauss_sums_2b(n_sparse, m, rb, Qs, pref, inv_s2, gs, hs)
               end if
               e_site = energies(i)
               do b = 1, m
                  k = kb(b)
                  r = rb(b)
                  if (r < rcut - buffer) then
                     fcut = 1.d0
                     dfcut = 0.d0
                  else
                     fcut = (dcos(pi*(r - rcut + buffer)/buffer) + 1.d0)/2.d0
                     dfcut = pi/2.d0/buffer*dsin(pi*(r - rcut + buffer)/buffer)
                  end if
                  e_site = e_site + fcut*gs(b)
                  fscal = -2.d0*(inv_s2*fcut*hs(b) + dfcut*gs(b))/r
                  this_force(1:3) = fscal*xyz(1:3, k)
                  forces(1:3, i) = forces(1:3, i) + this_force(1:3)
                  do k1 = 1, 3
                     do k2 = 1, 3
                        virial(k1, k2) = virial(k1, k2) - 0.5d0*(this_force(k1)*xyz(k2, k) + this_force(k2)*xyz(k1, k))
                     end do
                  end do
               end do
               energies(i) = e_site
            end do
         else
            allocate (pforce(1:3, 1:max(block_pairs, maxval(n_neigh(1:n_sites)))))
            allocate (active(1:size(pforce, 2)))
            ib = 1
            do while (ib <= n_sites)
               ie = ib
               do while (ie < n_sites)
                  if (k_first(ie + 1) + n_neigh(ie + 1) - k_first(ib) > size(pforce, 2)) exit
                  ie = ie + 1
               end do
               k0 = k_first(ib)
               active(1:k_first(ie) + n_neigh(ie) - k0) = .false.
               !$omp parallel do default(none) schedule(dynamic, 16) &
               !$omp shared(ib, ie, k0, n_neigh, k_first, species, neighbor_species, sp1, sp2, rjs, xyz, rcut, buffer, &
               !$omp        pi, n_sparse, pref, inv_s2, Qs, forces, energies, pforce, active, use_tab, tab_n, tab_inv_h, gh) &
               !$omp private(i, j, k, fcut, dfcut, this_force, e_site, r, fscal, m, b, rb, gs, hs, kb)
               do i = ib, ie
                  if (species(i) /= sp1 .and. species(i) /= sp2) then
                     cycle
                  end if
                  m = 0
                  k = k_first(i) + 1
                  do j = 2, n_neigh(i)
                     k = k + 1
                     if ((species(i) == sp1 .and. neighbor_species(k) == sp2) .or. &
                         (species(i) == sp2 .and. neighbor_species(k) == sp1)) then
                        continue
                     else
                        cycle
                     end if
                     if (rjs(k) < rcut) then
                        m = m + 1
                        kb(m) = k
                        rb(m) = rjs(k)
                     end if
                  end do
                  if (m == 0) then
                     cycle
                  end if
                  if (use_tab) then
                     call gauss_sums_2b_tab(m, rb, tab_n, tab_inv_h, gh, gs, hs)
                  else
                     call gauss_sums_2b(n_sparse, m, rb, Qs, pref, inv_s2, gs, hs)
                  end if
                  e_site = energies(i)
                  do b = 1, m
                     k = kb(b)
                     r = rb(b)
                     active(k - k0) = .true.
                     if (r < rcut - buffer) then
                        fcut = 1.d0
                        dfcut = 0.d0
                     else
                        fcut = (dcos(pi*(r - rcut + buffer)/buffer) + 1.d0)/2.d0
                        dfcut = pi/2.d0/buffer*dsin(pi*(r - rcut + buffer)/buffer)
                     end if
                     e_site = e_site + fcut*gs(b)
                     fscal = -2.d0*(inv_s2*fcut*hs(b) + dfcut*gs(b))/r
                     this_force(1:3) = fscal*xyz(1:3, k)
                     forces(1:3, i) = forces(1:3, i) + this_force(1:3)
                     pforce(1:3, k - k0) = this_force(1:3)
                  end do
                  energies(i) = e_site
               end do
               !$omp end parallel do
               !$omp parallel do default(none) schedule(static, 1) &
               !$omp shared(ib, ie, k0, n_neigh, k_first, pforce, active, xyz, virial) &
               !$omp private(c, k1, k2, j, k, v)
               do c = 1, 9
                  k1 = (c - 1)/3 + 1
                  k2 = c - 3*(k1 - 1)
                  v = virial(k1, k2)
                  do j = 1, k_first(ie) + n_neigh(ie) - k0
                     if (.not. active(j)) then
                        cycle
                     end if
                     k = k0 + j
                     v = v - 0.5d0*(pforce(k1, j)*xyz(k2, k) + pforce(k2, j)*xyz(k1, k))
                  end do
                  virial(k1, k2) = v
               end do
               !$omp end parallel do
               ib = ie + 1
            end do
            deallocate (pforce, active)
         end if
!     Half contribution to the virial for pair potentials
         virial = 0.5d0*virial
      end if
      deallocate (k_first, pref, rb, gs, hs, kb)

      if (do_timing) then
         call cpu_time(time2)
         write (*, *) '                                       |'
         write (*, *) 'Prediction timings (2b):               |'
         write (*, *) '                                       |'
         write (*, '(A, F8.3, A)') '  *) Total prediction: ', time2 - time1, ' seconds |'
         write (*, *) '                                       |'
         write (*, *) '.......................................|'
      end if

   end subroutine

   pure subroutine pol_sums_3b(n, m, q1, q2, q3, Qs, pref, is2, s0, g1, g2, g3)
!     The pol kernel sums of site_triplets for m triplets, vectorised over the
!     triplets so each sums in s order. Past the support 1 - r is clamped to 0:
!     the sums start at +0, so adding those terms changes nothing.
      implicit none
      integer, intent(in) :: n
      integer, intent(in) :: m
      real(dp), intent(in) :: q1(m)
      real(dp), intent(in) :: q2(m)
      real(dp), intent(in) :: q3(m)
      real(dp), intent(in) :: Qs(:, :)
      real(dp), intent(in) :: pref(n)
      real(dp), intent(in) :: is2(3)
      real(dp), intent(out) :: s0(m)
      real(dp), intent(out) :: g1(m)
      real(dp), intent(out) :: g2(m)
      real(dp), intent(out) :: g3(m)

      real(dp) :: qs1
      real(dp) :: qs2
      real(dp) :: qs3
      real(dp) :: is21
      real(dp) :: is22
      real(dp) :: is23
      real(dp) :: pr
      real(dp) :: pr20
      real(dp) :: x1
      real(dp) :: x2
      real(dp) :: x3
      real(dp) :: d1
      real(dp) :: d2
      real(dp) :: d3
      real(dp) :: rr
      real(dp) :: omr
      real(dp) :: o3
      real(dp) :: kd
      integer :: s
      integer :: b

      s0(1:m) = 0.d0
      g1(1:m) = 0.d0
      g2(1:m) = 0.d0
      g3(1:m) = 0.d0
      is21 = is2(1)
      is22 = is2(2)
      is23 = is2(3)
      do s = 1, n
         qs1 = Qs(s, 1)
         qs2 = Qs(s, 2)
         qs3 = Qs(s, 3)
         pr = pref(s)
         pr20 = -20.d0*pr
         !$omp simd private(x1, x2, x3, d1, d2, d3, rr, omr, o3, kd)
         do b = 1, m
            x1 = q1(b) - qs1
            x2 = q2(b) - qs2
            x3 = q3(b) - qs3
            d1 = x1*is21
            d2 = x2*is22
            d3 = x3*is23
            rr = dsqrt(x1*d1 + x2*d2 + x3*d3)
            omr = max(1.d0 - rr, 0.d0)
            o3 = omr*omr*omr
            s0(b) = s0(b) + pr*(o3*omr*(4.d0*rr + 1.d0))
            kd = pr20*o3
            g1(b) = g1(b) + kd*d1
            g2(b) = g2(b) + kd*d2
            g3(b) = g3(b) + kd*d3
         end do
      end do
   end subroutine pol_sums_3b

   subroutine get_core_pot_energy_and_forces(rjs, xyz, x, V, yp1, ypn, dVdx2, n_neigh, do_forces, do_timing, species, &
                                             neighbor_species, species1, species2, species_types, energies, forces, &
                                             virial)

      implicit none

      real(dp), intent(in) :: rjs(:)
      real(dp), intent(in) :: xyz(:, :)
      real(dp), intent(in) :: x(:)
      real(dp), intent(in) :: V(:)
      real(dp), intent(in) :: yp1
      real(dp), intent(in) :: ypn
      real(dp), intent(in) :: dVdx2(:)
      integer, intent(in) :: n_neigh(:)
      integer, intent(in) :: species(:)
      integer, intent(in) :: neighbor_species(:)
      character*8, intent(in) :: species_types(:)
      character*8, intent(in) :: species1
      character*8, intent(in) :: species2
      logical, intent(in) :: do_forces
      logical, intent(in) :: do_timing

      real(dp), intent(out) :: energies(:)
      real(dp), intent(out) :: forces(:, :)
      real(dp), intent(out) :: virial(1:3, 1:3)

!   There are two ways of doing the core_pot interpolation; most efficient probably depends on
!   whether a small subset or big subset of the total number of atom pairs has a core potential
!   term associated to it. The current implementation is fast going over pairs, but slow computing
!   the splines. This will give the best performance for systems with many atom types
      real(dp) :: V_int(1:1)
      real(dp) :: dV_int(1:1)
      real(dp) :: this_force(1:3)
!    real(dp), allocatable :: V_int(:), dV_int(:)
      real(dp) :: time1
      real(dp) :: time2
      real(dp) :: rcut
      integer :: n_sparse
      integer :: i
      integer :: j
      integer :: k
      integer :: n_sites
      integer :: n_atom_pairs
      integer :: s
      integer :: sp1
      integer :: sp2
      integer :: n_sites0
      integer :: k1
      integer :: k2

      if (do_timing) then
         call cpu_time(time1)
      end if

      n_sparse = size(x)
      n_sites = size(n_neigh)
      n_atom_pairs = size(rjs)
      n_sites0 = size(forces, 2)

      rcut = maxval(x)

!   Whether we do arrays or not depends on use case. Maybe we can improve the code in the future
!   to make some choices leading to faster execution (i.e., figure out when it pays off to use
!   arrays, or use masks and index assignments to avoid unecessary computations with arrays)
!    allocate( V_int(1:n_atom_pairs) )
!    if( do_forces )then
!      allocate( dV_int(1:n_atom_pairs) )
!    end if

!   Map species to index. A species of the potential that the input does not
!   list matches no atom: 0, which no species id equals, so the term adds
!   nothing. Left unset, it took whatever the stack held.
      sp1 = 0
      sp2 = 0
      do i = 1, size(species_types)
         if (species1 == species_types(i)) then
            sp1 = i
            exit
         end if
      end do
      do i = 1, size(species_types)
         if (species2 == species_types(i)) then
            sp2 = i
            exit
         end if
      end do

!   Energy calculation
      energies = 0.d0
      k = 0
      do i = 1, n_sites
         if (species(i) /= sp1 .and. species(i) /= sp2) then
            k = k + n_neigh(i)
            cycle
         end if
         k = k + 1
         do j = 2, n_neigh(i)
            k = k + 1
            if ((species(i) == sp1 .and. neighbor_species(k) == sp2) .or. &
                (species(i) == sp2 .and. neighbor_species(k) == sp1)) then
               continue
            else
               cycle
            end if
            if (rjs(k) < rcut) then
               V_int = spline(x, V, dVdx2, yp1, ypn, rjs(k:k), rcut)
               energies(i) = energies(i) + 0.5d0*V_int(1)
            end if
         end do
      end do

!   Force calculation
      if (do_forces) then
         forces = 0.d0
         virial = 0.d0
         k = 0
         do i = 1, n_sites
            if (species(i) /= sp1 .and. species(i) /= sp2) then
               k = k + n_neigh(i)
               cycle
            end if
            k = k + 1
            do j = 2, n_neigh(i)
               k = k + 1
               if ((species(i) == sp1 .and. neighbor_species(k) == sp2) .or. &
                   (species(i) == sp2 .and. neighbor_species(k) == sp1)) then
                  continue
               else
                  cycle
               end if
               if (rjs(k) < rcut) then
                  dV_int = spline_der(x, V, dVdx2, yp1, ypn, rjs(k:k), rcut)
                  this_force(1:3) = dV_int(1)*xyz(1:3, k)/rjs(k)
                  forces(1:3, i) = forces(1:3, i) + this_force(1:3)
                  do k1 = 1, 3
                     do k2 = 1, 3
                        virial(k1, k2) = virial(k1, k2) - 0.5d0*(this_force(k1)*xyz(k2, k) + this_force(k2)*xyz(k1, k))
                     end do
                  end do
               end if
            end do
         end do
!     Half contribution to the virial for pair potentials
         virial = 0.5d0*virial
      end if

      if (do_timing) then
         call cpu_time(time2)
         write (*, *) '                                       |'
         write (*, *) 'Prediction timings (core_pot):         |'
         write (*, *) '                                       |'
         write (*, '(A, F8.3, A)') '  *) Total prediction: ', time2 - time1, ' seconds |'
         write (*, *) '                                       |'
         write (*, *) '.......................................|'
      end if

   end subroutine

#ifdef _GPU
   subroutine setup_3b_gpu(kernel_type, species_center, species1, species2, species_types, c_name, sp0, sp1, sp2)
      implicit none
      character(kind=c_char, len=4) :: c_name
      character*3, intent(in) :: kernel_type
      character*8, intent(in) :: species_center
      character*8, intent(in) :: species1
      character*8, intent(in) :: species2
      character*8, intent(in) :: species_types(:)
      integer, intent(out) :: sp0
      integer, intent(out) :: sp1
      integer, intent(out) :: sp2
      integer :: i

      c_name = trim(kernel_type)//c_null_char
!   Map species to index; 0 for a species the input does not list, as in 2b.
      sp0 = 0
      sp1 = 0
      sp2 = 0
      do i = 1, size(species_types)
         if (species_center == species_types(i)) then
            sp0 = i
            exit
         end if
      end do
      do i = 1, size(species_types)
         if (species1 == species_types(i)) then
            sp1 = i
            exit
         end if
      end do
      do i = 1, size(species_types)
         if (species2 == species_types(i)) then
            sp2 = i
            exit
         end if
      end do

   end subroutine
#endif

   subroutine get_3b_energy_and_forces(rjs, xyz, alphas, cutoff, rcut, buffer, delta, sigma, e0, Qs, &
                                       n_neigh, neighbors_list, do_forces, do_timing, kernel_type, &
                                       species, neighbor_species, species_center, species1, species2, &
                                       species_types, energies, forces, virial)

      implicit none

      real(dp), intent(in) :: rjs(:)
      real(dp), intent(in) :: xyz(:, :)
      real(dp), intent(in) :: alphas(:)
      real(dp), intent(in) :: cutoff(:)
      real(dp), intent(in) :: rcut
      real(dp), intent(in) :: buffer
      real(dp), intent(in) :: delta
      real(dp), intent(in) :: sigma(:)
      real(dp), intent(in) :: e0
      real(dp), intent(in) :: Qs(:, :)
      integer, intent(in) :: n_neigh(:)
      integer, intent(in) :: neighbors_list(:)
      integer, intent(in) :: species(:)
      integer, intent(in) :: neighbor_species(:)
      logical, intent(in) :: do_timing
      logical, intent(in) :: do_forces
      character*3, intent(in) :: kernel_type
      character*8, intent(in) :: species_center
      character*8, intent(in) :: species1
      character*8, intent(in) :: species2
      character*8, intent(in) :: species_types(:)

      real(dp), intent(out) :: energies(:)
      real(dp), intent(out) :: forces(:, :)
      real(dp), intent(out) :: virial(1:3, 1:3)

!     Triplets whose forces and virial terms are held at once.
      integer, parameter :: block_triplets = 32768
!     Triplets per call of pol_sums_3b.
      integer, parameter :: chunk_3b = 64
      real(dp), allocatable :: pref(:)
      real(dp) :: s2(1:3)
      real(dp) :: is2(1:3)
!     Per triplet: the forces on its three atoms, and the two virial sums.
      real(dp), allocatable :: tforce(:, :, :)
      real(dp), allocatable :: tvir(:, :, :)
!     With the pol kernel, per triplet: its descriptor and its kernel sums.
      real(dp), allocatable :: tq1(:)
      real(dp), allocatable :: tq2(:)
      real(dp), allocatable :: tq3(:)
      real(dp), allocatable :: ts0(:)
      real(dp), allocatable :: tg1(:)
      real(dp), allocatable :: tg2(:)
      real(dp), allocatable :: tg3(:)
      real(dp) :: time1
      real(dp) :: time2
      real(dp) :: pi
      integer, allocatable :: tatom(:, :)
      integer, allocatable :: k_first(:)
      integer, allocatable :: near_k(:)
      integer, allocatable :: near_n(:)
      integer, allocatable :: n_trip(:)
      integer, allocatable :: t_first(:)
      integer :: n_sparse
      integer :: i
      integer :: k
      integer :: t
      integer :: n_sites
      integer :: n_atom_pairs
      integer :: sp0
      integer :: sp1
      integer :: sp2
      integer :: n_sites0
      integer :: k1
      integer :: k4
      integer :: ib
      integer :: ie
      integer :: nt
      integer :: tb
      integer :: te
      logical :: batch_pol

      if (do_timing) then
         call cpu_time(time1)
      end if

      pi = dacos(-1.d0)

      n_sparse = size(alphas)
      n_sites = size(n_neigh)
      n_atom_pairs = size(rjs)
      n_sites0 = size(forces, 2)

!   Map species to index; 0 for a species the input does not list, as in 2b.
      sp0 = 0
      sp1 = 0
      sp2 = 0
      do i = 1, size(species_types)
         if (species_center == species_types(i)) then
            sp0 = i
            exit
         end if
      end do
      do i = 1, size(species_types)
         if (species1 == species_types(i)) then
            sp1 = i
            exit
         end if
      end do
      do i = 1, size(species_types)
         if (species2 == species_types(i)) then
            sp2 = i
            exit
         end if
      end do

      allocate (pref(1:n_sparse))
      pref(1:n_sparse) = 2.d0*delta**2*alphas(1:n_sparse)*cutoff(1:n_sparse)
      s2(1:3) = sigma(1:3)**2
      is2(1:3) = 1.d0/s2(1:3)

      allocate (k_first(1:n_sites))
      k = 0
      do i = 1, n_sites
         k_first(i) = k
         k = k + n_neigh(i)
      end do
!   Site i's in-range neighbours in near_k(k_first(i)+1:): threads write disjoint parts.
      allocate (near_k(1:n_atom_pairs))
      allocate (near_n(1:n_sites))

!   A site's energy is its own, so sites run in parallel. The forces of a
!   triplet land on three atoms, and the virial is one sum over all of them:
!   a block of sites at a time, each triplet's terms are formed in parallel
!   into its own slot and then added serially in triplet order, so the result
!   does not depend on the thread count.
      energies = e0
      if (.not. do_forces) then
         !$omp parallel do default(none) schedule(dynamic, 64) shared(n_sites) private(i, t)
         do i = 1, n_sites
            t = 0
            call near_neighbors(i)
            call site_triplets(i, t, 0)
         end do
         !$omp end parallel do
      else
         forces = 0.d0
         virial = 0.d0
         allocate (n_trip(1:n_sites))
         allocate (t_first(1:n_sites))
         !$omp parallel do default(none) schedule(dynamic, 64) shared(n_sites, n_trip) private(i)
         do i = 1, n_sites
            call near_neighbors(i)
            n_trip(i) = count_triplets(i)
         end do
         !$omp end parallel do
         t = max(block_triplets, maxval(n_trip(1:n_sites)))
         allocate (tforce(1:3, 1:3, 1:t))
         allocate (tvir(1:9, 1:2, 1:t))
         allocate (tatom(1:3, 1:t))
!     pol kernel: site_triplets stores each triplet's descriptor (phase 1),
!     pol_sums_3b sums over the sparse points, site_triplets reads them (phase 2).
         batch_pol = kernel_type == "pol"
         if (batch_pol) then
            allocate (tq1(1:t), tq2(1:t), tq3(1:t), ts0(1:t), tg1(1:t), tg2(1:t), tg3(1:t))
         end if
         ib = 1
         do while (ib <= n_sites)
            ie = ib
            t = n_trip(ib)
            do while (ie < n_sites)
               if (t + n_trip(ie + 1) > size(tatom, 2)) exit
               ie = ie + 1
               t = t + n_trip(ie)
            end do
            t = 0
            do i = ib, ie
               t_first(i) = t
               t = t + n_trip(i)
            end do
            nt = t_first(ie) + n_trip(ie)
            if (batch_pol) then
               !$omp parallel do default(none) schedule(dynamic, 16) shared(ib, ie, t_first) private(i, t)
               do i = ib, ie
                  t = t_first(i)
                  call site_triplets(i, t, 1)
               end do
               !$omp end parallel do
               !$omp parallel do default(none) schedule(static) &
               !$omp shared(nt, n_sparse, Qs, pref, is2, tq1, tq2, tq3, ts0, tg1, tg2, tg3) private(tb, te)
               do tb = 1, nt, chunk_3b
                  te = min(tb + chunk_3b - 1, nt)
                  call pol_sums_3b(n_sparse, te - tb + 1, tq1(tb:te), tq2(tb:te), tq3(tb:te), Qs, pref, is2, &
                                   ts0(tb:te), tg1(tb:te), tg2(tb:te), tg3(tb:te))
               end do
               !$omp end parallel do
            end if
            !$omp parallel do default(none) schedule(dynamic, 16) shared(ib, ie, t_first, batch_pol) private(i, t)
            do i = ib, ie
               t = t_first(i)
               if (batch_pol) then
                  call site_triplets(i, t, 2)
               else
                  call site_triplets(i, t, 0)
               end if
            end do
            !$omp end parallel do
            do t = 1, nt
               forces(1:3, tatom(1, t)) = forces(1:3, tatom(1, t)) + tforce(1:3, 1, t)
               forces(1:3, tatom(2, t)) = forces(1:3, tatom(2, t)) + tforce(1:3, 2, t)
               forces(1:3, tatom(3, t)) = forces(1:3, tatom(3, t)) + tforce(1:3, 3, t)
!               force1 acting on i3 does not contribute to the virial
               do k1 = 1, 3
                  do k4 = 1, 3
                     virial(k1, k4) = virial(k1, k4) + 0.5d0*tvir(k4 + 3*(k1 - 1), 1, t)
                     virial(k1, k4) = virial(k1, k4) + 0.5d0*tvir(k4 + 3*(k1 - 1), 2, t)
                  end do
               end do
            end do
            ib = ie + 1
         end do
         deallocate (n_trip, t_first, tforce, tvir, tatom)
         if (batch_pol) then
            deallocate (tq1, tq2, tq3, ts0, tg1, tg2, tg3)
         end if
      end if

      deallocate (pref, k_first, near_k, near_n)

      if (do_timing) then
         call cpu_time(time2)
         write (*, *) '                                       |'
         write (*, *) 'Prediction timings (3b):               |'
         write (*, *) '                                       |'
         write (*, '(A, F8.3, A)') '  *) Total prediction: ', time2 - time1, ' seconds |'
         write (*, *) '                                       |'
         write (*, *) '.......................................|'
      end if

   contains

!     Site i's neighbours of species sp1 or sp2 inside rcut, in list order: the
!     only ones a triplet can have.
      subroutine near_neighbors(i)
         integer, intent(in) :: i
         integer :: k
         integer :: nn

         nn = 0
         if (species(i) == sp0) then
            do k = k_first(i) + 2, k_first(i) + n_neigh(i)
               if (rjs(k) < rcut .and. (neighbor_species(k) == sp1 .or. neighbor_species(k) == sp2)) then
                  nn = nn + 1
                  near_k(k_first(i) + nn) = k
               end if
            end do
         end if
         near_n(i) = nn
      end subroutine near_neighbors

!     The triplets site_triplets gives forces to, counted the same way.
      integer function count_triplets(i)
         integer, intent(in) :: i
         integer :: a
         integer :: b
         integer :: k
         integer :: k2

         count_triplets = 0
         if (species(i) /= sp0) then
            return
         end if
         if (kernel_type /= "exp" .and. kernel_type /= "pol") then
            return
         end if
         do a = 1, near_n(i)
            k = near_k(k_first(i) + a)
            do b = a + 1, near_n(i)
               k2 = near_k(k_first(i) + b)
               if ((neighbor_species(k) == sp1 .and. neighbor_species(k2) == sp2) .or. &
                   (neighbor_species(k) == sp2 .and. neighbor_species(k2) == sp1)) then
                  count_triplets = count_triplets + 1
               end if
            end do
         end do
      end function count_triplets

!     Site i's triplets: its energy, and with forces each triplet's terms in
!     slots t+1, t+2, ... The scratch arrays are local, so threads share none.
!     phase 0 sums over the sparse points here, 1 stores descriptors only, 2
!     reads pol_sums_3b's sums.
      subroutine site_triplets(i, t, phase)
         integer, intent(in) :: i
         integer, intent(inout) :: t
         integer, intent(in) :: phase
         real(dp) :: fcut
         real(dp) :: r12
         real(dp) :: r13
         real(dp) :: r23
         real(dp) :: xyz12(1:3)
         real(dp) :: xyz13(1:3)
         real(dp) :: xyz23(1:3)
         real(dp) :: q(1:3)
         real(dp) :: fcut12
         real(dp) :: fcut13
         real(dp) :: dfcut12(1:3)
         real(dp) :: dfcut13(1:3)
         real(dp) :: force1(1:3)
         real(dp) :: force2(1:3)
         real(dp) :: force3(1:3)
         real(dp) :: dfcut(1:3)
         real(dp) :: xyz12_red(1:3)
         real(dp) :: xyz13_red(1:3)
         real(dp) :: xyz23_red(1:3)
         real(dp) :: d1
         real(dp) :: d2
         real(dp) :: d3
         real(dp) :: x1
         real(dp) :: x2
         real(dp) :: x3
         real(dp) :: o3
         real(dp) :: rr
         real(dp) :: omr
         real(dp) :: kd
         real(dp) :: w
         real(dp) :: s0
         real(dp) :: g1
         real(dp) :: g2
         real(dp) :: g3
         real(dp) :: c
         integer :: a
         integer :: b
         integer :: k
         integer :: k2
         integer :: i3
         integer :: j3
         integer :: k3
         integer :: l
         integer :: s

         if (species(i) /= sp0) then
            return
         end if
         k = k_first(i) + 1
         i3 = mod(neighbors_list(k) - 1, n_sites0) + 1
         do a = 1, near_n(i)
            k = near_k(k_first(i) + a)
            r12 = rjs(k)
            j3 = mod(neighbors_list(k) - 1, n_sites0) + 1
            xyz12 = xyz(1:3, k)
            xyz12_red = xyz12/r12
            do b = a + 1, near_n(i)
               k2 = near_k(k_first(i) + b)
               r13 = rjs(k2)
               if ((neighbor_species(k) == sp1 .and. neighbor_species(k2) == sp2) .or. &
                   (neighbor_species(k) == sp2 .and. neighbor_species(k2) == sp1)) then
                  continue
               else
                  cycle
               end if
               xyz13 = xyz(1:3, k2)
               xyz23 = xyz13 - xyz12
               r23 = dsqrt(sum(xyz23**2))
               if (r12 < rcut .and. r13 < rcut) then
!           The same slots, in the same order, as store_triplet fills in phase 2.
                  if (phase == 1) then
                     t = t + 1
                     tq1(t) = r12 + r13
                     tq2(t) = (r12 - r13)**2
                     tq3(t) = r23
                     cycle
                  end if
                  k3 = mod(neighbors_list(k2) - 1, n_sites0) + 1
                  xyz13_red = xyz13/r13
                  xyz23_red = xyz23/r23
                  if (r12 < rcut - buffer) then
                     fcut12 = 1.d0
                     dfcut12(1:3) = 0.d0
                  else
                     fcut12 = (dcos(pi*(r12 - rcut + buffer)/buffer) + 1.d0)/2.d0
                     dfcut12(1:3) = dsin(pi*(r12 - rcut + buffer)/buffer)/2.d0*pi/buffer*xyz12_red(1:3)
                  end if
                  if (r13 < rcut - buffer) then
                     fcut13 = 1.d0
                     dfcut13(1:3) = 0.d0
                  else
                     fcut13 = (dcos(pi*(r13 - rcut + buffer)/buffer) + 1.d0)/2.d0
                     dfcut13(1:3) = dsin(pi*(r13 - rcut + buffer)/buffer)/2.d0*pi/buffer*xyz13_red(1:3)
                  end if
                  fcut = fcut12*fcut13
                  dfcut(1:3) = fcut12*dfcut13(1:3) + fcut13*dfcut12(1:3)
!           This builds the actual descriptor
                  q = [r12 + r13, (r12 - r13)**2, r23]
!           The forces are linear in the kernel sum s0 and the sums g_a of the
!           kernel derivative times dr/dq_a; pol is cov_pp for d = 3, q = 1.
                  if (kernel_type == "exp" .or. kernel_type == "pol") then
                     s0 = 0.d0
                     g1 = 0.d0
                     g2 = 0.d0
                     g3 = 0.d0
                     if (phase == 2) then
                        s0 = ts0(t + 1)
                        g1 = tg1(t + 1)
                        g2 = tg2(t + 1)
                        g3 = tg3(t + 1)
                     else if (kernel_type == "pol") then
!             (-4(1-r)^3(4r+1) + 4(1-r)^4)/r = -20(1-r)^3, and d_a = 0 at r = 0.
                        do s = 1, n_sparse
                           x1 = q(1) - Qs(s, 1)
                           x2 = q(2) - Qs(s, 2)
                           x3 = q(3) - Qs(s, 3)
                           d1 = x1*is2(1)
                           d2 = x2*is2(2)
                           d3 = x3*is2(3)
                           rr = dsqrt(x1*d1 + x2*d2 + x3*d3)
                           if (rr >= 1.d0) cycle
                           omr = 1.d0 - rr
                           o3 = omr*omr*omr
                           s0 = s0 + pref(s)*(o3*omr*(4.d0*rr + 1.d0))
                           kd = -20.d0*pref(s)*o3
                           g1 = g1 + kd*d1
                           g2 = g2 + kd*d2
                           g3 = g3 + kd*d3
                        end do
                     else
!             The exp kernel's derivative is -kernel
                        do s = 1, n_sparse
                           d1 = (q(1) - Qs(s, 1))/s2(1)
                           d2 = (q(2) - Qs(s, 2))/s2(2)
                           d3 = (q(3) - Qs(s, 3))/s2(3)
                           rr = dsqrt((q(1) - Qs(s, 1))**2/s2(1) + (q(2) - Qs(s, 2))**2/s2(2) &
                                      + (q(3) - Qs(s, 3))**2/s2(3))
                           w = pref(s)*dexp(-0.5d0*rr**2)
                           s0 = s0 + w
                           g1 = g1 - w*d1
                           g2 = g2 - w*d2
                           g3 = g3 - w*d3
                        end do
                     end if
                     energies(i) = energies(i) + fcut*s0
                     if (do_forces) then
                        c = 2.d0*(r12 - r13)
                        do l = 1, 3
                           force1(l) = -(s0*dfcut(l) - fcut*(g1*(xyz12_red(l) + xyz13_red(l)) &
                                                             + g2*c*(xyz12_red(l) - xyz13_red(l))))
                           force2(l) = -(-s0*fcut13*dfcut12(l) - fcut*(-g1*xyz12_red(l) - g2*c*xyz12_red(l) &
                                                                       + g3*xyz23_red(l)))
                           force3(l) = -(-s0*fcut12*dfcut13(l) - fcut*(-g1*xyz13_red(l) + g2*c*xyz13_red(l) &
                                                                       - g3*xyz23_red(l)))
                        end do
                        call store_triplet(t, i3, j3, k3, force1, force2, force3, xyz12, xyz13)
                     end if
                  end if
               end if
            end do
         end do

      end subroutine site_triplets

!     One triplet's forces and virial sums into slot t+1.
      subroutine store_triplet(t, i3, j3, k3, force1, force2, force3, xyz12, xyz13)
         integer, intent(inout) :: t
         integer, intent(in) :: i3
         integer, intent(in) :: j3
         integer, intent(in) :: k3
         real(dp), intent(in) :: force1(1:3)
         real(dp), intent(in) :: force2(1:3)
         real(dp), intent(in) :: force3(1:3)
         real(dp), intent(in) :: xyz12(1:3)
         real(dp), intent(in) :: xyz13(1:3)
         integer :: k1
         integer :: k4

         t = t + 1
         tatom(1, t) = i3
         tatom(2, t) = j3
         tatom(3, t) = k3
         tforce(1:3, 1, t) = force1(1:3)
         tforce(1:3, 2, t) = force2(1:3)
         tforce(1:3, 3, t) = force3(1:3)
         do k1 = 1, 3
            do k4 = 1, 3
               tvir(k4 + 3*(k1 - 1), 1, t) = force2(k1)*xyz12(k4) + force2(k4)*xyz12(k1)
               tvir(k4 + 3*(k1 - 1), 2, t) = force3(k1)*xyz13(k4) + force3(k4)*xyz13(k1)
            end do
         end do
      end subroutine store_triplet

   end subroutine

!
! This is two functions
   function cov_pp(r, d, q) result(cov)

      implicit none

      real(dp), intent(in) :: r(:)
      integer, intent(in) :: d
      integer, intent(in) :: q
      real(dp), dimension(1:size(r)) :: cov

      real(dp) :: j
      integer :: j_int
      integer :: i

      j_int = d/2 + q + 1
      j = dfloat(j_int)

      if (d == 3 .and. q == 1) then
         do i = 1, size(r)
            if (r(i) >= 1.d0) then
               cov(i) = 0.d0
            else if (r(i) <= 0.d0) then
               cov(i) = 1.d0
            else
               cov(i) = (1.d0 - r(i))**(j_int + 1)*((j + 1.d0)*r(i) + 1.d0)
            end if
         end do
      else
         write (*, *) "ERROR: This combination of input parameters is not currently supported for cov_pp!"
         stop
      end if

   end function
   function cov_pp_der(r, d, q) result(cov_der)

      implicit none

      real(dp), intent(in) :: r(:)
      integer, intent(in) :: d
      integer, intent(in) :: q
      real(dp), dimension(1:size(r)) :: cov_der

      real(dp) :: j
      integer :: j_int
      integer :: i

      j_int = d/2 + q + 1
      j = dfloat(j_int)

      if (d == 3 .and. q == 1) then
         do i = 1, size(r)
            if (r(i) >= 1.d0 .or. r(i) <= 0.d0) then
               cov_der(i) = 0.d0
            else
!         This expression contains the 1/r factor
               cov_der(i) = (-(j + 1.d0)*(1.d0 - r(i))**j_int*((j + 1.d0)*r(i) + 1.d0) + &
                             (1.d0 - r(i))**(j_int + 1)*(j + 1.d0))/r(i)
            end if
         end do
      else
         write (*, *) "ERROR: This combination of input parameters is not currently supported for cov_pp!"
         stop
      end if

   end function

end module gap
