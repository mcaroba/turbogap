! HND XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX
! HND X
! HND X   TurboGAP
! HND X
! HND X   TurboGAP is copyright (c) 2019-2023, Miguel A. Caro and others
! HND X
! HND X   TurboGAP is published and distributed under the
! HND X      Academic Software License v1.0 (ASL)
! HND X
! HND X   This file, gap_interface.f90, is copyright (c) 2019-2022, Miguel A. Caro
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

#ifdef _GPU
module gap_interface

   use kinds

   use soap_turbo_desc
   use gap
   use read_files
   use types
   use local_prop
   use F_B_C
   use iso_c_binding
   use gpu_context, only: cublas_handle, gpu_stream
   use mpi
   use timing

   private :: cublas_handle, gpu_stream

!  One batch's sites and pairs, renumbered for the descriptor: everything
!  get_gap_soap works out on the host before the device is involved, so a
!  second thread can do it for the next batch while this one runs.
   type, public :: soap_batch_t
      logical :: ready = .false.
      integer :: n_sites = 0
      integer :: n_all_sites = 0
      integer :: n_atom_pairs = 0
      integer :: max_species_multiplicity = 0
      integer :: n_sites_supercell = 0
      integer, allocatable :: n_neigh(:)
      integer, allocatable :: neighbors_list(:)
      integer, allocatable :: species_multiplicity(:)
      integer, allocatable :: in_to_out_site(:)
      integer, allocatable :: in_to_out_pairs(:)
      integer, allocatable :: out_to_in_site(:)
      integer, allocatable :: species_multiplicity0(:)
      integer, allocatable :: species(:, :)
      integer, allocatable :: species0(:, :)
      real(dp), allocatable :: rjs(:)
      real(dp), allocatable :: thetas(:)
      real(dp), allocatable :: phis(:)
      real(dp), allocatable :: xyz(:, :)
      logical, allocatable :: is_atom_seen(:)
      logical, allocatable :: mask(:, :)
      logical, allocatable :: mask0(:, :)
!     Built on the device: per-pair data in these buffers (mask as bool), the host
!     arrays empty. get_soap frees rjs_d and mask_d; xyz_d and nl_d are freed here.
      logical :: on_device = .false.
      type(c_ptr) :: rjs_d = c_null_ptr
      type(c_ptr) :: xyz_d = c_null_ptr
      type(c_ptr) :: mask_d = c_null_ptr
      type(c_ptr) :: nl_d = c_null_ptr
   end type soap_batch_t

contains

   subroutine get_gap_soap(n_sparse, n_total_sites, n_sites0, n_neigh0, neighbors_list0, n_species, species_types, &
        rjs0, thetas0, phis0, xyz0, alpha_max_d, alpha_max, l_max, n_soap, &
        rcut_hard_d, rcut_hard, rcut_soft_d, nf_d, global_scaling_d, atom_sigma_r_d, &
        atom_sigma_r, atom_sigma_r_scaling_d, atom_sigma_t_d, atom_sigma_t_scaling_d, &
        amplitude_scaling_d, radial_enhancement, central_weight_d, central_weight, basis, &
        scaling_mode, do_timing, do_derivatives, do_forces, do_prediction, &
        write_soap, write_derivatives, compress_soap, &
        compress_soap_indices, &
        delta, zeta, central_species, &
        xyz_species, xyz_species_supercell, all_atoms, &
        which_atom, indices, soap, soap_cart_der, der_neighbors, der_neighbors_list, &
        has_local_properties, n_local_properties, local_property_models, lp_index, &
        energies0, forces0, local_properties0,&
        & local_properties_cart_der0,&
        & local_property_indexes, virial, solo_time_soap, &
        time_get_soap, W_d, S_d, multiplicity_array_d,&
        & st_W_d, st_S_d, st_multiplicity_array_d,&
        & recompute_basis, time_local_prop, is_dipole_model, local_dipoles0,&
        & energies_dipole0, species_supercell, species_multiplicity_supercell, prepared, acc_d)

      implicit none

      type(local_property_soap_turbo), allocatable :: local_property_models(:)

      !   real(dp), intent(in) :: rjs0(:), thetas0(:), phis0(:), xyz0(:,:), rcut_hard(:), rcut_soft(:), &
      real(dp), intent(in) :: rjs0(:)
      real(dp), intent(in) :: thetas0(:)
      real(dp), intent(in) :: phis0(:)
      real(dp), intent(in) :: xyz0(:, :)
      real(dp), intent(in) :: rcut_hard(:)
      real(dp), intent(in) :: atom_sigma_r(:)
      real(dp), intent(in) ::                          central_weight(:)
      real(dp), intent(in) :: delta
      real(dp), intent(in) :: zeta
      integer, intent(in) :: n_sites0
      integer, intent(in) :: n_neigh0(:)
      integer, intent(in) :: neighbors_list0(:)
      integer, intent(in) :: n_species
      integer, intent(in) :: central_species
      integer, intent(in) :: radial_enhancement
      integer, intent(in) :: compress_soap_indices(:)
      integer, intent(in) :: which_atom
      integer, intent(in) :: indices(1:3)
      integer, intent(in) :: alpha_max(:)
      integer, intent(in) :: l_max
      integer, intent(in) :: n_total_sites
      integer, intent(in) :: n_sparse
      integer, intent(in) :: n_local_properties
      integer, intent(in) :: local_property_indexes(:)
      integer, intent(in) :: lp_index
      logical, intent(in) :: is_dipole_model

      logical, intent(in) :: do_timing
      logical, intent(in) :: do_derivatives
      logical, intent(in) :: compress_soap
      logical, intent(in) :: do_forces
      logical, intent(in) :: do_prediction
      logical, intent(in) :: all_atoms
      logical, intent(in) :: write_soap
      logical, intent(in) :: write_derivatives
      logical, intent(in) :: has_local_properties

      character*64, intent(in) :: basis
      character*32, intent(in) :: scaling_mode
      character*8, intent(in) :: xyz_species(:)
      character*8, intent(in) :: xyz_species_supercell(:)
      character*8, intent(in) :: species_types(:)

      real(dp), allocatable, intent(out) :: soap(:, :)
      real(dp), allocatable, intent(out) :: soap_cart_der(:, :, :)
      real(dp), intent(out) :: virial(1:3, 1:3)
      real(dp), intent(inout) :: solo_time_soap
      real(dp), intent(inout) :: time_get_soap

      !   Inout variables
      real(dp), intent(inout) :: energies0(:)
      real(dp), intent(inout) :: forces0(:, :)
      real(dp), intent(inout) :: local_properties0(:, :)
      real(dp), intent(inout) :: local_properties_cart_der0(:, :, :)
      real(dp), intent(inout) :: local_dipoles0(:, :)
      real(dp), intent(inout) :: energies_dipole0(:)
!     From get_species_supercell, once for all batches. Only the which_atom
!     path below rebuilds the multiplicities, and then for itself.
      integer, intent(in) :: species_supercell(:, :)
      integer, allocatable, intent(inout) :: species_multiplicity_supercell(:)
!     Prepared by prepare_gap_soap_batch, possibly on another thread; prepared here if not.
      type(soap_batch_t), optional, intent(inout) :: prepared
!     The evaluation's SOAP totals on the device, which the batch is added into;
!     energies0, forces0 and virial are then left alone.
      type(c_ptr), intent(in), optional :: acc_d(1:3)
      type(soap_batch_t) :: own

      real(dp), allocatable :: rjs(:)
      real(dp), allocatable :: thetas(:)
      real(dp), allocatable :: phis(:)
      real(dp), allocatable :: energies(:)
      real(dp), allocatable :: forces(:, :)
      real(dp), allocatable :: soap_temp(:, :)
      real(dp), allocatable :: dipoles(:, :)
      real(dp), allocatable :: energies_dipole(:)
      real(dp), allocatable :: local_properties(:)
      real(dp), allocatable :: local_properties_cart_der(:, :)
      real(dp), allocatable, target :: xyz(:, :)

      integer, allocatable :: in_to_out_site(:)
      integer, allocatable :: n_neigh(:)
      integer, allocatable :: neighbors_list(:)
      integer, allocatable :: species_multiplicity(:)
      integer, allocatable :: species(:, :)
      integer, allocatable :: species0(:, :)
      integer, allocatable :: species_multiplicity0(:)
      integer, allocatable :: out_to_in_site(:)
      integer, allocatable :: der_neighbors(:)
      integer, allocatable :: der_neighbors_list(:)
      integer, allocatable :: in_to_out_pairs(:)
      integer :: n_sites
      integer :: i
      integer :: j
      integer :: n_atom_pairs
      integer :: k
      integer :: k2
      integer :: i2
      integer :: j2
      integer :: n_soap
      integer :: max_species_multiplicity
      integer :: i3
      integer :: n_all_sites
      integer :: i4
      logical :: lp_der
      logical :: contract
      integer :: n_sites_supercell
      integer :: j3
      integer :: ierr
      integer :: rank
      logical, allocatable :: mask(:, :)
      logical, allocatable :: mask0(:, :)
      logical, allocatable :: is_atom_seen(:)
      !   CLEAN THIS UP
      real(dp) :: time1
      real(dp) :: time2
      real(dp) :: rcut_max
      real(dp) :: ttt(2)
      real(dp) :: time_local_prop(3)
      type(c_ptr) :: soap_cart_der_d
      type(c_ptr) :: soap_d
      type(c_ptr) :: nf_d
      type(c_ptr) :: rcut_hard_d
      type(c_ptr) :: rcut_soft_d
      type(c_ptr) :: global_scaling_d
      type(c_ptr) :: atom_sigma_r_d
      type(c_ptr) :: atom_sigma_r_scaling_d
      type(c_ptr) :: atom_sigma_t_d
      type(c_ptr) :: atom_sigma_t_scaling_d
      type(c_ptr) :: amplitude_scaling_d
      type(c_ptr) :: alpha_max_d
      type(c_ptr) :: central_weight_d
      type(c_ptr) :: n_neigh_d
!     The batch's pair vectors on the device, for get_soap and the forces
      type(c_ptr) :: xyz_d
      integer(c_size_t) :: st_xyz
!     A batch built on the device (soap_batch_t%on_device)
      logical :: on_device
      type(c_ptr) :: b_rjs_d
      type(c_ptr) :: b_mask_d
      type(c_ptr) :: b_nl_d

      type(c_ptr), intent(inout) :: W_d
      type(c_ptr), intent(inout) :: S_d
      type(c_ptr), intent(inout) :: multiplicity_array_d
      integer(c_size_t), intent(inout) :: st_W_d
      integer(c_size_t), intent(inout) :: st_S_d
      integer(c_size_t), intent(inout) :: st_multiplicity_array_d
      logical, intent(inout) :: recompute_basis

      ! For local properties
      type(c_ptr) :: alphas_lp_d
      type(c_ptr) :: Qs_lp_d
      type(c_ptr) :: l_index_d
      type(c_ptr) :: local_properties_d
      type(c_ptr) :: local_properties_cart_der_d
      integer(c_int) :: n_pairs

      ! Check for lp prediction
      integer :: n_sparse_lp
      integer :: dim_lp
      integer(c_size_t) :: st_soap
      integer(c_size_t) :: st_soap_cart_der
      integer(c_size_t) :: st_size_nf

      !--- TODO: CHANGE THE LOCAL PROPERTIES PARAMS TO DOUBLES TOO ---!

      call mpi_comm_rank(MPI_COMM_WORLD, rank, ierr)

      if (present(prepared)) then
         if (.not. prepared%ready) call prepare_gap_soap_batch(n_total_sites, n_sites0, n_neigh0, neighbors_list0, n_species, species_types, &
                                                               rjs0, thetas0, phis0, xyz0, rcut_hard, central_species, &
                                                               xyz_species, xyz_species_supercell, all_atoms, which_atom, indices, &
                                                               species_supercell, species_multiplicity_supercell, prepared)
         call take_batch(prepared)
      else
         call prepare_gap_soap_batch(n_total_sites, n_sites0, n_neigh0, neighbors_list0, n_species, species_types, &
                                     rjs0, thetas0, phis0, xyz0, rcut_hard, central_species, &
                                     xyz_species, xyz_species_supercell, all_atoms, which_atom, indices, &
                                     species_supercell, species_multiplicity_supercell, own)
         call take_batch(own)
      end if

      if (n_sites == 0) then

         deallocate (mask0, is_atom_seen)
         deallocate (species0, species_multiplicity0)

      else

         !   Get SOAP vectors and derivatives:
         allocate (soap(1:n_soap, 1:n_sites))
!        Device get_soap never fills the host copy; only write_soap reads it.
         if (write_soap) soap = 0.d0
         st_soap = n_soap*n_sites*sizeof(soap(1, 1))
         call gpu_malloc_async(soap_d, st_soap, gpu_stream)

         if (do_derivatives) then
            allocate (soap_cart_der(1:3, 1:n_soap, 1:n_atom_pairs))
!           Device get_soap never fills the host copy; only write_derivatives reads it.
            if (write_derivatives) soap_cart_der = 0.d0
         end if
!        Forces and local-property gradients contract dE/dq against the kept
!        expansion; only the dipole model and write_derivatives need dq/dr.
         contract = do_derivatives .and. .not. write_derivatives .and. .not. is_dipole_model
         soap_cart_der_d = c_null_ptr
         if (do_derivatives .and. .not. contract) then
            st_soap_cart_der = 3*n_soap*n_atom_pairs*sizeof(soap_cart_der(1, 1, 1))
            call gpu_malloc_async(soap_cart_der_d, st_soap_cart_der, gpu_stream)
         end if

!        Once per batch: get_soap takes the angles' sines and cosines from the
!        pair vectors, and the forces take the virial from the same copy.
         if (on_device) then
            st_xyz = 3*n_atom_pairs*sizeof(1.d0)
         else
            st_xyz = 3*n_atom_pairs*sizeof(xyz(1, 1))
            call gpu_malloc_async(xyz_d, st_xyz, gpu_stream)
            call cpy_htod(c_loc(xyz), xyz_d, st_xyz, gpu_stream)
         end if

         if (n_sites > 0 .and. on_device) then
            call get_soap(n_sites, n_neigh, n_species, species, species_multiplicity, n_atom_pairs, mask, rjs, &
                 thetas, phis, alpha_max_d, alpha_max, l_max, rcut_hard_d, rcut_hard, rcut_soft_d, nf_d, global_scaling_d, &
                 atom_sigma_r_d, atom_sigma_r, atom_sigma_r_scaling_d, atom_sigma_t_d, atom_sigma_t_scaling_d, &
                 amplitude_scaling_d, radial_enhancement, central_weight_d, central_weight, basis, scaling_mode, do_timing, &
                 do_derivatives, compress_soap, compress_soap_indices, soap,&
                 & soap_cart_der, time_get_soap, soap_d, &
                 & soap_cart_der_d, n_neigh_d, W_d, S_d, multiplicity_array_d,&
                 & st_W_d, st_S_d, st_multiplicity_array_d,&
                 & recompute_basis, &
                 & cublas_handle, gpu_stream, contract, xyz_d, rjs_dev=b_rjs_d, mask_dev=b_mask_d)
         else if (n_sites > 0) then
            call get_soap(n_sites, n_neigh, n_species, species, species_multiplicity, n_atom_pairs, mask, rjs, &
                 thetas, phis, alpha_max_d, alpha_max, l_max, rcut_hard_d, rcut_hard, rcut_soft_d, nf_d, global_scaling_d, &
                 atom_sigma_r_d, atom_sigma_r, atom_sigma_r_scaling_d, atom_sigma_t_d, atom_sigma_t_scaling_d, &
                 amplitude_scaling_d, radial_enhancement, central_weight_d, central_weight, basis, scaling_mode, do_timing, &
                 do_derivatives, compress_soap, compress_soap_indices, soap,&
                 & soap_cart_der, time_get_soap, soap_d, &
                 & soap_cart_der_d, n_neigh_d, W_d, S_d, multiplicity_array_d,&
                 & st_W_d, st_S_d, st_multiplicity_array_d,&
                 & recompute_basis, &
                 & cublas_handle, gpu_stream, contract, xyz_d)

         end if

         !###---      Dipole prediction        ---###!

         if (is_dipole_model) then
!          virial is intent(out) and is otherwise only defined inside
!          get_soap_energy_and_forces, which is skipped below for a dipole
!          model. Without this the caller would add an undefined value to
!          virial_soap.
            virial = 0.d0
            allocate (dipoles(1:3, 1:n_sites))
            allocate (energies_dipole(1:n_sites))
            if (n_sites > 0) then
               call get_soap_dipole(n_sparse, soap, delta, zeta, n_neigh, &
                                    dipoles, energies_dipole, soap_d, soap_cart_der_d)
            end if
!          Accumulate rather than assign, matching energies0/forces0 below:
!          these are the caller's accumulators over all batches.
            do i = 1, n_sites
               i2 = in_to_out_site(i)
               local_dipoles0(1:3, i2) = local_dipoles0(1:3, i2) + dipoles(1:3, i)
               energies_dipole0(i2) = energies_dipole0(i2) + energies_dipole(i)
            end do
            deallocate (dipoles, energies_dipole)
         end if

!        A dipole model's energy is a fitting artefact, not a physical energy,
!        so it must not reach energies0/forces0. Everything above still ran:
!        the descriptor and its derivatives are what the dipole was built from.
         if (do_prediction .and. .not. is_dipole_model) then
            !     Get energies and forces
            allocate (energies(1:n_sites))
            energies = 0.d0
            if (do_forces) then
               allocate (forces(1:3, 1:n_all_sites))
               if (.not. present(acc_d)) forces = 0.d0
            end if
            if (n_sites > 0 .and. on_device) then
               call get_soap_energy_and_forces(n_sparse, soap, soap_cart_der, delta, zeta, 0.d0, &
                                               n_neigh, neighbors_list, xyz, do_forces, do_timing, &
                                               energies, forces, virial, solo_time_soap, &
                                               soap_d, soap_cart_der_d, n_neigh_d, n_pairs, xyz_d, b_nl_d, &
                                               acc_d=acc_d, in_to_out_site=in_to_out_site)
               l_index_d = soap_l_index_d()
            else if (n_sites > 0) then
               call get_soap_energy_and_forces(n_sparse, soap, soap_cart_der, delta, zeta, 0.d0, &
                                               n_neigh, neighbors_list, xyz, do_forces, do_timing, &
                                               energies, forces, virial, solo_time_soap, &
                                               soap_d, soap_cart_der_d, n_neigh_d, n_pairs, xyz_d, &
                                               acc_d=acc_d, in_to_out_site=in_to_out_site)
               l_index_d = soap_l_index_d()

            end if

!           Add rather than assign. energies0 and forces0 are the caller's
!           accumulators over ALL batches, zeroed once before the descriptor
!           loop, so this batch contributes to them directly instead of the
!           caller clearing and folding in a full-system scratch array per
!           batch. in_to_out_site is injective within a batch, so no element is
!           touched twice here and the sum cannot double-count.
            if (.not. present(acc_d)) then
               do i = 1, n_sites
                  i2 = in_to_out_site(i)
                  energies0(i2) = energies0(i2) + energies(i)
               end do
               if (do_forces) then
                  do i = 1, n_all_sites
                     i2 = in_to_out_site(i)
                     forces0(1:3, i2) = forces0(1:3, i2) + forces(1:3, i)
                  end do
               end if
            end if
         end if

         !     !###---   Local property prediction   ---###!
         call get_time(time_local_prop(1))

         if (has_local_properties) then
            allocate (local_properties(1:n_sites))
            if (do_derivatives) then
               allocate (local_properties_cart_der(1:3, 1:n_atom_pairs))
            end if

            ! Allocate the arrays here so we dont have to reallocate
            ! Allocate gpu memory
            st_size_nf = n_sites*sizeof(local_properties(1))
            call gpu_malloc_async(local_properties_d, st_size_nf, gpu_stream)

            if (do_derivatives) then
               st_size_nf = n_atom_pairs*3*sizeof(local_properties_cart_der(1, 1))
               call gpu_malloc_async(local_properties_cart_der_d, st_size_nf, gpu_stream)
            end if

            ! We need to iterate over the number of local properties
            do i4 = 1, n_local_properties
               lp_der = do_derivatives .and. local_property_models(i4)%do_derivatives

               call gpu_local_property_predict(local_property_models(i4)%n_sparse, soap,&
                    & soap_d, local_property_models(i4)%Qs_d,&
                    & local_property_models(i4)%alphas_d,&
                    & local_property_models(i4)%V0,&
                    & local_property_models(i4)%delta,&
                    & local_property_models(i4)%zeta, local_properties, local_properties_d,&
                    & lp_der, soap_cart_der_d,&
                    & local_properties_cart_der,&
                    & local_properties_cart_der_d, n_pairs, l_index_d,&
                    & cublas_handle, gpu_stream,&
                    & local_property_models(i4)%zero_trunc,&
                    & trim(local_property_models(i4)%label))

               do i = 1, n_sites
                  i2 = in_to_out_site(i)

                  local_properties0(i2, local_property_indexes(lp_index + i4)) = &
                     local_properties0(i2, local_property_indexes(lp_index + i4)) + local_properties(i)
               end do
               if (lp_der) then
                  do k = 1, n_atom_pairs
                     k2 = in_to_out_pairs(k)
                     local_properties_cart_der0(1:3, k2, local_property_indexes(lp_index + i4)) &
                          & = local_properties_cart_der(1:3, k)
                  end do
               end if
            end do

            deallocate (local_properties)
            call gpu_free_async(local_properties_d, gpu_stream)
            if (do_derivatives) then
               deallocate (local_properties_cart_der)
               call gpu_free_async(local_properties_cart_der_d, gpu_stream)
            end if

         end if
         call get_time(time_local_prop(2))
         time_local_prop(3) = time_local_prop(3) + time_local_prop(2) - time_local_prop(1)

         call soap_backend_release()
         if (contract) call gpu_soap_expansion_release(gpu_stream)
         call gpu_free_async(soap_d, gpu_stream)
         call gpu_free_async(xyz_d, gpu_stream)
         if (on_device) call gpu_free_async(b_nl_d, gpu_stream)
         if (c_associated(soap_cart_der_d)) call gpu_free_async(soap_cart_der_d, gpu_stream)

         if (.not. write_soap) deallocate (soap)
         if (do_derivatives .and. .not. write_derivatives) deallocate (soap_cart_der)

         !   This is slow, but writing to disk is even slower so who cares
         if (write_soap) then
            allocate (soap_temp(1:n_soap, 1:n_sites0))
            soap_temp = 0.d0
            do i = 1, n_sites
               i2 = in_to_out_site(i)
               soap_temp(1:n_soap, i2) = soap(1:n_soap, i)
            end do
            deallocate (soap)
            allocate (soap(1:n_soap, 1:n_sites0))
            soap = soap_temp
            deallocate (soap_temp)
         end if

         if (do_derivatives .and. write_derivatives) then
            allocate (der_neighbors(1:n_sites))
            allocate (der_neighbors_list(1:n_atom_pairs))
            der_neighbors = n_neigh
            k = 0
            do i = 1, n_sites
               do j = 1, n_neigh(i)
                  k = k + 1
                  j2 = neighbors_list(k)
                  der_neighbors_list(k) = in_to_out_site(j2)
               end do
            end do
         end if

!        Guarded on allocation rather than on do_prediction: a dipole model
!        skips the block that allocates this.
         if (allocated(energies)) deallocate (energies)
         if (allocated(forces)) deallocate (forces)

         deallocate (neighbors_list, n_neigh, rjs, xyz, thetas, phis, mask, mask0, is_atom_seen)
         deallocate (species0, species_multiplicity0, species, species_multiplicity)
         deallocate (in_to_out_site, out_to_in_site, in_to_out_pairs)

      end if
   contains

      subroutine take_batch(b)
         type(soap_batch_t), intent(inout) :: b
         n_sites = b%n_sites
         n_all_sites = b%n_all_sites
         n_atom_pairs = b%n_atom_pairs
         max_species_multiplicity = b%max_species_multiplicity
         n_sites_supercell = b%n_sites_supercell
         call move_alloc(b%n_neigh, n_neigh)
         call move_alloc(b%neighbors_list, neighbors_list)
         call move_alloc(b%species_multiplicity, species_multiplicity)
         call move_alloc(b%in_to_out_site, in_to_out_site)
         call move_alloc(b%in_to_out_pairs, in_to_out_pairs)
         call move_alloc(b%out_to_in_site, out_to_in_site)
         call move_alloc(b%species_multiplicity0, species_multiplicity0)
         call move_alloc(b%species, species)
         call move_alloc(b%species0, species0)
         call move_alloc(b%rjs, rjs)
         call move_alloc(b%thetas, thetas)
         call move_alloc(b%phis, phis)
         call move_alloc(b%xyz, xyz)
         call move_alloc(b%is_atom_seen, is_atom_seen)
         call move_alloc(b%mask, mask)
         call move_alloc(b%mask0, mask0)
         on_device = b%on_device
         xyz_d = b%xyz_d
         b_rjs_d = b%rjs_d
         b_mask_d = b%mask_d
         b_nl_d = b%nl_d
         b%on_device = .false.
         b%rjs_d = c_null_ptr
         b%xyz_d = c_null_ptr
         b%mask_d = c_null_ptr
         b%nl_d = c_null_ptr
         b%ready = .false.
      end subroutine take_batch

   end subroutine get_gap_soap

   subroutine prepare_gap_soap_batch(n_total_sites, n_sites0, n_neigh0, neighbors_list0, n_species, species_types, &
                                     rjs0, thetas0, phis0, xyz0, rcut_hard, central_species, &
                                     xyz_species, xyz_species_supercell, all_atoms, which_atom, indices, &
                                     species_supercell, species_multiplicity_supercell, b)

      implicit none

      integer, intent(in) :: n_total_sites
      integer, intent(in) :: n_sites0
      integer, intent(in) :: n_neigh0(:)
      integer, intent(in) :: neighbors_list0(:)
      integer, intent(in) :: n_species
      character*8, intent(in) :: species_types(:)
      real(dp), intent(in) :: rjs0(:)
      real(dp), intent(in) :: thetas0(:)
      real(dp), intent(in) :: phis0(:)
      real(dp), intent(in) :: xyz0(:, :)
      real(dp), intent(in) :: rcut_hard(:)
      integer, intent(in) :: central_species
      character*8, intent(in) :: xyz_species(:)
      character*8, intent(in) :: xyz_species_supercell(:)
      logical, intent(in) :: all_atoms
      integer, intent(in) :: which_atom
      integer, intent(in) :: indices(1:3)
      integer, intent(in) :: species_supercell(:, :)
      integer, allocatable, intent(inout) :: species_multiplicity_supercell(:)
      type(soap_batch_t), intent(inout) :: b

      integer, allocatable :: n_neigh(:)
      integer, allocatable :: neighbors_list(:)
      integer, allocatable :: species_multiplicity(:)
      integer, allocatable :: in_to_out_site(:)
      integer, allocatable :: in_to_out_pairs(:)
      integer, allocatable :: out_to_in_site(:)
      integer, allocatable :: species_multiplicity0(:)
      integer, allocatable :: species(:, :)
      integer, allocatable :: species0(:, :)
      real(dp), allocatable :: rjs(:)
      real(dp), allocatable :: thetas(:)
      real(dp), allocatable :: phis(:)
      real(dp), allocatable :: xyz(:, :)
      logical, allocatable :: is_atom_seen(:)
      logical, allocatable :: mask(:, :)
      logical, allocatable :: mask0(:, :)
      integer :: n_sites
      integer :: n_all_sites
      integer :: n_atom_pairs
      integer :: max_species_multiplicity
      integer :: n_sites_supercell
      integer :: i
      integer :: j
      integer :: k
      integer :: k2
      integer :: i2
      integer :: j2
      integer :: i3
      integer :: i4
      integer :: j3
      real(dp) :: rcut_max

      n_sites_supercell = size(xyz_species_supercell)

      !   Work out the multiplicity stuff
      !   Check if the user wants to represent one or more of the species more than once
      max_species_multiplicity = 0
      do i = 1, n_species
         k = 1
         do j = i + 1, n_species
            if (species_types(i) == species_types(j)) then
               k = k + 1
            end if
         end do
         if (k > max_species_multiplicity) then
            max_species_multiplicity = k
         end if
      end do
      n_atom_pairs = size(rjs0)
      if (all_atoms) then
         call assign_species_multiplicity_batch(max_species_multiplicity, species_types, xyz_species, &
                                                n_species, n_neigh0, n_atom_pairs, neighbors_list0, &
                                                species_supercell, species_multiplicity_supercell, &
                                                mask0, species0, species_multiplicity0)
      else
         call assign_species_multiplicity(max_species_multiplicity, species_types, xyz_species, &
                                          xyz_species_supercell, n_species, all_atoms, which_atom, &
                                          indices, n_neigh0, n_atom_pairs, neighbors_list0, mask0, &
                                          species0, species_multiplicity0, &
                                          species_multiplicity_supercell)
      end if

      !--- ALLOCATED mask0, species0,  species_multiplicity0 ---!

      !   We need to sort out which atoms from the general neighbors list we actually keep
      !
      !   First, we just count the number of sites to keep and the number of atom pairs for allocation purposes
      n_sites = 0
      !   n_all_sites are all the sites (central or else) to which this descriptor is not blind (including neighbors)
      !   and on which forces might be acting
      n_all_sites = 0
      n_atom_pairs = 0
      k = 0
      allocate (is_atom_seen(1:n_total_sites))
      is_atom_seen = .false.
      rcut_max = maxval(rcut_hard)
      do i = 1, n_sites0
         if (species0(1, i) == central_species .or. central_species == 0) then
            n_sites = n_sites + 1
            do j = 1, n_neigh0(i)
               k = k + 1
               j2 = mod(neighbors_list0(k) - 1, n_total_sites) + 1
               if (rjs0(k) < rcut_max .and. species_multiplicity_supercell(j2) > 0) then
                  n_atom_pairs = n_atom_pairs + 1
                  is_atom_seen(j2) = .true.
               end if
            end do
         else
            k = k + n_neigh0(i)
         end if
      end do
      do i = 1, n_total_sites
         if (is_atom_seen(i)) then
            n_all_sites = n_all_sites + 1
         end if
      end do

      ! We may not have the sites for a calculation here!
      ! - If we have a multispecies GAP, then we could be simulating something without a specific species.
      ! - Therefore, if the species does not exist in the system, we can ignore everything else

      if (n_sites > 0) then
         !   Second, we build all the new neighbors list stuff with the correct subset of information
         allocate (n_neigh(1:n_sites))
         allocate (species_multiplicity(1:n_sites))
         allocate (species(1:max_species_multiplicity, 1:n_sites))
         allocate (neighbors_list(1:n_atom_pairs))
         allocate (rjs(1:n_atom_pairs))
!        get_soap reads xyz on the device in place of thetas and phis.
         allocate (thetas(1:0))
         allocate (phis(1:0))
         allocate (xyz(1:3, 1:n_atom_pairs))
         allocate (mask(1:n_atom_pairs, 1:n_species))
         allocate (in_to_out_site(1:n_all_sites))
         allocate (in_to_out_pairs(1:n_atom_pairs))
         allocate (out_to_in_site(1:n_total_sites))
         in_to_out_site = 0
         in_to_out_pairs = 0
         out_to_in_site = 0
         k2 = 0
         i4 = 0
         k = 0
         i2 = 0
         !   The first n_sites sites are assigned to the central sites
         do i = 1, n_sites0
            k = k + 1
            j = mod(neighbors_list0(k) - 1, n_total_sites) + 1
            if (species0(1, i) == central_species .or. central_species == 0) then
               i2 = i2 + 1
               in_to_out_site(i2) = j
               out_to_in_site(j) = i2
               species_multiplicity(i2) = species_multiplicity0(i)
               species(:, i2) = species0(:, i)
               k = k + n_neigh0(i) - 1
            else
               k = k + n_neigh0(i) - 1
            end if
         end do
         k = 0
         i2 = 0
         !   Now we loop over neighbors and make sure that if a neighbor has already been registered, which
         !   means its out_to_in_site /= 0, we do not update the out_to_in_site variable further
         do i = 1, n_sites0
            if (species0(1, i) == central_species .or. central_species == 0) then
               i2 = i2 + 1
               j2 = 0
               do j = 1, n_neigh0(i)
                  k = k + 1
                  !         We fold neighbors in the supercell back to the central unit cell
                  j3 = mod(neighbors_list0(k) - 1, n_total_sites) + 1
                  if (rjs0(k) < rcut_max .and. species_multiplicity_supercell(j3) > 0) then
                     j2 = j2 + 1
                     k2 = k2 + 1
                     rjs(k2) = rjs0(k)
                     xyz(1:3, k2) = xyz0(1:3, k)
                     in_to_out_pairs(k2) = k
                     do i3 = 1, n_species
                        mask(k2, i3) = mask0(k, i3)
                     end do
                     if (j > 1 .and. out_to_in_site(j3) == 0) then
                        i4 = i4 + 1
                        in_to_out_site(n_sites + i4) = j3
                        out_to_in_site(j3) = n_sites + i4
                        neighbors_list(k2) = out_to_in_site(j3)
                     else if (j > 1 .and. out_to_in_site(j3) /= 0) then
                        neighbors_list(k2) = out_to_in_site(j3)
                     else if (j == 1) then
                        neighbors_list(k2) = i2
                     end if
                  end if
               end do
               n_neigh(i2) = j2
            else
               k = k + n_neigh0(i)
            end if
         end do

      end if

      b%n_sites = n_sites
      b%n_all_sites = n_all_sites
      b%n_atom_pairs = n_atom_pairs
      b%max_species_multiplicity = max_species_multiplicity
      b%n_sites_supercell = n_sites_supercell
      call move_alloc(n_neigh, b%n_neigh)
      call move_alloc(neighbors_list, b%neighbors_list)
      call move_alloc(species_multiplicity, b%species_multiplicity)
      call move_alloc(in_to_out_site, b%in_to_out_site)
      call move_alloc(in_to_out_pairs, b%in_to_out_pairs)
      call move_alloc(out_to_in_site, b%out_to_in_site)
      call move_alloc(species_multiplicity0, b%species_multiplicity0)
      call move_alloc(species, b%species)
      call move_alloc(species0, b%species0)
      call move_alloc(rjs, b%rjs)
      call move_alloc(thetas, b%thetas)
      call move_alloc(phis, b%phis)
      call move_alloc(xyz, b%xyz)
      call move_alloc(is_atom_seen, b%is_atom_seen)
      call move_alloc(mask, b%mask)
      call move_alloc(mask0, b%mask0)
      b%ready = .true.

   end subroutine prepare_gap_soap_batch

#else
   module gap_interface

      use kinds

      use timing
      use soap_turbo_desc
      use gap
      use read_files
      use local_prop
      use types
      use mad_ir, only: mad_ir_collect, mad_ir_dmu_dr, mad_ir_need_dmu
      use mad_ir_xl, only: mad_ir_xl_active, mad_ir_xl_collect, mad_ir_xl_site_w, mad_ir_xl_force

!     Forces and local-property gradients from soap_contract rather than from
!     soap_cart_der, which is then never formed. Set from the soap_contract
!     keyword before each descriptor pass.
      logical, public, save :: soap_contract_on = .true.
   contains

      subroutine get_gap_soap(n_total_sites, n_sites0, n_neigh0, neighbors_list0, n_species, species_types, &
                              rjs0, thetas0, phis0, xyz0, alpha_max, l_max, n_soap, &
                              rcut_hard, rcut_soft, nf, global_scaling, atom_sigma_r, &
                              atom_sigma_r_scaling, atom_sigma_t, atom_sigma_t_scaling, &
                              amplitude_scaling, radial_enhancement, central_weight, basis, &
                              scaling_mode, do_timing, do_derivatives, do_forces, do_prediction, &
                              write_soap, write_derivatives, compress_soap, &
                              compress_P_nonzero, compress_P_i, compress_P_j, compress_P_el, &
                              delta, zeta, central_species, &
                              xyz_species, xyz_species_supercell, all_atoms, &
                              which_atom, indices, soap, soap_cart_der, der_neighbors, der_neighbors_list, &
                              has_local_properties, n_local_properties, local_property_models, &
                              energies0, forces0, local_properties0,&
                              & local_properties_cart_der0,&
                              & local_property_indexes, this_i_beg, this_i_end, this_j_beg,&
                              & this_j_end, virial, lp_index, is_dipole_model, local_dipoles0, &
                              & energies_dipole0)

         implicit none

         type(local_property_soap_turbo), allocatable, intent(in) :: local_property_models(:)

         real(dp), intent(in) :: rjs0(:)
         real(dp), intent(in) :: thetas0(:)
         real(dp), intent(in) :: phis0(:)
         real(dp), intent(in) :: xyz0(:, :)
         real(dp), intent(in) :: rcut_hard(:)
         real(dp), intent(in) :: rcut_soft(:)
         real(dp), intent(in) :: nf(:)
         real(dp), intent(in) :: global_scaling(:)
         real(dp), intent(in) :: atom_sigma_r(:)
         real(dp), intent(in) :: atom_sigma_r_scaling(:)
         real(dp), intent(in) :: atom_sigma_t(:)
         real(dp), intent(in) :: atom_sigma_t_scaling(:)
         real(dp), intent(in) :: amplitude_scaling(:)
         real(dp), intent(in) :: central_weight(:)
         real(dp), intent(in) :: delta
         real(dp), intent(in) :: zeta
         real(dp), intent(in) :: compress_P_el(:)
         integer, intent(in) :: n_sites0
         integer, intent(in) :: n_neigh0(:)
         integer, intent(in) :: neighbors_list0(:)
         integer, intent(in) :: n_species
         integer, intent(in) :: central_species
         integer, intent(in) :: radial_enhancement
         integer, intent(in) :: which_atom
         integer, intent(in) :: indices(1:3)
         integer, intent(in) :: alpha_max(:)
         integer, intent(in) :: l_max
         integer, intent(in) :: n_total_sites
         integer, intent(in) :: compress_P_nonzero
         integer, intent(in) :: compress_P_i(:)
         integer, intent(in) :: compress_P_j(:)
         integer, intent(in) :: n_local_properties
         integer, intent(in) :: local_property_indexes(:)
         integer, intent(in) :: this_i_beg
         integer, intent(in) :: this_i_end
         integer, intent(in) :: this_j_beg
         integer, intent(in) :: this_j_end
         integer, intent(in) :: lp_index
         logical, intent(in) :: is_dipole_model
         logical, intent(in) :: do_timing
         logical, intent(in) :: do_derivatives
         logical, intent(in) :: compress_soap
         logical, intent(in) :: do_forces
         logical, intent(in) :: do_prediction
         logical, intent(in) :: all_atoms
         logical, intent(in) :: write_soap
         logical, intent(in) :: write_derivatives
         logical, intent(in) :: has_local_properties
         character*64, intent(in) :: basis
         character*32, intent(in) :: scaling_mode
         character*8, intent(in) :: xyz_species(:)
         character*8, intent(in) :: xyz_species_supercell(:)
         character*8, intent(in) :: species_types(:)

         real(dp), allocatable, intent(out) :: soap(:, :)
         real(dp), allocatable, intent(out) :: soap_cart_der(:, :, :)
         real(dp), intent(out) :: virial(1:3, 1:3)

!   Inout variables
         real(dp), intent(inout) :: energies0(:)
         real(dp), intent(inout) :: forces0(:, :)
         real(dp), intent(inout) :: local_properties0(:, :)
         real(dp), intent(inout) :: local_properties_cart_der0(:, :, :)
         real(dp), intent(inout) :: local_dipoles0(:, :)
         real(dp), intent(inout) :: energies_dipole0(:)

         real(dp), allocatable :: rjs(:)
         real(dp), allocatable :: thetas(:)
         real(dp), allocatable :: phis(:)
         real(dp), allocatable :: energies(:)
         real(dp), allocatable :: forces(:, :)
         real(dp), allocatable :: soap_temp(:, :)
         real(dp), allocatable :: local_properties(:)
         real(dp), allocatable :: local_properties_cart_der(:, :)
         real(dp), allocatable :: dipoles(:, :)
         real(dp), allocatable :: energies_dipole(:)
         real(dp), allocatable :: mad_w(:, :)
         real(dp), allocatable :: mad_V(:, :, :)
         real(dp), allocatable :: mad_wv(:, :, :)
         real(dp), allocatable :: mad_hess(:, :, :, :)
         real(dp), allocatable :: mad_dmu(:, :, :)
         logical :: do_mad_here
         logical :: do_mad_xl_here
         logical :: need_angles
         real(dp), allocatable :: xyz(:, :)
         real(dp) :: rcut_max
         integer, allocatable :: in_to_out_site(:)
         integer, allocatable :: n_neigh(:)
         integer, allocatable :: neighbors_list(:)
         integer, allocatable :: species_multiplicity(:)
         integer, allocatable :: species(:, :)
         integer, allocatable :: species0(:, :)
         integer, allocatable :: species_multiplicity0(:)
         integer, allocatable :: out_to_in_site(:)
         integer, allocatable :: der_neighbors(:)
         integer, allocatable :: der_neighbors_list(:)
         integer, allocatable :: in_to_out_pairs(:)
         integer, allocatable :: species_multiplicity_supercell(:)
         integer :: n_sites
         integer :: i
         integer :: j
         integer :: n_atom_pairs
         integer :: k
         integer :: k2
         integer :: i2
         integer :: j2
         integer :: n_soap
         integer :: max_species_multiplicity
         integer :: i3
         integer :: n_all_sites
         integer :: i4
         logical :: lp_der
         logical :: contract
         integer :: n_sites_supercell
         integer :: j3
         logical, allocatable :: mask(:, :)
         logical, allocatable :: mask0(:, :)
         logical, allocatable :: is_atom_seen(:)
!   CLEAN THIS UP
         real(dp) :: time1
         real(dp) :: time2

         n_sites_supercell = size(xyz_species_supercell)

!   Work out the multiplicity stuff
!   Check if the user wants to represent one or more of the species more than once
         max_species_multiplicity = 0
         do i = 1, n_species
            k = 1
            do j = i + 1, n_species
               if (species_types(i) == species_types(j)) then
                  k = k + 1
               end if
            end do
            if (k > max_species_multiplicity) then
               max_species_multiplicity = k
            end if
         end do
         n_atom_pairs = size(rjs0)
         call assign_species_multiplicity(max_species_multiplicity, species_types, xyz_species, &
                                          xyz_species_supercell, n_species, all_atoms, which_atom, &
                                          indices, n_neigh0, n_atom_pairs, neighbors_list0, mask0, &
                                          species0, species_multiplicity0, &
                                          species_multiplicity_supercell)

!   We need to sort out which atoms from the general neighbors list we actually keep
!
!   First, we just count the number of sites to keep and the number of atom pairs for allocation purposes
         rcut_max = maxval(rcut_hard)
         n_sites = 0
!   n_all_sites are all the sites (central or else) to which this descriptor is not blind (including neighbors)
!   and on which forces might be acting
         n_all_sites = 0
         n_atom_pairs = 0
         k = 0
         allocate (is_atom_seen(1:n_total_sites))
         is_atom_seen = .false.
         do i = 1, n_sites0
            if (species0(1, i) == central_species .or. central_species == 0) then
               n_sites = n_sites + 1
               do j = 1, n_neigh0(i)
                  k = k + 1
                  j2 = mod(neighbors_list0(k) - 1, n_total_sites) + 1
                  if (rjs0(k) < rcut_max .and. species_multiplicity_supercell(j2) > 0) then
                     n_atom_pairs = n_atom_pairs + 1
                     is_atom_seen(j2) = .true.
                  end if
               end do
            else
               k = k + n_neigh0(i)
            end if
         end do
         do i = 1, n_total_sites
            if (is_atom_seen(i)) then
               n_all_sites = n_all_sites + 1
            end if
         end do

!   Whether the central-atom second derivatives are wanted, known before the
!   pair loop because they read the angles.
         do_mad_xl_here = mad_ir_xl_active .and. mad_ir_xl_collect .and. is_dipole_model &
                          .and. do_derivatives .and. n_sites > 0
         do_mad_here = mad_ir_collect .and. mad_ir_need_dmu .and. is_dipole_model &
                       .and. do_derivatives .and. n_sites > 0
         do_mad_here = do_mad_here .or. do_mad_xl_here
         need_angles = do_mad_here .or. .not. soap_angles_from_vectors

!   Second, we build all the new neighbors list stuff with the correct subset of information
         allocate (n_neigh(1:n_sites))
         allocate (species_multiplicity(1:n_sites))
         allocate (species(1:max_species_multiplicity, 1:n_sites))
         allocate (neighbors_list(1:n_atom_pairs))
         allocate (rjs(1:n_atom_pairs))
         allocate (thetas(1:n_atom_pairs))
         allocate (phis(1:n_atom_pairs))
         allocate (xyz(1:3, 1:n_atom_pairs))
         allocate (mask(1:n_atom_pairs, 1:n_species))
         allocate (in_to_out_site(1:n_all_sites))
         allocate (in_to_out_pairs(1:n_atom_pairs))
         allocate (out_to_in_site(1:n_total_sites))
         in_to_out_site = 0
         in_to_out_pairs = 0
         out_to_in_site = 0
         k2 = 0
         i4 = 0
         k = 0
         i2 = 0
!   The first n_sites sites are assigned to the central sites
         do i = 1, n_sites0
            k = k + 1
            j = mod(neighbors_list0(k) - 1, n_total_sites) + 1
            if (species0(1, i) == central_species .or. central_species == 0) then
               i2 = i2 + 1
               in_to_out_site(i2) = j
               out_to_in_site(j) = i2
               species_multiplicity(i2) = species_multiplicity0(i)
               species(:, i2) = species0(:, i)
               k = k + n_neigh0(i) - 1
            else
               k = k + n_neigh0(i) - 1
            end if
         end do
         k = 0
         i2 = 0
!   Now we loop over neighbors and make sure that if a neighbor has already been registered, which
!   means its out_to_in_site /= 0, we do not update the out_to_in_site variable further
         do i = 1, n_sites0
            if (species0(1, i) == central_species .or. central_species == 0) then
               i2 = i2 + 1
               j2 = 0
               do j = 1, n_neigh0(i)
                  k = k + 1
!         We fold neighbors in the supercell back to the central unit cell
                  j3 = mod(neighbors_list0(k) - 1, n_total_sites) + 1
                  if (rjs0(k) < rcut_max .and. species_multiplicity_supercell(j3) > 0) then
                     j2 = j2 + 1
                     k2 = k2 + 1
                     rjs(k2) = rjs0(k)
!         The host list forms no angles; for their readers they are formed
!         here as build_neighbors_list would.
                     if (need_angles .and. j > 1) then
                        if (dabs(xyz0(3, k)) >= rjs0(k)) then
                           if (xyz0(3, k) > 0.d0) then
                              thetas(k2) = 0.d0
                           else
                              thetas(k2) = dacos(-1.d0)
                           end if
                        else
                           thetas(k2) = dacos(xyz0(3, k)/rjs0(k))
                        end if
                        phis(k2) = datan2(xyz0(2, k), xyz0(1, k))
                     else
                        thetas(k2) = 0.d0
                        phis(k2) = 0.d0
                     end if
                     xyz(1:3, k2) = xyz0(1:3, k)
                     in_to_out_pairs(k2) = k
                     do i3 = 1, n_species
                        mask(k2, i3) = mask0(k, i3)
                     end do
                     if (j > 1 .and. out_to_in_site(j3) == 0) then
                        i4 = i4 + 1
                        in_to_out_site(n_sites + i4) = j3
                        out_to_in_site(j3) = n_sites + i4
                        neighbors_list(k2) = out_to_in_site(j3)
                     else if (j > 1 .and. out_to_in_site(j3) /= 0) then
                        neighbors_list(k2) = out_to_in_site(j3)
                     else if (j == 1) then
                        neighbors_list(k2) = i2
                     end if
                  end if
               end do
               n_neigh(i2) = j2
            else
               k = k + n_neigh0(i)
            end if
         end do

!   Get SOAP vectors and derivatives. Cleared by the threads that will write
!   them, so the pages are first touched where they are used.
         allocate (soap(1:n_soap, 1:n_sites))
         !$omp parallel do default(none) shared(n_sites, soap) private(i)
         do i = 1, n_sites
            soap(:, i) = 0.d0
         end do
         !$omp end parallel do
!   Only the dipole model and write_derivatives need dq/dr itself; everything
!   else contracts against the expansion get_soap keeps.
         contract = do_derivatives .and. soap_contract_on .and. .not. write_derivatives .and. .not. is_dipole_model
         if (contract) then
            allocate (soap_cart_der(1:3, 1:1, 1:1))
         else if (do_derivatives) then
            allocate (soap_cart_der(1:3, 1:n_soap, 1:n_atom_pairs))
            !$omp parallel do default(none) shared(n_atom_pairs, soap_cart_der) private(k)
            do k = 1, n_atom_pairs
               soap_cart_der(:, :, k) = 0.d0
            end do
            !$omp end parallel do
         end if

!   The central-atom second derivatives have to be asked for BEFORE the
!   descriptor is built, because get_soap only produces the radial ones when it
!   is told to. Only a dipole model needs them, and only when a MAD IR bias is
!   running.
!   The extended-Lagrangian bias needs the same second derivatives; what it
!   does with them differs (see below), not whether it wants them.
         soap_hessian_enabled = do_mad_here

         if (n_sites > 0) then
            call get_soap(n_sites, n_neigh, n_species, species, species_multiplicity, n_atom_pairs, mask, rjs, &
                          thetas, phis, alpha_max, l_max, rcut_hard, rcut_soft, nf, global_scaling, &
                          atom_sigma_r, atom_sigma_r_scaling, atom_sigma_t, atom_sigma_t_scaling, &
                          amplitude_scaling, radial_enhancement, central_weight, basis, scaling_mode, do_timing, &
                          do_derivatives, compress_soap, compress_P_nonzero, compress_P_i, compress_P_j, &
                          compress_P_el, soap, soap_cart_der, contract, xyz=xyz)
         end if
         soap_hessian_enabled = .false.

!   d(total dipole)/d(atom position) for this batch, accumulated straight into
!   the run-wide per-atom array. The per-pair blocks are never stored, and
!   lambda is not needed yet -- it cannot be, since it depends on the total
!   dipole, which is only known once every batch and every rank has been
!   summed.
         if (do_mad_here) then
            allocate (mad_w(1:n_soap, 1:n_sites))
            allocate (mad_V(1:n_soap, 1:3, 1:n_sites))
            allocate (mad_wv(1:n_soap, 1:1, 1:n_sites))
            allocate (mad_hess(1:3, 1:3, 1:1, 1:n_atom_pairs))
!        The (3,3,n_all_sites) scatter target is the ACF bias's, and the whole
!        point of the extended-Lagrangian path is not to form it.
            if (.not. do_mad_xl_here) allocate (mad_dmu(1:3, 1:3, 1:n_all_sites))
            call get_soap_dipole_weights(soap, soap_cart_der, delta, zeta, n_neigh, mad_w, mad_V)
            mad_wv(1:n_soap, 1, 1:n_sites) = mad_w(1:n_soap, 1:n_sites)
            call get_soap_central_hessian(n_sites, n_neigh, n_atom_pairs, n_species, mask, rjs, &
                                          thetas, phis, l_max, rcut_hard, atom_sigma_t, &
                                          atom_sigma_t_scaling, compress_soap, compress_P_nonzero, &
                                          compress_P_i, compress_P_j, compress_P_el, soap, 1, &
                                          mad_wv, mad_hess)
            if (do_mad_xl_here) then
!           EXTENDED LAGRANGIAN. The weight w_i = sum_k g x_{k,i} is a
!           dynamical variable carried in from the previous stored frame, so it
!           already exists and is contracted here, inside the pass. Nothing of
!           size 9*n_atoms is formed and there is a third of the work in the V
!           term. This is the practical difference the formulation makes: the
!           ACF bias cannot do it, because its weight is a function of the
!           dipole this pass is still computing.
               call accumulate_mu_weighted_force(mad_ir_xl_site_w, mad_V, soap_cart_der, &
                                                 mad_hess, n_neigh, neighbors_list, &
                                                 n_all_sites, in_to_out_site, mad_ir_xl_force)
            else
               mad_dmu = 0.d0
               call accumulate_dmu_dr(mad_V, soap_cart_der, mad_hess, n_neigh, neighbors_list, &
                                      n_all_sites, mad_dmu)
               do i = 1, n_all_sites
                  i2 = in_to_out_site(i)
                  mad_ir_dmu_dr(1:3, 1:3, i2) = mad_ir_dmu_dr(1:3, 1:3, i2) + mad_dmu(1:3, 1:3, i)
               end do
            end if
            deallocate (mad_w, mad_V, mad_wv, mad_hess)
            if (allocated(mad_dmu)) deallocate (mad_dmu)
         end if

         !###---   Local property prediction   ---###!

         if (has_local_properties) then
            !call get_time(time1)
            ! We need to iterate over the number of local properties
            allocate (local_properties(1:n_sites))
            if (do_derivatives) then
               allocate (local_properties_cart_der(1:3, 1:n_atom_pairs))
            end if

            do i4 = 1, n_local_properties
               lp_der = do_derivatives .and. local_property_models(i4)%do_derivatives
               local_properties = 0.d0
               if (lp_der) then
                  local_properties_cart_der = 0.d0
               end if

               call local_property_predict(soap,&
                    & local_property_models(i4)%Qs,&
                    & local_property_models(i4)%alphas,&
                    & local_property_models(i4)%V0,&
                    & local_property_models(i4)%delta,&
                    & local_property_models(i4)%zeta, local_properties,&
                    & lp_der, soap_cart_der, n_neigh,&
                    & local_properties_cart_der,&
                    & local_property_models(i4)%zero_trunc,&
                    & trim(local_property_models(i4)%label), contract)

               ! call local_property_predict( soap, Qs, alphas, V0, delta, zeta, &
               !      local_property, do_derivatives, soap_cart_der, n_neigh_out, &
               !      local_property_cart_der )

               do i = 1, n_sites
                  i2 = in_to_out_site(i)
                  local_properties0(i2, local_property_indexes(lp_index + i4)) = &
                     local_properties0(i2, local_property_indexes(lp_index + i4)) + &
                     local_properties(i)
               end do
               if (lp_der) then
                  do k = 1, n_atom_pairs
                     k2 = in_to_out_pairs(k)
                     local_properties_cart_der0(1:3, k2, local_property_indexes(lp_index + i4)) &
                        = local_properties_cart_der0(1:3, k2, local_property_indexes(lp_index + i4)) &
                          + local_properties_cart_der(1:3, k)
                  end do
               end if
            end do

            deallocate (local_properties)
            if (do_derivatives) then
               deallocate (local_properties_cart_der)
            end if

         end if

         !###---      Dipole prediction        ---###!

         if (is_dipole_model) then
!       virial is intent(out) and is otherwise only defined inside
!       get_soap_energy_and_forces, which is skipped below for a dipole model.
!       Without this the caller would add an undefined value to virial_soap.
            virial = 0.d0
            allocate (dipoles(1:3, 1:n_sites))
            allocate (energies_dipole(1:n_sites))
            call get_soap_dipole(soap, soap_cart_der, delta, zeta, n_neigh, do_timing, &
                                 dipoles, energies_dipole)
            do i = 1, n_sites
               i2 = in_to_out_site(i)
               local_dipoles0(1:3, i2) = local_dipoles0(1:3, i2) + dipoles(1:3, i)
               energies_dipole0(i2) = energies_dipole0(i2) + energies_dipole(i)
            end do
            deallocate (dipoles, energies_dipole)
         end if

!   A dipole model's energy is a fitting artefact, not a physical energy, so it
!   must not reach energies_soap/forces_soap. Everything above still ran: the
!   descriptor and its derivatives are what the dipole was built from.
         if (do_prediction .and. .not. is_dipole_model) then
!     Get energies and forces
            allocate (energies(1:n_sites))
            energies = 0.d0
            if (do_forces) then
               allocate (forces(1:3, 1:n_all_sites))
               forces = 0.d0
            end if
            if (n_sites > 0) then
               call get_soap_energy_and_forces(soap, soap_cart_der, delta, zeta, 0.d0, &
                                               n_neigh, neighbors_list, xyz, do_forces, do_timing, &
                                               energies, forces, virial, contract)
            end if

            do i = 1, n_sites
               i2 = in_to_out_site(i)
               energies0(i2) = energies(i)
            end do
            if (do_forces) then
               do i = 1, n_all_sites
                  i2 = in_to_out_site(i)
                  forces0(1:3, i2) = forces(1:3, i)
               end do
            end if
         end if

!   This is slow, but writing to disk is even slower so who cares
         if (write_soap) then
            allocate (soap_temp(1:n_soap, 1:n_sites0))
            soap_temp = 0.d0
            do i = 1, n_sites
               i2 = in_to_out_site(i)
               soap_temp(1:n_soap, i2) = soap(1:n_soap, i)
            end do
            deallocate (soap)
            allocate (soap(1:n_soap, 1:n_sites0))
            soap = soap_temp
            deallocate (soap_temp)
         end if
         if (do_derivatives .and. write_derivatives) then
            allocate (der_neighbors(1:n_sites))
            allocate (der_neighbors_list(1:n_atom_pairs))
            der_neighbors = n_neigh
            k = 0
            do i = 1, n_sites
               do j = 1, n_neigh(i)
                  k = k + 1
                  j2 = neighbors_list(k)
                  der_neighbors_list(k) = in_to_out_site(j2)
               end do
            end do
         end if

!   Guarded on allocation rather than on do_prediction/do_forces: a dipole model
!   skips the block that allocates these.
         if (allocated(energies)) then
            deallocate (energies)
         end if
         if (allocated(forces)) then
            deallocate (forces)
         end if

         deallocate (neighbors_list, n_neigh, rjs, thetas, phis, mask, mask0, is_atom_seen)
         deallocate (species0, species_multiplicity0, species, species_multiplicity, species_multiplicity_supercell)
         deallocate (in_to_out_site, out_to_in_site, in_to_out_pairs)
         if (.not. write_soap) then
            deallocate (soap)
         end if
         if (do_derivatives .and. .not. write_derivatives) then
            deallocate (soap_cart_der)
         end if

      end subroutine get_gap_soap
#endif

!   subroutine get_gap_soap(n_total_sites, n_sites0, n_neigh0, neighbors_list0, n_species, species_types, &
!                           rjs0, thetas0, phis0, xyz0, alpha_max, l_max, n_soap, &
!                           rcut_hard, rcut_soft, nf, global_scaling, atom_sigma_r, &
!                           atom_sigma_r_scaling, atom_sigma_t, atom_sigma_t_scaling, &
!                           amplitude_scaling, radial_enhancement, central_weight, basis, &
!                           scaling_mode, do_timing, do_derivatives, do_forces, do_prediction, &
!                           write_soap, write_derivatives, compress_soap, &
!                           compress_P_nonzero, compress_P_i, compress_P_j, compress_P_el, &
!                           delta, zeta, central_species, &
!                           xyz_species, xyz_species_supercell, alphas, Qs, all_atoms, &
!                           which_atom, indices, soap, soap_cart_der, der_neighbors, der_neighbors_list, &
!                           energies0, forces0, virial,&
!                           & has_local_properties, n_atom_pairs, in_to_out_pairs,&
!                           & n_all_sites, in_to_out_site, n_neigh_out,&
!                           & n_sites_out, this_j_beg, this_j_end,&
!                           & local_properties0,&
!                           & local_properties_cart_der0  )

!     implicit none

! !   Input variables
!     real(dp), intent(in) :: rjs0(:), thetas0(:), phis0(:), xyz0(:,:), rcut_hard(:), rcut_soft(:), &
!                           nf(:), global_scaling(:), atom_sigma_r(:), atom_sigma_r_scaling(:), &
!                           atom_sigma_t(:), atom_sigma_t_scaling(:), amplitude_scaling(:), &
!                           central_weight(:), delta, zeta, alphas(:), Qs(:,:), compress_P_el(:)
!     integer, intent(in) :: n_sites0, n_neigh0(:), neighbors_list0(:), n_species, central_species, &
!                            radial_enhancement, which_atom, indices(1:3), alpha_max(:), l_max, &
!                            n_total_sites, compress_P_nonzero,&
!                            & compress_P_i(:), compress_P_j(:)
!     logical, intent(in) :: do_timing, do_derivatives, compress_soap,&
!          & do_forces, do_prediction, all_atoms, write_soap,&
!          & write_derivatives,  has_local_properties
!     character*64, intent(in) :: basis
!     character*32, intent(in) :: scaling_mode
!     character*8, intent(in) :: xyz_species(:), xyz_species_supercell(:), species_types(:)

! !   Output variables
!     real(dp), allocatable, intent(out) :: soap(:,:), soap_cart_der(:,:,:)
!     real(dp), intent(out) :: virial(1:3, 1:3)

! !   Inout variables
!     real(dp), intent(inout) :: energies0(:), forces0(:,:), local_properties0(:), local_properties_cart_der0(:,:)

! !   Internal variables
!     real(dp), allocatable :: rjs(:), thetas(:), phis(:), energies(:), forces(:,:), soap_temp(:,:), &
!                            & xyz(:,:)
!     real(dp) :: rcut_max
!     integer, allocatable :: neighbors_list(:), species_multiplicity(:), &
!                             species(:,:), species0(:,:), species_multiplicity0(:), out_to_in_site(:), &
!                             der_neighbors(:), der_neighbors_list(:)
!     integer, allocatable, intent(out) :: in_to_out_pairs(:), in_to_out_site(:), n_neigh_out(:)
!     integer, allocatable :: species_multiplicity_supercell(:)
!     integer :: n_sites, i, j, k, k2, i2, j2, n_soap, max_species_multiplicity, i3, &
!          i4, n_sites_supercell, j3, this_j_beg, this_j_end
!     integer, intent(out) :: n_atom_pairs, n_all_sites, n_sites_out
!     logical, allocatable :: mask(:,:), mask0(:,:), is_atom_seen(:)

! !   CLEAN THIS UP
!     real(dp) :: time1, time2

!     n_sites_supercell = size(xyz_species_supercell)

! !   Work out the multiplicity stuff
! !   Check if the user wants to represent one or more of the species more than once
!     max_species_multiplicity = 0
!     do i = 1, n_species
!       k = 1
!       do j = i+1, n_species
!         if( species_types(i) == species_types(j) )then
!           k = k + 1
!         end if
!       end do
!       if( k > max_species_multiplicity )then
!         max_species_multiplicity = k
!       end if
!     end do
!     n_atom_pairs = size(rjs0)
!     call assign_species_multiplicity(max_species_multiplicity, species_types, xyz_species, &
!                                      xyz_species_supercell, n_species, all_atoms, which_atom, &
!                                      indices, n_neigh0, n_atom_pairs, neighbors_list0, mask0, &
!                                      species0, species_multiplicity0, &
!                                      species_multiplicity_supercell )

! !   We need to sort out which atoms from the general neighbors list we actually keep
! !
! !   First, we just count the number of sites to keep and the number of atom pairs for allocation purposes
!     rcut_max = maxval(rcut_hard)
!     n_sites_out = 0
! !   n_all_sites are all the sites (central or else) to which this descriptor is not blind (including neighbors)
! !   and on which forces might be acting
!     n_all_sites = 0
!     n_atom_pairs = 0
!     k = 0
!     allocate( is_atom_seen(1:n_total_sites) )
!     is_atom_seen = .false.
!     do i = 1, n_sites0
!       if( species0(1, i) == central_species .or. central_species == 0 )then
!         n_sites_out = n_sites_out + 1
!         do j = 1, n_neigh0(i)
!           k = k + 1
!           j2 = mod(neighbors_list0(k)-1, n_total_sites)+1
!           if( rjs0(k) < rcut_max .and. species_multiplicity_supercell(j2) > 0 )then
!             n_atom_pairs = n_atom_pairs + 1
!             is_atom_seen(j2) = .true.
!           end if
!         end do
!       else
!         k = k + n_neigh0(i)
!       end if
!     end do
!     do i = 1, n_total_sites
!       if( is_atom_seen(i) )then
!         n_all_sites = n_all_sites + 1
!       end if
!     end do

! !   Second, we build all the new neighbors list stuff with the correct subset of information
!     allocate( n_neigh_out(1:n_sites_out) )
!     allocate( species_multiplicity(1:n_sites_out) )
!     allocate( species(1:max_species_multiplicity, 1:n_sites_out) )
!     allocate( neighbors_list(1:n_atom_pairs) )
!     allocate( rjs(1:n_atom_pairs) )
!     allocate( thetas(1:n_atom_pairs) )
!     allocate( phis(1:n_atom_pairs) )
!     allocate( xyz(1:3, 1:n_atom_pairs) )
!     allocate( mask(1:n_atom_pairs, 1:n_species) )
!     allocate( in_to_out_site(1:n_all_sites) )
!     allocate( in_to_out_pairs(1:n_atom_pairs) )
! !    allocate( out_to_in_site(1:n_sites_out0) )
!     allocate( out_to_in_site(1:n_total_sites) )
!     in_to_out_site = 0
!     in_to_out_pairs = 0
!     out_to_in_site = 0
!     k2 = 0
!     i4 = 0
!     k = 0
!     i2 = 0
! !   The first n_sites_out sites are assigned to the central sites
!     do i = 1, n_sites0
!       k = k + 1
!       j = mod(neighbors_list0(k)-1, n_total_sites) + 1
!       if( species0(1, i) == central_species .or. central_species == 0 )then
!         i2 = i2 + 1
!         in_to_out_site(i2) = j
!         out_to_in_site(j) = i2
!         species_multiplicity(i2) = species_multiplicity0(i)
!         species(:, i2) = species0(:, i)
!         k = k + n_neigh0(i) - 1
!       else
!         k = k + n_neigh0(i) - 1
!       end if
!     end do
!     k = 0
!     i2 = 0
! !   Now we loop over neighbors and make sure that if a neighbor has already been registered, which
! !   means its out_to_in_site /= 0, we do not update the out_to_in_site variable further
!     do i = 1, n_sites0
!       if( species0(1, i) == central_species .or. central_species == 0 )then
!         i2 = i2 + 1
!         j2 = 0
!         do j = 1, n_neigh0(i)
!           k = k + 1
! !         We fold neighbors in the supercell back to the central unit cell
!           j3 = mod(neighbors_list0(k)-1, n_total_sites)+1
!           if( rjs0(k) < rcut_max .and. species_multiplicity_supercell(j3) > 0 )then
!             j2 = j2 + 1
!             k2 = k2 + 1
!             rjs(k2) = rjs0(k)
!             phis(k2) = phis0(k)
!             thetas(k2) = thetas0(k)
!             xyz(1:3, k2) = xyz0(1:3, k)
!             in_to_out_pairs(k2) = k
!             do i3 = 1, n_species
!               mask(k2, i3) = mask0(k, i3)
!             end do
!             if( j > 1 .and. out_to_in_site(j3) == 0 )then
!               i4 = i4 + 1
!               in_to_out_site(n_sites_out + i4) = j3
!               out_to_in_site(j3) = n_sites_out + i4
!               neighbors_list(k2) = out_to_in_site(j3)
!             else if( j > 1 .and. out_to_in_site(j3) /= 0 )then
!               neighbors_list(k2) = out_to_in_site(j3)
!             else if( j == 1 )then
!               neighbors_list(k2) = i2
!             end if
!           end if
!         end do
!         n_neigh_out(i2) = j2
!       else
!         k = k + n_neigh0(i)
!       end if
!     end do

! !   Get SOAP vectors and derivatives:
!     allocate( soap(1:n_soap, 1:n_sites_out) )
!     soap = 0.d0
!     if( do_derivatives )then
!       allocate( soap_cart_der(1:3, 1:n_soap, 1:n_atom_pairs) )
!       soap_cart_der = 0.d0
!     end if

!     if( n_sites_out > 0 )then
!       call get_soap(n_sites_out, n_neigh_out, n_species, species, species_multiplicity, n_atom_pairs, mask, rjs, &
!                     thetas, phis, alpha_max, l_max, rcut_hard, rcut_soft, nf, global_scaling, &
!                     atom_sigma_r, atom_sigma_r_scaling, atom_sigma_t, atom_sigma_t_scaling, &
!                     amplitude_scaling, radial_enhancement, central_weight, basis, scaling_mode, do_timing, &
!                     do_derivatives, compress_soap, compress_P_nonzero, compress_P_i, compress_P_j, &
!                     compress_P_el, soap, soap_cart_der)
!     end if

! !     if( has_vdw )then
! ! !call get_time(time1)
! !       allocate( hirshfeld_v( 1:n_sites_out ) )
! !       hirshfeld_v = 0.d0
! !       if( do_derivatives )then
! !         allocate( hirshfeld_v_cart_der(1:3, 1:n_atom_pairs) )
! !         hirshfeld_v_cart_der = 0.d0
! !       end if

! !       call hirshfeld_predict( soap, vdw_Qs, vdw_alphas, vdw_V0, vdw_delta, vdw_zeta, &
! !                               hirshfeld_v, do_derivatives, soap_cart_der, n_neigh_out, &
! !                               hirshfeld_v_cart_der )
! !       do i = 1, n_sites_out
! !         i2 = in_to_out_site(i)
! !         hirshfeld_v0(i2) = hirshfeld_v(i)
! !       end do
! !       if( do_derivatives )then
! !         do k = 1, n_atom_pairs
! !           k2 = in_to_out_pairs(k)
! !           hirshfeld_v_cart_der0(1:3, k2) = hirshfeld_v_cart_der(1:3, k)
! !         end do
! !       end if

! !       deallocate( hirshfeld_v )
! !       if( do_derivatives )then
! !         deallocate( hirshfeld_v_cart_der )
! !       end if
! ! !call get_time(time2)
! ! !write(*,*) "hirshfeld_v time =", time2-time1, "seconds"
! !     end if

!     if( has_local_properties )then
! !call get_time(time1)
!        allocate( local_properties( 1:n_sites_out, 1:n_local_properties ) )

! !call get_time(time2)
! !write(*,*) "hirshfeld_v time =", time2-time1, "seconds"
!    end if

!     if( do_prediction )then
! !     Get energies and forces
!       allocate( energies(1:n_sites_out) )
!       energies = 0.d0
!       if( do_forces )then
!         allocate( forces(1:3, 1:n_all_sites) )
!         forces = 0.d0
!       end if
!       if( n_sites_out > 0 )then
!         call get_soap_energy_and_forces(soap, soap_cart_der, alphas, delta, zeta, 0.d0, Qs, &
!                                         n_neigh_out, neighbors_list, xyz, do_forces, do_timing, &
!                                         energies, forces, virial)
!       end if

! !   This is slow, but writing to disk is even slower so who cares
!     if( write_soap )then
!       allocate( soap_temp(1:n_soap, 1:n_sites0) )
!       soap_temp = 0.d0
!       do i = 1, n_sites_out
!         i2 = in_to_out_site(i)
!         soap_temp(1:n_soap, i2) = soap(1:n_soap, i)
!       end do
!       deallocate( soap )
!       allocate( soap(1:n_soap, 1:n_sites0) )
!       soap = soap_temp
!       deallocate( soap_temp )
!     end if
!     if( do_derivatives .and. write_derivatives )then
!       allocate( der_neighbors(1:n_sites_out) )
!       allocate( der_neighbors_list(1:n_atom_pairs) )
!       der_neighbors = n_neigh_out
!       k = 0
!       do i = 1, n_sites_out
!         do j = 1, n_neigh_out(i)
!           k = k + 1
!           j2 = neighbors_list(k)
!           der_neighbors_list(k) = in_to_out_site(j2)
!         end do
!       end do
!     end if

!     deallocate( neighbors_list, rjs, thetas, phis, mask, mask0, is_atom_seen )
!     deallocate( species0, species_multiplicity0, species, species_multiplicity, species_multiplicity_supercell )
!     if(.not. has_local_properties )then
!        deallocate( in_to_out_site, out_to_in_site , in_to_out_pairs, n_neigh_out )
!     else
!        deallocate(out_to_in_site)
!     end if

      subroutine get_local_properties(soap, Qs, alphas, V0, delta, zeta, &
                                    local_property0, do_derivatives, soap_cart_der, n_neigh_out, &
                                    local_property_cart_der0, n_atom_pairs,&
                                    & in_to_out_pairs, n_all_sites,&
                                    & in_to_out_site, n_sites_out)

         real(dp), allocatable, intent(in) :: soap(:, :)
         real(dp), allocatable, intent(in) :: soap_cart_der(:, :, :)
         real(dp), intent(in) :: Qs(:, :)
         real(dp), intent(in) :: alphas(:)
         real(dp), intent(in) :: zeta
         real(dp), intent(in) :: delta
         real(dp), intent(in) :: V0
         real(dp), intent(inout) :: local_property0(:)
         real(dp), intent(inout) :: local_property_cart_der0(:, :)
         real(dp), allocatable :: local_property(:)
         real(dp), allocatable :: local_property_cart_der(:, :)
         integer, intent(in) :: n_atom_pairs
         integer, intent(in) :: in_to_out_pairs(:)
         integer, intent(in) :: n_all_sites
         integer, intent(in) :: in_to_out_site(:)
         integer, intent(in) :: n_neigh_out(:)
         integer, intent(in) :: n_sites_out
         logical, intent(in) :: do_derivatives

         allocate (local_property(1:n_sites_out))
         local_property = 0.d0
         if (do_derivatives) then
            allocate (local_property_cart_der(1:3, 1:n_atom_pairs))
            local_property_cart_der = 0.d0
         end if

         call local_property_predict(soap, Qs, alphas, V0, delta, zeta, &
                                     local_property, do_derivatives, soap_cart_der, n_neigh_out, &
                                     local_property_cart_der)
         do i = 1, n_sites_out
            i2 = in_to_out_site(i)
            local_property0(i2) = local_property(i)
         end do
         if (do_derivatives) then
            do k = 1, n_atom_pairs
               k2 = in_to_out_pairs(k)
               local_property_cart_der0(1:3, k2) = local_property_cart_der(1:3, k)
            end do
         end if

         deallocate (local_property)
         if (do_derivatives) then
            deallocate (local_property_cart_der)
         end if
      end subroutine get_local_properties

   end module
