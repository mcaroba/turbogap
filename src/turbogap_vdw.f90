! Copyright (c) 2020-2026 by Albert Bartok and Miguel Caro
!
! van der Waals / many-body dispersion phase of the TurboGAP driver.
!
! This is a verbatim lift of the block that used to sit inline in
! turbogap.f90 between the "Compute vdW energies and forces" comment and its
! matching end if. Nothing about the computation changed; the point of the
! move is that 29 arrays which the main program declared, but which only this
! block ever touched, are now locals here and are gone from the driver's
! ~300-variable shared scope.
!
! The argument list is long. That is not the end state -- it is what remains
! once the block-local variables are removed, and it is what bundling the
! energy/force/virial families into a derived type is meant to collapse. It is
! left explicit here so that this commit is a pure move and can be reviewed
! as one.

module turbogap_vdw

   use kinds

   use timing
   use types
   use vdw
   use misc
   use turbogap_comm, only: comm_t, comm_bcast, comm_sum_all
   use mbd_nl, only: mbd_nl_clusters_t, mbd_nl_gather, mbd_nl_solve, mbd_nl_scatter, mbd_nl_take, mbd_nl_tail, &
                     mbd_nl_lp_forces
   use error, only: turbogap_abort
   use turbogap_structure, only: state_t
   use turbogap_results, only: results_t
   use turbogap_loop, only: loop_t
#ifdef _MPIF90
   use mpi
   use mpi_helper
#endif

   implicit none

   private
   public :: vdw_state
   public :: compute_vdw
   public :: compute_mbd_nl
   public :: vdw_read_ts_scaling
   public :: vdw_write_ts_scaling

   logical, save :: mbd_device_told = .false.

! Persistent state of the ts+mbd correction.
!
! These buffers deliberately outlive a single call: the MBD correction is
! recomputed only every mbd_correction_freq steps and reused in between, so
! their contents must survive from one call to the next. As locals of the main
! program that requirement was invisible, and it is exactly what the crash in
! tests/regression/KNOWN_ISSUES.md is -- the allocation and the consumer branch
! on the same modulo() expression, so in predict mode the consumer runs having
! never been allocated. Naming the lifetime is the first step to fixing it.
   type :: vdw_state
      real(dp), allocatable :: this_energies_vdw_corr(:)
      real(dp), allocatable :: this_forces_vdw_corr(:, :)
      real(dp), allocatable :: this_local_virial_vdw_diag_corr(:, :)
      real(dp) :: this_virial_vdw_corr(1:3, 1:3) = 0.d0
      real(dp) :: virial_vdw_corr(1:3, 1:3) = 0.d0
   end type vdw_state

!  MBD-NL on the device and the host threads at once (GPU build): clusters per second of each, running estimates that
!  set the device's share when vdw_nl_device_share is negative.
   real(dp) :: mbd_nl_rate_device = 0.0_dp
   real(dp) :: mbd_nl_rate_host = 0.0_dp

contains

   subroutine compute_vdw(params, has_vdw, n_sites, n_neigh, neighbors_list, &
                          neighbor_species, rjs, xyz, local_properties, local_properties_cart_der, &
                          vdw_lp_index, i_beg, i_end, j_beg, j_end, n_atom_pairs_by_rank, &
                          site_in_rank, indices, rank, ntasks, md_istep, state, &
                          energies_vdw, forces_vdw, virial_vdw, local_virial_vdw_diag, &
                          this_energies_vdw, this_forces_vdw, this_virial_vdw, &
                          this_local_virial_vdw_diag, energies_vdw_corr, forces_vdw_corr, &
                          local_virial_vdw_diag_corr, mbd_ts_scaling, this_mbd_ts_scaling, &
                          update_mbd_ts_scaling, time)

      implicit none

!   Input
      type(input_parameters), intent(in) :: params
      logical, intent(in) :: has_vdw
      integer, intent(in) :: n_sites
      integer, intent(in) :: vdw_lp_index
      integer, intent(in) :: i_beg
      integer, intent(in) :: i_end
      integer, intent(in) :: j_beg
      integer, intent(in) :: j_end
      integer, intent(in) :: rank
      integer, intent(in) :: ntasks
      integer, intent(in) :: md_istep
      integer, intent(in) :: n_neigh(:)
      integer, intent(in) :: neighbors_list(:)
      integer, intent(in) :: neighbor_species(:)
      integer, intent(in) :: n_atom_pairs_by_rank(:)
      integer, intent(in) :: site_in_rank(:)
      integer, intent(in) :: indices(1:3)
      real(dp), intent(in) :: rjs(:)
      real(dp), intent(in) :: xyz(:, :)
      real(dp), intent(in) :: local_properties(:, :)
      real(dp), intent(in) :: local_properties_cart_der(:, :, :)

!   Correction state, persistent across calls
      type(vdw_state), intent(inout) :: state

!   Output
      real(dp), allocatable, intent(inout) :: energies_vdw(:)
      real(dp), allocatable, intent(inout) :: forces_vdw(:, :)
      real(dp), allocatable, intent(inout) :: local_virial_vdw_diag(:, :)
      real(dp), intent(inout) :: virial_vdw(1:3, 1:3)
      real(dp), intent(inout) :: this_virial_vdw(1:3, 1:3)
      real(dp), allocatable, intent(inout) :: this_energies_vdw(:)
      real(dp), allocatable, intent(inout) :: this_forces_vdw(:, :)
      real(dp), allocatable, intent(inout) :: this_local_virial_vdw_diag(:, :)
      real(dp), allocatable, intent(inout) :: energies_vdw_corr(:)
      real(dp), allocatable, intent(inout) :: forces_vdw_corr(:, :)
      real(dp), allocatable, intent(inout) :: local_virial_vdw_diag_corr(:, :)
      real(dp), allocatable, intent(inout) :: mbd_ts_scaling(:)
      real(dp), allocatable, intent(inout) :: this_mbd_ts_scaling(:)
      logical, intent(inout) :: update_mbd_ts_scaling
      type(times_t), intent(inout) :: time

!   Local. Every one of these was previously a variable of the main program
!   that no other part of it referenced.
      real(dp), allocatable :: v_neigh_vdw(:)
      real(dp), allocatable :: alpha_SCS(:)
      real(dp), allocatable :: omega_SCS(:)
      real(dp), allocatable :: alpha_SCS_grad(:, :)
      real(dp), allocatable :: this_alpha_SCS(:)
      real(dp), allocatable :: this_omega_SCS(:)
      real(dp), allocatable :: c6_scs(:)
      real(dp), allocatable :: r0_scs(:)
      real(dp), allocatable :: alpha0_scs(:)
      real(dp), allocatable :: S_xyz_inv(:, :)
      real(dp), allocatable :: hirshfeld_v_cart_der_send(:, :)
      real(dp), allocatable :: hirshfeld_v_cart_der_receive(:, :)
      real(dp), allocatable :: hirshfeld_v_cart_der_ji(:, :)
      integer, allocatable :: hirshfeld_transfer(:, :)
      integer, allocatable :: this_hirshfeld_transfer(:)
      integer, allocatable :: i_send(:)
      integer, allocatable :: j_send(:)
      integer, allocatable :: k_array(:)
      integer, allocatable :: k_start(:)
      integer, allocatable :: i_receive(:)
      integer, allocatable :: j_receive(:)
      integer, allocatable :: send_count(:)
      integer, allocatable :: send_disp(:)
      integer, allocatable :: hirshfeld_disp(:)
      integer :: i
      integer :: j
      integer :: k
      integer :: i2
      integer :: j2
      integer :: k2
      integer :: n
      integer :: jx
      integer :: jy
      integer :: jz
      integer :: ierr
      logical :: include_2b
      logical :: is_correction_step
!   Scratch timers for the commented-out stage timings inside the block. The
!   main program's time1/time2 were used for this before; both are written
!   before they are next read there, so nothing depended on the clobbering.
      real(dp) :: time1
      real(dp) :: time2

      if (has_vdw .and. (params%do_prediction) &
          .and. (params%vdw_type == "ts" .or. params%vdw_type == "mbd" .or. params%vdw_type == "ts+mbd")) then
         call time_start(time%vdw, "vdw")

!          Does this call recompute the ts+mbd correction, or reuse the one a
!          previous call stored? The reuse half of that cycle only means
!          anything during MD, where there was a previous step to store it.
!          predict and mc leave md_istep at -1, and modulo(-1, freq) is
!          non-zero for every freq > 1, so spelling this test as the modulo
!          alone sent them down the reuse path with nothing stored: reading
!          correction buffers the recompute branch had never allocated, and
!          an mbd_ts_scaling nobody had initialised. Outside MD there is no
!          cycle to be part of, so every call recomputes.
!
!          For md_istep >= 0 this is exactly the old expression, so the MD
!          path is unchanged. It is computed once because it used to be
!          spelled out at six sites that all had to agree, and the crash was
!          two of them disagreeing about whether the buffers existed.
         is_correction_step = (md_istep < 0) .or. &
                              (modulo(md_istep, params%mbd_correction_freq) == 0)
#ifdef _MPIF90
         allocate (this_energies_vdw(1:n_sites))
         this_energies_vdw = 0.d0
         if (params%do_forces) then
            allocate (this_forces_vdw(1:3, 1:n_sites))
            allocate (this_local_virial_vdw_diag(1:3, 1:n_sites))
            this_forces_vdw = 0.d0
            this_virial_vdw = 0.d0
            this_local_virial_vdw_diag = 0.d0
         end if
#endif
! TEST COMMENT THIS OUT
!        call mpi_reduce(local_properties(:,vdw_lp_index), this_local_properties(:,vdw_lp_index), n_sites, &
!                        MPI_DOUBLE_PRECISION, MPI_SUM, 0, MPI_COMM_WORLD, ierr)
!        if( params%do_forces )then
!         I'm not sure if this is necessary at all... CHECK
!          call mpi_reduce(hirshfeld_v_cart_der, this_hirshfeld_v_cart_der, 3*n_atom_pairs, MPI_DOUBLE_PRECISION, MPI_SUM, &
!                          0, MPI_COMM_WORLD, ierr)
!          hirshfeld_v_cart_der = this_hirshfeld_v_cart_der
!        end if
!        local_properties(:,vdw_lp_index) = this_local_properties(:,vdw_lp_index)
!        call mpi_bcast(local_properties(:,vdw_lp_index), n_sites, MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, ierr)
!       HERE WE TRANSFER THE HIRSHFELD VOLUME GRADIENTS IF NEEDED FOR SCS
!       Putting this outside the if condition to avoid segfaults for vdw_hirsh_grad = .false.
         if (allocated(hirshfeld_v_cart_der_ji)) deallocate (hirshfeld_v_cart_der_ji)
         allocate (hirshfeld_v_cart_der_ji(1:3, 1:n_atom_pairs_by_rank(rank + 1)))
         hirshfeld_v_cart_der_ji = 0.d0
!        Only MBD reads the transferred gradients; TS uses each pair's own.
         if (params%do_forces .and. params%vdw_hirsh_grad .and. params%vdw_type /= "ts") then
            allocate (hirshfeld_transfer(1:ntasks, 1:ntasks))
            allocate (this_hirshfeld_transfer(1:ntasks))
            this_hirshfeld_transfer = 0
            hirshfeld_transfer = 0
            do i = 1, n_atom_pairs_by_rank(rank + 1)
!           j is the atom's index in the supercell, use mod() to wrap it back to the unit cell
               j = neighbors_list(i)
               k = site_in_rank(mod(j - 1, n_sites) + 1)
!           Transfer only those derivatives that are not zero
               if (.not. all(abs(local_properties_cart_der(1:3, i, vdw_lp_index)) < 1.d-20)) then
!             rank = rank sends another derivative to rank = k
                  this_hirshfeld_transfer(k + 1) = this_hirshfeld_transfer(k + 1) + 1
               end if
            end do
#ifdef _MPIF90
            call mpi_allgather(this_hirshfeld_transfer, ntasks, MPI_INTEGER, hirshfeld_transfer, ntasks, &
                               MPI_INTEGER, MPI_COMM_WORLD, ierr)
#else
            hirshfeld_transfer(1:ntasks, 1) = this_hirshfeld_transfer(1:ntasks)
#endif
!         Now we repeat the operation above but actually populating the array that is to be scattered by this rank.
!         The gradients are stored in hirshfeld_v_cart_der_send in such a way that contiguous blocks of memory
!         are going to be sent to the same rank
!         i_send stores the *central* atom's index; j_send stores the neighbor atom's index
            allocate (hirshfeld_v_cart_der_send(1:3, 1:sum(hirshfeld_transfer(1:ntasks, rank + 1))))
            allocate (i_send(1:sum(hirshfeld_transfer(1:ntasks, rank + 1))))
            allocate (j_send(1:sum(hirshfeld_transfer(1:ntasks, rank + 1))))
            allocate (k_array(1:ntasks))
            k = 0
!         This points to the part of hirshfeld_v_cart_der_send where gradients are to be put
            k_array = 0
            do i = 2, ntasks
               k_array(i) = k_array(i - 1) + this_hirshfeld_transfer(i - 1)
            end do
            do i = i_beg, i_end
               do j = 1, n_neigh(i)
                  k = k + 1
                  if (j == 1) then
                     i2 = neighbors_list(k)
                  end if
                  j2 = neighbors_list(k)
                  k2 = site_in_rank(mod(j2 - 1, n_sites) + 1)
                  if (.not. all(abs(local_properties_cart_der(1:3, k, vdw_lp_index)) < 1.d-20)) then
!               Roll the pointer for rank k2 by 1
                     k_array(k2 + 1) = k_array(k2 + 1) + 1
                     hirshfeld_v_cart_der_send(1:3, k_array(k2 + 1)) = local_properties_cart_der(1:3, k, vdw_lp_index)
!               i2 and j2 are "supercell" indices, although i2 is always also a primitive unit cell index
                     i_send(k_array(k2 + 1)) = i2
                     j_send(k_array(k2 + 1)) = j2
                  end if
               end do
            end do
!         Here we allocate the arrays where we're going to put the received data
            allocate (hirshfeld_v_cart_der_receive(1:3, 1:sum(hirshfeld_transfer(rank + 1, 1:ntasks))))
            allocate (i_receive(1:sum(hirshfeld_transfer(rank + 1, 1:ntasks))))
            allocate (j_receive(1:sum(hirshfeld_transfer(rank + 1, 1:ntasks))))
!         Do the communication | THIS IS SLOW, BUT A RELATIVELY STRAIGHTFORWARD WAY TO IMPLEMENT IT
!                                CHECK POSSIBLE WAYS TO SPEED THIS UP (REDUCE COMMUNICATION)
!         One all-to-all per array. Rank r's block for rank k is
!         hirshfeld_transfer(k+1, r+1) long, and the received blocks are laid
!         out by source rank, which is the layout the inverse mapping below reads
!         through hirshfeld_disp.
            allocate (hirshfeld_disp(1:ntasks))
            allocate (send_count(1:ntasks))
            allocate (send_disp(1:ntasks))
            send_count = hirshfeld_transfer(1:ntasks, rank + 1)
            send_disp(1) = 0
            hirshfeld_disp(1) = 0
            do j = 2, ntasks
               send_disp(j) = send_disp(j - 1) + send_count(j - 1)
               hirshfeld_disp(j) = hirshfeld_disp(j - 1) + hirshfeld_transfer(rank + 1, j - 1)
            end do
#ifdef _MPIF90
            call mpi_alltoallv(hirshfeld_v_cart_der_send, 3*send_count, 3*send_disp, MPI_DOUBLE_PRECISION, &
                               hirshfeld_v_cart_der_receive, 3*hirshfeld_transfer(rank + 1, 1:ntasks), 3*hirshfeld_disp, &
                               MPI_DOUBLE_PRECISION, MPI_COMM_WORLD, ierr)
            call mpi_alltoallv(i_send, send_count, send_disp, MPI_INTEGER, &
                               i_receive, hirshfeld_transfer(rank + 1, 1:ntasks), hirshfeld_disp, &
                               MPI_INTEGER, MPI_COMM_WORLD, ierr)
            call mpi_alltoallv(j_send, send_count, send_disp, MPI_INTEGER, &
                               j_receive, hirshfeld_transfer(rank + 1, 1:ntasks), hirshfeld_disp, &
                               MPI_INTEGER, MPI_COMM_WORLD, ierr)
#else
            hirshfeld_v_cart_der_receive = hirshfeld_v_cart_der_send
            i_receive = i_send
            j_receive = j_send
#endif
            deallocate (send_count, send_disp)
!         Now we do the inverse mapping so that we know where to find grad_i(nu_j). Things to note:
!         *) On this rank, the central atom is i and the neighbor is j
!         *) i_receive and j_receive contain central and neighbor atoms from the point of view of the rank that
!            sent them. We do need to swap i and j
!         *) We need to consider that for this rank j can be > n_sites if a supercell was used to construct the
!            neighbors list. Therefore, local-rank (i,j) can correspond to a different (j',i') on the remote
!            rank. i <= n_sites and j' <= n_sites, but that's only necessarily true for j and i' modulo n_sites.
!            The (i,j) and (j',i') tuples need their two elements to be separated by the same distance to be
!            equivalent (in addition to being equal modulo n_sites)
!
!         First, reduce the indices to those native to the local rank
            k = 0
            do i = 1, ntasks
               do j = hirshfeld_disp(i) + 1, hirshfeld_disp(i) + hirshfeld_transfer(rank + 1, i)
                  k = k + 1
                  i2 = i_receive(k)
                  j2 = j_receive(k)
                  jx = modulo((j2 - 1)/n_sites, indices(1))
                  jy = modulo((j2 - 1)/(indices(1)*n_sites), indices(2))
                  jz = modulo((j2 - 1)/(indices(1)*indices(2)*n_sites), indices(3))
!             This reduces j2 to the primitive unit cell
                  j_receive(k) = j2 - jx*n_sites - jy*indices(1)*n_sites - jz*indices(1)*indices(2)*n_sites
!             Now we need to provide the correct supercell tag for i2 !!!!!!!!!!!!!!!!!!!!! NOT SURE IF THIS IS CORRECT!!!!!
!              i_receive(k) = i2 + jx*n_sites + jy*indices(1)*n_sites + jz*indices(1)*indices(2)*n_sites
                  i_receive(k) = i2 + modulo(-jx, indices(1))*n_sites + modulo(-jy, indices(2))*indices(1)*n_sites &
                                 + modulo(-jz, indices(3))*indices(1)*indices(2)*n_sites
               end do
            end do
!         Now we need to map the position in the big hirshfeld_v_cart_der array to those in the hirshfeld_v_cart_der_receive array
!         NOTE THIS ARRAY INDEX DOES NOT START BY 1
            allocate (k_start(i_beg:i_end))
            k = 1
            do i = i_beg, i_end
               k_start(i) = k
               k = k + n_neigh(i)
            end do
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! FIX: PUT THE DEALLOCATION AFTER MBD COMPUTATION
            !if( allocated(hirshfeld_v_cart_der_ji) )deallocate( hirshfeld_v_cart_der_ji )
            !allocate( hirshfeld_v_cart_der_ji(1:3, 1:n_atom_pairs_by_rank(rank+1)) )
            !hirshfeld_v_cart_der_ji = 0.d0
            do k2 = 1, size(i_receive)
!           These indices are inverted here
               j = i_receive(k2)
               i = j_receive(k2)
               do k = k_start(i), k_start(i) + n_neigh(i) - 1
                  j2 = neighbors_list(k)
                  if (j == j2) then
                     hirshfeld_v_cart_der_ji(1:3, k) = hirshfeld_v_cart_der_receive(1:3, k2)
                  end if
               end do
            end do
            deallocate (this_hirshfeld_transfer, hirshfeld_transfer, hirshfeld_v_cart_der_send, i_send, j_send, &
                        k_array, hirshfeld_v_cart_der_receive, i_receive, j_receive, hirshfeld_disp, k_start)
         end if

         if (params%vdw_type == "ts+mbd" .and. is_correction_step) then
!        if( allocated(state%this_energies_vdw_corr) )deallocate( state%this_energies_vdw_corr, this_mbd_ts_scaling )
            if (allocated(state%this_energies_vdw_corr)) deallocate (state%this_energies_vdw_corr)
            allocate (state%this_energies_vdw_corr(1:n_sites))
            state%this_energies_vdw_corr = 0.d0
            if (params%do_forces) then
           if (allocated(state%this_forces_vdw_corr)) deallocate (state%this_forces_vdw_corr, state%this_local_virial_vdw_diag_corr)
               allocate (state%this_forces_vdw_corr(1:3, 1:n_sites))
               state%this_forces_vdw_corr = 0.d0
               allocate (state%this_local_virial_vdw_diag_corr(1:3, 1:n_sites))
               state%this_local_virial_vdw_diag_corr = 0.d0
            end if
         else if (params%vdw_type == "ts") then
            if (allocated(this_mbd_ts_scaling)) deallocate (this_mbd_ts_scaling)
            allocate (this_mbd_ts_scaling(1:n_sites))
            this_mbd_ts_scaling = 1.d0
#ifndef _MPIF90
            mbd_ts_scaling = 1.d0
#endif
         end if

         if (.not. allocated(v_neigh_vdw)) allocate (v_neigh_vdw(1:j_end - j_beg + 1))
         v_neigh_vdw = 0.d0
         k = 0
         if (params%vdw_type == "ts" .or. params%vdw_type == "ts+mbd" .or. params%vdw_type == "mbd") then
            do i = i_beg, i_end
               do j = 1, n_neigh(i)
                  !           I'm not sure if this is necessary or neighbors_list is already bounded between 1 and n_sites -> CHECK THIS
                  j2 = mod(neighbors_list(j_beg + k) - 1, n_sites) + 1
                  k = k + 1
                  !                 v_neigh_vdw(k) = hirshfeld_v(j2)
                  v_neigh_vdw(k) = local_properties(j2, vdw_lp_index)
               end do
            end do
         end if
! TODO: change this back to get_ts_energy_and_forces and implement call for mbd energy
         if (params%vdw_type == "ts" .or. params%vdw_type == "ts+mbd") then
            call get_ts_energy_and_forces(local_properties(i_beg:i_end, vdw_lp_index), &
                  & local_properties_cart_der(1:3, j_beg:j_end, vdw_lp_index), &
                  n_neigh(i_beg:i_end), neighbors_list(j_beg:j_end), &
                  neighbor_species(j_beg:j_end), &
                  params%vdw_rcut, params%vdw_buffer, &
                  params%vdw_rcut_inner, params%vdw_buffer_inner, &
                  rjs(j_beg:j_end), xyz(1:3, j_beg:j_end), v_neigh_vdw, &
                  params%vdw_sr, params%vdw_d, params%vdw_c6_ref, params%vdw_r0_ref, &
                  params%vdw_alpha0_ref, params%do_forces, &
                  params%poly_cut_xmin, params%poly_cut_xmax, &
#ifdef _MPIF90
                  this_energies_vdw(i_beg:i_end), this_forces_vdw, this_virial_vdw, &
                  this_local_virial_vdw_diag, this_mbd_ts_scaling)
#else
            energies_vdw(i_beg:i_end), forces_vdw, virial_vdw, local_virial_vdw_diag, &
               mbd_ts_scaling)
#endif
            if (.not. (params%vdw_type == "ts+mbd" .and. is_correction_step)) then
               deallocate (v_neigh_vdw)
            end if
! TESTING FOR MERGING
!write(*,*) "local_properties", local_properties(i_beg:i_end,vdw_lp_index)
!write(*,*) "this_energies_vdw", this_energies_vdw
         end if
         if (params%vdw_type == "mbd" .or. &
             (params%vdw_type == "ts+mbd" .and. is_correction_step)) then
            if (params%vdw_type == "ts+mbd" .and. is_correction_step) then
#ifdef _MPIF90
!            state%this_energies_vdw_corr(i_beg:i_end) = this_energies_vdw(i_beg:i_end)
               state%this_energies_vdw_corr = this_energies_vdw
               state%this_forces_vdw_corr = this_forces_vdw
               state%this_virial_vdw_corr = this_virial_vdw
               state%this_local_virial_vdw_diag_corr = this_local_virial_vdw_diag
               this_energies_vdw = 0.d0
               this_forces_vdw = 0.d0
               this_virial_vdw = 0.d0
               this_local_virial_vdw_diag = 0.d0
#else
!            energies_vdw_corr(i_beg:i_end) = energies_vdw(i_beg:i_end)
               energies_vdw_corr = energies_vdw
               forces_vdw_corr = forces_vdw
               state%virial_vdw_corr = virial_vdw
               local_virial_vdw_diag_corr = local_virial_vdw_diag
               energies_vdw = 0.d0
               forces_vdw = 0.d0
               virial_vdw = 0.d0
               local_virial_vdw_diag = 0.d0
#endif
            end if
            allocate (alpha_SCS(1:n_sites))
            allocate (this_alpha_SCS(1:n_sites))
            allocate (omega_SCS(1:n_sites))
            allocate (this_omega_SCS(1:n_sites))
            alpha_SCS = 0.d0
            omega_SCS = 0.d0
            this_alpha_SCS = 0.d0
            this_omega_SCS = 0.d0
            allocate (alpha_SCS_grad(1:n_sites, 1:3))
            allocate (c6_scs(1:j_end - j_beg + 1))
            allocate (r0_scs(1:j_end - j_beg + 1))
            allocate (alpha0_scs(1:j_end - j_beg + 1))
            call get_time(time1)
            mbd_device_on = params%vdw_mbd_device
            mbd_device_min_pairs = params%vdw_mbd_device_min_pairs
            call get_scs_polarizabilities(n_neigh(i_beg:i_end), neighbors_list(j_beg:j_end), &
                                          neighbor_species(j_beg:j_end), &
                                          params%vdw_scs_rcut, params%vdw_buffer, &
                                          rjs(j_beg:j_end), xyz(1:3, j_beg:j_end), v_neigh_vdw, &
                                          params%vdw_sr_mbd, params%vdw_d_mbd, params%vdw_c6_ref, params%vdw_r0_ref, &
                                          params%vdw_alpha0_ref, &
                                          params%vdw_polynomial, params%vdw_omega_ref, &
                                          alpha_SCS(i_beg:i_end), omega_SCS(i_beg:i_end), &
#ifdef _MPIF90
                                          this_forces_vdw)
#else
            forces_vdw)
#endif
            call get_time(time2)
            call get_time(time1)

#ifdef _MPIF90
            call mpi_reduce(alpha_SCS, this_alpha_SCS, n_sites, MPI_DOUBLE_PRECISION, MPI_SUM, 0, MPI_COMM_WORLD, ierr)
            alpha_SCS = this_alpha_SCS
            call mpi_bcast(alpha_SCS, n_sites, MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, ierr)
            call mpi_reduce(omega_SCS, this_omega_SCS, n_sites, MPI_DOUBLE_PRECISION, MPI_SUM, 0, MPI_COMM_WORLD, ierr)
            omega_SCS = this_omega_SCS
            call mpi_bcast(omega_SCS, n_sites, MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, ierr)
#endif

            call get_time(time2)

            call get_time(time1)
            if (params%vdw_2b_rcut > params%vdw_mbd_rcut) then ! Call 2b version if primary 2b cut-off is larger than primary mbd cut-off
               include_2b = .true.
               call get_mbd_energies_and_forces(hirshfeld_v_cart_der_ji(1:3, j_beg:j_end), &
                                                n_neigh(i_beg:i_end), neighbors_list(j_beg:j_end), &
                                                neighbor_species(j_beg:j_end), &
                                                params%vdw_scs_rcut, params%vdw_loc_rcut, params%vdw_2b_rcut, &
                                                params%vdw_2b_rcut2, &
                                                params%vdw_buffer, &
                                                rjs(j_beg:j_end), xyz(1:3, j_beg:j_end), v_neigh_vdw, &
                                                params%vdw_sr_mbd, params%vdw_d_mbd, params%vdw_c6_ref, params%vdw_r0_ref, &
                                                params%vdw_alpha0_ref, params%vdw_mbd_grad, params%vdw_hirsh_grad, &
                                                params%vdw_polynomial, params%do_nnls, params%vdw_mbd_nfreq, &
                                                2, params%vdw_mbd_cent_appr, &
                                                params%vdw_omega_ref, alpha_SCS, omega_SCS, include_2b, &
                                                params%poly_cut_xmin, params%poly_cut_xmax, &
#ifdef _MPIF90
                                                this_energies_vdw(i_beg:i_end), this_forces_vdw, this_virial_vdw, &
                                                this_local_virial_vdw_diag)
#else
               energies_vdw(i_beg:i_end), forces_vdw, virial_vdw, local_virial_vdw_diag)
#endif
               if (params%vdw_mbd_norder > 2) then ! Call 3b+ version if maximum body order > 2, otherwise only 2b with SCS polarizabilities is included
                  include_2b = .false.
                  call get_mbd_energies_and_forces(hirshfeld_v_cart_der_ji(1:3, j_beg:j_end), &
                                                   n_neigh(i_beg:i_end), neighbors_list(j_beg:j_end), &
                                                   neighbor_species(j_beg:j_end), &
                                                   params%vdw_scs_rcut, params%vdw_loc_rcut, params%vdw_mbd_rcut, &
                                                   params%vdw_mbd_rcut2, &
                                                   params%vdw_buffer, &
                                                   rjs(j_beg:j_end), xyz(1:3, j_beg:j_end), v_neigh_vdw, &
                                                   params%vdw_sr_mbd, params%vdw_d_mbd, params%vdw_c6_ref, params%vdw_r0_ref, &
                                                   params%vdw_alpha0_ref, params%vdw_mbd_grad, params%vdw_hirsh_grad, &
                                                   params%vdw_polynomial, params%do_nnls, params%vdw_mbd_nfreq, &
                                                   params%vdw_mbd_norder, params%vdw_mbd_cent_appr, &
                                                   params%vdw_omega_ref, alpha_SCS, omega_SCS, include_2b, &
                                                   params%poly_cut_xmin, params%poly_cut_xmax, &
#ifdef _MPIF90
                                                   this_energies_vdw(i_beg:i_end), this_forces_vdw, this_virial_vdw, &
                                                   this_local_virial_vdw_diag)
#else
                  energies_vdw(i_beg:i_end), forces_vdw, virial_vdw, local_virial_vdw_diag)
#endif
               end if
            else ! If 2b cut-off <= mbd cut-off, just execute normally with 2b and 3b+ for same cut-off
               include_2b = .true.
               call get_mbd_energies_and_forces(hirshfeld_v_cart_der_ji(1:3, j_beg:j_end), &
                                                n_neigh(i_beg:i_end), neighbors_list(j_beg:j_end), &
                                                neighbor_species(j_beg:j_end), &
                                                params%vdw_scs_rcut, params%vdw_loc_rcut, params%vdw_mbd_rcut, &
                                                params%vdw_mbd_rcut2, &
                                                params%vdw_buffer, &
                                                rjs(j_beg:j_end), xyz(1:3, j_beg:j_end), v_neigh_vdw, &
                                                params%vdw_sr_mbd, params%vdw_d_mbd, params%vdw_c6_ref, params%vdw_r0_ref, &
                                                params%vdw_alpha0_ref, params%vdw_mbd_grad, params%vdw_hirsh_grad, &
                                                params%vdw_polynomial, params%do_nnls, params%vdw_mbd_nfreq, &
                                                params%vdw_mbd_norder, params%vdw_mbd_cent_appr, &
                                                params%vdw_omega_ref, alpha_SCS, omega_SCS, include_2b, &
                                                params%poly_cut_xmin, params%poly_cut_xmax, &
#ifdef _MPIF90
                                                this_energies_vdw(i_beg:i_end), this_forces_vdw, this_virial_vdw, &
                                                this_local_virial_vdw_diag)
#else
               energies_vdw(i_beg:i_end), forces_vdw, virial_vdw, local_virial_vdw_diag)
#endif
            end if
            if (mbd_device_used .and. .not. mbd_device_told .and. rank == 0) &
               write (*, '(A)') ' MBD: runs on the device for sites with at least vdw_mbd_device_min_pairs pairs'
            mbd_device_told = mbd_device_told .or. mbd_device_used
            call get_time(time2)

!        call get_ts_energy_and_forces( hirshfeld_v(i_beg:i_end), hirshfeld_v_cart_der(1:3, j_beg:j_end), &
!                                       n_neigh(i_beg:i_end), neighbors_list(j_beg:j_end), &
!                                       neighbor_species(j_beg:j_end), &
!                                       params%vdw_rcut, params%vdw_buffer, &
!                                       params%vdw_rcut_inner, params%vdw_buffer_inner, &
!                                       rjs(j_beg:j_end), xyz(1:3, j_beg:j_end), v_neigh_vdw, &
!                                       params%vdw_sr, params%vdw_d, params%vdw_c6_ref, params%vdw_r0_ref, &
!                                       params%vdw_alpha0_ref, c6_scs, r0_scs, alpha0_scs, params%do_forces, &
!#ifdef _MPIF90
!                                       this_energies_vdw(i_beg:i_end), this_forces_vdw, this_virial_vdw )
!#else
!                                       energies_vdw(i_beg:i_end), forces_vdw, virial_vdw )
!#endif
!write(*,*) "TS_energies", sum(energies)

            !call get_mbd_energies_and_forces( alpha_SCS, alpha_SCS_grad, n_neigh(i_beg:i_end), neighbors_list(j_beg:j_end), &
            !              neighbor_species(j_beg:j_end), params%vdw_rcut, params%vdw_buffer, &
            !              params%vdw_rcut_inner, params%vdw_buffer_inner, rjs(j_beg:j_end), &
            !              xyz(1:3, j_beg:j_end), params%vdw_sr, params%vdw_d, &
            !              params%vdw_c6_ref, params%vdw_r0_ref, params%vdw_alpha0_ref, &
            !              params%vdw_mbd_grad, energies_vdw(i_beg:i_end), forces_vdw, virial_vdw )

            deallocate (alpha_SCS, omega_SCS, alpha_SCS_grad, c6_scs, r0_scs, alpha0_scs, &
                        this_alpha_SCS, this_omega_SCS)
            if (.not. (params%vdw_type == "ts+mbd" .and. is_correction_step)) deallocate (v_neigh_vdw)
         end if
!write(*,*) "This local virial", this_local_virial_vdw_diag
!       Apply the MBD-TS correction if needed/requested
         if (params%vdw_type == "ts+mbd") then
            if (allocated(S_xyz_inv)) then
               deallocate (S_xyz_inv)
            end if
            allocate (S_xyz_inv(1:3, 1:n_sites))
            S_xyz_inv = 0.d0
            k = j_beg - 1
            do i = i_beg, i_end
               k = k + 1
               n = 0
               do j = 2, n_neigh(i) ! exclude self term
                  k = k + 1
                  if (rjs(k) < params%vdw_rcut) then ! this should be the TS rcut, make sure!
                     S_xyz_inv(1:3, i) = S_xyz_inv(1:3, i) + screened_one_over_x(xyz(1:3, k))
                     n = n + 1
                  end if
               end do
               if (n >= 1) then
                  S_xyz_inv(1:3, i) = S_xyz_inv(1:3, i)/dfloat(n)
               end if
            end do
!write(*,*) rank, state%this_local_virial_vdw_diag_corr * S_xyz_inv
!         This updates the correction every mbd_correction_freq steps
            if (is_correction_step) then
#ifdef _MPIF90
               state%this_energies_vdw_corr = this_energies_vdw ! we do this when scaling is used in TS because TS is run twice
!            state%this_forces_vdw_corr = this_forces_vdw - state%this_forces_vdw_corr
!            state%this_virial_vdw_corr = this_virial_vdw - state%this_virial_vdw_corr
               state%this_virial_vdw_corr = this_virial_vdw ! we do this when scaling is used in TS because TS is run twice
!            state%this_local_virial_vdw_diag_corr = this_local_virial_vdw_diag - state%this_local_virial_vdw_diag_corr
               call mpi_reduce(state%this_local_virial_vdw_diag_corr, local_virial_vdw_diag_corr, 3*n_sites, &
                               MPI_DOUBLE_PRECISION, MPI_SUM, 0, MPI_COMM_WORLD, ierr)
               call mpi_reduce(this_local_virial_vdw_diag, local_virial_vdw_diag, 3*n_sites, &
                               MPI_DOUBLE_PRECISION, MPI_SUM, 0, MPI_COMM_WORLD, ierr)
               if (rank == 0) then
                  if (update_mbd_ts_scaling) then
                     this_mbd_ts_scaling = this_mbd_ts_scaling + 0.1d0*( &
                                      smooth_ratio(sum(local_virial_vdw_diag, 1), sum(local_virial_vdw_diag_corr, 1), -1.d0, 3.d0) &
                                           - 1.d0)
                     this_mbd_ts_scaling = clip(this_mbd_ts_scaling, 0.1d0, 2.5d0)
                  end if
                  update_mbd_ts_scaling = .true.
!write(*,*) "mbd_ts_scaling:", this_mbd_ts_scaling
!write(*,*)
!write(*,*) "Tr(virial):", md_istep, sum(local_virial_vdw_diag), sum(local_virial_vdw_diag_corr), &
!sum(this_mbd_ts_scaling)/size(this_mbd_ts_scaling), std(this_mbd_ts_scaling)!, local_virial_vdw_diag/local_virial_vdw_diag_corr
!sum(this_mbd_ts_scaling*sum(local_virial_vdw_diag_corr,1))
               end if
               call mpi_bcast(this_mbd_ts_scaling, n_sites, MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, ierr)
#else
               energies_vdw_corr = energies_vdw ! we do this when scaling is used in TS because TS is run twice
               state%virial_vdw_corr = virial_vdw ! we do this when scaling is used in TS because TS is run twice
               if (update_mbd_ts_scaling) then
                  mbd_ts_scaling = mbd_ts_scaling + 0.1d0*( &
                                   smooth_ratio(sum(local_virial_vdw_diag, 1), sum(local_virial_vdw_diag_corr, 1), -1.d0, 3.d0) &
                                   - 1.d0)
                  mbd_ts_scaling = clip(mbd_ts_scaling, 0.1d0, 2.5d0)
               end if
               update_mbd_ts_scaling = .true.
#endif
               call get_ts_energy_and_forces(local_properties(i_beg:i_end, vdw_lp_index), &
                   & local_properties_cart_der(1:3, j_beg:j_end, vdw_lp_index), &
                   n_neigh(i_beg:i_end), neighbors_list(j_beg:j_end), &
                   neighbor_species(j_beg:j_end), &
                   params%vdw_rcut, params%vdw_buffer, &
                   params%vdw_rcut_inner, params%vdw_buffer_inner, &
                   rjs(j_beg:j_end), xyz(1:3, j_beg:j_end), v_neigh_vdw, &
                   params%vdw_sr, params%vdw_d, params%vdw_c6_ref, params%vdw_r0_ref, &
                   params%vdw_alpha0_ref, params%do_forces, &
                   params%poly_cut_xmin, params%poly_cut_xmax, &
#ifdef _MPIF90
                   this_energies_vdw(i_beg:i_end), this_forces_vdw, this_virial_vdw, &
                   this_local_virial_vdw_diag, this_mbd_ts_scaling)
#else
               energies_vdw(i_beg:i_end), forces_vdw, virial_vdw, local_virial_vdw_diag, &
                  mbd_ts_scaling)
#endif
#ifdef _MPIF90
               state%this_energies_vdw_corr = -(this_energies_vdw - state%this_energies_vdw_corr) ! for scaling with TS
               this_energies_vdw = this_energies_vdw + state%this_energies_vdw_corr
               state%this_virial_vdw_corr = -(this_virial_vdw - state%this_virial_vdw_corr) ! for scaling with TS
               this_virial_vdw = this_virial_vdw + state%this_virial_vdw_corr
#else
               energies_vdw_corr = -(energies_vdw - energies_vdw_corr) ! for scaling with TS
               energies_vdw = energies_vdw + energies_vdw_corr
               state%virial_vdw_corr = -(virial_vdw - state%virial_vdw_corr) ! for scaling with TS
               virial_vdw = virial_vdw + state%virial_vdw_corr
#endif
               deallocate (v_neigh_vdw)
            else
!         This applies the correction
#ifdef _MPIF90
!            this_energies_vdw(i_beg:i_end) = this_energies_vdw(i_beg:i_end) + state%this_energies_vdw_corr(i_beg:i_end)
               this_energies_vdw = this_energies_vdw + state%this_energies_vdw_corr
               this_virial_vdw = this_virial_vdw + state%this_virial_vdw_corr
#else
!            energies_vdw(i_beg:i_end) = energies_vdw(i_beg:i_end) + energies_vdw_corr(i_beg:i_end)
               energies_vdw = energies_vdw + energies_vdw_corr
               virial_vdw = virial_vdw + state%virial_vdw_corr
#endif
            end if
         end if

! REMOVE EVERYTHING UNDER THIS WHEN YOU ARE DONE MERGING MBD

!           call get_ts_energy_and_forces( local_properties(i_beg:i_end, vdw_lp_index), &
!                & local_properties_cart_der(1:3, j_beg:j_end, vdw_lp_index), &
!                n_neigh(i_beg:i_end), neighbors_list(j_beg:j_end), &
!                neighbor_species(j_beg:j_end), &
!                params%vdw_rcut, params%vdw_buffer, &
!                params%vdw_rcut_inner, params%vdw_buffer_inner, &
!                rjs(j_beg:j_end), xyz(1:3, j_beg:j_end), v_neigh_vdw, &
!                params%vdw_sr, params%vdw_d, params%vdw_c6_ref, params%vdw_r0_ref, &
!                params%vdw_alpha0_ref, params%do_forces, &
!                params%poly_cut_xmin, params%poly_cut_xmax, &
!#ifdef _MPIF90
!                this_energies_vdw(i_beg:i_end), this_forces_vdw, this_virial_vdw, &
!                this_local_virial_vdw_diag, this_mbd_ts_scaling )
!#else
!                energies_vdw(i_beg:i_end), forces_vdw, virial_vdw, local_virial_vdw_diag, &
!                mbd_ts_scaling )
!#endif
         call time_end(time%vdw, "vdw")
      end if

   end subroutine compute_vdw

!  vdw_type = "mbd-nl": the local MBD-NL energy of this rank's centres (src/mbd_nl.f90) and its pairwise tail, from
!  the alpha_0 and C6 ratio models, and with forces also the terms through the ratios' position derivatives, which
!  need dE/da and dE/dc summed over every rank's clusters first. Partial sums go to the vdw this_ arrays, which
!  domain_complete_contributions completes.
   subroutine compute_mbd_nl(params, valid_mbd_nl, lp_index, n_sites, n_neigh, neighbors_list, neighbor_species, &
                             rjs, xyz, local_properties, local_properties_cart_der, i_beg, i_end, j_beg, j_end, comm, &
                             this_energies_vdw, this_forces_vdw, this_virial_vdw, this_local_virial_vdw_diag, time)
      type(input_parameters), intent(in) :: params
      logical, intent(in) :: valid_mbd_nl
      integer, intent(in) :: lp_index(2)
      integer, intent(in) :: n_sites
      integer, intent(in) :: n_neigh(:)
      integer, intent(in) :: neighbors_list(:)
      integer, intent(in) :: neighbor_species(:)
      real(dp), intent(in) :: rjs(:)
      real(dp), intent(in) :: xyz(:, :)
      real(dp), intent(in) :: local_properties(:, :)
      real(dp), intent(in) :: local_properties_cart_der(:, :, :)
      integer, intent(in) :: i_beg
      integer, intent(in) :: i_end
      integer, intent(in) :: j_beg
      integer, intent(in) :: j_end
      type(comm_t), intent(in) :: comm
      real(dp), allocatable, intent(inout) :: this_energies_vdw(:)
      real(dp), allocatable, intent(inout) :: this_forces_vdw(:, :)
      real(dp), intent(inout) :: this_virial_vdw(1:3, 1:3)
      real(dp), allocatable, intent(inout) :: this_local_virial_vdw_diag(:, :)
      type(times_t), intent(inout) :: time
      real(dp), allocatable :: de_da(:)
      real(dp), allocatable :: de_dc(:)
      type(mbd_nl_clusters_t) :: cl
      logical :: device
      integer :: info

      if (.not. (params%vdw_type == "mbd-nl" .and. params%do_prediction)) return
      if (.not. valid_mbd_nl) then
         write (*, *) 'ERROR: vdw_type = "mbd-nl" without the mbd_nl_alpha_ratio and mbd_nl_c6_ratio local properties'
         call turbogap_abort()
      end if
      call time_start(time%vdw, "vdw")

      allocate (this_energies_vdw(1:n_sites))
      this_energies_vdw = 0.d0
      this_virial_vdw = 0.d0
      if (params%do_forces) then
         allocate (this_forces_vdw(1:3, 1:n_sites))
         allocate (this_local_virial_vdw_diag(1:3, 1:n_sites))
         this_forces_vdw = 0.d0
         this_local_virial_vdw_diag = 0.d0
      else
!        the kernels add into a forces array whether or not they fill it
         allocate (this_forces_vdw(1:3, 1:n_sites))
      end if
      allocate (de_da(1:n_sites))
      allocate (de_dc(1:n_sites))
      de_da = 0.d0
      de_dc = 0.d0

      call mbd_nl_gather(n_neigh(i_beg:i_end), neighbors_list(j_beg:j_end), neighbor_species(j_beg:j_end), &
                         rjs(j_beg:j_end), xyz(1:3, j_beg:j_end), local_properties(1:n_sites, lp_index(1)), &
                         local_properties(1:n_sites, lp_index(2)), params%vdw_alpha0_ref, params%vdw_c6_ref, &
                         params%vdw_nl_rcut, params%vdw_nl_buffer, params%do_forces, cl)
      device = .false.
#ifdef _GPU
      device = params%vdw_nl_device .and. mbd_nl_device_available()
#endif
      if (device) then
         call solve_mbd_nl_device(params, cl)
      else
         call mbd_nl_solve(cl, params%vdw_nl_beta, params%vdw_nl_a)
      end if
      call mbd_nl_scatter(cl, xyz(1:3, j_beg:j_end), local_properties(1:n_sites, lp_index(1)), &
                          local_properties(1:n_sites, lp_index(2)), this_energies_vdw(i_beg:i_end), this_forces_vdw, &
                          this_virial_vdw, de_da, de_dc, info)
      if (info == 1) then
         write (*, *) 'ERROR: MBD-NL: the MBD matrix of a cluster is not positive definite (polarization catastrophe).'
         call turbogap_abort()
      else if (info == 2) then
         write (*, *) 'ERROR: MBD-NL: an alpha_0 or C6 ratio is not positive; the ratio models are extrapolating.'
         call turbogap_abort()
      end if
      call mbd_nl_tail(n_neigh(i_beg:i_end), neighbors_list(j_beg:j_end), neighbor_species(j_beg:j_end), &
                       rjs(j_beg:j_end), xyz(1:3, j_beg:j_end), local_properties(1:n_sites, lp_index(1)), &
                       local_properties(1:n_sites, lp_index(2)), params%vdw_alpha0_ref, params%vdw_c6_ref, &
                       params%vdw_nl_rcut, params%vdw_nl_buffer, params%vdw_nl_rcut_2b, params%vdw_nl_buffer_2b, &
                       params%vdw_nl_beta, params%vdw_nl_a, i_beg, params%do_forces, this_energies_vdw(i_beg:i_end), &
                       this_forces_vdw, this_virial_vdw, de_da, de_dc)

      if (params%do_forces) then
         call comm_sum_all(comm, de_da, n_sites)
         call comm_sum_all(comm, de_dc, n_sites)
         call mbd_nl_lp_forces(n_neigh(i_beg:i_end), neighbors_list(j_beg:j_end), xyz(1:3, j_beg:j_end), de_da, de_dc, &
                               local_properties_cart_der(1:3, j_beg:j_end, lp_index(1)), &
                               local_properties_cart_der(1:3, j_beg:j_end, lp_index(2)), i_beg, this_forces_vdw, &
                               this_virial_vdw)
      else
         deallocate (this_forces_vdw)
      end if
      call time_end(time%vdw, "vdw")
   end subroutine compute_mbd_nl

!  GPU build: a share of the clusters, the smallest first, goes to the device, which works through them while the host
!  threads solve the rest; the device's results are then taken into cl. The share is vdw_nl_device_share or, when that
!  is negative, the device's fraction of the combined speed, from running estimates of both.
   subroutine solve_mbd_nl_device(params, cl)
#ifdef _GPU
      use iso_c_binding, only: c_int
      use iso_c_binding, only: c_double
      use F_B_C, only: mbd_nl_gpu_launch, mbd_nl_gpu_wait
#endif
      type(input_parameters), intent(in) :: params
      type(mbd_nl_clusters_t), intent(inout) :: cl
#ifdef _GPU
      logical, allocatable :: on_device(:)
      integer(c_int), allocatable :: todo(:)
      real(dp), allocatable :: energy(:)
      integer(c_int), allocatable :: info(:)
      real(dp), allocatable :: de_dx(:, :)
      real(dp), allocatable :: de_dalpha(:)
      real(dp), allocatable :: de_dc6(:)
      real(dp), allocatable :: de_dr(:)
      real(dp), allocatable :: de_dw(:)
      real(c_double) :: device_seconds
      real(dp) :: share
      real(dp) :: host_seconds
      integer(8) :: t0
      integer(8) :: t1
      integer(8) :: clock_rate
      integer :: n_live
      integer :: n_device
      integer :: n_host

      n_live = count(cl%info == 0)
      if (params%vdw_nl_device_share >= 0.0_dp) then
         share = min(params%vdw_nl_device_share, 1.0_dp)
      else if (mbd_nl_rate_device > 0.0_dp .and. mbd_nl_rate_host > 0.0_dp) then
         share = mbd_nl_rate_device/(mbd_nl_rate_device + mbd_nl_rate_host)
      else
         share = 0.5_dp
      end if
      allocate (on_device(cl%n_centres))
      call pick_smallest(cl%n_mem, cl%info == 0 .and. 3*cl%n_mem <= params%vdw_nl_device_max_size, nint(share*n_live), &
                         on_device)
      n_device = count(on_device)
      n_host = n_live - n_device
      allocate (todo(cl%n_centres))
      todo = merge(1, 0, on_device)
      call mbd_nl_gpu_launch(cl%n_centres, cl%n_members, cl%n_mem, cl%m_first, todo, cl%xm, cl%alpha, cl%c6, cl%r_vdw, &
                             cl%w, params%vdw_nl_beta, params%vdw_nl_a, merge(1, 0, cl%do_gradients))
      call system_clock(t0, clock_rate)
      call mbd_nl_solve(cl, params%vdw_nl_beta, params%vdw_nl_a,.not. on_device)
      call system_clock(t1)
      host_seconds = real(t1 - t0, dp)/real(clock_rate, dp)
      allocate (energy(cl%n_centres))
      allocate (info(cl%n_centres))
      allocate (de_dx(3, cl%n_members))
      allocate (de_dalpha(cl%n_members))
      allocate (de_dc6(cl%n_members))
      allocate (de_dr(cl%n_members))
      allocate (de_dw(cl%n_members))
      call mbd_nl_gpu_wait(energy, info, de_dx, de_dalpha, de_dc6, de_dr, de_dw, device_seconds)
      call mbd_nl_take(cl, on_device, energy, info, de_dx, de_dalpha, de_dc6, de_dr, de_dw)
      if (params%vdw_nl_device_share < 0.0_dp) then
         if (n_device > 0 .and. device_seconds > 0.0_dp) call running_rate(mbd_nl_rate_device, n_device/device_seconds)
         if (n_host > 0 .and. host_seconds > 0.0_dp) call running_rate(mbd_nl_rate_host, n_host/host_seconds)
      end if
#else
      call mbd_nl_solve(cl, params%vdw_nl_beta, params%vdw_nl_a)
#endif
   end subroutine solve_mbd_nl_device

!  chosen: n_target of the eligible centres, those with the fewest members first, ties in index order.
   subroutine pick_smallest(n_mem, eligible, n_target, chosen)
      integer, intent(in) :: n_mem(:)
      logical, intent(in) :: eligible(:)
      integer, intent(in) :: n_target
      logical, intent(out) :: chosen(:)
      integer, allocatable :: count_of(:)
      integer :: i
      integer :: s
      integer :: taken
      integer :: size_cut
      integer :: left

      chosen = .false.
      if (n_target <= 0 .or. .not. any(eligible)) return
      allocate (count_of(maxval(n_mem, mask=eligible)))
      count_of = 0
      do i = 1, size(n_mem)
         if (eligible(i)) count_of(n_mem(i)) = count_of(n_mem(i)) + 1
      end do
      taken = 0
      size_cut = 0
      do s = 1, size(count_of)
         if (taken + count_of(s) > n_target) exit
         taken = taken + count_of(s)
         size_cut = s
      end do
      left = n_target - taken
      do i = 1, size(n_mem)
         if (.not. eligible(i)) cycle
         if (n_mem(i) <= size_cut) then
            chosen(i) = .true.
         else if (n_mem(i) == size_cut + 1 .and. left > 0) then
            chosen(i) = .true.
            left = left - 1
         end if
      end do
   end subroutine pick_smallest

   subroutine running_rate(rate, measured)
      real(dp), intent(inout) :: rate
      real(dp), intent(in) :: measured

      if (rate <= 0.0_dp) then
         rate = measured
      else
         rate = 0.5_dp*(rate + measured)
      end if
   end subroutine running_rate

   logical function mbd_nl_device_available()
#ifdef _GPU
      use F_B_C, only: mbd_nl_gpu_available
      mbd_nl_device_available = mbd_nl_gpu_available() == 1
#else
      mbd_nl_device_available = .false.
#endif
   end function mbd_nl_device_available

!  The ts+mbd scaling factors: from mbd_ts_scaling.dat when rank 0 finds one,
!  otherwise 1, on the first step or outside MD.
   subroutine vdw_read_ts_scaling(res, state, params, loop, comm)
      type(results_t), intent(inout) :: res
      type(state_t), intent(in) :: state
      type(input_parameters), intent(in) :: params
      type(loop_t), intent(in) :: loop
      type(comm_t), intent(in) :: comm
      integer :: i
      integer :: iostatus

! Read in file for ts+mbd van der Waals mode if it exists
! Initialise the TS scaling factors. md_istep <= 0 rather than == 0 because
! predict and mc never advance md_istep past -1, and without this they reach
! get_ts_energy_and_forces with mbd_ts_scaling never having been set. For MD
! this is still exactly the first step, so the MD path is unchanged.
      if (params%vdw_type == "ts+mbd" .and. loop%md_istep <= 0) then
         if (comm%rank == 0) then
            open (unit=30, file="mbd_ts_scaling.dat", status="old", iostat=iostatus)
            if (iostatus == 0) then
               write (*, *) '                                       |'
               write (*, *) '.......................................|'
               write (*, *) '                                       |'
               write (*, *) 'Reading TS scaling factors from file   |'
               write (*, *) 'mbd_ts_scaling.dat                     |'
               write (*, *) '                                       |'
               write (*, *) '.......................................|'
               write (*, *) '                                       |'
               do i = 1, state%n_sites
                  read (30, *) res%mbd_ts_scaling(i)
               end do
               res%update_mbd_ts_scaling = .false.
            else
               res%mbd_ts_scaling = 1.d0
            end if
            close (30)
            res%this_mbd_ts_scaling = res%mbd_ts_scaling
         end if
         call comm_bcast(comm, res%this_mbd_ts_scaling, state%n_sites)
      end if
   end subroutine vdw_read_ts_scaling

!  Leave the ts+mbd scaling factors for the next run to start from.
   subroutine vdw_write_ts_scaling(res, state, params, comm)
      type(results_t), intent(in) :: res
      type(state_t), intent(in) :: state
      type(input_parameters), intent(in) :: params
      type(comm_t), intent(in) :: comm
      integer :: i

      if (params%vdw_type == "ts+mbd") then
         if (comm%rank == 0) then
            open (unit=30, file="mbd_ts_scaling.dat", status="unknown")
            do i = 1, state%n_sites
#ifdef _MPIF90
               write (30, *) res%this_mbd_ts_scaling(i)
#else
               write (30, *) res%mbd_ts_scaling(i)
#endif
            end do
            close (30)
         end if
      end if
   end subroutine vdw_write_ts_scaling

end module turbogap_vdw
