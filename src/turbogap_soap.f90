! HND XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX
! HND X
! HND X   TurboGAP
! HND X
! HND X   TurboGAP is copyright (c) 2019-2026, Miguel A. Caro and others
! HND X
! HND X   TurboGAP is published and distributed under the
! HND X      Academic Software License v1.0 (ASL)
! HND X
! HND X   This file, turbogap_soap.f90, is copyright (c) 2026, Miguel A. Caro and
! HND X   Tigany Zarrouk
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

!  The soap_turbo descriptors and the GAPs on them: one pass over every
!  descriptor, split into batches that fit the memory budget, accumulating
!  energies, forces, virial, local properties and dipoles, and writing the
!  descriptors and their derivatives out when asked.
module turbogap_soap

   use kinds, only: dp
   use types, only: input_parameters, soap_turbo
   use timing, only: times_t, time_start, time_end, get_time
   use neighbors, only: get_number_of_atom_pairs
   use gap, only: soap_backend_begin, soap_backend_end
   use gap_interface, only: get_gap_soap
   use turbogap_comm, only: comm_t
   use turbogap_structure, only: state_t
   use turbogap_domain, only: domain_t, neighbors_t
   use turbogap_setup, only: model_t
   use turbogap_results, only: results_t
   use turbogap_loop, only: loop_t
#ifndef _GPU
   use gap_interface, only: soap_contract_on
#endif
#ifdef _GPU
   use iso_c_binding
   use F_B_C, only: gpu_malloc_async, cpy_htod, gpu_free_async, cpy_dtoh, gpu_stream_sync, gpu_soap_batch_build, &
                    gpu_soap_batch_take
   use neighbors, only: get_number_of_atom_pairs_batches, geometry_generation, geometry_check_due, geometry_host_valid, &
                        geometry_device_only
   use gpu_context, only: gpu_stream
   use soap_turbo_desc, only: get_species_supercell, soap_dumps_on
   use gap_interface, only: soap_batch_t, prepare_gap_soap_batch
   use gap_backend, only: gap_backend_pair_data
!$ use omp_lib, only: omp_get_thread_num, omp_get_max_threads
#endif

   implicit none

#ifdef _GPU
!  Batches built on the device (gpu_soap_batch_build). A descriptor's first after
!  each rebuild is also made on the host and compared; a difference returns them
!  to the host for the run. batch_checked(i): the generation i was checked at.
   logical, save :: device_batches_ok = .true.
!  Every descriptor of the last compute_soap ran on device batches.
   logical, public, save :: soap_batches_on_device = .false.
   integer, allocatable, save :: batch_checked(:)
!  Each descriptor's batch split and supercell species, kept per list on the
!  device-only path, where they depend only on n_neigh and the species.
   type :: split_cache_t
      integer :: generation = -1
      integer, allocatable :: i_beg(:)
      integer, allocatable :: i_end(:)
      integer, allocatable :: j_beg(:)
      integer, allocatable :: j_end(:)
      real(dp) :: need_gb = 0.d0
      integer, allocatable :: species_supercell(:, :)
      integer, allocatable :: species_multiplicity_supercell(:)
   end type split_cache_t
   type(split_cache_t), allocatable, target, save :: split_cache(:)
#endif

   private
   public :: compute_soap
   public :: soap_free_device

contains

   subroutine compute_soap(res, state, nl, j_end, full_pair, dom, model, params, loop, comm, time)
      type(results_t), target, intent(inout) :: res
      type(state_t), intent(in) :: state
      type(neighbors_t), intent(inout) :: nl
!     nl's last pair. When nl is cut from the whole list, full_pair(k) is pair
!     k's index in that list, which the local properties' derivatives keep;
!     otherwise it is empty.
      integer, intent(in) :: j_end
      integer, intent(in) :: full_pair(:)
      type(domain_t), intent(in) :: dom
      type(model_t), target, intent(inout) :: model
      type(input_parameters), intent(inout) :: params
      type(loop_t), intent(in) :: loop
      type(comm_t), intent(in) :: comm
      type(times_t), intent(inout) :: time
      real(dp), allocatable :: soap(:, :)
      real(dp), allocatable :: soap_cart_der(:, :, :)
      integer, allocatable :: der_neighbors(:)
      integer, allocatable :: der_neighbors_list(:)
      integer, allocatable :: i_beg_list(:)
      integer, allocatable :: i_end_list(:)
      integer, allocatable :: j_beg_list(:)
      integer, allocatable :: j_end_list(:)
      integer :: i
      integer :: j
      integer :: k
      integer :: i2
      integer :: k2
      integer :: kp
      integer :: n_lp_count
      integer :: n_sites_this
      integer :: n_soap
      integer :: this_i_beg
      integer :: this_i_end
      integer :: this_j_beg
      integer :: this_j_end
      integer :: this_n_sites_mpi
      character*8 :: i_char
#ifdef _GPU
      integer(c_size_t) :: st_size_nf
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
      integer :: n_sparse
      integer :: dim
      integer :: n_sp
      integer, allocatable, target :: species_supercell(:, :)
      integer, allocatable, target :: species_multiplicity_supercell(:)
!     batch_done(j) = 1 once a worker has prepared batches(j).
      type(soap_batch_t), allocatable :: batches(:)
      integer, allocatable :: batch_done(:)
      integer :: next_batch
      integer :: n_workers
      integer :: done_flag
!     Device-built batches (see device_batches_ok)
      logical :: use_dev
      logical :: dl_ready
      type(c_ptr) :: dl_n_neigh_d
      type(c_ptr) :: dl_nl_d
      type(c_ptr) :: dl_rjs_d
      type(c_ptr) :: dl_xyz_d
      type(c_ptr) :: sp_sc_d
      type(c_ptr) :: mult_sc_d
      logical, allocatable :: soap_central(:)
      integer, save :: n_split_reported = 0
      real(dp) :: soap_need_gb
      integer :: tid
      logical :: overlap
!     The SOAP energies, forces and virial summed on the device batch by batch,
!     from the host totals on entry, and copied back once: the same additions in
!     the same order as the host's per-batch sums.
      type(c_ptr) :: acc_d(1:3)
      integer(c_size_t) :: st_acc(1:3)
      logical :: acc_on
      logical :: use_cache
      logical :: cached
      type(split_cache_t), pointer :: sc
#endif

      !     Loop through soap_turbo descriptors - we always call this routine, even if we don't want to do prediction
      n_lp_count = 0 ! This counts the local properties
      call time_start(time%gap)
#ifdef _GPU
      soap_batches_on_device = .true.
      acc_on = params%do_prediction .and. size(res%energies_soap) > 0
      if (acc_on) then
         st_acc(1) = int(size(res%energies_soap), c_size_t)*c_double
         st_acc(2) = 0
         if (allocated(res%forces_soap)) st_acc(2) = int(size(res%forces_soap), c_size_t)*c_double
         st_acc(3) = 9*c_double
         call gpu_malloc_async(acc_d(1), st_acc(1), gpu_stream)
         call gpu_malloc_async(acc_d(2), max(st_acc(2), int(c_double, c_size_t)), gpu_stream)
         call gpu_malloc_async(acc_d(3), st_acc(3), gpu_stream)
         call cpy_htod(c_loc(res%energies_soap), acc_d(1), st_acc(1), gpu_stream)
         if (st_acc(2) > 0) call cpy_htod(c_loc(res%forces_soap), acc_d(2), st_acc(2), gpu_stream)
         call cpy_htod(c_loc(res%virial_soap), acc_d(3), st_acc(3), gpu_stream)
      end if
#endif
      do i = 1, model%n_soap_turbo
         call time_start(time%soap)
         !       Compute number of pairs for this SOAP. SOAP has in general a different cutoff than overall max
         !       cutoff, so the number of pairs may be a lot smaller for the SOAP subset.
         !       This subroutine splits the load optimally so as to not use more memory per MPI process than available.
         !       TurboGAP does not check how much memory is available, it just relies on heuristics and a user provided
         !       max_Gbytes_per_process (default = 1.d0)
#ifdef _GPU
!        On the device only where nothing per pair is read on the host after
!        (no debug dumps, local-property gradients, dipoles or derivatives).
!        Decided before the split: device batches are cut larger.
         call gap_backend_pair_data(dl_ready, dl_n_neigh_d, dl_nl_d, dl_rjs_d, dl_xyz_d)
         use_dev = device_batches_ok .and. .not. soap_dumps_on() .and. dl_ready .and. params%all_atoms .and. &
                   params%do_prediction .and. .not. params%write_derivatives .and. &
                   .not. model%soap_turbo_hypers(i)%is_dipole_model .and. .not. lp_gradients(model%soap_turbo_hypers(i))
         if (params%n_batches > 0) then
            call get_number_of_atom_pairs_batches(params%n_batches, nl%n_neigh(dom%i_beg:dom%i_end), &
                                                  nl%rjs(dom%j_beg:j_end), model%soap_turbo_hypers(i)%rcut_max, &
                                                  model%soap_turbo_hypers(i)%l_max, &
                                                  model%soap_turbo_hypers(i)%n_max, &
                                                  model%soap_turbo_hypers(i)%dim, &
                                                  model%soap_turbo_hypers(i)%n_species, &
                                                  params%max_Gbytes_per_process, i_beg_list, &
                                                  i_end_list, j_beg_list, j_end_list)
         else
!           The split is kept per list on the device-only path.
            if (.not. allocated(split_cache)) allocate (split_cache(1:model%n_soap_turbo))
            sc => split_cache(i)
            use_cache = geometry_device_only .and. .not. geometry_host_valid
            if (use_cache .and. sc%generation == geometry_generation) then
               i_beg_list = sc%i_beg
               i_end_list = sc%i_end
               j_beg_list = sc%j_beg
               j_end_list = sc%j_end
               soap_need_gb = sc%need_gb
            else
!              Only central sites reach the device; contract is get_gap_soap's test.
               if (allocated(soap_central)) deallocate (soap_central)
               allocate (soap_central(1:dom%i_end - dom%i_beg + 1))
               if (model%soap_turbo_hypers(i)%central_species == 0 .or. .not. params%all_atoms) then
                  soap_central = .true.
               else
                  soap_central = state%xyz_species(dom%i_beg:dom%i_end) == &
                     model%soap_turbo_hypers(i)%species_types(model%soap_turbo_hypers(i)%central_species)
               end if
               call get_number_of_atom_pairs(nl%n_neigh(dom%i_beg:dom%i_end), nl%rjs(dom%j_beg:j_end), &
                                             model%soap_turbo_hypers(i)%rcut_max, &
                                             model%soap_turbo_hypers(i)%l_max, &
                                             model%soap_turbo_hypers(i)%n_max, &
                                             model%soap_turbo_hypers(i)%dim, &
                                             model%soap_turbo_hypers(i)%n_species, &
                                             params%max_Gbytes_per_process, i_beg_list, &
                                             i_end_list, j_beg_list, j_end_list, central=soap_central, &
                                             contract=params%do_derivatives .and. .not. params%write_derivatives &
                                             .and. .not. model%soap_turbo_hypers(i)%is_dipole_model, &
                                             n_sparse=model%soap_turbo_hypers(i)%n_sparse, estimated_gb=soap_need_gb, &
                                             count_all=.not. geometry_host_valid, device_built=use_dev)
               sc%generation = -1
               if (use_cache) then
                  sc%i_beg = i_beg_list
                  sc%i_end = i_end_list
                  sc%j_beg = j_beg_list
                  sc%j_end = j_end_list
                  sc%need_gb = soap_need_gb
                  sc%generation = geometry_generation
                  if (allocated(sc%species_supercell)) deallocate (sc%species_supercell)
               end if
            end if
            if (comm%rank == 0 .and. i > n_split_reported) then
               write (*, '(A,I0,A,F8.3,A,I0,A,I0,A,I0,A)') ' <<<< GPU MEM >>>> soap_turbo descriptor ', i, &
                  ': ~', soap_need_gb, ' GB on the device -> ', size(i_beg_list), ' batch(es) on rank 0 (n_soap ', &
                  model%soap_turbo_hypers(i)%dim, ', n_sparse ', model%soap_turbo_hypers(i)%n_sparse, ')'
               n_split_reported = i
            end if
         end if

         n_sp = model%soap_turbo_hypers(i)%n_species

         st_size_nf = n_sp*sizeof(model%soap_turbo_hypers(i)%nf(1))
         call gpu_malloc_async(nf_d, st_size_nf, gpu_stream)
         call cpy_htod(c_loc(model%soap_turbo_hypers(i)%nf), nf_d, st_size_nf, gpu_stream)
         call gpu_malloc_async(rcut_hard_d, st_size_nf, gpu_stream)
         call cpy_htod(c_loc(model%soap_turbo_hypers(i)%rcut_hard), rcut_hard_d, st_size_nf, gpu_stream)
         call gpu_malloc_async(rcut_soft_d, st_size_nf, gpu_stream)
         call cpy_htod(c_loc(model%soap_turbo_hypers(i)%rcut_soft), rcut_soft_d, st_size_nf, gpu_stream)
         call gpu_malloc_async(global_scaling_d, st_size_nf, gpu_stream)
         call cpy_htod(c_loc(model%soap_turbo_hypers(i)%global_scaling), global_scaling_d, st_size_nf, gpu_stream)
         call gpu_malloc_async(atom_sigma_r_d, st_size_nf, gpu_stream)
         call cpy_htod(c_loc(model%soap_turbo_hypers(i)%atom_sigma_r), atom_sigma_r_d, st_size_nf, gpu_stream)
         call gpu_malloc_async(atom_sigma_r_scaling_d, st_size_nf, gpu_stream)
         call cpy_htod(c_loc(model%soap_turbo_hypers(i)%atom_sigma_r_scaling), atom_sigma_r_scaling_d, st_size_nf, gpu_stream)
         call gpu_malloc_async(atom_sigma_t_d, st_size_nf, gpu_stream)
         call cpy_htod(c_loc(model%soap_turbo_hypers(i)%atom_sigma_t), atom_sigma_t_d, st_size_nf, gpu_stream)
         call gpu_malloc_async(atom_sigma_t_scaling_d, st_size_nf, gpu_stream)
         call cpy_htod(c_loc(model%soap_turbo_hypers(i)%atom_sigma_t_scaling), atom_sigma_t_scaling_d, st_size_nf, gpu_stream)
         call gpu_malloc_async(amplitude_scaling_d, st_size_nf, gpu_stream)
         call cpy_htod(c_loc(model%soap_turbo_hypers(i)%amplitude_scaling), amplitude_scaling_d, st_size_nf, gpu_stream)
         call gpu_malloc_async(central_weight_d, st_size_nf, gpu_stream)
         call cpy_htod(c_loc(model%soap_turbo_hypers(i)%central_weight), central_weight_d, st_size_nf, gpu_stream)
         st_size_nf = n_sp*sizeof(model%soap_turbo_hypers(i)%alpha_max(1))
         call gpu_malloc_async(alpha_max_d, st_size_nf, gpu_stream)
         call cpy_htod(c_loc(model%soap_turbo_hypers(i)%alpha_max), alpha_max_d, st_size_nf, gpu_stream)
         n_sparse = model%soap_turbo_hypers(i)%n_sparse
         dim = model%soap_turbo_hypers(i)%dim
         call soap_backend_begin(model%soap_turbo_hypers(i))

         if (model%soap_turbo_hypers(i)%has_local_properties) then
            ! Allocate gpu memory
            do j = 1, model%soap_turbo_hypers(i)%n_local_properties
               model%soap_turbo_hypers(i)%local_property_models(j)%st_size_alphas = &
                  model%soap_turbo_hypers(i)%local_property_models(j)%n_sparse* &
                  sizeof(model%soap_turbo_hypers(i)%local_property_models(j)%alphas(1))
               call gpu_malloc_async(model%soap_turbo_hypers(i)%local_property_models(j)%alphas_d, &
                                     model%soap_turbo_hypers(i)%local_property_models(j)%st_size_alphas, gpu_stream)
               call cpy_htod(c_loc(model%soap_turbo_hypers(i)&
                 &%local_property_models(j)%alphas), &
                 & model%soap_turbo_hypers(i)%local_property_models(j)&
                 &%alphas_d, model%soap_turbo_hypers(i)&
                 &%local_property_models(j)%st_size_alphas,&
                 & gpu_stream)

               model%soap_turbo_hypers(i)%local_property_models(j)%st_size_Qs = &
                  model%soap_turbo_hypers(i)%local_property_models(j)%n_sparse* &
                  model%soap_turbo_hypers(i)%local_property_models(j)%dim* &
                  sizeof(model%soap_turbo_hypers(i)%local_property_models(j)%Qs(1, 1))

               call gpu_malloc_async(model%soap_turbo_hypers(i)%local_property_models(j)%Qs_d, &
                                     model%soap_turbo_hypers(i)%local_property_models(j)%st_size_Qs, gpu_stream)
               call cpy_htod(c_loc(model%soap_turbo_hypers(i)%local_property_models(j)%Qs), &
                             model%soap_turbo_hypers(i)%local_property_models(j)%Qs_d, &
                             model%soap_turbo_hypers(i)%local_property_models(j)%st_size_Qs, &
                             gpu_stream)

            end do

         end if
#else
         call get_number_of_atom_pairs(nl%n_neigh(dom%i_beg:dom%i_end), nl%rjs(dom%j_beg:j_end), &
                                       model%soap_turbo_hypers(i)%rcut_max, &
                                       model%soap_turbo_hypers(i)%l_max, model%soap_turbo_hypers(i)%n_max, &
                                       model%soap_turbo_hypers(i)%dim, model%soap_turbo_hypers(i)%n_species, &
                                       params%max_Gbytes_per_process, i_beg_list, i_end_list, j_beg_list, j_end_list)
#endif
#ifdef _GPU
!        Every batch looks its neighbours' species up in this; built per batch,
!        it cost more host time than the batch's own bookkeeping.
         sc => null()
         if (allocated(split_cache)) then
            if (split_cache(i)%generation == geometry_generation .and. geometry_device_only .and. &
                .not. geometry_host_valid) sc => split_cache(i)
         end if
         cached = .false.
         if (associated(sc)) cached = allocated(sc%species_supercell)
         if (cached) then
            species_supercell = sc%species_supercell
            species_multiplicity_supercell = sc%species_multiplicity_supercell
         else
            call get_species_supercell(model%soap_turbo_hypers(i)%species_types, state%xyz_species_supercell, &
                                       model%soap_turbo_hypers(i)%n_species, species_supercell, &
                                       species_multiplicity_supercell)
            if (associated(sc)) then
               sc%species_supercell = species_supercell
               sc%species_multiplicity_supercell = species_multiplicity_supercell
            end if
         end if
         if (.not. allocated(batch_checked)) then
            allocate (batch_checked(1:model%n_soap_turbo))
            batch_checked = -1
         end if
         if (use_dev) then
            call gpu_malloc_async(sp_sc_d, int(size(species_supercell), c_size_t)*c_int, gpu_stream)
            call cpy_htod(c_loc(species_supercell), sp_sc_d, int(size(species_supercell), c_size_t)*c_int, gpu_stream)
            call gpu_malloc_async(mult_sc_d, int(size(species_multiplicity_supercell), c_size_t)*c_int, gpu_stream)
            call cpy_htod(c_loc(species_multiplicity_supercell), mult_sc_d, &
                          int(size(species_multiplicity_supercell), c_size_t)*c_int, gpu_stream)
         end if
!        which_atom rebuilds the multiplicities as it goes, so it cannot share
!        them; device batches need no host preparation.
         overlap = params%all_atoms .and. size(i_beg_list) > 1 .and. .not. use_dev
!        Thread 0 holds the device and MPI and runs the batches in order while
!        the other threads prepare batches 2 onwards.
         allocate (batches(1:size(i_beg_list)), batch_done(1:size(i_beg_list)))
         batch_done = 0
         next_batch = 2
         n_workers = 0
!$       if (overlap) n_workers = max(1, omp_get_max_threads() - 1)
!$omp parallel num_threads(n_workers + 1) if (n_workers > 0) default(shared) private(tid)
         tid = 0
!$       tid = omp_get_thread_num()
         if (tid > 0) then
            call prepare_worker()
         else
#endif

            do j = 1, size(i_beg_list)
               this_i_beg = dom%i_beg - 1 + i_beg_list(j)
               this_i_end = dom%i_beg - 1 + i_end_list(j)
               this_j_beg = dom%j_beg - 1 + j_beg_list(j)
               this_j_end = dom%j_beg - 1 + j_end_list(j)
               this_n_sites_mpi = this_i_end - this_i_beg + 1
               call time_start(time%soap_solo)
#ifndef _GPU
!           Host-only scratch: the device backend writes energies_soap,
!           forces_soap and the dipole arrays itself and is never handed these,
!           so zeroing them and adding them back moves zeros.
               res%this_energies = 0.d0
               if (params%do_forces) then
                  res%this_forces = 0.d0
               end if
               if (model%soap_turbo_hypers(i)%is_dipole_model) then
                  res%this_local_dipoles = 0.d0
                  res%this_energies_dipole = 0.d0
               end if
#endif
               if (params%do_forces) then
                  res%this_virial = 0.d0
               end if
               if (model%soap_turbo_hypers(i)%has_local_properties) then
#ifndef _GPU
                  res%this_local_properties = 0.d0
#endif
                  if (params%do_forces) then
!                 Pair-wide, and the backend gets a pointer to this batch's
!                 slice of it, so only that slice can have been written. Read
!                 back only under the same condition as here.
                     if (any(model%soap_turbo_hypers(i)%local_property_models(:)%do_derivatives)) then
                        res%this_local_properties_cart_der(:, this_j_beg:this_j_end, :) = 0.d0
                     end if
                     !             I don't remember why this needs a pointer <----------------------------------------- CHECK
                     nullify (res%this_local_properties_cart_der_pt)
                     res%this_local_properties_cart_der_pt =>&
                          & res%this_local_properties_cart_der(1:3,&
                          & this_j_beg:this_j_end, 1:params&
                          &%n_local_properties)
                  end if
               end if
               call time_end(time%soap_solo)

#ifdef _GPU
!           Local properties go straight into the total: the device adds each
!           batch's sites into it once, so a zeroed whole-structure scratch added
!           back per batch, O(batches x sites), gave the same bits.
!           Without workers get_gap_soap prepares the batch itself.
               if (n_workers > 0 .and. j > 1) then
                  do
!$omp atomic read
                     done_flag = batch_done(j)
                     if (done_flag == 1) exit
                  end do
!$omp flush
               end if
               if (use_dev .and. device_batches_ok) call device_batch(j, batches(j))
               call get_gap_soap( &
                  n_sparse, state%n_sites, this_n_sites_mpi, nl%n_neigh(this_i_beg:this_i_end), &
                  nl%neighbors_list(this_j_beg:this_j_end), model%soap_turbo_hypers(i)%n_species, &
                  model%soap_turbo_hypers(i)%species_types, nl%rjs(this_j_beg:this_j_end), nl%thetas(this_j_beg:this_j_end), &
                  nl%phis(this_j_beg:this_j_end), nl%xyz(1:3, this_j_beg:this_j_end), alpha_max_d, &
                  model%soap_turbo_hypers(i)%alpha_max, model%soap_turbo_hypers(i)%l_max, model%soap_turbo_hypers(i)%dim, &
                  rcut_hard_d, &
                  model%soap_turbo_hypers(i)%rcut_hard, rcut_soft_d, nf_d, global_scaling_d, atom_sigma_r_d, &
                  model%soap_turbo_hypers(i)%atom_sigma_r, atom_sigma_r_scaling_d, atom_sigma_t_d, atom_sigma_t_scaling_d, &
                  amplitude_scaling_d, model%soap_turbo_hypers(i)%radial_enhancement, central_weight_d, &
                  model%soap_turbo_hypers(i)%central_weight, model%soap_turbo_hypers(i)%basis, &
                  model%soap_turbo_hypers(i)%scaling_mode, params%do_timing, params%do_derivatives, params%do_forces, &
                  params%do_prediction, params%write_soap, params%write_derivatives, &
                  model%soap_turbo_hypers(i)%compress_soap, model%soap_turbo_hypers(i)%compress_soap_indices, &
                  model%soap_turbo_hypers(i)%delta, model%soap_turbo_hypers(i)%zeta, model%soap_turbo_hypers(i)%central_species, &
                  state%xyz_species(this_i_beg:this_i_end), state%xyz_species_supercell, params%all_atoms, &
                  params%which_atom, state%indices, soap, soap_cart_der, der_neighbors, der_neighbors_list, &
                  model%soap_turbo_hypers(i)%has_local_properties, model%soap_turbo_hypers(i)%n_local_properties, &
                  model%soap_turbo_hypers(i)%local_property_models, n_lp_count, res%energies_soap, res%forces_soap, &
                  res%local_properties, res%this_local_properties_cart_der_pt, model%local_property_indexes, &
                  res%this_virial, &
                  time%soap_lin(3), time%get_soap(3), model%soap_turbo_hypers(i)%W_d, model%soap_turbo_hypers(i)%S_d, &
                  model%soap_turbo_hypers(i)%multiplicity_array_d, model%soap_turbo_hypers(i)%st_W_d, &
                  model%soap_turbo_hypers(i)%st_S_d, model%soap_turbo_hypers(i)%st_multiplicity_array_d, &
                  model%soap_turbo_hypers(i)%recompute_basis, time%local_prop, &
                  model%soap_turbo_hypers(i)%is_dipole_model, res%local_dipoles, res%energies_dipole, &
                  species_supercell, species_multiplicity_supercell, batches(j), acc_d)
#else
               soap_contract_on = params%soap_contract
               call soap_backend_begin(model%soap_turbo_hypers(i))
               call get_gap_soap(state%n_sites, this_n_sites_mpi, nl%n_neigh(this_i_beg:this_i_end), &
                  nl%neighbors_list(this_j_beg:this_j_end), &
                    model%soap_turbo_hypers(i)%n_species, model%soap_turbo_hypers(i)%species_types, &
                    nl%rjs(this_j_beg:this_j_end), nl%thetas(this_j_beg:this_j_end), nl%phis(this_j_beg:this_j_end), &
                    nl%xyz(1:3, this_j_beg:this_j_end), &
                    model%soap_turbo_hypers(i)%alpha_max, &
                    model%soap_turbo_hypers(i)%l_max, model%soap_turbo_hypers(i)%dim, model%soap_turbo_hypers(i)%rcut_hard, &
                    model%soap_turbo_hypers(i)%rcut_soft, model%soap_turbo_hypers(i)%nf, &
                       model%soap_turbo_hypers(i)%global_scaling, &
                    model%soap_turbo_hypers(i)%atom_sigma_r, model%soap_turbo_hypers(i)%atom_sigma_r_scaling, &
                    model%soap_turbo_hypers(i)%atom_sigma_t, model%soap_turbo_hypers(i)%atom_sigma_t_scaling, &
                    model%soap_turbo_hypers(i)%amplitude_scaling, model%soap_turbo_hypers(i)%radial_enhancement, &
                    model%soap_turbo_hypers(i)%central_weight, model%soap_turbo_hypers(i)%basis, &
                    model%soap_turbo_hypers(i)%scaling_mode, params%do_timing, params%do_derivatives, params%do_forces, &
                    params%do_prediction, params%write_soap, params%write_derivatives, &
                    model%soap_turbo_hypers(i)%compress_soap, model%soap_turbo_hypers(i)%compress_P_nonzero, &
                    model%soap_turbo_hypers(i)%compress_P_i, model%soap_turbo_hypers(i)%compress_P_j, &
                    model%soap_turbo_hypers(i)%compress_P_el, &
                    model%soap_turbo_hypers(i)%delta, model%soap_turbo_hypers(i)%zeta, model%soap_turbo_hypers(i)%central_species, &
                    state%xyz_species(this_i_beg:this_i_end), state%xyz_species_supercell, &
                    params%all_atoms, params%which_atom, state%indices, soap, soap_cart_der, &
                    der_neighbors, der_neighbors_list, &
                    & model%soap_turbo_hypers(i)%has_local_properties,&
                    & model%soap_turbo_hypers(i)%n_local_properties,&
                    & model%soap_turbo_hypers(i)%local_property_models,&
                    & res%this_energies, res%this_forces, res%this_local_properties_pt,&
                    & res%this_local_properties_cart_der_pt,&
                    & model%local_property_indexes, this_i_beg, this_i_end, this_j_beg, this_j_end, &
                    & res%this_virial, n_lp_count, model%soap_turbo_hypers(i)%is_dipole_model, &
                    & res%this_local_dipoles, res%this_energies_dipole)

               call soap_backend_end()
#endif

               ! We can have a pointer to specific parts of this_local_properties array to then

!              A dipole descriptor leaves this_energies and this_forces at the
!              zero they were set to above -- get_gap_soap never writes them --
!              so its fictitious energy stays out of energies_soap and its
!              gradient out of forces_soap. It is carried separately.
#ifndef _GPU
               res%energies_soap = res%energies_soap + res%this_energies

               if (model%soap_turbo_hypers(i)%is_dipole_model) then
                  res%local_dipoles = res%local_dipoles + res%this_local_dipoles
                  res%energies_dipole = res%energies_dipole + res%this_energies_dipole
               end if
#endif

               if (model%soap_turbo_hypers(i)%has_local_properties) then

#ifndef _GPU
                  res%local_properties(:, :) = res%local_properties(:, :) + res%this_local_properties(:, :)
#endif
                  if (any(model%soap_turbo_hypers(i)&
                       &%local_property_models(:)%do_derivatives) &
                       & .and. params%do_derivatives) then
                     if (size(full_pair) > 0) then
                        do kp = this_j_beg, this_j_end
                           res%local_properties_cart_der(:, full_pair(kp), :) = &
                              res%local_properties_cart_der(:, full_pair(kp), :) + &
                              res%this_local_properties_cart_der(:, kp, :)
                        end do
                     else
                        res%local_properties_cart_der(:, this_j_beg:this_j_end, :) =&
                             & res%local_properties_cart_der(:, this_j_beg:this_j_end, :) +&
                             & res%this_local_properties_cart_der(:, this_j_beg:this_j_end, :)
                     end if
                  end if

               end if
               if (params%do_forces) then
#ifndef _GPU
                  res%forces_soap = res%forces_soap + res%this_forces
#endif
                  res%virial_soap = res%virial_soap + res%this_virial
               end if
            end do
#ifdef _GPU
         end if
!$omp end parallel
         deallocate (batches, batch_done)
#endif
         n_lp_count = n_lp_count + model%soap_turbo_hypers(i)%n_local_properties

#ifdef _GPU
         call gpu_free_async(nf_d, gpu_stream)
         call gpu_free_async(rcut_hard_d, gpu_stream)
         call gpu_free_async(rcut_soft_d, gpu_stream)
         call gpu_free_async(global_scaling_d, gpu_stream)
         call gpu_free_async(atom_sigma_r_d, gpu_stream)
         call gpu_free_async(atom_sigma_r_scaling_d, gpu_stream)
         call gpu_free_async(atom_sigma_t_d, gpu_stream)
         call gpu_free_async(atom_sigma_t_scaling_d, gpu_stream)
         call gpu_free_async(amplitude_scaling_d, gpu_stream)
         call gpu_free_async(alpha_max_d, gpu_stream)
         call gpu_free_async(central_weight_d, gpu_stream)

         if (model%soap_turbo_hypers(i)%has_local_properties) then
            do j = 1, model%soap_turbo_hypers(i)%n_local_properties
               call gpu_free_async(model%soap_turbo_hypers(i)%local_property_models(j)%alphas_d, gpu_stream)
               call gpu_free_async(model%soap_turbo_hypers(i)%local_property_models(j)%Qs_d, gpu_stream)
            end do
         end if

         call soap_backend_end()

         call get_time(time%soap_solo(2))
         deallocate (species_supercell, species_multiplicity_supercell)
         if (use_dev) then
            call gpu_free_async(sp_sc_d, gpu_stream)
            call gpu_free_async(mult_sc_d, gpu_stream)
         end if
         soap_batches_on_device = soap_batches_on_device .and. use_dev .and. device_batches_ok
#endif
         deallocate (i_beg_list, i_end_list, j_beg_list, j_end_list)
#ifdef _GPU
         time%soap_solo(3) = time%soap_solo(3) + time%soap_solo(2) - time%soap_solo(1)
#endif

         ! THIS WON'T WORK! THE SOAP AND SOAP DERIVATIVES NEED TO BE COLLECTED FROM ALL RANKS <--------------------- FIX THIS!!!!
         ! AT THE MOMENT I'M MAKING THE CODE PRINT AN ERROR MESSAGE AND STOP EXECUTION IF THE USER TRIES TO WRITE OUT THESE
         ! FILES WITH MORE THAN ONE MPI TASK
         if (comm%rank == 0) then
            !       Write out stuff - THIS SHOULD PROBABLY BE PUT IN A MODULE
            if (model%n_soap_turbo == 1) then
               i_char = ""
            else
               write (i_char, '(I7)') i
               i_char = "_"//adjustl(i_char)
            end if
            !       Write the SOAP vectors - NOT THE OPTIMAL STRATEGY IN TERMS OF DISK SPACE SINCE SOME ATOMS HAVE SOAP = 0
            if (params%write_soap) then
               if (loop%n_xyz == 1 .or. loop%md_istep == 0) then
                  open (unit=10, file="soap"//trim(i_char)//".dat", status="unknown")
               else
                  open (unit=10, file="soap"//trim(i_char)//".dat", status="old", position="append")
               end if
               if (.not. params%do_md .or. &
                   (params%do_md .and. (loop%md_istep == 0 .or. loop%md_istep == params%md_nsteps .or. &
                                        modulo(loop%md_istep, params%write_xyz) == 0))) then
                  n_sites_this = size(soap, 2)
                  n_soap = size(soap, 1)
                  write (10, *) n_sites_this, n_soap
                  do i2 = 1, n_sites_this
                     write (10, '(*(ES24.15))') soap(1:n_soap, i2)
                  end do
               end if
               close (10)
            end if
            if (allocated(soap)) deallocate (soap)

            !       Optionally, write out the derivatives (might take a lot of disk space)
            if ((params%do_derivatives .or. params%do_derivatives_fd) .and. params%write_derivatives) then
               if (loop%n_xyz == 1 .or. loop%md_istep == 0) then
                  open (unit=10, file="soap_der"//trim(i_char)//".dat", status="unknown")
               else
                  open (unit=10, file="soap_der"//trim(i_char)//".dat", status="old", position="append")
               end if
               if (.not. params%do_md .or. &
                   (params%do_md .and. (loop%md_istep == 0 .or. loop%md_istep == params%md_nsteps .or. &
                                        modulo(loop%md_istep, params%write_xyz) == 0))) then
                  !           Note, this n_sites is not the same as the total number of sites, it's just the total number
                  !           of sites that have a derivative, since the first neighbor of each site is itself, the site
                  !           ID can always be retrieved from there. Note also that the sites are not necessarily given in
                  !           order
                  n_sites_this = size(der_neighbors, 1)
                  n_soap = size(soap_cart_der, 2)
                  nl%n_atom_pairs = size(der_neighbors_list, 1)
                  write (10, *) state%n_sites, n_soap, nl%n_atom_pairs
                  k = 1
                  k2 = 0
                  do i2 = 1, n_sites_this
                     write (10, *) der_neighbors_list(k), der_neighbors(i2), der_neighbors_list(k:k + der_neighbors(i2) - 1)
                     k = k + der_neighbors(i)
                     do j = 1, der_neighbors(i)
                        k2 = k2 + 1
                        write (10, '(*(ES24.15))') soap_cart_der(1, 1:n_soap, k2)
                        write (10, '(*(ES24.15))') soap_cart_der(2, 1:n_soap, k2)
                        write (10, '(*(ES24.15))') soap_cart_der(3, 1:n_soap, k2)
                     end do
                  end do
               end if
               close (10)
            end if
            if (params%write_derivatives) then
               deallocate (soap_cart_der, der_neighbors, der_neighbors_list)
            end if
         end if

         call time_end(time%soap)

      end do
#ifdef _GPU
      if (acc_on) then
         call cpy_dtoh(acc_d(1), c_loc(res%energies_soap), st_acc(1), gpu_stream)
         if (st_acc(2) > 0) call cpy_dtoh(acc_d(2), c_loc(res%forces_soap), st_acc(2), gpu_stream)
         call cpy_dtoh(acc_d(3), c_loc(res%virial_soap), st_acc(3), gpu_stream)
         call gpu_stream_sync(gpu_stream)
         call gpu_free_async(acc_d(1), gpu_stream)
         call gpu_free_async(acc_d(2), gpu_stream)
         call gpu_free_async(acc_d(3), gpu_stream)
      end if
#endif
      call time_end(time%gap)
#ifdef _GPU

   contains

!     The host-side preparation of batch jb of descriptor i.
      subroutine prepare_batch(jb, b)
         integer, intent(in) :: jb
         type(soap_batch_t), intent(inout) :: b
         integer :: i_beg
         integer :: i_end
         integer :: j_beg
         integer :: j_end

         i_beg = dom%i_beg - 1 + i_beg_list(jb)
         i_end = dom%i_beg - 1 + i_end_list(jb)
         j_beg = dom%j_beg - 1 + j_beg_list(jb)
         j_end = dom%j_beg - 1 + j_end_list(jb)
         call prepare_gap_soap_batch(state%n_sites, i_end - i_beg + 1, nl%n_neigh(i_beg:i_end), &
                                     nl%neighbors_list(j_beg:j_end), model%soap_turbo_hypers(i)%n_species, &
                                     model%soap_turbo_hypers(i)%species_types, nl%rjs(j_beg:j_end), &
                                     nl%thetas(j_beg:j_end), nl%phis(j_beg:j_end), nl%xyz(1:3, j_beg:j_end), &
                                     model%soap_turbo_hypers(i)%rcut_hard, model%soap_turbo_hypers(i)%central_species, &
                                     state%xyz_species(i_beg:i_end), state%xyz_species_supercell, params%all_atoms, &
                                     params%which_atom, state%indices, species_supercell, &
                                     species_multiplicity_supercell, b)
      end subroutine prepare_batch

!     The flush before batch_done(jb) publishes the batch to thread 0.
      subroutine prepare_worker()
         integer :: jb
         do
!$omp atomic capture
            jb = next_batch
            next_batch = next_batch + 1
!$omp end atomic
            if (jb > size(i_beg_list)) exit
            call prepare_batch(jb, batches(jb))
!$omp flush
!$omp atomic write
            batch_done(jb) = 1
         end do
      end subroutine prepare_worker

!     Whether get_gap_soap forms local-property gradients for this
!     descriptor: they are copied out pair by pair through in_to_out_pairs.
      logical function lp_gradients(h)
         type(soap_turbo), intent(in) :: h
         lp_gradients = .false.
         if (.not. h%has_local_properties .or. .not. params%do_derivatives) return
         lp_gradients = any(h%local_property_models(1:h%n_local_properties)%do_derivatives)
      end function lp_gradients

!     Batch jb built on the device into b; unchecked since the last rebuild, it
!     is made on the host too, and a difference keeps the host's for the run.
      subroutine device_batch(jb, b)
         integer, intent(in) :: jb
         type(soap_batch_t), intent(inout), target :: b
         type(soap_batch_t), target :: h
         integer :: i_beg
         integer :: i_end
         integer :: j_beg
         integer :: j_end
         integer :: max_mult
         integer(c_int) :: c_ns
         integer(c_int) :: c_np
         integer(c_int) :: c_na

         i_beg = dom%i_beg - 1 + i_beg_list(jb)
         i_end = dom%i_beg - 1 + i_end_list(jb)
         j_beg = dom%j_beg - 1 + j_beg_list(jb)
         j_end = dom%j_beg - 1 + j_end_list(jb)
         max_mult = size(species_supercell, 1)
         call gpu_soap_batch_build(dl_n_neigh_d, dl_nl_d, dl_rjs_d, dl_xyz_d, sp_sc_d, mult_sc_d, max_mult, &
                                   i_beg, i_end, j_beg, j_end - j_beg + 1, state%n_sites, &
                                   model%soap_turbo_hypers(i)%central_species, &
                                   maxval(model%soap_turbo_hypers(i)%rcut_hard), &
                                   model%soap_turbo_hypers(i)%n_species, c_ns, c_np, c_na, gpu_stream)
         b%n_sites = c_ns
         b%n_atom_pairs = c_np
         b%n_all_sites = c_na
         b%max_species_multiplicity = max_mult
         b%n_sites_supercell = size(state%xyz_species_supercell)
         allocate (b%n_neigh(1:c_ns), b%species(1:max_mult, 1:c_ns), b%species_multiplicity(1:c_ns))
         allocate (b%in_to_out_site(1:c_na))
!        What get_gap_soap would otherwise read per pair on the host, empty.
         allocate (b%neighbors_list(1:0), b%rjs(1:0), b%thetas(1:0), b%phis(1:0), b%xyz(1:3, 1:0))
         allocate (b%mask(1:0, 1:model%soap_turbo_hypers(i)%n_species), b%mask0(1:0, 1:0))
         allocate (b%in_to_out_pairs(1:0), b%out_to_in_site(1:0), b%is_atom_seen(1:0))
         allocate (b%species0(1:max_mult, 1:0), b%species_multiplicity0(1:0))
         if (c_ns > 0 .and. c_np > 0) then
            call gpu_soap_batch_take(b%rjs_d, b%xyz_d, b%mask_d, b%nl_d, c_null_ptr, c_loc(b%n_neigh), &
                                     c_loc(b%species), c_loc(b%species_multiplicity), c_loc(b%in_to_out_site), &
                                     gpu_stream)
         end if
         b%on_device = .true.
         b%ready = .true.

         if (batch_checked(i) == geometry_generation) return
!        Checked before, and no check due on this list.
         if (batch_checked(i) >= 0 .and. .not. geometry_check_due(geometry_generation)) return
         call prepare_batch(jb, h)
         if (same_batch(b, h)) then
            batch_checked(i) = geometry_generation
            return
         end if
         if (comm%rank == 0) write (*, '(A,I0,A)') ' <<<< GPU >>>> SOAP batch built on the device differs from '// &
            'the host''s (descriptor ', i, '); preparing batches on the host from now on'
         device_batches_ok = .false.
         if (c_associated(b%rjs_d)) call gpu_free_async(b%rjs_d, gpu_stream)
         if (c_associated(b%xyz_d)) call gpu_free_async(b%xyz_d, gpu_stream)
         if (c_associated(b%mask_d)) call gpu_free_async(b%mask_d, gpu_stream)
         if (c_associated(b%nl_d)) call gpu_free_async(b%nl_d, gpu_stream)
         b = h
      end subroutine device_batch

!     The device batch bd against the host's bh, bit for bit.
      logical function same_batch(bd, bh) result(same)
         type(soap_batch_t), intent(in) :: bd
         type(soap_batch_t), intent(in) :: bh
         real(dp), allocatable, target :: r(:)
         real(dp), allocatable, target :: x(:, :)
         integer(c_int8_t), allocatable, target :: m(:, :)
         integer, allocatable, target :: nlist(:)
         integer :: np
         integer :: ns

         same = bd%n_sites == bh%n_sites .and. bd%n_atom_pairs == bh%n_atom_pairs .and. &
                bd%n_all_sites == bh%n_all_sites
         if (.not. same) return
         ns = bh%n_sites
         np = bh%n_atom_pairs
         if (ns == 0) return
         same = all(bd%n_neigh == bh%n_neigh) .and. all(bd%species == bh%species) .and. &
                all(bd%species_multiplicity == bh%species_multiplicity) .and. &
                all(bd%in_to_out_site == bh%in_to_out_site)
         if (.not. same .or. np == 0) return
         allocate (r(1:np), x(1:3, 1:np), m(1:np, 1:size(bh%mask, 2)), nlist(1:np))
         call cpy_dtoh(bd%rjs_d, c_loc(r), int(np, c_size_t)*c_double, gpu_stream)
         call cpy_dtoh(bd%xyz_d, c_loc(x), int(3*np, c_size_t)*c_double, gpu_stream)
         call cpy_dtoh(bd%mask_d, c_loc(m), int(size(m), c_size_t), gpu_stream)
         call cpy_dtoh(bd%nl_d, c_loc(nlist), int(np, c_size_t)*c_int, gpu_stream)
         call gpu_stream_sync(gpu_stream)
         same = all(transfer(r, 1_c_int64_t, np) == transfer(bh%rjs, 1_c_int64_t, np)) .and. &
                all(transfer(x, 1_c_int64_t, 3*np) == transfer(bh%xyz, 1_c_int64_t, 3*np)) .and. &
                all((m /= 0) .eqv. bh%mask) .and. all(nlist == bh%neighbors_list)
      end function same_batch
#endif
   end subroutine compute_soap

!  Release the device copies of the compression basis that outlive a step.
   subroutine soap_free_device(model)
      type(model_t), intent(inout) :: model
#ifdef _GPU
      integer :: i

      do i = 1, model%n_soap_turbo
         if (.not. model%soap_turbo_hypers(i)%recompute_basis) then
            call gpu_free_async(model%soap_turbo_hypers(i)%W_d, gpu_stream)
            call gpu_free_async(model%soap_turbo_hypers(i)%S_d, gpu_stream)
            call gpu_free_async(model%soap_turbo_hypers(i)%multiplicity_array_d, gpu_stream)
         end if
      end do
#endif
   end subroutine soap_free_device

end module turbogap_soap
