! Copyright (c) 2020-2026 by Albert Bartok and Miguel Caro
!
! The two-body, core-potential and three-body contributions: the GPU
! implementation of the gap_backend seam. The CPU implementation is
! gap_backend_cpu.f90 on the master branch. Same module name, same three
! contribution procedures, same argument lists; the Makefile compiles one.
!
! The point of this file is what is NOT in its interface. These three
! computations were internal procedures of turbogap.f90 reaching ten device
! buffers by host association -- rjs_d, xyz_d, species_d, neighbors_list_d,
! neighbor_species_d, n_neigh_d, alphas_d, qs_d, cutoff_d and the stream. The
! driver allocated them, the procedures used them, the driver freed them, and
! none of that could be expressed in an interface a CPU build could also
! satisfy. They are module state here, so the driver never names a device
! pointer and the argument lists match the CPU side exactly.
!
! gap_backend_begin uploads the neighbour data once for all three calls, which
! is what the driver used to do inline; gap_backend_end frees it. On the CPU
! both are empty.
!
! alphas_d is declared here rather than shared with the driver on purpose. The
! driver reuses one alphas_d for the SOAP path and the 2b/3b path -- separate
! allocate/upload/free cycles holding different data through one name. That is
! the reuse pattern that hid bug 5 (handoff section 4); the backend owning its
! own removes one instance of it.
module gap_backend

   use kinds

   use types
   use gap
   use gap_2b_sums, only: interpolation_tables_on, tab2b, tab2b_get
   use error, only: turbogap_abort
   use timing
   use F_B_C
   use iso_c_binding

   implicit none

   private
   public :: gap_backend_init
   public :: gap_backend_begin
   public :: gap_backend_end
   public :: gap_backend_pair_data
   public :: gap_backend_geometry_on_device
   public :: add_2b_contribution
   public :: add_core_pot_contribution
   public :: add_3b_contribution

!   Device state owned by this module. Named as in the driver so the lifted
!   bodies below are unchanged.
   type(c_ptr) :: n_neigh_d
   type(c_ptr) :: species_d
   type(c_ptr) :: neighbor_species_d
   type(c_ptr) :: rjs_d
   type(c_ptr) :: xyz_d
   type(c_ptr) :: neighbors_list_d
   type(c_ptr) :: alphas_d
   type(c_ptr) :: cutoff_d
   type(c_ptr) :: qs_d
   type(c_ptr) :: gpu_stream

!   Kept between evaluations: the list and the pair geometry. A buffer only
!   grows; cap_* is its size in bytes.
   integer(c_size_t), save :: cap_neighbor_species = 0
   integer(c_size_t), save :: cap_neighbors_list = 0
   integer(c_size_t), save :: cap_rjs = 0
   integer(c_size_t), save :: cap_xyz = 0
   integer(c_size_t), save :: cap_positions = 0
   type(c_ptr), save :: positions_d = c_null_ptr
   type(c_ptr), save :: mismatch_d = c_null_ptr
!   The geometry_generation (neighbors.f90) of the device list, and of the last
!   device geometry checked against the host's; -1 for none.
   integer, save :: list_generation = -1
   integer, save :: checked_generation = -1
!   geometry_calls at the previous evaluation.
   integer, save :: calls_seen = -1
!   Cleared for the rest of the run by a failed check.
   logical, save :: device_geometry_ok = .true.
!   Between gap_backend_begin and gap_backend_end: the device holds this
!   evaluation's list and geometry (gap_backend_pair_data).
   logical, save :: pairs_ready = .false.
!   The last gap_backend_begin formed rjs and xyz on the device, or matched the host's.
   logical, save :: geometry_was_device = .false.
!   geometry_generation whose list and neighbor_species device_list_build left
!   in neighbors_list_d and neighbor_species_d; -1 = none.
   integer, save :: device_list_generation = -1

contains

! Take the stream the backend launches on from gpu_context, so the call itself
! carries no device handle and the CPU branch can offer the same name with an
! empty body. Called once from the driver, straight after gpu_context_init.
   subroutine gap_backend_init()
      use gpu_context, only: ctx_stream => gpu_stream
      use neighbors, only: device_list_builder
      implicit none
      gpu_stream = ctx_stream
      device_list_builder => device_list_build
   end subroutine gap_backend_init

!   build_neighbors_list's device_list_builder: the list into neighbors_list_d and
!   neighbor_species_d. With check_list and check_species it is compared with the
!   host's instead, and a difference turns the device build off for the run.
   subroutine device_list_build(positions, n_sites, box_l, mx, my, mz, tol, rcut, do_list, species, &
                                n_neigh, n_pairs, built, check_list, check_species)
      use neighbors, only: device_list_ok, geometry_generation
      implicit none
      real(dp), intent(in), target :: positions(:, :)
      integer, intent(in) :: n_sites
      real(dp), intent(in) :: box_l(1:3)
      integer, intent(in) :: mx
      integer, intent(in) :: my
      integer, intent(in) :: mz
      real(dp), intent(in) :: tol
      real(dp), intent(in) :: rcut
      logical, intent(in) :: do_list(:)
      integer, intent(in), target :: species(:)
      integer, intent(in), optional :: check_list(:)
      integer, intent(in), optional :: check_species(:)
      integer, intent(out) :: n_pairs
      logical, intent(out) :: built
      integer, intent(inout), target :: n_neigh(:)
      integer, allocatable, target :: dl(:)
      integer, allocatable, target :: nn(:)
      integer, allocatable, target :: got_list(:)
      integer, allocatable, target :: got_species(:)
      integer(c_long_long) :: total
      integer(c_size_t) :: st
      logical :: grown
      logical :: same

      built = .false.
      n_pairs = 0
      if (n_sites < 1) return
      allocate (dl(1:n_sites), nn(1:n_sites))
      dl = merge(1, 0, do_list(1:n_sites))
      total = gpu_list_count(c_loc(positions), c_loc(dl), c_loc(species), n_sites, box_l(1), box_l(2), box_l(3), &
                             mx, my, mz, tol, rcut, c_loc(nn), gpu_stream)
      st = int(total, c_size_t)*c_int
      grown = .false.
      call keep_room(neighbors_list_d, cap_neighbors_list, max(st, int(c_int, c_size_t)), grown)
      call keep_room(neighbor_species_d, cap_neighbor_species, max(st, int(c_int, c_size_t)), grown)
      call gpu_list_fill(neighbors_list_d, neighbor_species_d, gpu_stream)
      if (present(check_list)) then
         same = all(nn == n_neigh(1:n_sites)) .and. size(check_list) == total .and. size(check_species) >= total
         if (same .and. total > 0) then
            allocate (got_list(1:total), got_species(1:total))
            call cpy_dtoh(neighbors_list_d, c_loc(got_list), st, gpu_stream)
            call cpy_dtoh(neighbor_species_d, c_loc(got_species), st, gpu_stream)
            call gpu_stream_sync(gpu_stream)
            same = all(got_list == check_list(1:total)) .and. all(got_species == check_species(1:total))
         end if
         if (.not. same) then
            device_list_ok = .false.
            write (*, '(A)') ' <<<< GPU >>>> neighbour list built on the device differs from the host''s; '// &
               'building it on the host from now on'
         else
!           The device holds this generation's list too: nothing to upload.
            device_list_generation = geometry_generation
         end if
         return
      end if
      n_neigh(1:n_sites) = nn
      n_pairs = int(total)
      built = .true.
!     build_neighbors_list counts this build as the next generation.
      device_list_generation = geometry_generation + 1
   end subroutine device_list_build

! Upload the neighbour data once for all three contribution calls. The list goes
! up when rebuilt; rjs and xyz are formed on the device when build_neighbors_list
! made them from this list and positions by the orthorhombic minimum image,
! checked bit for bit on a list's first evaluation, and are uploaded otherwise.
   subroutine gap_backend_begin(params, rjs, xyz, n_neigh, species, neighbor_species, &
                                neighbors_list, i_beg, i_end, j_beg, j_end, positions)

      use neighbors, only: geometry_rjs, geometry_list, geometry_positions, geometry_n_pairs, &
                           geometry_n_positions, geometry_inline, geometry_box_l, geometry_generation, geometry_calls, &
                           geometry_check_due, geometry_host_valid, list_host_valid
      implicit none
      type(input_parameters), intent(inout) :: params
      real(dp), intent(in), target :: positions(:, :)
      real(dp), intent(in), allocatable, target :: rjs(:)
      real(dp), intent(in), allocatable, target :: xyz(:, :)
      integer, intent(in), allocatable, target :: n_neigh(:)
      integer, intent(in), allocatable, target :: species(:)
      integer, intent(in), allocatable, target :: neighbor_species(:)
      integer, intent(in), allocatable, target :: neighbors_list(:)
      integer, intent(in) :: i_beg
      integer, intent(in) :: i_end
      integer, intent(in) :: j_beg
      integer, intent(in) :: j_end

      integer(c_size_t) :: st_n_sites_int
      integer(c_size_t) :: st_n_atom_pairs_int
      integer(c_size_t) :: st_n_atom_pairs_double
      integer(c_size_t) :: size_maxnp_bytes
      integer(c_size_t) :: st_positions
      logical :: grown
      logical :: own_list
      logical :: fresh_list
      logical :: same_data
      logical :: use_device
      integer(c_long_long), target :: n_bad
      logical(c_bool) :: c_false
      logical(c_bool) :: c_true

      c_false = .false.
      c_true = .true.

!   i_end, not (i_end - i_beg + 1). This is the fix for the multi-rank crash.
!
!   The copy starts at c_loc(n_neigh), i.e. element 1 of the WHOLE array, and
!   the kernels index it with the GLOBAL site number:
!
!       int i_site = i_beg - 1 + threadIdx.x + blockIdx.x * blockDim.x;
!       ... species_d[i_site] ... n_neigh_d[i]  for i in [i_beg-1, i_site)
!
!   so the buffer has to reach index i_end - 1, not hold i_end - i_beg + 1
!   elements. The two agree only when i_beg == 1 -- which is rank 0, and only
!   rank 0. Every other rank read past the end of the allocation, and
!   compute-sanitizer put it exactly there:
!
!       Invalid __global__ read of size 4 bytes
!         at kernel_get_2b+0xd0 by thread (32,0,0) in block (1,0,0)
!         Access to 0x7da1bef90 is out of bounds
!         and is 112 bytes before the nearest allocation
!
!   Note the shape of the failure: it read BEFORE a neighbouring allocation, so
!   with a different allocator layout it would silently read another buffer's
!   data instead of faulting. A single-rank test can never see any of this.
!
!   The pair buffers below already do exactly this -- j_end, the global top
!   pair index, not the rank's pair count -- as does neighbors_list_d with
!   size(neighbors_list). These two were the only ones written the other way.
      st_n_sites_int = i_end*sizeof(n_neigh(1))
      call gpu_malloc_async(n_neigh_d, st_n_sites_int, gpu_stream)
      call cpy_htod(c_loc(n_neigh), n_neigh_d, st_n_sites_int, gpu_stream)
      call gpu_malloc_async(species_d, st_n_sites_int, gpu_stream)
      call cpy_htod(c_loc(species), species_d, st_n_sites_int, gpu_stream)
      ! Changed n_atom_pairs to n_atom_pairs_by_rank
      st_n_atom_pairs_int = j_end*sizeof(neighbor_species(1))
      st_n_atom_pairs_double = j_end*sizeof(rjs(1))
      size_maxnp_bytes = size(neighbors_list)*c_int
      grown = .false.
      call keep_room(neighbor_species_d, cap_neighbor_species, st_n_atom_pairs_int, grown)
      call keep_room(neighbors_list_d, cap_neighbors_list, size_maxnp_bytes, grown)
      call keep_room(rjs_d, cap_rjs, st_n_atom_pairs_double, grown)
      call keep_room(xyz_d, cap_xyz, 3*st_n_atom_pairs_double, grown)

      own_list = .false.
      if (size(neighbors_list) > 0) own_list = geometry_list == transfer(c_loc(neighbors_list(1)), geometry_list)
      fresh_list = grown .or. .not. own_list .or. list_generation /= geometry_generation
      if (fresh_list .and. own_list .and. .not. grown .and. device_list_generation == geometry_generation) then
!        Built on the device for this generation (device_list_build).
         list_generation = geometry_generation
      else if (fresh_list) then
         if (.not. list_host_valid) then
            write (*, '(A)') ' <<<< GPU >>>> the host has no neighbour list to upload'
            call turbogap_abort()
         end if
         call cpy_htod(c_loc(neighbor_species), neighbor_species_d, st_n_atom_pairs_int, gpu_stream)
         call cpy_htod(c_loc(neighbors_list), neighbors_list_d, size_maxnp_bytes, gpu_stream)
         list_generation = geometry_generation
         if (.not. own_list) list_generation = -1
      end if

      same_data = .false.
      if (own_list .and. size(rjs) > 0 .and. size(positions, 2) > 0) then
         same_data = geometry_rjs == transfer(c_loc(rjs(1)), geometry_rjs) .and. geometry_n_pairs >= j_end .and. &
                     geometry_positions == transfer(c_loc(positions(1, 1)), geometry_positions) .and. &
                     geometry_n_positions == size(positions, 2)
      end if
      use_device = device_geometry_ok .and. geometry_inline .and. same_data .and. geometry_calls /= calls_seen
      calls_seen = geometry_calls

      if (use_device) then
         st_positions = 3*size(positions, 2)*sizeof(positions(1, 1))
         grown = .false.
         call keep_room(positions_d, cap_positions, st_positions, grown)
         call cpy_htod(c_loc(positions), positions_d, st_positions, gpu_stream)
      end if

!     A list with no check due counts as checked once an earlier one has been.
      if (use_device .and. checked_generation >= 0 .and. checked_generation /= list_generation .and. &
          .not. geometry_check_due(list_generation)) checked_generation = list_generation
      if (.not. (use_device .and. checked_generation == list_generation) .and. .not. geometry_host_valid) then
         write (*, '(A)') ' <<<< GPU >>>> the host skipped the pair geometry but the device cannot form it'
         call turbogap_abort()
      end if
      if (use_device .and. checked_generation == list_generation) then
         call gpu_pair_geometry(i_beg, i_end, n_neigh_d, neighbors_list_d, positions_d, geometry_box_l(1), &
                                geometry_box_l(2), geometry_box_l(3), rjs_d, xyz_d, c_false, &
                                c_null_ptr, gpu_stream)
      else
         call cpy_htod(c_loc(rjs), rjs_d, st_n_atom_pairs_double, gpu_stream)
         call cpy_htod(c_loc(xyz), xyz_d, 3*st_n_atom_pairs_double, gpu_stream)
         if (use_device) then
!           First evaluation of this list: count the pairs that differ.
            if (.not. c_associated(mismatch_d)) call gpu_malloc_async(mismatch_d, int(8, c_size_t), gpu_stream)
            call gpu_memset_async(mismatch_d, 0, int(8, c_size_t), gpu_stream)
            call gpu_pair_geometry(i_beg, i_end, n_neigh_d, neighbors_list_d, positions_d, geometry_box_l(1), &
                                   geometry_box_l(2), geometry_box_l(3), rjs_d, xyz_d, c_true, &
                                   mismatch_d, gpu_stream)
            n_bad = 0
            call cpy_dtoh(mismatch_d, c_loc(n_bad), int(8, c_size_t), gpu_stream)
            call gpu_stream_sync(gpu_stream)
            if (n_bad == 0) then
               checked_generation = list_generation
            else
               device_geometry_ok = .false.
               write (*, '(A,I0,A)') ' <<<< GPU >>>> pair geometry formed on the device differs from the host''s in ', &
                  n_bad, ' pairs; uploading the host''s from now on'
            end if
         end if
      end if

      geometry_was_device = use_device .and. checked_generation == list_generation
      pairs_ready = .true.

   end subroutine gap_backend_begin

!   The last evaluation formed rjs and xyz on the device, and still may.
   logical function gap_backend_geometry_on_device() result(yes)
      yes = geometry_was_device .and. device_geometry_ok
   end function gap_backend_geometry_on_device

!   gap_backend_begin's device copies of the whole list for a batch built on the
!   device; ready is false outside gap_backend_begin ... gap_backend_end.
   subroutine gap_backend_pair_data(ready, n_neigh_dp, neighbors_list_dp, rjs_dp, xyz_dp)
      implicit none
      logical, intent(out) :: ready
      type(c_ptr), intent(out) :: n_neigh_dp
      type(c_ptr), intent(out) :: neighbors_list_dp
      type(c_ptr), intent(out) :: rjs_dp
      type(c_ptr), intent(out) :: xyz_dp

      ready = pairs_ready
      n_neigh_dp = n_neigh_d
      neighbors_list_dp = neighbors_list_d
      rjs_dp = rjs_d
      xyz_dp = xyz_d
   end subroutine gap_backend_pair_data

!   buf made to hold need bytes if it does not; grown says its contents are lost.
   subroutine keep_room(buf, cap, need, grown)
      implicit none
      integer(c_size_t), intent(in) :: need
      type(c_ptr), intent(inout) :: buf
      integer(c_size_t), intent(inout) :: cap
      logical, intent(inout) :: grown

      if (cap >= need .and. c_associated(buf)) return
      if (c_associated(buf)) call gpu_free_async(buf, gpu_stream)
      cap = max(need, int(1, c_size_t))
      cap = cap + cap/8
      call gpu_malloc_async(buf, cap, gpu_stream)
      grown = .true.
   end subroutine keep_room

   subroutine gap_backend_end()
      implicit none

      call gpu_free_async(species_d, gpu_stream)
      call gpu_free_async(n_neigh_d, gpu_stream)
!   neighbor_species_d, neighbors_list_d, rjs_d and xyz_d stay for the next one.
      pairs_ready = .false.

   end subroutine gap_backend_end

! Accumulate the two-body energies, forces and virial on the GPU.
   subroutine add_2b_contribution(n_distance_2b, distance_2b_hypers, &
                                  params, rjs, xyz, n_neigh, species, neighbor_species, &
                                  i_beg, i_end, j_beg, j_end, this_energies, this_forces, this_virial, &
                                  energies_2b, forces_2b, virial_2b, time)

      implicit none
      integer, intent(in) :: n_distance_2b
      type(distance_2b), allocatable, intent(inout), target :: distance_2b_hypers(:)
      type(input_parameters), intent(inout) :: params
      real(dp), intent(in), allocatable, target :: rjs(:)
      real(dp), intent(in), allocatable, target :: xyz(:, :)
      integer, intent(in), allocatable, target :: n_neigh(:)
      integer, intent(in), allocatable, target :: species(:)
      integer, intent(in), allocatable, target :: neighbor_species(:)
      integer, intent(in) :: i_beg
      integer, intent(in) :: i_end
      integer, intent(in) :: j_beg
      integer, intent(in) :: j_end
      real(dp), intent(inout), allocatable, target :: this_energies(:)
      real(dp), intent(inout), allocatable, target :: this_forces(:, :)
      real(dp), intent(inout), target :: this_virial(1:3, 1:3)
      real(dp), intent(inout), allocatable, target :: energies_2b(:)
      real(dp), intent(inout), allocatable, target :: forces_2b(:, :)
      real(dp), intent(inout), target :: virial_2b(1:3, 1:3)
      type(times_t), intent(inout) :: time
      type(c_ptr) :: energies_2b_d
      type(c_ptr) :: forces_2b_d
      type(c_ptr) :: virial_2b_d
      type(c_ptr) :: desc_int_d
      type(c_ptr) :: desc_real_d
      integer(c_int), allocatable, target :: desc_int(:, :)
      real(dp), allocatable, target :: desc_real(:, :)
      real(dp), allocatable, target :: alphas_all(:)
      real(dp), allocatable, target :: cutoff_all(:)
      real(dp), allocatable, target :: qs_all(:)
      real(dp), allocatable, target :: gh_all(:, :)
      integer, allocatable :: tab_it(:)
      type(c_ptr) :: gh_d
      integer :: i
      integer :: n
      integer :: off
      integer :: n_sparse
      integer :: n_nodes
      integer(c_size_t) :: st_n_sites_double
      integer(c_size_t) :: st_virial
      logical(c_bool) :: c_do_forces
      integer :: n_sites
      real(dp) :: t1
      real(dp) :: t2

      n_sites = i_end - i_beg + 1
      c_do_forces = logical(params%do_forces, kind=c_bool)
!   These two were set in the 2b procedure and read by the other two through
!   host association -- an undocumented ordering dependency between the three,
!   which is exactly what a shared host scope hides. Each computes its own now.
      st_n_sites_double = int(n_sites, c_size_t)*c_double
      st_virial = int(9, c_size_t)*c_double

      if (n_distance_2b == 0) return

      call time_start(time%gap_2b, "2b")

!   size(energies_2b), not the rank's site count. Same defect as the one fixed
!   in gap_backend_begin, one layer along and on the OUTPUT side.
!
!   The 2b kernels write energies_d[i_site] and forces_d[3*i_site + l] with the
!   GLOBAL site index, and the host arrays it is copied to and from --
!   energies_2b, forces_2b, this_energies, this_forces -- are allocated
!   (1:n_sites) over the WHOLE system on every rank (turbogap.f90). Only the
!   device buffer was sized by (i_end - i_beg + 1), so on any rank but the first
!   the kernel wrote past the end of it and the read-back took the wrong slice.
!
!   Sizing from the host array rather than from a count means the buffer cannot
!   drift from the thing it is copied to. add_3b_contribution has always done
!   this (size(n_neigh), size(forces,2)); 2b and core_pot were the two that did
!   not.
      st_n_sites_double = size(energies_2b)*sizeof(energies_2b(1))
      call gpu_malloc_async(energies_2b_d, st_n_sites_double, gpu_stream)
      call cpy_htod(c_loc(energies_2b), energies_2b_d, st_n_sites_double, gpu_stream)
      call gpu_malloc_async(forces_2b_d, 3*st_n_sites_double, gpu_stream)
      call cpy_htod(c_loc(forces_2b), forces_2b_d, 3*st_n_sites_double, gpu_stream)
      st_virial = 9*sizeof(virial_2b(1, 1))
      call gpu_malloc_async(virial_2b_d, st_virial, gpu_stream)
      call cpy_htod(c_loc(virial_2b), virial_2b_d, st_virial, gpu_stream)

      allocate (desc_int(1:6, 1:n_distance_2b))
      allocate (desc_real(1:4, 1:n_distance_2b))
      n_sparse = 0
      do i = 1, n_distance_2b
         n_sparse = n_sparse + distance_2b_hypers(i)%n_sparse
      end do
      allocate (alphas_all(1:n_sparse))
      allocate (cutoff_all(1:n_sparse))
      allocate (qs_all(1:n_sparse))
      off = 0
      do i = 1, n_distance_2b
         n = distance_2b_hypers(i)%n_sparse
         desc_int(1, i) = species_index(distance_2b_hypers(i)%species1, params%species_types)
         desc_int(2, i) = species_index(distance_2b_hypers(i)%species2, params%species_types)
         desc_int(3, i) = n
         desc_int(4, i) = off
         desc_real(1, i) = distance_2b_hypers(i)%rcut
         desc_real(2, i) = distance_2b_hypers(i)%delta
         desc_real(3, i) = distance_2b_hypers(i)%sigma
         alphas_all(off + 1:off + n) = distance_2b_hypers(i)%alphas(1:n)
         cutoff_all(off + 1:off + n) = distance_2b_hypers(i)%cutoff(1:n)
         qs_all(off + 1:off + n) = distance_2b_hypers(i)%Qs(1:n, 1)
         off = off + n
      end do

!   The host's tables, for the descriptors whose table passed its check:
!   desc_int(5) is its first node in gh_all, -1 for exact sums.
      allocate (tab_it(1:n_distance_2b))
      tab_it = 0
      n_nodes = 0
      desc_int(5, 1:n_distance_2b) = -1
      desc_int(6, 1:n_distance_2b) = 0
      desc_real(4, 1:n_distance_2b) = 0.d0
      if (interpolation_tables_on) then
         do i = 1, n_distance_2b
            n = distance_2b_hypers(i)%n_sparse
            call tab2b_get(distance_2b_hypers(i)%rcut, distance_2b_hypers(i)%delta, distance_2b_hypers(i)%sigma, &
                           distance_2b_hypers(i)%alphas(1:n), distance_2b_hypers(i)%cutoff(1:n), &
                           distance_2b_hypers(i)%Qs(1:n, 1), tab_it(i))
            if (.not. tab2b(tab_it(i))%ok) cycle
            desc_int(5, i) = n_nodes
            desc_int(6, i) = tab2b(tab_it(i))%n
            desc_real(4, i) = tab2b(tab_it(i))%inv_h
            n_nodes = n_nodes + tab2b(tab_it(i))%n + 7
         end do
      end if
      allocate (gh_all(1:2, 1:max(1, n_nodes)))
      gh_all = 0.d0
      do i = 1, n_distance_2b
         if (desc_int(5, i) < 0) cycle
         gh_all(1:2, desc_int(5, i) + 1:desc_int(5, i) + desc_int(6, i) + 7) = tab2b(tab_it(i))%gh
      end do
      desc_int_d = to_device(c_loc(desc_int), int(sizeof(desc_int), c_size_t))
      desc_real_d = to_device(c_loc(desc_real), int(sizeof(desc_real), c_size_t))
      alphas_d = to_device(c_loc(alphas_all), int(sizeof(alphas_all), c_size_t))
      cutoff_d = to_device(c_loc(cutoff_all), int(sizeof(cutoff_all), c_size_t))
      qs_d = to_device(c_loc(qs_all), int(sizeof(qs_all), c_size_t))
      gh_d = to_device(c_loc(gh_all), int(sizeof(gh_all), c_size_t))

      call gpu_get_2b_all(i_beg, i_end, sum(n_neigh(i_beg:i_end)), n_distance_2b, desc_int_d, desc_real_d, alphas_d, &
                          cutoff_d, qs_d, gh_d, 0.5d0, n_neigh_d, species_d, neighbor_species_d, rjs_d, xyz_d, c_do_forces, &
                          energies_2b_d, forces_2b_d, virial_2b_d, gpu_stream)

      call gpu_free_async(desc_int_d, gpu_stream)
      call gpu_free_async(desc_real_d, gpu_stream)
      call gpu_free_async(alphas_d, gpu_stream)
      call gpu_free_async(cutoff_d, gpu_stream)
      call gpu_free_async(qs_d, gpu_stream)
      call gpu_free_async(gh_d, gpu_stream)

!     The kernel accumulates into the device buffers, which held the host
!     totals on entry.
      call cpy_dtoh(energies_2b_d, c_loc(this_energies), st_n_sites_double, gpu_stream)
      call cpy_dtoh(forces_2b_d, c_loc(this_forces), 3*st_n_sites_double, gpu_stream)
      call cpy_dtoh(virial_2b_d, c_loc(this_virial), st_virial, gpu_stream)

      call gpu_stream_sync(gpu_stream)
      energies_2b = energies_2b + this_energies
      if (params%do_forces) then
         forces_2b = forces_2b + this_forces
         virial_2b = virial_2b + this_virial
      end if

      call gpu_free_async(energies_2b_d, gpu_stream)
      call gpu_free_async(forces_2b_d, gpu_stream)
      call gpu_free_async(virial_2b_d, gpu_stream)

!   Encloses the gpu_stream_sync above, so it measures the kernels.
      call time_end(time%gap_2b, "2b")

   end subroutine add_2b_contribution

! Accumulate the core-potential energies, forces and virial on the GPU.
   subroutine add_core_pot_contribution(n_core_pot, core_pot_hypers, &
                                        params, rjs, xyz, n_neigh, species, neighbor_species, &
                                        i_beg, i_end, j_beg, j_end, this_energies, this_forces, this_virial, &
                                        energies_core_pot, forces_core_pot, virial_core_pot, time)

      implicit none
      integer, intent(in) :: n_core_pot
      type(core_pot), allocatable, intent(inout), target :: core_pot_hypers(:)
      type(input_parameters), intent(inout) :: params
      real(dp), intent(in), allocatable, target :: rjs(:)
      real(dp), intent(in), allocatable, target :: xyz(:, :)
      integer, intent(in), allocatable, target :: n_neigh(:)
      integer, intent(in), allocatable, target :: species(:)
      integer, intent(in), allocatable, target :: neighbor_species(:)
      integer, intent(in) :: i_beg
      integer, intent(in) :: i_end
      integer, intent(in) :: j_beg
      integer, intent(in) :: j_end
      real(dp), intent(inout), allocatable, target :: this_energies(:)
      real(dp), intent(inout), allocatable, target :: this_forces(:, :)
      real(dp), intent(inout), target :: this_virial(1:3, 1:3)
      real(dp), intent(inout), allocatable, target :: energies_core_pot(:)
      real(dp), intent(inout), allocatable, target :: forces_core_pot(:, :)
      real(dp), intent(inout), target :: virial_core_pot(1:3, 1:3)
      type(times_t), intent(inout) :: time
      type(c_ptr) :: energies_core_pot_d
      type(c_ptr) :: forces_core_pot_d
      type(c_ptr) :: virial_core_pot_d
      type(c_ptr) :: x_d
      type(c_ptr) :: V_d
      type(c_ptr) :: dVdx2_d
      type(c_ptr) :: desc_int_d
      type(c_ptr) :: desc_real_d
      integer(c_int), allocatable, target :: desc_int(:, :)
      real(dp), allocatable, target :: desc_real(:, :)
      real(dp), allocatable, target :: x_all(:)
      real(dp), allocatable, target :: V_all(:)
      real(dp), allocatable, target :: dVdx2_all(:)
      integer :: i
      integer :: n
      integer :: off
      integer :: n_sparse
      integer(c_size_t) :: st_n_sites_double
      integer(c_size_t) :: st_virial
      logical(c_bool) :: c_do_forces
      integer :: n_sites
      real(dp) :: t1
      real(dp) :: t2

      n_sites = i_end - i_beg + 1
      c_do_forces = logical(params%do_forces, kind=c_bool)
!   These two were set in the 2b procedure and read by the other two through
!   host association -- an undocumented ordering dependency between the three,
!   which is exactly what a shared host scope hides. Each computes its own now.
      st_n_sites_double = int(n_sites, c_size_t)*c_double
      st_virial = int(9, c_size_t)*c_double

      if (n_core_pot == 0) return

      !        print *, rank, " > Allocating core_pot on gpu "
!   Global, not rank-local -- see the note in add_2b_contribution. The core
!   potential kernel indexes energies_d and forces_d exactly as the 2b one does.
      st_n_sites_double = size(energies_core_pot)*sizeof(energies_core_pot(1))
      call gpu_malloc_async(energies_core_pot_d, st_n_sites_double, gpu_stream)
      call cpy_htod(c_loc(energies_core_pot), energies_core_pot_d, st_n_sites_double, gpu_stream)
      call gpu_malloc_async(forces_core_pot_d, 3*st_n_sites_double, gpu_stream)
      call cpy_htod(c_loc(forces_core_pot), forces_core_pot_d, 3*st_n_sites_double, gpu_stream)
      st_virial = 9*sizeof(virial_core_pot(1, 1))
      call gpu_malloc_async(virial_core_pot_d, st_virial, gpu_stream)
      call cpy_htod(c_loc(virial_core_pot), virial_core_pot_d, st_virial, gpu_stream)

      call time_start(time%gap_core_pot, "core_pot")
      allocate (desc_int(1:4, 1:n_core_pot))
      allocate (desc_real(1:3, 1:n_core_pot))
      n_sparse = 0
      do i = 1, n_core_pot
         n_sparse = n_sparse + core_pot_hypers(i)%n
      end do
      allocate (x_all(1:n_sparse))
      allocate (V_all(1:n_sparse))
      allocate (dVdx2_all(1:n_sparse))
      off = 0
      do i = 1, n_core_pot
         n = core_pot_hypers(i)%n
         desc_int(1, i) = species_index(core_pot_hypers(i)%species1, params%species_types)
         desc_int(2, i) = species_index(core_pot_hypers(i)%species2, params%species_types)
         desc_int(3, i) = n
         desc_int(4, i) = off
         desc_real(1, i) = core_pot_hypers(i)%yp1
         desc_real(2, i) = core_pot_hypers(i)%ypn
         desc_real(3, i) = maxval(core_pot_hypers(i)%x(1:n))
         x_all(off + 1:off + n) = core_pot_hypers(i)%x(1:n)
         V_all(off + 1:off + n) = core_pot_hypers(i)%V(1:n)
         dVdx2_all(off + 1:off + n) = core_pot_hypers(i)%dVdx2(1:n)
         off = off + n
      end do
      desc_int_d = to_device(c_loc(desc_int), int(sizeof(desc_int), c_size_t))
      desc_real_d = to_device(c_loc(desc_real), int(sizeof(desc_real), c_size_t))
      x_d = to_device(c_loc(x_all), int(sizeof(x_all), c_size_t))
      V_d = to_device(c_loc(V_all), int(sizeof(V_all), c_size_t))
      dVdx2_d = to_device(c_loc(dVdx2_all), int(sizeof(dVdx2_all), c_size_t))

      call gpu_get_core_pot_all(i_beg, i_end, sum(n_neigh(i_beg:i_end)), n_core_pot, desc_int_d, desc_real_d, x_d, V_d, &
                                dVdx2_d, n_neigh_d, species_d, neighbor_species_d, rjs_d, xyz_d, c_do_forces, &
                                energies_core_pot_d, forces_core_pot_d, virial_core_pot_d, gpu_stream)

      call gpu_free_async(desc_int_d, gpu_stream)
      call gpu_free_async(desc_real_d, gpu_stream)
      call gpu_free_async(x_d, gpu_stream)
      call gpu_free_async(V_d, gpu_stream)
      call gpu_free_async(dVdx2_d, gpu_stream)

!     As for 2b, the kernel accumulates into the device buffers.
      call cpy_dtoh(energies_core_pot_d, c_loc(this_energies), st_n_sites_double, gpu_stream)
      call cpy_dtoh(forces_core_pot_d, c_loc(this_forces), 3*st_n_sites_double, gpu_stream)
      call cpy_dtoh(virial_core_pot_d, c_loc(this_virial), st_virial, gpu_stream)

      call gpu_stream_sync(gpu_stream)

      energies_core_pot = energies_core_pot + this_energies
      if (params%do_forces) then
         forces_core_pot = forces_core_pot + this_forces
         virial_core_pot = virial_core_pot + this_virial
      end if

      call gpu_free_async(energies_core_pot_d, gpu_stream)
      call gpu_free_async(forces_core_pot_d, gpu_stream)
      call gpu_free_async(virial_core_pot_d, gpu_stream)
      call time_end(time%gap_core_pot, "core_pot")

   end subroutine add_core_pot_contribution

! Accumulate the three-body energies, forces and virial on the GPU.
   subroutine add_3b_contribution(n_angle_3b, angle_3b_hypers, neighbors_list, &
                                  params, rjs, xyz, n_neigh, species, neighbor_species, &
                                  i_beg, i_end, j_beg, j_end, this_energies, this_forces, this_virial, &
                                  forces, energies_3b, forces_3b, virial_3b, time)

      implicit none
      integer, intent(in) :: n_angle_3b
      type(angle_3b), allocatable, intent(inout), target :: angle_3b_hypers(:)
      integer, intent(in), allocatable, target :: neighbors_list(:)
      type(input_parameters), intent(inout) :: params
      real(dp), intent(in), allocatable, target :: rjs(:)
      real(dp), intent(in), allocatable, target :: xyz(:, :)
      integer, intent(in), allocatable, target :: n_neigh(:)
      integer, intent(in), allocatable, target :: species(:)
      integer, intent(in), allocatable, target :: neighbor_species(:)
      integer, intent(in) :: i_beg
      integer, intent(in) :: i_end
      integer, intent(in) :: j_beg
      integer, intent(in) :: j_end
      real(dp), intent(inout), allocatable, target :: this_energies(:)
      real(dp), intent(inout), allocatable, target :: this_forces(:, :)
      real(dp), intent(inout), target :: this_virial(1:3, 1:3)
!   Read only for its extent; the 3b kernel sizes a device buffer from it.
      real(dp), intent(in), allocatable :: forces(:, :)
      real(dp), intent(inout), allocatable, target :: energies_3b(:)
      real(dp), intent(inout), allocatable, target :: forces_3b(:, :)
      real(dp), intent(inout), target :: virial_3b(1:3, 1:3)
      type(times_t), intent(inout) :: time
      type(c_ptr) :: energies_3b_d
      type(c_ptr) :: forces_3b_d
      type(c_ptr) :: virial_3b_d
      integer :: i
      integer :: j
      integer :: sp1
      integer :: sp2
      integer :: n_sparse
      integer(c_size_t) :: st_n_sites_double
      integer(c_size_t) :: st_n_sparse_double
      integer(c_size_t) :: st_virial
      logical(c_bool) :: c_do_forces
      integer :: n_sites
      real(dp) :: t1
      real(dp) :: t2
      integer :: k
      integer :: max_np
      integer :: sp0_3b
      integer :: sp1_3b
      integer :: sp2_3b
      integer, allocatable, target :: kappas(:)
      type(c_ptr) :: kappas_array_d
      character(kind=c_char, len=4) :: c_name_3b
      integer(c_size_t) :: size_maxnp_bytes
      integer(c_size_t) :: size_maxnp_qs_bytes
      integer(c_size_t) :: size_alphas_bytes
      integer(c_size_t) :: size_energy3b
      integer(c_size_t) :: size_forces3b
      integer(c_size_t) :: size_virial3b
      type(c_ptr) :: sigma_d

      n_sites = i_end - i_beg + 1
      c_do_forces = logical(params%do_forces, kind=c_bool)
!   These two were set in the 2b procedure and read by the other two through
!   host association -- an undocumented ordering dependency between the three,
!   which is exactly what a shared host scope hides. Each computes its own now.
      st_n_sites_double = int(n_sites, c_size_t)*c_double
      st_virial = int(9, c_size_t)*c_double

      if (n_angle_3b == 0) return

      size_energy3b = size(n_neigh)*c_double
      call gpu_malloc_async(energies_3b_d, size_energy3b, gpu_stream)
      call gpu_memset_async(energies_3b_d, 0, size_energy3b, gpu_stream)
      size_forces3b = size(forces, 2)*3*c_double
      call gpu_malloc_async(forces_3b_d, size_forces3b, gpu_stream)
      call gpu_memset_async(forces_3b_d, 0, size_forces3b, gpu_stream)
      size_virial3b = 9*c_double
      call gpu_malloc_async(virial_3b_d, size_virial3b, gpu_stream)
      call gpu_memset_async(virial_3b_d, 0, size_virial3b, gpu_stream)

      size_maxnp_bytes = size(n_neigh)*c_int
      call gpu_malloc_async(kappas_array_d, size_maxnp_bytes, gpu_stream)

!   size(n_neigh), not the rank's site count, and zeroed.
!
!   The loop below indexes kappas with the GLOBAL site number i in [i_beg,i_end],
!   and the cpy_htod two statements down copies size_maxnp_bytes = size(n_neigh)
!   integers out of it. Allocated (1:i_end-i_beg+1) it was too small for both:
!   on rank 0 (i_beg = 1) the two agree by accident, and on every other rank the
!   loop wrote one element past the end of the heap block. That is the
!   `free(): invalid next size` abort, and gfortran's -fcheck=all names it
!   outright:
!
!       Fortran runtime error: Index '3589' of dimension 1 of array 'kappas'
!       above upper bound of 3588
!
!   Zeroed because only [i_beg,i_end] is filled: the rest is uploaded too, and
!   uninitialised heap makes a run that differs from itself.
      allocate (kappas(1:size(n_neigh)))
      kappas = 0

      k = 0
      do i = i_beg, i_end
         kappas(i) = k
         do j = 1, n_neigh(i)
            k = k + 1
         end do
      end do

      ! do i = 1, size(n_neigh)
      !    if( i == 1 )then
      !       kappas( i ) = 0
      !    else
      !       kappas( i ) = n_neigh( i-1 ) + kappas( i-1 )
      !    end if
      ! end do

      call cpy_htod(c_loc(kappas), kappas_array_d, size_maxnp_bytes, gpu_stream)
      call gpu_stream_sync(gpu_stream)
      deallocate (kappas)

      max_np = 0
      do i = 1, n_angle_3b
      if (angle_3b_hypers(i)%n_sparse > max_np) then
         max_np = angle_3b_hypers(i)%n_sparse
      end if
      end do

      size_maxnp_bytes = max_np*c_double
      call gpu_malloc_async(cutoff_d, size_maxnp_bytes, gpu_stream)
      call gpu_malloc_async(alphas_d, size_maxnp_bytes, gpu_stream)
      size_maxnp_qs_bytes = 3*size_maxnp_bytes
      call gpu_malloc_async(qs_d, size_maxnp_qs_bytes, gpu_stream)
      size_alphas_bytes = 3*c_double
      call gpu_malloc_async(sigma_d, size_alphas_bytes, gpu_stream)

      !       Loop through angle_3b descriptors
      do i = 1, n_angle_3b
         call time_start(time%gap_3b, "3b")

         call cpy_htod(c_loc(angle_3b_hypers(i)%cutoff), cutoff_d, size_maxnp_bytes, gpu_stream)
         call cpy_htod(c_loc(angle_3b_hypers(i)%sigma), sigma_d, size_alphas_bytes, gpu_stream)
         call cpy_htod(c_loc(angle_3b_hypers(i)%qs), qs_d, size_maxnp_qs_bytes, gpu_stream)
         call cpy_htod(c_loc(angle_3b_hypers(i)%alphas), alphas_d, size_maxnp_bytes, gpu_stream)

         call setup_3b_gpu(angle_3b_hypers(i)%kernel_type, angle_3b_hypers(i)%species_center, &
                           angle_3b_hypers(i)%species1, angle_3b_hypers(i)%species2, params%species_types, &
                           c_name_3b, sp0_3b, sp1_3b, sp2_3b)

         call gpu_3b(size(angle_3b_hypers(i)%alphas), i_end - i_beg + 1, size(rjs), size(forces, 2), &
                     sp0_3b, sp1_3b, sp2_3b, alphas_d, angle_3b_hypers(i)%delta, 0.d0, cutoff_d, gpu_stream, &
                     rjs_d, xyz_d, n_neigh_d, species_d, neighbors_list_d, neighbor_species_d, &
                     c_do_forces, angle_3b_hypers(i)%rcut, 0.5d0, sigma_d, qs_d, c_name_3b, &
                     i_beg, i_end, energies_3b_d, forces_3b_d, virial_3b_d, kappas_array_d)

         call time_end(time%gap_3b, "3b")

         ! print *, rank, " >>--- Finished 3b on gpu ---<< took ",&
         !   time%gap_3b(2) - time%gap_3b(1), " with total being ", time%gap_3b(3)

      end do

      !              As for the 2b term, the kernels accumulate into the device
      !              buffers, so the totals are only read back once the loop over
      !              descriptors has finished.
!              The READ-BACK lengths, which are the last place this file mixed
!              the two conventions.
!
!              These buffers were allocated size_energy3b = size(n_neigh) and
!              size_forces3b = size(forces,2) -- global -- and the kernel writes
!              into them at the global site index. Reading them back with
!              st_n_sites_double = (i_end - i_beg + 1) copied that many doubles
!              from OFFSET ZERO, i.e. global sites 1..n_local. On rank 0
!              (i_beg = 1) that is exactly rank 0's own sites and the answer is
!              right; on every other rank it is a slice the kernel never wrote,
!              so the rank contributed zeros and its share of the energy simply
!              vanished in the MPI_SUM.
!
!              It showed up as a 3b energy that fell to 1/nranks on a test cell
!              that happens to be a 2x2x2 replication -- exactly 1/2 on two
!              ranks and 1/4 on four, but not 1/3 on three, which is the
!              signature of "only rank 0 counted" rather than of a division.
      call cpy_dtoh(energies_3b_d, c_loc(this_energies), size_energy3b, gpu_stream)
      call cpy_dtoh(forces_3b_d, c_loc(this_forces), size_forces3b, gpu_stream)
      call cpy_dtoh(virial_3b_d, c_loc(this_virial), st_virial, gpu_stream)

      call gpu_stream_sync(gpu_stream)

      energies_3b = energies_3b + this_energies
      if (params%do_forces) then
         forces_3b = forces_3b + this_forces
         virial_3b = virial_3b + this_virial
      end if

      !              All of the buffers below are allocated once before the descriptor
      !              loop (the parameter buffers are sized for max_np so they can be
      !              reused by every descriptor). They must therefore only be released
      !              after the loop has finished -- freeing them per iteration left
      !              dangling device pointers that the next iteration copied into.
      call gpu_free_async(energies_3b_d, gpu_stream)
      call gpu_free_async(forces_3b_d, gpu_stream)
      call gpu_free_async(kappas_array_d, gpu_stream)
      call gpu_free_async(virial_3b_d, gpu_stream)

      call gpu_free_async(cutoff_d, gpu_stream)
      call gpu_free_async(sigma_d, gpu_stream)
      call gpu_free_async(qs_d, gpu_stream)
      call gpu_free_async(alphas_d, gpu_stream)

   end subroutine add_3b_contribution

!  label's position in species_types; 0 when the input does not list it, which
!  no site's species equals, so a term for it adds nothing.
   integer function species_index(label, species_types)
      implicit none
      character(len=*), intent(in) :: label
      character(len=*), intent(in) :: species_types(:)
      integer :: j
      species_index = 0
      do j = 1, size(species_types)
         if (label == species_types(j)) then
            species_index = j
            return
         end if
      end do
   end function species_index

!  A device copy of bytes from host, on the backend's stream.
   type(c_ptr) function to_device(host, bytes)
      implicit none
      type(c_ptr), intent(in) :: host
      integer(c_size_t), intent(in) :: bytes
      call gpu_malloc_async(to_device, bytes, gpu_stream)
      call cpy_htod(host, to_device, bytes, gpu_stream)
   end function to_device

end module gap_backend
