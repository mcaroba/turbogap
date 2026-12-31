! Driver for dipole/polarisability ("tensor") models.
!
! A tensor model runs ALONGSIDE the energy code path, not through it: the main
! program calls tensor_setup once and evaluate_tensor once per frame, and
! evaluate (turbogap_evaluate.f90) is never entered. This module holds only the
! plumbing: what is sent between MPI ranks, the loop over soap_turbo blocks and
! chunks of atoms, the two routines that run one kind of block (get_tensor_soap,
! add_bond_blocks), and the output. The kernels they call are in
! tensor_methods.f90; the .gap reading is in tensor_io.f90.
!
! Not supported, and refused in tensor_setup: MD and MC, domain decomposition
! (dd_type other than none), the GPU build, and a model file that also holds a
! soap_turbo dipole block of the energy code path (is_dipole_model).
module turbogap_tensor

   use kinds, only: dp
   use types, only: input_parameters, tensor_readout, soap_turbo, model_energy, model_polarisability
   use turbogap_comm, only: comm_t, comm_bcast, comm_sum_all
   use turbogap_structure, only: state_t
   use turbogap_domain, only: domain_t, neighbors_t
   use turbogap_setup, only: model_t
   use turbogap_loop, only: loop_t
   use turbogap_md, only: dynamics_t
   use neighbors, only: get_number_of_atom_pairs
   use md, only: wrap_pbc
   use xyz_module, only: write_extxyz
   use error, only: turbogap_abort
   use tensor_io, only: get_readout_sizes
   use tensor_methods, only: get_readout_geometry, get_site_scalars, contract_readout, get_bond_descriptors, &
                             get_bond_geometry, get_soap_kernels, get_bond_scalars
#ifndef _GPU
   use soap_turbo_desc, only: get_soap, assign_species_multiplicity, soap_angles_from_vectors
#endif

   implicit none

   private
   public :: tensor_setup
   public :: evaluate_tensor
!  Public for tests/tensor_readout/tensor_test.f90 only; evaluate_tensor is the caller
   public :: add_bond_blocks

! SOAP kernels of one site_bond block, computed once per frame by
! add_bond_blocks (through get_soap_kernels) and looked up for every bond:
!   Ki(m, column) = q_i . Qi_m   for this rank's atoms of the block's central species
!   Kj(m, column) = q_j . Qj_m   for the bond-end atoms of the block's neighbour species
   type bond_kernels
      real(dp), allocatable :: Ki(:, :), Kj(:, :)
   end type bond_kernels

contains

!  Once, after the model file was read on rank 0: give every rank the tensor
!  part of the model, then switch the energy code path off. Does nothing for
!  an ordinary energy model beyond telling every rank that it is one.
   subroutine tensor_setup(model, params, comm)
      type(model_t), intent(inout) :: model
      type(input_parameters), intent(inout) :: params
      type(comm_t), intent(in) :: comm
      integer :: i
      integer :: n_sparse
      integer :: n_rows
      integer :: n_soap

      associate (readout => model%readout)

!        Only what was read from the file is sent; the derived sizes are
!        recomputed on each rank.
         call comm_bcast(comm, readout%model_type)
         readout%is_tensor = (readout%model_type /= model_energy)
         if (.not. readout%is_tensor) return

         call comm_bcast(comm, readout%rcut)
         call comm_bcast(comm, readout%n_channels)
         call comm_bcast(comm, readout%cross_channels)
         call comm_bcast(comm, readout%bond_channels)
         call comm_bcast(comm, readout%bond_l_max)
         call get_readout_sizes(readout, model%n_species)

!        Each soap_turbo block: Qs, delta and zeta were sent with the rest of
!        the block; only the K-column alphas are new.
         do i = 1, model%n_soap_turbo
            call comm_bcast(comm, model%soap_turbo_hypers(i)%n_columns)
            n_sparse = size(model%soap_turbo_hypers(i)%Qs, 2)
            if (.not. comm%is_root) then
               allocate (model%soap_turbo_hypers(i)%alphas_tensor(1:model%soap_turbo_hypers(i)%n_columns, 1:n_sparse))
            end if
            call comm_bcast(comm, model%soap_turbo_hypers(i)%alphas_tensor, &
                            model%soap_turbo_hypers(i)%n_columns*n_sparse)
         end do

!        The site_bond blocks. Sizes first, so that the other ranks can allocate.
         call comm_bcast(comm, readout%n_bond_blocks)
         if (readout%n_bond_blocks > 0 .and. .not. comm%is_root) allocate (readout%bond(1:readout%n_bond_blocks))
         do i = 1, readout%n_bond_blocks
            call comm_bcast(comm, readout%bond(i)%central_species)
            call comm_bcast(comm, readout%bond(i)%neighbor_species)
            call comm_bcast(comm, readout%bond(i)%n_sparse)
            call comm_bcast(comm, readout%bond(i)%n_columns)
            call comm_bcast(comm, readout%bond(i)%rcut)
            call comm_bcast(comm, readout%bond(i)%delta)
            call comm_bcast(comm, readout%bond(i)%zeta)
            if (comm%is_root) then
               n_rows = size(readout%bond(i)%Qb, 1)
               n_soap = size(readout%bond(i)%Qi, 1)
            end if
            call comm_bcast(comm, n_rows)
            call comm_bcast(comm, n_soap)
            n_sparse = readout%bond(i)%n_sparse
            if (.not. comm%is_root) then
               allocate (readout%bond(i)%Qb(1:n_rows, 1:n_sparse))
               allocate (readout%bond(i)%Qi(1:n_soap, 1:n_sparse))
               allocate (readout%bond(i)%Qj(1:n_soap, 1:n_sparse))
               allocate (readout%bond(i)%alphas(1:readout%bond(i)%n_columns, 1:n_sparse))
            end if
            call comm_bcast(comm, readout%bond(i)%Qb, n_rows*n_sparse)
            call comm_bcast(comm, readout%bond(i)%Qi, n_soap*n_sparse)
            call comm_bcast(comm, readout%bond(i)%Qj, n_soap*n_sparse)
            call comm_bcast(comm, readout%bond(i)%alphas, readout%bond(i)%n_columns*n_sparse)
         end do

!        What a tensor model cannot be combined with
#ifdef _GPU
         call refuse("tensor (dipole/polarisability) models are not available in the GPU build")
#endif
         if (params%do_md .or. params%do_mc) then
            call refuse("a dipole/polarisability .gap file cannot be used for MD, MC or i-PI; run it in predict mode")
         end if
!        Options the tensor branch of the main loop would skip without a word
         if (params%write_soap .or. params%write_derivatives) then
            call refuse("write_soap and write_derivatives (and soap mode) are not implemented for a "// &
                        "dipole/polarisability model; write the SOAP vectors with the energy model")
         end if
         if (params%do_nested_sampling) then
            call refuse("nested sampling is not implemented for a dipole/polarisability model")
         end if
         if (params%do_exp .or. params%do_ir .or. params%do_xps) then
            call refuse("experimental, IR and XPS terms are not implemented for a dipole/polarisability model")
         end if
         if (trim(params%vdw_type) /= "none" .or. trim(params%estat_method) /= "none") then
            call refuse("vdw_type and estat_method must be none with a dipole/polarisability model")
         end if
         if (trim(params%dd_type) /= "none") then
            call refuse("a dipole/polarisability .gap file needs dd_type = none")
         end if
         if (any(model%soap_turbo_hypers(1:model%n_soap_turbo)%is_dipole_model)) then
            call refuse("a tensor_readout block cannot be combined with a soap_turbo dipole block")
         end if
!        central_species counts in the block's own species list, while the
!        readout geometry and the bond blocks count in the input file's, and
!        the bond blocks compare SOAP vectors of different blocks. So every
!        block lists the input file's species in the same order, as the
!        tensor_readout block must.
!        One soap_turbo block per species, each for that species alone: a block
!        for all species (central_species = 0) or two for one species would
!        add the same atoms twice
         do i = 1, model%n_soap_turbo
            if (model%soap_turbo_hypers(i)%n_species /= model%n_species) then
               call refuse("each soap_turbo block of a dipole/polarisability model must list the species of "// &
                           "the input file, in the same order")
            else if (any(model%soap_turbo_hypers(i)%species_types(1:model%n_species) /= &
                         params%species_types(1:model%n_species))) then
               call refuse("each soap_turbo block of a dipole/polarisability model must list the species of "// &
                           "the input file, in the same order")
            end if
            if (model%soap_turbo_hypers(i)%central_species < 1 .or. &
                model%soap_turbo_hypers(i)%central_species > model%n_species .or. &
                count(model%soap_turbo_hypers(1:model%n_soap_turbo)%central_species == &
                      model%soap_turbo_hypers(i)%central_species) > 1) then
               call refuse("each soap_turbo block of a dipole/polarisability model needs its own central_species, "// &
                           "between 1 and n_species")
            end if
!           get_site_scalars raises the kernel to nint(zeta)
            if (model%soap_turbo_hypers(i)%zeta < 1.d0 .or. &
                model%soap_turbo_hypers(i)%zeta /= dble(nint(model%soap_turbo_hypers(i)%zeta))) then
               call refuse("the zeta of a soap_turbo block of a dipole/polarisability model must be a whole number >= 1; "// &
                           "non-integer powers are not implemented")
            end if
         end do
         do i = 1, readout%n_bond_blocks
            if (size(readout%bond(i)%Qi, 1) /= size(readout%bond(1)%Qi, 1) .or. readout%bond(i)%rcut /= readout%bond(1)%rcut) then
               call refuse("all site_bond blocks must share one SOAP length and one rcut")
            end if
         end do
         if (readout%n_bond_blocks > 0) then
            do i = 1, model%n_soap_turbo
               if (model%soap_turbo_hypers(i)%dim /= size(readout%bond(1)%Qi, 1)) then
                  call refuse("the SOAP length of the site_bond blocks differs from a soap_turbo block's")
               end if
            end do
         end if

!        A tensor model has no energies or forces: with these off, the energy
!        code path skips itself and nothing in it needs to know about tensors.
         params%do_prediction = .false.
         params%do_forces = .false.
         params%do_derivatives = .false.
!        The answer is a sum over every atom, so which_atom is reset to all
!        atoms, as read_input does for md
         params%which_atom = 0
         params%all_atoms = .true.

      end associate

   contains

!     Rank 0 prints the reason and ends the run. The other ranks wait for a
!     broadcast that never comes: if they aborted too, one of them could bring
!     the run down before rank 0 has printed anything.
      subroutine refuse(why)
         character(len=*), intent(in) :: why
         integer :: never_sent
         if (comm%is_root) then
            write (*, *) "ERROR: ", why
            call turbogap_abort()
         end if
         never_sent = 0
         call comm_bcast(comm, never_sent)
      end subroutine refuse

   end subroutine tensor_setup

!  Once per frame, in place of evaluate: the frame's dipole or polarisability,
!  written to trajectory_out.xyz by rank 0.
   subroutine evaluate_tensor(state, nl, dom, model, params, loop, dyn, comm)
      type(state_t), intent(inout) :: state
      type(neighbors_t), intent(in) :: nl
      type(domain_t), intent(in) :: dom
      type(model_t), intent(in) :: model
      type(input_parameters), intent(in) :: params
      type(loop_t), intent(in) :: loop
      type(dynamics_t), intent(in) :: dyn
      type(comm_t), intent(in) :: comm

!     The frame total: 3 numbers (dipole) or 6 (polarisability, Voigt order
!     xx yy zz xy yz zx)
      real(dp) :: tensor(1:6)
!     Readout geometry v(1:D, 1:K, i) of this rank's atoms, i = i_beg .. i_end
      real(dp), allocatable :: v(:, :, :)
!     Bond model: SOAP vector of every atom of the frame, column = atom id
      real(dp), allocatable :: soap_store(:, :)
      integer, allocatable :: i_beg_list(:)
      integer, allocatable :: i_end_list(:)
      integer, allocatable :: j_beg_list(:)
      integer, allocatable :: j_end_list(:)
      integer :: i
      integer :: j
      integer :: n_dim
      integer :: this_i_beg
      integer :: this_i_end
      integer :: this_j_beg
      integer :: this_j_end
      logical :: has_atoms

      associate (readout => model%readout)

         n_dim = readout%n_dim
         tensor = 0.d0
         has_atoms = (dom%i_end >= dom%i_beg)

!        Geometry once per frame for this rank's atoms, shared by every block
         allocate (v(1:n_dim, 1:readout%n_columns, dom%i_beg:dom%i_end))
         if (has_atoms) then
            call get_readout_geometry(nl%n_neigh(dom%i_beg:dom%i_end), nl%rjs(dom%j_beg:dom%j_end), &
                                      nl%xyz(1:3, dom%j_beg:dom%j_end), nl%neighbor_species(dom%j_beg:dom%j_end), &
                                      model%n_species, readout%model_type, readout%rcut, readout%n_channels, &
                                      readout%cross_channels, v)
         end if

!        Left unallocated for a model without site_bond blocks. Held in full on
!        every rank and summed over ranks once per frame; it is not split by
!        max_Gbytes_per_process as the SOAP work is.
         if (readout%n_bond_blocks > 0) then
            allocate (soap_store(1:size(readout%bond(1)%Qi, 1), 1:state%n_sites))
            soap_store = 0.d0
         end if

!        Every soap_turbo block, in chunks of atoms small enough for memory
         if (has_atoms) then
            do i = 1, model%n_soap_turbo
               call get_number_of_atom_pairs(nl%n_neigh(dom%i_beg:dom%i_end), nl%rjs(dom%j_beg:dom%j_end), &
                                             model%soap_turbo_hypers(i)%rcut_max, &
                                             model%soap_turbo_hypers(i)%l_max, model%soap_turbo_hypers(i)%n_max, &
                                             model%soap_turbo_hypers(i)%dim, model%soap_turbo_hypers(i)%n_species, &
                                             params%max_Gbytes_per_process, i_beg_list, i_end_list, j_beg_list, j_end_list)
               do j = 1, size(i_beg_list)
                  this_i_beg = dom%i_beg - 1 + i_beg_list(j)
                  this_i_end = dom%i_beg - 1 + i_end_list(j)
                  this_j_beg = dom%j_beg - 1 + j_beg_list(j)
                  this_j_end = dom%j_beg - 1 + j_end_list(j)
                  call get_tensor_soap(model%soap_turbo_hypers(i), state%n_sites, &
                                       nl%n_neigh(this_i_beg:this_i_end), nl%neighbors_list(this_j_beg:this_j_end), &
                                       nl%rjs(this_j_beg:this_j_end), nl%xyz(1:3, this_j_beg:this_j_end), &
                                       state%xyz_species(this_i_beg:this_i_end), &
                                       state%xyz_species_supercell, params%all_atoms, params%which_atom, &
                                       state%indices, params%do_timing, v(:, :, this_i_beg:this_i_end), &
                                       tensor(1:n_dim), soap_store)
               end do
               deallocate (i_beg_list, i_end_list, j_beg_list, j_end_list)
            end do
         end if

!        Bond model. Every atom's SOAP vector was computed by exactly one rank,
!        so summing the stores over ranks gives each rank the complete one. Then
!        this rank adds the bond blocks of its own atoms.
         if (readout%n_bond_blocks > 0) then
            call comm_sum_all(comm, soap_store, size(soap_store))
            if (has_atoms) then
               call add_bond_blocks(nl%n_neigh(dom%i_beg:dom%i_end), nl%neighbors_list(dom%j_beg:dom%j_end), &
                                    nl%rjs(dom%j_beg:dom%j_end), nl%xyz(1:3, dom%j_beg:dom%j_end), &
                                    nl%neighbor_species(dom%j_beg:dom%j_end), state%n_sites, model%n_species, &
                                    readout, soap_store, tensor(1:n_dim))
            end if
         end if

!        Each rank summed its own atoms: add them up
         call comm_sum_all(comm, tensor, 6)

         if (comm%is_root) call write_frame(tensor(1:n_dim))

      end associate

   contains

!     One frame of trajectory_out.xyz: species and positions, with the tensor in
!     the header as dipole="..." or pol="...", the keys the TNEP Python reads.
      subroutine write_frame(t)
         real(dp), intent(in) :: t(:)
         character(len=256) :: header
         logical :: write_property(1:size(params%write_property))
         logical :: write_array_property(1:size(params%write_array_property))
!        write_extxyz takes these whether or not it writes them; none is written
         real(dp) :: no_sites(1:3, 1:1)
         real(dp) :: no_values(1:1)
         real(dp) :: no_virial(1:3, 1:3)
         logical :: no_fix(1:3, 1:1)
!        Left unallocated: write_extxyz then writes no local-property columns
         logical, allocatable :: no_local_properties(:)

         if (model%readout%model_type == model_polarisability) then
            write (header, '(A,*(ES24.15))') 'pol="', t
         else
            write (header, '(A,*(ES24.15))') 'dipole="', t
         end if
         header = trim(header)//'"'

!        No pressure, energy, virial or stress in the header; of the per-atom
!        columns only species and positions
         write_property = params%write_property
         write_property(4) = .false.
         write_property(7:9) = .false.
         write_array_property = .false.
         write_array_property(1:2) = params%write_array_property(1:2)
         no_sites = 0.d0
         no_values = 0.d0
         no_virial = 0.d0
         no_fix = .false.

         call wrap_pbc(state%positions(1:3, 1:state%n_sites), state%a_box/dfloat(state%indices(1)), &
                       state%b_box/dfloat(state%indices(2)), state%c_box/dfloat(state%indices(3)))
         call write_extxyz(state%n_sites, -loop%n_xyz, dyn%md_time, dyn%time_step, &
                           dyn%instant_temp, dyn%instant_pressure, state%a_box/dfloat(state%indices(1)), &
                           state%b_box/dfloat(state%indices(2)), state%c_box/dfloat(state%indices(3)), no_virial, &
                           state%xyz_species, state%positions(1:3, 1:state%n_sites), no_sites, no_sites, &
                           no_values, no_values, write_property, write_array_property, &
                           no_local_properties, model%local_property_labels, no_sites, &
                           no_fix, "trajectory_out.xyz", "", .false., extra_header=trim(header))
      end subroutine write_frame

   end subroutine evaluate_tensor

!**************************************************************************
! Add the site_bond blocks to the frame total. Called by evaluate_tensor
!     once per frame and MPI rank, after every soap_turbo block has run.
!
!     The neighbour arrays are this rank's slices, as in get_readout_geometry:
!       n_neigh(i)            entries of atom i, the first being the atom itself
!       neighbors_list(k)     atom id of entry k in the SUPERCELL. The atom of
!                             the unit cell it is an image of is
!                               modulo(neighbors_list(k) - 1, n_total_sites) + 1
!       rjs(k), xyz(1:3, k)   distance and vector of entry k
!       neighbor_species(k)   species of entry k; for an atom's first entry this
!                             is the species of the atom itself
!     soap_store(1:n_soap, 1:n_total_sites)   SOAP vector of every atom of the
!                             unit cell, column = atom id (filled by get_tensor_soap)
!     readout%bond(1:readout%n_bond_blocks)   the blocks (type bond_site_model,
!                             types.f90). All blocks share one rcut.
!     tensor(1:D)             the running frame total, added to
!
!     Part 1, once per frame: the SOAP kernels of every atom that will be needed.
!       - one pass over the neighbour list notes the atom id and species of each
!         centre atom and the species of every atom at the far end of a bond
!       - each of those atoms gets a column number, counted within its species
!       - per block, get_soap_kernels with Qi for the centres of the block's
!         central species and with Qj for the bond ends of its neighbour species
!
!     Part 2, for each atom i of the slice:
!       - its bonds and their descriptors (get_bond_descriptors, C =
!         readout%bond_channels), once per atom on its own part of the arrays
!       - for each block whose central_species is the species of atom i:
!           . keep the bonds whose neighbour has the block's neighbor_species,
!             with their descriptors and the kernel column of each neighbour;
!             the centre's kernel is the column of atom i itself
!           . their scalars (get_bond_scalars)
!           . tensor = tensor + sum_k g(:, k) * t(k, bond), with g(1:D, 1:K_b)
!             from get_bond_geometry; K_b = D/3
!
!     Memory: part 1 holds n_sparse numbers per atom and block, about as much as
!     soap_store itself when n_sparse is similar to the SOAP length.
   subroutine add_bond_blocks(n_neigh, neighbors_list, rjs, xyz, neighbor_species, n_total_sites, n_species, &
                              readout, soap_store, tensor)

      implicit none

!   Input variables
      integer, intent(in) :: n_neigh(:), neighbors_list(:), neighbor_species(:), n_total_sites, n_species
      real(dp), intent(in) :: rjs(:), xyz(:, :), soap_store(:, :)
      type(tensor_readout), intent(in) :: readout
!   In/out variables
      real(dp), intent(inout) :: tensor(:)
!   Internal variables
      integer :: i, ib, m, jb, k, off, n, n_bonds, n_max, n_keep, n_local, n_sparse, n_sparse_max, atom, s
      integer, allocatable :: bond_entry(:), keep(:)
!   Part 1: centre(i), centre_species(i), column_i(i) for this rank's atoms;
!   end_species(atom), column_j(atom) for every atom of the unit cell
!   (end_species = 0: the atom is not the far end of any bond of this rank)
      integer, allocatable :: centre(:), centre_species(:), column_i(:), end_species(:), column_j(:), n_of_species(:)
      type(bond_kernels), allocatable :: kernels(:)
      real(dp), allocatable :: b(:, :), b_keep(:, :), kernel_j_keep(:, :), t(:, :)
      real(dp) :: g(1:readout%n_dim, 1:readout%n_dim/3), rcut

      if (readout%n_bond_blocks == 0) return
      n_local = size(n_neigh)
      rcut = readout%bond(1)%rcut

!   Part 1 ------------------------------------------------------------------
!   One pass over the neighbour list: who is a centre, who is a bond end
      allocate (centre(1:n_local), centre_species(1:n_local), column_i(1:n_local))
      allocate (end_species(1:n_total_sites), column_j(1:n_total_sites), n_of_species(1:n_species))
      end_species = 0
      off = 0
      do i = 1, n_local
         centre(i) = modulo(neighbors_list(off + 1) - 1, n_total_sites) + 1
         centre_species(i) = neighbor_species(off + 1)
         do k = off + 2, off + n_neigh(i)
            if (rjs(k) < rcut) then
               end_species(modulo(neighbors_list(k) - 1, n_total_sites) + 1) = neighbor_species(k)
            end if
         end do
         off = off + n_neigh(i)
      end do
!   Column numbers, counted separately for each species: the kernels of a
!   block only hold the atoms of the block's species
      n_of_species = 0
      do i = 1, n_local
         s = centre_species(i)
         n_of_species(s) = n_of_species(s) + 1
         column_i(i) = n_of_species(s)
      end do
      n_of_species = 0
      column_j = 0
      do atom = 1, n_total_sites
         s = end_species(atom)
         if (s == 0) cycle
         n_of_species(s) = n_of_species(s) + 1
         column_j(atom) = n_of_species(s)
      end do
!   The kernels. pack keeps the order of the lists, so the columns come out in
!   the order they were numbered above.
      allocate (kernels(1:readout%n_bond_blocks))
      n_sparse_max = 0
      do ib = 1, readout%n_bond_blocks
         associate (blk => readout%bond(ib))
            call get_soap_kernels(soap_store, pack(centre, centre_species == blk%central_species), blk%Qi, kernels(ib)%Ki)
            call get_soap_kernels(soap_store, pack([(atom, atom=1, n_total_sites)], end_species == blk%neighbor_species), &
                                  blk%Qj, kernels(ib)%Kj)
            n_sparse_max = max(n_sparse_max, size(blk%Qb, 2))
         end associate
      end do

!   Part 2 ------------------------------------------------------------------
!   Sized once for the atom with the most neighbours, instead of once per atom
      n_max = maxval(n_neigh)
      allocate (bond_entry(1:n_max), keep(1:n_max))
      allocate (b(1:readout%bond_channels**2*n_species*(readout%bond_l_max + 1), 1:n_max))
      allocate (b_keep(1:size(b, 1), 1:n_max))
      allocate (kernel_j_keep(1:n_sparse_max, 1:n_max))
      allocate (t(1:size(g, 2), 1:n_max))

      off = 0
      do i = 1, n_local
         n = n_neigh(i)
!       No block has this atom's species as its centre: its descriptors would
!       never be used
         if (.not. any(readout%bond(:)%central_species == centre_species(i))) then
            off = off + n
            cycle
         end if
!       Atom i owns entries off+1 .. off+n; entry off+1 is the atom itself
         call get_bond_descriptors(rjs(off + 1:off + n), xyz(:, off + 1:off + n), neighbor_species(off + 1:off + n), n_species, &
                                   rcut, readout%bond_channels, readout%bond_l_max, n_bonds, bond_entry, b)
         do ib = 1, readout%n_bond_blocks
            associate (blk => readout%bond(ib))
               if (blk%central_species /= centre_species(i)) cycle
               n_sparse = size(blk%Qb, 2)
!           Keep the bonds that end on the block's neighbour species: keep(m) is
!           the list entry of the m-th kept bond. Its descriptor and its
!           neighbour's kernel column are copied next to each other.
               n_keep = 0
               do jb = 1, n_bonds
                  k = off + bond_entry(jb)
                  if (neighbor_species(k) /= blk%neighbor_species) cycle
                  n_keep = n_keep + 1
                  keep(n_keep) = k
                  b_keep(:, n_keep) = b(:, jb)
                  atom = modulo(neighbors_list(k) - 1, n_total_sites) + 1
                  kernel_j_keep(1:n_sparse, n_keep) = kernels(ib)%Kj(:, column_j(atom))
               end do
               call get_bond_scalars(b_keep(:, 1:n_keep), kernels(ib)%Ki(:, column_i(i)), &
                                     kernel_j_keep(1:n_sparse, 1:n_keep), blk%Qb, blk%alphas, blk%delta, blk%zeta, &
                                     t(:, 1:n_keep))
               do m = 1, n_keep
                  k = keep(m)
                  call get_bond_geometry(rjs(k), xyz(:, k), blk%rcut, readout%model_type, g)
                  tensor = tensor + matmul(g, t(:, m))
               end do
            end associate
         end do
         off = off + n
      end do

   end subroutine
!**************************************************************************

!**************************************************************************
! One soap_turbo block of a tensor model, for one chunk of this rank's
!     atoms: the tensor counterpart of get_gap_soap (gap_interface.f90).
!
!     What it does, in order:
!       - pick the atoms of the chunk that this block describes (its central
!         species) and, for each, the neighbours inside the block's cutoff
!       - their SOAP vectors: get_soap (soap_turbo), no derivatives
!       - site scalars and contraction with the readout geometry
!         (get_site_scalars, contract_readout)
!       - if the model has bond blocks, keep the SOAP vectors in soap_store
!
!     hyper                 the block (type soap_turbo, types.f90): descriptor
!                           settings, Qs, alphas_tensor, delta, zeta
!     n_total_sites         atoms in the unit cell
!     n_neigh0(i)           entries of chunk atom i, the first being the atom itself
!     neighbors_list0(k)    SUPERCELL atom id of entry k (see add_bond_blocks)
!     rjs0, xyz0            distance and vector of entry k (the list forms no
!                           angles; get_soap takes them from the vectors)
!     xyz_species(i)        element name of chunk atom i
!     xyz_species_supercell element name of every atom of the supercell
!     all_atoms, which_atom, indices, do_timing   passed on unchanged, as
!                           get_gap_soap does
!     v(1:D, 1:K, i)        readout geometry of chunk atom i: the
!                           caller passes its slice for this chunk
!     tensor(1:D)           the running frame total: ADDED to
!     soap_store(:, atom)   SOAP vector of every atom of the unit cell, filled
!                           here for this chunk's atoms; unallocated when the
!                           model has no bond blocks
!
!     The selection of atoms and pairs follows get_gap_soap line by line, so
!     that both give get_soap the same input. What is left out is everything a
!     tensor model does not have: derivatives, energies, local properties.
   subroutine get_tensor_soap(hyper, n_total_sites, n_neigh0, neighbors_list0, rjs0, xyz0, &
                              xyz_species, xyz_species_supercell, all_atoms, which_atom, indices, do_timing, &
                              v, tensor, soap_store)

      implicit none

!   Input variables
      type(soap_turbo), intent(in) :: hyper
      integer, intent(in) :: n_total_sites, n_neigh0(:), neighbors_list0(:), which_atom, indices(1:3)
      real(dp), intent(in) :: rjs0(:), xyz0(:, :), v(:, :, :)
      character*8, intent(in) :: xyz_species(:), xyz_species_supercell(:)
      logical, intent(in) :: all_atoms, do_timing
!   In/out variables
      real(dp), intent(inout) :: tensor(:)
      real(dp), allocatable, intent(inout) :: soap_store(:, :)
#ifndef _GPU
!   Internal variables
!   site(i), atom(i): position in the chunk and unit-cell atom id of the i-th
!   atom that this block describes
      integer, allocatable :: site(:), atom(:), n_neigh(:), species(:, :), species_multiplicity(:)
      integer, allocatable :: species0(:, :), species_multiplicity0(:), species_multiplicity_supercell(:)
      logical, allocatable :: mask(:, :), mask0(:, :)
      real(dp), allocatable :: rjs(:), thetas(:), phis(:), xyz(:, :), soap(:, :), soap_cart_der(:, :, :)
      real(dp), allocatable :: site_scalars(:, :), v_sites(:, :, :)
      real(dp) :: rcut_max
      integer :: n_sites0, n_sites, n_atom_pairs, n_species, max_species_multiplicity
      integer :: i, j, k, i2, j2, k2
      logical :: wanted

      n_sites0 = size(n_neigh0)
      n_species = hyper%n_species

!   A species can be listed more than once in a block; get_soap needs to know
      max_species_multiplicity = 0
      do i = 1, n_species
         k = 1
         do j = i + 1, n_species
            if (hyper%species_types(i) == hyper%species_types(j)) k = k + 1
         end do
         max_species_multiplicity = max(max_species_multiplicity, k)
      end do
      call assign_species_multiplicity(max_species_multiplicity, hyper%species_types, xyz_species, &
                                       xyz_species_supercell, n_species, all_atoms, which_atom, &
                                       indices, n_neigh0, size(rjs0), neighbors_list0, mask0, &
                                       species0, species_multiplicity0, species_multiplicity_supercell)

!   First pass: count the atoms and pairs that are kept
      rcut_max = maxval(hyper%rcut_hard)
      n_sites = 0
      n_atom_pairs = 0
      k = 0
      do i = 1, n_sites0
         wanted = (species0(1, i) == hyper%central_species)
         if (wanted) n_sites = n_sites + 1
         do j = 1, n_neigh0(i)
            k = k + 1
            if (.not. wanted) cycle
            j2 = modulo(neighbors_list0(k) - 1, n_total_sites) + 1
            if (rjs0(k) < rcut_max .and. species_multiplicity_supercell(j2) > 0) n_atom_pairs = n_atom_pairs + 1
         end do
      end do
!   A chunk with no atom of this block's species: nothing to add
      if (n_sites == 0) return

!   Second pass: copy them out
      allocate (site(1:n_sites), atom(1:n_sites), n_neigh(1:n_sites), species_multiplicity(1:n_sites))
      allocate (species(1:max_species_multiplicity, 1:n_sites))
      allocate (rjs(1:n_atom_pairs), thetas(1:n_atom_pairs), phis(1:n_atom_pairs), xyz(1:3, 1:n_atom_pairs))
      allocate (mask(1:n_atom_pairs, 1:n_species))
      k = 0
      k2 = 0
      i2 = 0
      do i = 1, n_sites0
         wanted = (species0(1, i) == hyper%central_species)
         if (.not. wanted) then
            k = k + n_neigh0(i)
            cycle
         end if
         i2 = i2 + 1
         site(i2) = i
!       The first entry of an atom's list is the atom itself
         atom(i2) = modulo(neighbors_list0(k + 1) - 1, n_total_sites) + 1
         species_multiplicity(i2) = species_multiplicity0(i)
         species(:, i2) = species0(:, i)
         n_neigh(i2) = 0
         do j = 1, n_neigh0(i)
            k = k + 1
            j2 = modulo(neighbors_list0(k) - 1, n_total_sites) + 1
            if (rjs0(k) < rcut_max .and. species_multiplicity_supercell(j2) > 0) then
               k2 = k2 + 1
               n_neigh(i2) = n_neigh(i2) + 1
               rjs(k2) = rjs0(k)
!             The list forms no angles. get_soap takes them from xyz unless
!             soap_angles_from_vectors is off; then they are formed here, as
!             get_gap_soap does
               if (.not. soap_angles_from_vectors .and. j > 1) then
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
               mask(k2, :) = mask0(k, :)
            end if
         end do
      end do

!   SOAP vectors, one column per kept atom. No derivatives: soap_cart_der is
!   only there because get_soap's argument list asks for it.
      allocate (soap(1:hyper%dim, 1:n_sites))
      soap = 0.d0
      allocate (soap_cart_der(1:3, 1:1, 1:1))
      call get_soap(n_sites, n_neigh, n_species, species, species_multiplicity, n_atom_pairs, mask, rjs, &
                    thetas, phis, hyper%alpha_max, hyper%l_max, hyper%rcut_hard, hyper%rcut_soft, hyper%nf, &
                    hyper%global_scaling, hyper%atom_sigma_r, hyper%atom_sigma_r_scaling, hyper%atom_sigma_t, &
                    hyper%atom_sigma_t_scaling, hyper%amplitude_scaling, hyper%radial_enhancement, &
                    hyper%central_weight, hyper%basis, hyper%scaling_mode, do_timing, .false., &
                    hyper%compress_soap, hyper%compress_P_nonzero, hyper%compress_P_i, hyper%compress_P_j, &
                    hyper%compress_P_el, soap, soap_cart_der, xyz=xyz)

!   Readout: the same atoms, in the same order, for both arrays
      allocate (site_scalars(1:n_sites, 1:size(hyper%alphas_tensor, 1)))
      allocate (v_sites(1:size(v, 1), 1:size(v, 2), 1:n_sites))
      do i = 1, n_sites
         v_sites(:, :, i) = v(:, :, site(i))
      end do
      call get_site_scalars(soap, hyper%Qs, hyper%alphas_tensor, hyper%delta, hyper%zeta, site_scalars)
      call contract_readout(site_scalars, v_sites, tensor)

!   Bond model: the bond blocks run after all soap_turbo blocks and need the
!   SOAP vectors of both end atoms of a bond
      if (allocated(soap_store)) then
         do i = 1, n_sites
            soap_store(:, atom(i)) = soap(:, i)
         end do
      end if
#else
!   Not reached: tensor_setup refuses the GPU build
#endif

   end subroutine
!**************************************************************************

end module turbogap_tensor
