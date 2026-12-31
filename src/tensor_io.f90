! Readers for the .gap file blocks of a dipole/polarisability model:
! tensor_readout, site_bond, and the K-column sparse files of their blocks.
! read_gap_hypers (read_files.f90) calls these; the keywords and their
! documentation live here so that the shared reader carries one call per block.
!
! Each block reader is entered just after the "gap_beg <block>" line and reads
! up to its "gap_end", on the unit read_gap_hypers has open.
module tensor_io

   use kinds, only: dp
   use types, only: tensor_readout, model_energy, model_dipole, model_polarisability
   use error, only: turbogap_abort

   implicit none

   private
   public :: read_tensor_readout_block
   public :: read_site_bond_block
   public :: read_tensor_alphas_and_descriptors
   public :: get_readout_sizes

contains

!**************************************************************************
! The tensor_readout block: what the model predicts and its readout geometry.
! It must come before the soap_turbo blocks, which need K when they load.
   subroutine read_tensor_readout_block(unit, species_types, readout, rcut_max, iostatus)

      implicit none

      integer, intent(in) :: unit
      character*8, intent(in) :: species_types(:)
      type(tensor_readout), intent(inout) :: readout
      real(dp), intent(inout) :: rcut_max
      integer, intent(out) :: iostatus

      character*64 :: keyword
      character*128 :: cjunk
      character*64 :: tensor_string
      character*8, allocatable :: tensor_species(:)
      logical :: tensor_logical
      logical :: use_soap, use_2b, use_3b
      integer :: n_flags

!     A second block would replace settings the soap_turbo blocks already
!     loaded against
      if (readout%is_tensor) then
         write (*, *) "ERROR: a model file can hold only one tensor_readout block"
         call turbogap_abort()
      end if

      use_soap = .false.
      use_2b = .false.
      use_3b = .false.
      n_flags = 0
      keyword = ""
      iostatus = 0
      do while (keyword /= "gap_end" .and. iostatus == 0)
         read (unit, *, iostat=iostatus) keyword
!        End of file: keyword still holds the previous line's, so leave now
         if (iostatus /= 0) exit
         !> @kw target
         !> What the model predicts: dipole (3 numbers per frame) or polarisability (6 numbers, in
         !> the order xx yy zz xy yz zx). The tensor_readout block must come before the soap_turbo
         !> blocks of the file.
         !> @see n_channels
         !> @type string
         if (keyword == "target") then
            backspace (unit)
            read (unit, *, iostat=iostatus) cjunk, cjunk, tensor_string
            call check_value(iostatus, "tensor_readout", keyword)
            if (tensor_string == "dipole") then
               readout%model_type = model_dipole
            else if (tensor_string == "polarisability") then
               readout%model_type = model_polarisability
            else
               write (*, *) "ERROR: tensor_readout target must be dipole or polarisability, got ", trim(tensor_string)
               call turbogap_abort()
            end if
            !> @kw rcut
            !> Cutoff radius of the readout geometry: neighbours closer than this contribute to an atom's
            !> readout. It can differ from the SOAP cutoff.
            !> @units A
            !> @type real
         else if (keyword == "rcut") then
            backspace (unit)
            read (unit, *, iostat=iostatus) cjunk, cjunk, readout%rcut
            call check_value(iostatus, "tensor_readout", keyword)
            !> @kw n_channels
            !> Number of radial channels C of the readout geometry (warped Chebyshev polynomials times
            !> the cutoff function).
            !> @see cross_channels
            !> @type integer
         else if (keyword == "n_channels") then
            backspace (unit)
            read (unit, *, iostat=iostatus) cjunk, cjunk, readout%n_channels
            call check_value(iostatus, "tensor_readout", keyword)
            !> @kw cross_channels
            !> Number of radial channels of the cross group of a polarisability model; it cannot exceed
            !> n_channels. Must be 0 for a dipole model.
            !> @see n_channels
            !> @type integer
            !> @default 0
         else if (keyword == "cross_channels") then
            backspace (unit)
            read (unit, *, iostat=iostatus) cjunk, cjunk, readout%cross_channels
            call check_value(iostatus, "tensor_readout", keyword)
!   Radial channels of the bond descriptor; only needed with site_bond blocks
            !> @kw bond_channels
            !> Number of radial channels of the bond descriptor. Only needed when the file has
            !> site_bond blocks.
            !> @see n_bond
            !> @type integer
         else if (keyword == "bond_channels") then
            backspace (unit)
            read (unit, *, iostat=iostatus) cjunk, cjunk, readout%bond_channels
            call check_value(iostatus, "tensor_readout", keyword)
            !> @kw bond_l_max
            !> Legendre order of the bond descriptor, a whole number >= 0. Only needed when the file has
            !> site_bond blocks.
            !> @see bond_channels, n_bond
            !> @type integer
         else if (keyword == "bond_l_max") then
            backspace (unit)
            read (unit, *, iostat=iostatus) cjunk, cjunk, readout%bond_l_max
            call check_value(iostatus, "tensor_readout", keyword)
!   Which site models the file holds. All four flags are required; only the
!   SOAP model (one soap_turbo block per species) and the bond model (one
!   site_bond block per bond type) are implemented.
            !> @kw use_soap
            !> Whether the model has a SOAP site model: one soap_turbo block per species, after the
            !> tensor_readout block. Must be true. Required, as are use_2b, use_3b and use_bond.
            !> @see use_bond
            !> @type logical
         else if (keyword == "use_soap") then
            backspace (unit)
            read (unit, *, iostat=iostatus) cjunk, cjunk, use_soap
            call check_value(iostatus, "tensor_readout", keyword)
            n_flags = n_flags + 1
            !> @kw use_2b
            !> Whether the model has a two-body (radial distribution) site model. Not implemented:
            !> a model with use_2b = .true. is refused.
            !> @type logical
         else if (keyword == "use_2b") then
            backspace (unit)
            read (unit, *, iostat=iostatus) cjunk, cjunk, use_2b
            call check_value(iostatus, "tensor_readout", keyword)
            n_flags = n_flags + 1
            !> @kw use_3b
            !> Whether the model has a three-body (angular power spectrum) site model. Not
            !> implemented: a model with use_3b = .true. is refused.
            !> @type logical
         else if (keyword == "use_3b") then
            backspace (unit)
            read (unit, *, iostat=iostatus) cjunk, cjunk, use_3b
            call check_value(iostatus, "tensor_readout", keyword)
            n_flags = n_flags + 1
            !> @kw use_bond
            !> Whether the model has the two-ended bond site model: one site_bond block per bond type,
            !> in bond_type order, after the soap_turbo blocks. Needs bond_channels and bond_l_max.
            !> @see bond_channels, bond_l_max
            !> @type logical
         else if (keyword == "use_bond") then
            backspace (unit)
            read (unit, *, iostat=iostatus) cjunk, cjunk, readout%use_bond
            call check_value(iostatus, "tensor_readout", keyword)
            n_flags = n_flags + 1
!   The remaining keywords are hard-coded choices: parsed only to refuse
!   a model that was fitted with something else.
            !> @kw species
            !> The species the model was fitted with, in the fit's order. They must match the species of
            !> the input file, in the same order; a model with a different list is refused.
            !> @type string list
         else if (keyword == "species") then
            backspace (unit)
            allocate (tensor_species(1:size(species_types)))
            read (unit, *, iostat=iostatus) cjunk, cjunk, tensor_species
            call check_value(iostatus, "tensor_readout", keyword)
            if (any(tensor_species /= species_types)) then
               write (*, *) "ERROR: tensor_readout species must match the input file species, in the same order"
               call turbogap_abort()
            end if
            deallocate (tensor_species)
            !> @kw radial
            !> Radial basis the model was fitted with. Only chebyshev_warped is implemented; the keyword
            !> is read so that a model fitted with anything else is refused.
            !> @type string
            !> @default chebyshev_warped
         else if (keyword == "radial") then
            backspace (unit)
            read (unit, *, iostat=iostatus) cjunk, cjunk, tensor_string
            call check_value(iostatus, "tensor_readout", keyword)
            if (tensor_string /= "chebyshev_warped") then
               write (*, *) "ERROR: tensor_readout radial must be chebyshev_warped, got ", trim(tensor_string)
               call turbogap_abort()
            end if
            !> @kw cutoff_function
            !> Cutoff function the model was fitted with. Only cosine2 (the squared cosine) is
            !> implemented; the keyword is read so that a model fitted with anything else is refused.
            !> @type string
            !> @default cosine2
         else if (keyword == "cutoff_function") then
            backspace (unit)
            read (unit, *, iostat=iostatus) cjunk, cjunk, tensor_string
            call check_value(iostatus, "tensor_readout", keyword)
            if (tensor_string /= "cosine2") then
               write (*, *) "ERROR: tensor_readout cutoff_function must be cosine2, got ", trim(tensor_string)
               call turbogap_abort()
            end if
            !> @kw species_pairs
            !> Whether the readout channels are split by neighbour species. Only true is implemented;
            !> false is refused.
            !> @type logical
            !> @default true
         else if (keyword == "species_pairs") then
            backspace (unit)
            read (unit, *, iostat=iostatus) cjunk, cjunk, tensor_logical
            call check_value(iostatus, "tensor_readout", keyword)
            if (.not. tensor_logical) then
               write (*, *) "ERROR: tensor_readout species_pairs = false is not implemented"
               call turbogap_abort()
            end if
            !> @kw unit_vector
            !> Whether the readout uses unit bond vectors. Only true is implemented; false is refused.
            !> @type logical
            !> @default true
         else if (keyword == "unit_vector") then
            backspace (unit)
            read (unit, *, iostat=iostatus) cjunk, cjunk, tensor_logical
            call check_value(iostatus, "tensor_readout", keyword)
            if (.not. tensor_logical) then
               write (*, *) "ERROR: tensor_readout unit_vector must be true (full bond vectors are not implemented)"
               call turbogap_abort()
            end if
         end if
      end do
      call check_block_end(iostatus, "tensor_readout")
      readout%is_tensor = (readout%model_type /= model_energy)
      if (.not. readout%is_tensor) then
         write (*, *) "ERROR: the tensor_readout block has no target keyword"
         call turbogap_abort()
      end if
      if (readout%rcut <= 0.d0 .or. readout%n_channels < 1 .or. readout%cross_channels < 0) then
         write (*, *) "ERROR: tensor_readout needs rcut > 0, n_channels >= 1 and cross_channels >= 0"
         call turbogap_abort()
      end if
      if (n_flags /= 4) then
         write (*, *) "ERROR: tensor_readout needs all of use_soap, use_2b, use_3b and use_bond"
         call turbogap_abort()
      end if
      if (use_2b .or. use_3b) then
         write (*, *) "ERROR: the 2b and 3b site models are not implemented; use_2b and use_3b must be false"
         call turbogap_abort()
      end if
      if (.not. use_soap) then
         write (*, *) "ERROR: a tensor model needs its SOAP site model; use_soap must be true"
         call turbogap_abort()
      end if
      if (readout%use_bond .and. (readout%bond_channels < 1 .or. readout%bond_l_max < 0)) then
         write (*, *) "ERROR: use_bond needs bond_channels >= 1 and bond_l_max >= 0, got", readout%bond_channels, &
            readout%bond_l_max
         call turbogap_abort()
      end if
      if (readout%model_type == model_dipole .and. readout%cross_channels /= 0) then
         write (*, *) "ERROR: the dipole cross group is not implemented; cross_channels must be 0"
         call turbogap_abort()
      end if
!   The cross group reads the first C_x of the C radial channels
      if (readout%cross_channels > readout%n_channels) then
         write (*, *) "ERROR: tensor_readout cross_channels =", readout%cross_channels, &
            "exceeds n_channels =", readout%n_channels, "; the cross group uses the first cross_channels channels"
         call turbogap_abort()
      end if
!   D, K1 and K follow from the numbers just read
      call get_readout_sizes(readout, size(species_types))
      if (readout%rcut > rcut_max) then
         rcut_max = readout%rcut
      end if
   end subroutine
!**************************************************************************

!**************************************************************************
! One site_bond block: the sparse bonds of one bond type (centre species,
! neighbour species). It must come after the tensor_readout block. The sparse
! file has one sparse bond per column: [ bond descriptor | SOAP_i | SOAP_j ].
! readout%bond was allocated by read_gap_hypers when it counted the blocks.
   subroutine read_site_bond_block(unit, n_species, readout, rcut_max, iostatus)

      implicit none

      integer, intent(in) :: unit
      integer, intent(in) :: n_species
      type(tensor_readout), intent(inout) :: readout
      real(dp), intent(inout) :: rcut_max
      integer, intent(out) :: iostatus

      character*64 :: keyword
      character*128 :: cjunk
      integer :: n, i, bond_type, n_bond
      character*1024 :: bond_file_desc, bond_file_alphas
      real(dp), allocatable :: bond_Qs(:, :)

      if (.not. readout%is_tensor) then
         write (*, *) "ERROR: a site_bond block needs a tensor_readout block before it"
         call turbogap_abort()
      end if
      if (.not. readout%use_bond) then
         write (*, *) "ERROR: a site_bond block in a model whose tensor_readout has use_bond = .false."
         call turbogap_abort()
      end if
      readout%n_bond_blocks = readout%n_bond_blocks + 1
      n = readout%n_bond_blocks
      bond_type = 0
      n_bond = 0
      bond_file_desc = "none"
      bond_file_alphas = "none"
      keyword = ""
      iostatus = 0
      do while (keyword /= "gap_end" .and. iostatus == 0)
         read (unit, *, iostat=iostatus) keyword
!        End of file: keyword still holds the previous line's, so leave now
         if (iostatus /= 0) exit
         !> @kw bond_type
         !> Which pair of species this block's bonds join, as (t_i - 1)*n_species + t_j with t_i the
         !> species index of the centre atom and t_j that of its neighbour.
         !> @see n_bond
         !> @type integer
         if (keyword == "bond_type") then
            backspace (unit)
            read (unit, *, iostat=iostatus) cjunk, cjunk, bond_type
            call check_value(iostatus, "site_bond", keyword)
            !> @kw rcut
            !> Bond cutoff radius: every neighbour closer than this is a bond. All site_bond blocks of a
            !> file must use the same value.
            !> @units A
            !> @type real
         else if (keyword == "rcut") then
            backspace (unit)
            read (unit, *, iostat=iostatus) cjunk, cjunk, readout%bond(n)%rcut
            call check_value(iostatus, "site_bond", keyword)
            !> @kw n_bond
            !> Length of the bond descriptor, bond_channels**2 * n_species * (bond_l_max + 1). It is
            !> checked against bond_channels and bond_l_max, and tells the reader where each column of
            !> desc_sparse splits into the bond descriptor and the two SOAP vectors.
            !> @see bond_channels
            !> @type integer
         else if (keyword == "n_bond") then
            backspace (unit)
            read (unit, *, iostat=iostatus) cjunk, cjunk, n_bond
            call check_value(iostatus, "site_bond", keyword)
            !> @kw zeta
            !> Exponent the product of the three kernels (bond descriptor and the SOAP vectors of both end
            !> atoms) is raised to. A whole number >= 1; non-integer powers are refused.
            !> @type real
         else if (keyword == "zeta") then
            backspace (unit)
            read (unit, *, iostat=iostatus) cjunk, cjunk, readout%bond(n)%zeta
            call check_value(iostatus, "site_bond", keyword)
            !> @kw delta
            !> Scale of this block's kernel; the bond scalars are multiplied by its square.
            !> @type real
         else if (keyword == "delta") then
            backspace (unit)
            read (unit, *, iostat=iostatus) cjunk, cjunk, readout%bond(n)%delta
            call check_value(iostatus, "site_bond", keyword)
            !> @kw n_columns
            !> Number of weight columns of this block: 1 for a dipole model, 2 for a polarisability
            !> model.
            !> @see alphas_sparse
            !> @type integer
         else if (keyword == "n_columns") then
            backspace (unit)
            read (unit, *, iostat=iostatus) cjunk, cjunk, readout%bond(n)%n_columns
            call check_value(iostatus, "site_bond", keyword)
            !> @kw desc_sparse
            !> File holding the sparse bonds, one value per line and one sparse bond after another: the
            !> bond descriptor (n_bond values), then the SOAP vector of the centre atom, then that of the
            !> neighbour.
            !> @see n_bond
            !> @type string
         else if (keyword == "desc_sparse") then
            backspace (unit)
            read (unit, *, iostat=iostatus) cjunk, cjunk, bond_file_desc
            call check_value(iostatus, "site_bond", keyword)
            !> @kw alphas_sparse
            !> File holding the weights, one line of n_columns values per sparse bond. Its line count
            !> sets the number of sparse bonds.
            !> @see n_columns
            !> @type string
         else if (keyword == "alphas_sparse") then
            backspace (unit)
            read (unit, *, iostat=iostatus) cjunk, cjunk, bond_file_alphas
            call check_value(iostatus, "site_bond", keyword)
         end if
      end do
      call check_block_end(iostatus, "site_bond")
!   bond_type = (t_i - 1)*n_species + t_j, the order the Python fit uses
      if (bond_type < 1 .or. bond_type > n_species**2) then
         write (*, *) "ERROR: site_bond bond_type must be between 1 and n_species**2, got ", bond_type
         call turbogap_abort()
      end if
      if (bond_type /= n) then
         write (*, *) "ERROR: site_bond blocks must come in bond_type order; block", n, "has bond_type", bond_type
         call turbogap_abort()
      end if
      readout%bond(n)%central_species = (bond_type - 1)/n_species + 1
      readout%bond(n)%neighbor_species = mod(bond_type - 1, n_species) + 1
!   Both default to 0, which would drop the bond term without a word
      if (readout%bond(n)%rcut <= 0.d0 .or. readout%bond(n)%delta <= 0.d0) then
         write (*, *) "ERROR: site_bond needs rcut > 0 and delta > 0; block", n, "has rcut =", readout%bond(n)%rcut, &
            " and delta =", readout%bond(n)%delta
         call turbogap_abort()
      end if
      if (n_bond /= readout%bond_channels**2*n_species*(readout%bond_l_max + 1)) then
         write (*, *) "ERROR: site_bond n_bond =", n_bond, " but bond_channels =", readout%bond_channels, &
            " and bond_l_max =", readout%bond_l_max, " give bond descriptors of length", &
            readout%bond_channels**2*n_species*(readout%bond_l_max + 1)
         call turbogap_abort()
      end if
      if (readout%bond(n)%n_columns /= readout%n_dim/3) then
         write (*, *) "ERROR: site_bond n_columns must be 1 for a dipole and 2 for a polarisability"
         call turbogap_abort()
      end if
      if (bond_file_desc == "none" .or. bond_file_alphas == "none") then
         write (*, *) "ERROR: a site_bond block needs desc_sparse and alphas_sparse"
         call turbogap_abort()
      end if
!   get_bond_scalars raises the kernel to nint(zeta)
      if (readout%bond(n)%zeta < 1.d0 .or. readout%bond(n)%zeta /= dble(nint(readout%bond(n)%zeta))) then
         write (*, *) "ERROR: site_bond zeta must be a whole number >= 1 (non-integer powers are not implemented), got", &
            readout%bond(n)%zeta
         call turbogap_abort()
      end if
      call read_tensor_alphas_and_descriptors(bond_file_desc, bond_file_alphas, readout%bond(n)%n_columns, &
                                              readout%bond(n)%n_sparse, readout%bond(n)%alphas, bond_Qs)
!   Split each column into its three parts; the two SOAP parts are equally long
      i = (size(bond_Qs, 1) - n_bond)/2
      if (i < 1 .or. n_bond + 2*i /= size(bond_Qs, 1)) then
         write (*, *) "ERROR: site_bond sparse file does not hold [bond | SOAP_i | SOAP_j]: ", trim(bond_file_desc)
         call turbogap_abort()
      end if
      allocate (readout%bond(n)%Qb(1:n_bond, 1:readout%bond(n)%n_sparse))
      allocate (readout%bond(n)%Qi(1:i, 1:readout%bond(n)%n_sparse))
      allocate (readout%bond(n)%Qj(1:i, 1:readout%bond(n)%n_sparse))
      readout%bond(n)%Qb = bond_Qs(1:n_bond, :)
      readout%bond(n)%Qi = bond_Qs(n_bond + 1:n_bond + i, :)
      readout%bond(n)%Qj = bond_Qs(n_bond + i + 1:n_bond + 2*i, :)
      deallocate (bond_Qs)
!   The neighbour list must reach the bond cutoff
      if (readout%bond(n)%rcut > rcut_max) then
         rcut_max = readout%bond(n)%rcut
      end if
   end subroutine
!**************************************************************************

!**************************************************************************
! Sibling of read_alphas_and_descriptors for a tensor
! block. Same descriptor file; the alphas file has n_cols values per sparse point.
   subroutine read_tensor_alphas_and_descriptors(file_desc, file_alphas, n_cols, n_sparse, alphas, Qs)

      implicit none

!   Input variables
      character*1024, intent(in) :: file_desc, file_alphas
      integer, intent(in) :: n_cols

!   Output variables
      real(dp), allocatable, intent(out) :: alphas(:, :), Qs(:, :)
      integer, intent(out) :: n_sparse

!   Internal variables
      integer :: i, j, iostatus, dim, unit_number

!   One line per sparse point, so counting lines gives n_sparse
      open (newunit=unit_number, file=file_alphas, status="old")
      iostatus = 0
      n_sparse = -1
      do while (iostatus == 0)
         read (unit_number, *, iostat=iostatus)
         n_sparse = n_sparse + 1
      end do
      close (unit_number)

!   One value per line, so the line count is dim*n_sparse
      open (newunit=unit_number, file=file_desc, status="old")
      iostatus = 0
      i = -1
      do while (iostatus == 0)
         read (unit_number, *, iostat=iostatus)
         i = i + 1
      end do
      close (unit_number)
      if (n_sparse < 1 .or. mod(i, max(n_sparse, 1)) /= 0) then
         write (*, *) "ERROR: bad tensor descriptor/alphas files, line counts do not match: ", trim(file_desc)
         call turbogap_abort()
      end if
      dim = i/n_sparse

!   alphas(1:n_cols, i): each file line is one COLUMN, so the Python [M, K] rows read straight in
      allocate (alphas(1:n_cols, 1:n_sparse))
      allocate (Qs(1:dim, 1:n_sparse))
      open (newunit=unit_number, file=file_alphas, status="old")
      do i = 1, n_sparse
         read (unit_number, *, iostat=iostatus) alphas(1:n_cols, i)
         if (iostatus /= 0) then
            write (*, *) "ERROR: could not read", n_cols, "alphas from line", i, "of ", trim(file_alphas)
            call turbogap_abort()
         end if
      end do
      close (unit_number)
      open (newunit=unit_number, file=file_desc, status="old")
      do i = 1, n_sparse
         do j = 1, dim
            read (unit_number, *, iostat=iostatus) Qs(j, i)
            if (iostatus /= 0) then
               write (*, *) "ERROR: could not read value", (i - 1)*dim + j, "of ", trim(file_desc)
               call turbogap_abort()
            end if
         end do
      end do
      close (unit_number)

   end subroutine
!**************************************************************************

!**************************************************************************
! Sizes of the readout, derived from what the .gap file said.
!
!    Called once when the model is loaded and once per MPI rank, so that every
!    array extent in the code comes from this one place. Kept here, beside the
!    reader that fills the fields it reads.
!
!    Set:  readout%n_dim      D   3 for a dipole, 6 for a polarisability
!          readout%n_columns  K   dipole: C*T    polarisability: 2*C*T + K1*(K1+1)/2,
!                                 K1 = cross_channels * n_species
!    From: readout%model_type (compare with model_dipole / model_polarisability),
!          readout%n_channels (C), readout%cross_channels (C_x), n_species (T)
   subroutine get_readout_sizes(readout, n_species)

      implicit none

!   Input variables
      integer, intent(in) :: n_species
!   In/out variables (inout, not out: the fields read from the file must survive)
      type(tensor_readout), intent(inout) :: readout
!   Internal variables
      integer :: n_cross

      select case (readout%model_type)
      case (model_dipole)
         readout%n_dim = 3
         readout%n_columns = readout%n_channels*n_species
      case (model_polarisability)
         readout%n_dim = 6
         n_cross = readout%cross_channels*n_species
         readout%n_columns = 2*readout%n_channels*n_species + n_cross*(n_cross + 1)/2
      end select

   end subroutine
!**************************************************************************

!**************************************************************************
! A keyword's value that does not read as the type it needs: stop here with
! the keyword's name. Left alone, the failed read would end the block, and so
! the whole .gap parse, and a later check would give an unrelated message.
   subroutine check_value(iostatus, block, keyword)
      integer, intent(in) :: iostatus
      character(len=*), intent(in) :: block, keyword
      if (iostatus /= 0) then
         write (*, *) "ERROR: ", block, " block: could not read the value of ", trim(keyword)
         call turbogap_abort()
      end if
   end subroutine
!**************************************************************************

!**************************************************************************
! The keyword loop of a block ends at gap_end, or at the end of the file
   subroutine check_block_end(iostatus, block)
      integer, intent(in) :: iostatus
      character(len=*), intent(in) :: block
      if (iostatus /= 0) then
         write (*, *) "ERROR: a ", block, " block has no gap_end"
         call turbogap_abort()
      end if
   end subroutine
!**************************************************************************

end module tensor_io
