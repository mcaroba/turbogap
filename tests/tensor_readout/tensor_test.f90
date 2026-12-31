! Unit checks for the tensor routines: the kernels in tensor_methods.f90,
! get_readout_sizes (tensor_io.f90) and add_bond_blocks (turbogap_tensor.f90).
! One labelled check per feature, each with an input small enough to work out
! by hand and compared with the hand-computed answer. No model files needed.
!
! tests/tensor_readout/run.sh builds it against lib/libturbogap.a and runs it
! before the end-to-end comparison. Exits non-zero on a failure.

program tensor_test

   use kinds, only: dp
   use types
   use tensor_methods
   use tensor_io, only: get_readout_sizes
   use turbogap_tensor, only: add_bond_blocks

   implicit none

   type(tensor_readout) :: readout
   real(dp) :: radial(1:3), tensor(1:3), expected(1:6)
   real(dp) :: soap(1:2, 1:1), Qs(1:2, 1:2), alphas(1:2, 1:2), site_scalars(1:1, 1:2), v_small(1:3, 1:2, 1:1)
   real(dp), allocatable :: v(:, :, :)
!  One atom of species 1 with one neighbour of species 2 at distance 2 along +x.
!  The first entry of the list is the atom itself, as TurboGAP stores it.
   integer :: n_neigh(1:1) = [2], neighbor_species(1:2) = [1, 2]
   real(dp) :: rjs(1:2) = [0.d0, 2.d0]
   real(dp) :: xyz(1:3, 1:2) = reshape([0.d0, 0.d0, 0.d0, 2.d0, 0.d0, 0.d0], [3, 2])
   integer :: n_failed = 0
!  Bond model: one atom of species 1 with two neighbours of species 2, both at
!  distance 2: one along +x and one along +y (so the angle between them is 90).
   integer :: nb_species(1:3) = [1, 2, 2], n_bonds, bond_entry(1:3)
   real(dp) :: nb_rjs(1:3) = [0.d0, 2.d0, 2.d0]
   real(dp) :: nb_xyz(1:3, 1:3) = reshape([0.d0, 0.d0, 0.d0, 2.d0, 0.d0, 0.d0, 0.d0, 2.d0, 0.d0], [3, 3])
   real(dp) :: legendre(1:3), b(1:96, 1:3), norm, g1(1:3, 1:1), g2(1:6, 1:2)
   real(dp) :: bb(1:2, 1:1), qi(1:2), qj(1:2, 1:1), Qb(1:2, 1:2), Qi2(1:2, 1:2), Qj2(1:2, 1:2), t(1:2, 1:1)
   integer :: nb_n_neigh(1:1) = [3], nb_list(1:3) = [1, 2, 3]
   real(dp) :: soap_store(1:2, 1:3)
!  For the further checks of each routine (their comments give the inputs)
   real(dp) :: radial1(1:1), radial2(1:2), pi, cut1, x1, s2, b_ref(1:96, 1:3), b6(1:6, 1:3), b_far(1:6, 1:2)
   real(dp) :: v2(1:3, 1:4, 1:2), v7(1:6, 1:7, 1:1), tensor6(1:6)
   real(dp) :: kernel_ref(1:2, 1:2), b_xz(1:96, 1:4)
   real(dp), allocatable :: kernel(:, :)
   integer :: bond_entry4(1:4), atoms0(1:0)
!  Generic inputs: a direction with three different components, r = 1 (where
!  the radial basis is not symmetric), zeta = delta = 3, unequal kernels
   real(dp) :: ug(1:3), uu(1:6), cg(1:2), v11(1:6, 1:11, 1:1), soap2(1:2, 1:2), s22(1:2, 1:2), v322(1:3, 1:2, 1:2)
   real(dp) :: g1g(1:3, 1:1), g2g(1:6, 1:2), b12(1:12, 1:2), ea(1:2), eb(1:2), pl(1:3), want12(1:12, 1:2)
   real(dp) :: bb2(1:2, 1:2), kj2(1:2, 1:2), t2(1:2, 1:2), soap_store5(1:2, 1:5), cos12
   integer :: ia, ic, il
   real(dp) :: pl4(1:4), b16(1:16, 1:2), want16(1:16, 1:2), b4(1:4, 1:2)

   write (*, *) "Unit checks for the tensor routines"
   write (*, *)

! get_readout_sizes: Sizes ---------------------------------------------------------------------
   readout%model_type = model_dipole
   readout%n_channels = 10
   readout%cross_channels = 0
   call get_readout_sizes(readout, 2)
   call check_int("get_readout_sizes: dipole C=10 T=2: D", readout%n_dim, 3)
   call check_int("get_readout_sizes: dipole C=10 T=2: K", readout%n_columns, 20)
   readout%model_type = model_polarisability
   readout%cross_channels = 4
   call get_readout_sizes(readout, 2)
   call check_int("get_readout_sizes: pol C=10 C_x=4 T=2: D", readout%n_dim, 6)
   call check_int("get_readout_sizes: pol C=10 C_x=4 T=2: K", readout%n_columns, 76)

! cosine_cutoff: Cutoff --------------------------------------------------------------------
   call check_real("cosine_cutoff: at r = 0", [cosine_cutoff(0.d0, 4.d0)], [1.d0])
! cosine_cutoff returns the SQUARED cosine: (0.5)**2 at half the cutoff
   call check_real("cosine_cutoff: at r = rcut/2", [cosine_cutoff(2.d0, 4.d0)], [0.25d0])
   call check_real("cosine_cutoff: at r = rcut", [cosine_cutoff(4.d0, 4.d0)], [0.d0])

! radial_basis: Radial basis --------------------------------------------------------------
! x = 2*(0.5 - 1)**2 - 1 = -0.5, so T_0, T_1, T_2 = 1, -0.5, -0.5; the cutoff
! function returns 0.25 (squared cosine)
   call radial_basis(2.d0, 4.d0, 3, radial)
   call check_real("radial_basis: 3 channels", radial, [0.25d0, -0.125d0, -0.125d0])

! get_readout_geometry: Geometry, dipole ----------------------------------------------------------
! C = 2, T = 2, so K = 4. The neighbour is species 2: only columns 2 and 4 are
! filled, with R_1 = 0.25 and R_2 = -0.125 times the unit vector (1, 0, 0).
   readout%model_type = model_dipole
   readout%rcut = 4.d0
   readout%n_channels = 2
   readout%cross_channels = 0
   call get_readout_sizes(readout, 2)
   allocate (v(1:3, 1:4, 1:1))
   call get_readout_geometry(n_neigh, rjs, xyz, neighbor_species, 2, readout%model_type, readout%rcut, &
                             readout%n_channels, readout%cross_channels, v)
   call check_real("get_readout_geometry: dipole, column 1 (empty)", v(:, 1, 1), [0.d0, 0.d0, 0.d0])
   call check_real("get_readout_geometry: dipole, column 2", v(:, 2, 1), [0.25d0, 0.d0, 0.d0])
   call check_real("get_readout_geometry: dipole, column 3 (empty)", v(:, 3, 1), [0.d0, 0.d0, 0.d0])
   call check_real("get_readout_geometry: dipole, column 4", v(:, 4, 1), [-0.125d0, 0.d0, 0.d0])
   deallocate (v)

! get_readout_geometry: Geometry, polarisability --------------------------------------------------
! C = 2, C_x = 1, T = 2: K = 8 bond columns + 3 cross columns = 11.
! Voigt order xx yy zz xy yz zx; the unit vector is (1, 0, 0).
   readout%model_type = model_polarisability
   readout%cross_channels = 1
   call get_readout_sizes(readout, 2)
   allocate (v(1:6, 1:11, 1:1))
   call get_readout_geometry(n_neigh, rjs, xyz, neighbor_species, 2, readout%model_type, readout%rcut, &
                             readout%n_channels, readout%cross_channels, v)
!   isotropic group: R * (1,1,1,0,0,0)
   expected = [1.d0, 1.d0, 1.d0, 0.d0, 0.d0, 0.d0]
   call check_real("get_readout_geometry: pol, isotropic n=1 (column 2)", v(:, 2, 1), 0.25d0*expected)
   call check_real("get_readout_geometry: pol, isotropic n=2 (column 4)", v(:, 4, 1), -0.125d0*expected)
!   traceless group: R * (u u^T - I/3)
   expected = [2.d0/3.d0, -1.d0/3.d0, -1.d0/3.d0, 0.d0, 0.d0, 0.d0]
   call check_real("get_readout_geometry: pol, traceless n=1 (column 6)", v(:, 6, 1), 0.25d0*expected)
   call check_real("get_readout_geometry: pol, traceless n=2 (column 8)", v(:, 8, 1), -0.125d0*expected)
!   cross group: slots are k1 = 1 (species 1, empty) and k1 = 2, v = (0.25, 0, 0).
!   Pairs (1,1), (1,2), (2,2) -> columns 9, 10, 11; only (2,2) is non-zero.
   call check_real("get_readout_geometry: pol, cross (1,1) (column 9)", v(:, 9, 1), [0.d0, 0.d0, 0.d0, 0.d0, 0.d0, 0.d0])
   call check_real("get_readout_geometry: pol, cross (1,2) (column 10)", v(:, 10, 1), [0.d0, 0.d0, 0.d0, 0.d0, 0.d0, 0.d0])
   call check_real("get_readout_geometry: pol, cross (2,2) (column 11)", v(:, 11, 1), 0.0625d0*expected)
   call check_real("get_readout_geometry: pol, all species-1 bond columns empty", &
                   [maxval(dabs(v(:, 1:7:2, 1)))], [0.d0])
   deallocate (v)

! get_site_scalars: Site scalars --------------------------------------------------------------
! One atom with descriptor (1, 0); sparse points (1, 0) and (0, 1), so the
! kernel row is (1, 0). delta = 2, zeta = 2: s = 4 * (first column of alphas).
   soap(:, 1) = [1.d0, 0.d0]
   Qs(:, 1) = [1.d0, 0.d0]
   Qs(:, 2) = [0.d0, 1.d0]
   alphas(:, 1) = [1.d0, 2.d0]
   alphas(:, 2) = [3.d0, 4.d0]
   call get_site_scalars(soap, Qs, alphas, 2.d0, 2.d0, site_scalars)
   call check_real("get_site_scalars: one atom", site_scalars(1, :), [4.d0, 8.d0])

! contract_readout: Contraction ---------------------------------------------------------------
! tensor = 4 * (1,0,0) + 8 * (0,1,0), added to a total that starts at (1,1,1).
   site_scalars(1, :) = [4.d0, 8.d0]
   v_small(:, 1, 1) = [1.d0, 0.d0, 0.d0]
   v_small(:, 2, 1) = [0.d0, 1.d0, 0.d0]
   tensor = 1.d0
   call contract_readout(site_scalars, v_small, tensor)
   call check_real("contract_readout: adds to the running total", tensor, [5.d0, 9.d0, 1.d0])

! legendre_polynomials: Legendre polynomials ------------------------------------------------------
! P_0, P_1, P_2 at x = 0.5:  1, 0.5, (3*0.25 - 1)/2 = -0.125
   call legendre_polynomials(0.5d0, 2, legendre)
   call check_real("legendre_polynomials: P_0..P_2 at x = 0.5", legendre, [1.d0, 0.5d0, -0.125d0])

! get_bond_descriptors: Bond descriptors ----------------------------------------------------------
! C = 4, T = 2, L = 2: 4*4*2*3 = 96 entries per bond. Both bonds have r = 2, so
! R = 0.25 * (T_0..T_3 at x = -0.5) = (0.25, -0.125, -0.125, 0.25). Each bond has
! ONE other bond, of species 2, at 90 degrees: P_0, P_1, P_2 = 1, 0, -0.5.
! Before normalising, entry (a, c, t=2, l) = R_a * R_c * P_l and the t = 1
! entries are zero. Normalising removes the overall factor, so the expected
! numbers below are written with R/0.5: squared length 0.625 * 0.625 * 1.25.
   call get_bond_descriptors(nb_rjs, nb_xyz, nb_species, 2, 4.d0, 4, 2, n_bonds, bond_entry, b)
   call check_int("get_bond_descriptors: number of bonds", n_bonds, 2)
   call check_int("get_bond_descriptors: first bond is list entry", bond_entry(1), 2)
   call check_int("get_bond_descriptors: second bond is list entry", bond_entry(2), 3)
   norm = dsqrt(0.48828125d0)
!   index = (a-1)*24 + ((c-1)*2 + (t-1))*3 + l + 1
   call check_real("get_bond_descriptors: species-1 slot is empty (a=1,c=1,t=1)", b(1:3, 1), [0.d0, 0.d0, 0.d0])
   call check_real("get_bond_descriptors: a=1,c=1,t=2, l=0..2 (entries 4-6)", b(4:6, 1), [0.25d0, 0.d0, -0.125d0]/norm)
   call check_real("get_bond_descriptors: a=2,c=4,t=2, l=0..2 (entries 46-48)", b(46:48, 1), &
                   [-0.125d0, 0.d0, 0.0625d0]/norm)
   call check_real("get_bond_descriptors: unit length", [sum(b(:, 1)**2), sum(b(:, 2)**2)], [1.d0, 1.d0])
   call check_real("get_bond_descriptors: the two bonds are equivalent", b(:, 2), b(:, 1))

! get_bond_geometry: Bond geometry -------------------------------------------------------------
! r = 2 along +x, rcut = 4: the cutoff function returns 0.25.
   call get_bond_geometry(2.d0, [2.d0, 0.d0, 0.d0], 4.d0, model_dipole, g1)
   call check_real("get_bond_geometry: dipole (unit vector)", g1(:, 1), [0.25d0, 0.d0, 0.d0])
   call get_bond_geometry(2.d0, [2.d0, 0.d0, 0.d0], 4.d0, model_polarisability, g2)
   call check_real("get_bond_geometry: pol isotropic", g2(:, 1), 0.25d0*[1.d0, 1.d0, 1.d0, 0.d0, 0.d0, 0.d0])
   call check_real("get_bond_geometry: pol traceless", g2(:, 2), &
                   0.25d0*[2.d0/3.d0, -1.d0/3.d0, -1.d0/3.d0, 0.d0, 0.d0, 0.d0])

! get_bond_scalars: Bond scalars -------------------------------------------------------------
! One bond: b = (1, 0), centre SOAP (1, 0), neighbour SOAP (0.6, 0.8).
! Sparse bond 1 = ((1,0), (1,0), (1,0)): product 1 * 1 * 0.6 = 0.6.
! Sparse bond 2 = ((1,0), (0,1), (1,0)): the CENTRE does not match, product 0.
! delta = 2, zeta = 2: t = 4 * 0.36 * (first column of alphas) = (1.44, 2.88).
   bb(:, 1) = [1.d0, 0.d0]
   qi = [1.d0, 0.d0]
   qj(:, 1) = [0.6d0, 0.8d0]
   Qb(:, 1) = [1.d0, 0.d0]
   Qb(:, 2) = [1.d0, 0.d0]
   Qi2(:, 1) = [1.d0, 0.d0]
   Qi2(:, 2) = [0.d0, 1.d0]
   Qj2(:, 1) = [1.d0, 0.d0]
   Qj2(:, 2) = [1.d0, 0.d0]
   alphas(:, 1) = [1.d0, 2.d0]
   alphas(:, 2) = [3.d0, 4.d0]
! The routine takes the two SOAP dot products ready-made (add_bond_blocks computes
! them once per frame): centre (1, 0), neighbour (0.6, 0.6).
   call get_bond_scalars(bb, matmul(transpose(Qi2), qi), matmul(transpose(Qj2), qj), Qb, alphas, 2.d0, 2.d0, t)
   call check_real("get_bond_scalars: two-ended kernel", t(:, 1), [1.44d0, 2.88d0])

! add_bond_blocks: Bond blocks, whole ---------------------------------------------------------
! The atom of the first get_bond_descriptors check again, as a dipole model with ONE block: centre species 1,
! neighbour species 2, one sparse bond that is exactly the bonds of this atom
! (their descriptor from get_bond_descriptors, centre SOAP (1,0), neighbour SOAP (0,1)).
! Both bonds then have kernel 1, so t = delta**2 * alpha = 2 for each, and
! tensor = 2 * 0.25 * ( (1,0,0) + (0,1,0) ) = (0.5, 0.5, 0), added to (1, 1, 1).
! (unit bond vectors: both bonds have length 2, which does not enter)
   readout%model_type = model_dipole
   readout%n_dim = 3
   readout%n_bond_blocks = 1
   readout%bond_channels = 4
   readout%bond_l_max = 2
   allocate (readout%bond(1:1))
   readout%bond(1)%central_species = 1
   readout%bond(1)%neighbor_species = 2
   readout%bond(1)%n_sparse = 1
   readout%bond(1)%n_columns = 1
   readout%bond(1)%rcut = 4.d0
   readout%bond(1)%delta = 1.d0
   readout%bond(1)%zeta = 2.d0
   allocate (readout%bond(1)%Qb(1:96, 1:1), readout%bond(1)%Qi(1:2, 1:1), readout%bond(1)%Qj(1:2, 1:1), &
             readout%bond(1)%alphas(1:1, 1:1))
   call get_bond_descriptors(nb_rjs, nb_xyz, nb_species, 2, 4.d0, 4, 2, n_bonds, bond_entry, b)
   readout%bond(1)%Qb(:, 1) = b(:, 1)
   readout%bond(1)%Qi(:, 1) = [1.d0, 0.d0]
   readout%bond(1)%Qj(:, 1) = [0.d0, 1.d0]
   readout%bond(1)%alphas(1, 1) = 2.d0
   soap_store(:, 1) = [1.d0, 0.d0]
   soap_store(:, 2) = [0.d0, 1.d0]
   soap_store(:, 3) = [0.d0, 1.d0]
   tensor = 1.d0
   call add_bond_blocks(nb_n_neigh, nb_list, nb_rjs, nb_xyz, nb_species, 3, 2, readout, soap_store, tensor)
   call check_real("add_bond_blocks: whole", tensor, [1.5d0, 1.5d0, 1.d0])

!==============================================================================
! One check per feature not covered above. Same conventions: r = 2 and
! rcut = 4 unless stated, so the cutoff function is 0.25 and the radial basis
! (C = 4) is 0.25 * (1, -0.5, -0.5, 1).
!==============================================================================

! radial_basis: Radial basis, 1 and 2 channels: the recursion starts at n = 3, so these
! two take their own branches
   call radial_basis(2.d0, 4.d0, 1, radial1)
   call check_real("radial_basis: 1 channel", radial1, [0.25d0])
   call radial_basis(2.d0, 4.d0, 2, radial2)
   call check_real("radial_basis: 2 channels", radial2, [0.25d0, -0.125d0])
! r = 1: x = 2*(1/4 - 1)**2 - 1 = 0.125, so T_0..T_2 = 1, 0.125, 2*0.125**2 - 1;
! the cutoff function is ((1 + cos(pi/4))/2)**2
   pi = dacos(-1.d0)
   cut1 = (0.5d0*(1.d0 + dcos(pi/4.d0)))**2
   x1 = 0.125d0
   call radial_basis(1.d0, 4.d0, 3, radial)
   call check_real("radial_basis: r = rcut/4", radial, cut1*[1.d0, x1, 2.d0*x1**2 - 1.d0])

! get_readout_geometry: Geometry: a neighbour beyond the readout cutoff adds nothing. The atom of
! the first dipole check with a second neighbour, species 1, at r = 5 along +y (outside
! rcut = 4, where the cutoff function would still give 0.02, not 0). Columns
! must be those of the first dipole check: species-1 columns 1 and 3 stay empty.
   v2 = 9.d0
   call get_readout_geometry([3], [0.d0, 2.d0, 5.d0], &
                             reshape([0.d0, 0.d0, 0.d0, 2.d0, 0.d0, 0.d0, 0.d0, 5.d0, 0.d0], [3, 3]), [1, 2, 1], 2, &
                             model_dipole, 4.d0, 2, 0, v2(:, :, 1:1))
   call check_real("get_readout_geometry: dipole, neighbour beyond rcut skipped", &
                   reshape(v2(:, :, 1), [12]), [0.d0, 0.d0, 0.d0, 0.25d0, 0.d0, 0.d0, 0.d0, 0.d0, 0.d0, -0.125d0, 0.d0, 0.d0])

! get_readout_geometry: Geometry: two atoms in one slice. Atom 1 is the atom of the first dipole check; atom 2 is
! species 2 with one species-1 neighbour at r = 2 along -z. The list index
! runs on across atoms: atom 2's entries are 3 and 4. Atom 2 fills columns 1
! and 3 (neighbour species 1) with 0.25 and -0.125 times (0, 0, -1).
   v2 = 9.d0
   call get_readout_geometry([2, 2], [0.d0, 2.d0, 0.d0, 2.d0], &
                             reshape([0.d0, 0.d0, 0.d0, 2.d0, 0.d0, 0.d0, 0.d0, 0.d0, 0.d0, 0.d0, 0.d0, -2.d0], [3, 4]), &
                             [1, 2, 2, 1], 2, model_dipole, 4.d0, 2, 0, v2)
   call check_real("get_readout_geometry: dipole, two atoms: atom 1 as in the first dipole check", reshape(v2(:, :, 1), [12]), &
                   [0.d0, 0.d0, 0.d0, 0.25d0, 0.d0, 0.d0, 0.d0, 0.d0, 0.d0, -0.125d0, 0.d0, 0.d0])
   call check_real("get_readout_geometry: dipole, two atoms: atom 2", reshape(v2(:, :, 2), [12]), &
                   [0.d0, 0.d0, -0.25d0, 0.d0, 0.d0, 0.d0, 0.d0, 0.d0, 0.125d0, 0.d0, 0.d0, 0.d0])

! get_readout_geometry: Geometry, polarisability cross group with BOTH slots filled. One atom with
! a species-1 neighbour along +x and a species-2 neighbour along +y, both at
! r = 2. C = 1, C_x = 1, T = 2: K = 2*1*2 + 2*3/2 = 7, cross columns 5, 6, 7.
! Cross vectors a1 = 0.25*(1,0,0), a2 = 0.25*(0,1,0).
!   (1,1): a1 a1^T - |a1|**2/3   = 0.0625*(2/3, -1/3, -1/3, 0, 0, 0)
!   (1,2): sym(a1 a2^T), trace 0 = (0, 0, 0, 0.5*0.0625, 0, 0)
!   (2,2): a2 a2^T - |a2|**2/3   = 0.0625*(-1/3, 2/3, -1/3, 0, 0, 0)
   call get_readout_geometry([3], [0.d0, 2.d0, 2.d0], &
                             reshape([0.d0, 0.d0, 0.d0, 2.d0, 0.d0, 0.d0, 0.d0, 2.d0, 0.d0], [3, 3]), [1, 1, 2], 2, &
                             model_polarisability, 4.d0, 1, 1, v7)
   call check_real("get_readout_geometry: pol, cross (1,1), both slots filled", v7(:, 5, 1), &
                   0.0625d0*[2.d0/3.d0, -1.d0/3.d0, -1.d0/3.d0, 0.d0, 0.d0, 0.d0])
   call check_real("get_readout_geometry: pol, cross (1,2), off-diagonal pair", v7(:, 6, 1), &
                   [0.d0, 0.d0, 0.d0, 0.03125d0, 0.d0, 0.d0])
   call check_real("get_readout_geometry: pol, cross (2,2), both slots filled", v7(:, 7, 1), &
                   0.0625d0*[-1.d0/3.d0, 2.d0/3.d0, -1.d0/3.d0, 0.d0, 0.d0, 0.d0])
!   bond columns: isotropic group in 1 (species 1) and 2 (species 2); traceless
!   group in 3 (u = x) and 4 (u = y)
   call check_real("get_readout_geometry: pol, two species: isotropic columns", [v7(:, 1, 1), v7(:, 2, 1)], &
                   0.25d0*[1.d0, 1.d0, 1.d0, 0.d0, 0.d0, 0.d0, 1.d0, 1.d0, 1.d0, 0.d0, 0.d0, 0.d0])
   call check_real("get_readout_geometry: pol, two species: traceless columns", [v7(:, 3, 1), v7(:, 4, 1)], &
                   0.25d0*[2.d0/3.d0, -1.d0/3.d0, -1.d0/3.d0, 0.d0, 0.d0, 0.d0, &
                           -1.d0/3.d0, 2.d0/3.d0, -1.d0/3.d0, 0.d0, 0.d0, 0.d0])

! get_bond_descriptors: Bond descriptors, an atom with a single bond: no other bond, so the
! descriptor is a column of zeros
   b = 9.d0
   call get_bond_descriptors([0.d0, 2.d0], reshape([0.d0, 0.d0, 0.d0, 2.d0, 0.d0, 0.d0], [3, 2]), [1, 2], 2, 4.d0, 4, 2, &
                             n_bonds, bond_entry, b)
   call check_int("get_bond_descriptors: single bond: number of bonds", n_bonds, 1)
   call check_real("get_bond_descriptors: single bond: column of zeros", [maxval(dabs(b(:, 1)))], [0.d0])

! get_bond_descriptors: Bond descriptors, a neighbour beyond the bond cutoff: the atom of the first
! get_bond_descriptors check
! with a third neighbour, species 1, at r = 5 along +z. Not a bond: two bonds,
! with the descriptors of that check.
   call get_bond_descriptors(nb_rjs, nb_xyz, nb_species, 2, 4.d0, 4, 2, n_bonds, bond_entry, b_ref)
   b = 9.d0
   call get_bond_descriptors([0.d0, 2.d0, 2.d0, 5.d0], &
                             reshape([0.d0, 0.d0, 0.d0, 2.d0, 0.d0, 0.d0, 0.d0, 2.d0, 0.d0, 0.d0, 0.d0, 5.d0], [3, 4]), &
                             [1, 2, 2, 1], 2, 4.d0, 4, 2, n_bonds, bond_entry4, b)
   call check_int("get_bond_descriptors: neighbour beyond rcut: number of bonds", n_bonds, 2)
   call check_int("get_bond_descriptors: neighbour beyond rcut: bonds are entries 2, 3", &
                  bond_entry4(1)*10 + bond_entry4(2), 23)
  call check_real("get_bond_descriptors: neighbour beyond rcut: as the first check", [b(:, 1), b(:, 2)], [b_ref(:, 1), b_ref(:, 2)])

! get_bond_descriptors: Bond descriptors, other bonds of both species, at two angles. C = 1, so
! R = 0.25 for every bond and the descriptor has T*(L+1) = 6 entries: (t=1,
! l=0..2) then (t=2, l=0..2). Bonds: species 2 along +x, species 2 along +y,
! species 1 along (1,1,0)/sqrt(2). With s = 1/sqrt(2):
!   P(90 deg) = (1, 0, -0.5)    P(45 deg) = (1, s, 0.25)
!   bond x: t=1 gets the diagonal bond, t=2 the y bond
!           -> (1, s, 0.25, 1, 0, -0.5) / sqrt(2.8125); bond y the same
!   bond on the diagonal: both others are species 2 at 45 deg
!           -> (0, 0, 0, 2, 2s, 0.5) / sqrt(6.25)
   s2 = 1.d0/dsqrt(2.d0)
   call get_bond_descriptors([0.d0, 2.d0, 2.d0, 2.d0], &
                             reshape([0.d0, 0.d0, 0.d0, 2.d0, 0.d0, 0.d0, 0.d0, 2.d0, 0.d0, 2.d0*s2, 2.d0*s2, 0.d0], [3, 4]), &
                             [1, 2, 2, 1], 2, 4.d0, 1, 2, n_bonds, bond_entry4, b6)
   call check_real("get_bond_descriptors: two species: bond along x", b6(:, 1), &
                   [1.d0, s2, 0.25d0, 1.d0, 0.d0, -0.5d0]/dsqrt(2.8125d0))
   call check_real("get_bond_descriptors: two species: bond along y", b6(:, 2), b6(:, 1))
   call check_real("get_bond_descriptors: two species: bond on the diagonal", b6(:, 3), &
                   [0.d0, 0.d0, 0.d0, 2.d0, 2.d0*s2, 0.5d0]/dsqrt(6.25d0))

! get_bond_descriptors: Bond descriptors, the direct-sum path. Bond 1 at r = 2 along +x; bond 2 at
! r = 3.99, 60 degrees away, where the radial basis is about 2e-10. For bond 1
! the coefficients then hold 0.25 + 2e-10, and taking bond 1's own 0.25 back out
! keeps only about 7 digits of the 2e-10: the routine must sum over the other
! bonds directly. (At 60 degrees the three Legendre orders lose DIFFERENT
! digits; at 90 they lose the same fraction, which normalising would hide.)
! C = 1, both species 2: normalising removes R, so both descriptors are
! (0, 0, 0, P_0, P_1, P_2) at cos = 0.5: (0, 0, 0, 1, 0.5, -0.125) / 1.125.
   call get_bond_descriptors([0.d0, 2.d0, 3.99d0], &
                             reshape([0.d0, 0.d0, 0.d0, 2.d0, 0.d0, 0.d0, 0.5d0*3.99d0, 0.5d0*dsqrt(3.d0)*3.99d0, 0.d0], &
                                     [3, 3]), [1, 2, 2], 2, 4.d0, 1, 2, n_bonds, bond_entry, b_far)
   call check_real("get_bond_descriptors: other bond at the cutoff (direct sum)", b_far(:, 1), &
                   [0.d0, 0.d0, 0.d0, 1.d0, 0.5d0, -0.125d0]/1.125d0)
   call check_real("get_bond_descriptors: the bond at the cutoff itself", b_far(:, 2), &
                   [0.d0, 0.d0, 0.d0, 1.d0, 0.5d0, -0.125d0]/1.125d0)

! get_soap_kernels: SOAP kernels: atoms 3 and 1 of a store with columns (1,0), (0,1),
! (0.6,0.8), against sparse points (1,0) and (0,1). Column a of the kernel is
! the SOAP vector of the a-th atom asked for, in the order asked.
   soap_store(:, 1) = [1.d0, 0.d0]
   soap_store(:, 2) = [0.d0, 1.d0]
   soap_store(:, 3) = [0.6d0, 0.8d0]
   kernel_ref = reshape([0.6d0, 0.8d0, 1.d0, 0.d0], [2, 2])
   call get_soap_kernels(soap_store, [3, 1], Qs, kernel)
   call check_real("get_soap_kernels: atoms 3 and 1", reshape(kernel, [4]), reshape(kernel_ref, [4]))
   call get_soap_kernels(soap_store, atoms0, Qs, kernel)
   call check_int("get_soap_kernels: zero atoms: no columns", size(kernel, 2), 0)

! add_bond_blocks: Bond blocks, polarisability: the model of the first add_bond_blocks check with two scalars per
! bond, alphas (2, 3). Both bonds have kernel 1, so t = (2, 3) for each, and
!   bond x: 0.25*(2*(1,1,1,0,0,0) + 3*(2/3,-1/3,-1/3,0,0,0)) = (1, 0.25, 0.25, 0, 0, 0)
!   bond y: 0.25*(2*(1,1,1,0,0,0) + 3*(-1/3,2/3,-1/3,0,0,0)) = (0.25, 1, 0.25, 0, 0, 0)
   readout%model_type = model_polarisability
   readout%n_dim = 6
   readout%bond(1)%n_columns = 2
   deallocate (readout%bond(1)%alphas)
   allocate (readout%bond(1)%alphas(1:2, 1:1))
   readout%bond(1)%alphas(:, 1) = [2.d0, 3.d0]
   soap_store(:, 1) = [1.d0, 0.d0]
   soap_store(:, 2) = [0.d0, 1.d0]
   soap_store(:, 3) = [0.d0, 1.d0]
   tensor6 = 0.d0
   call add_bond_blocks(nb_n_neigh, nb_list, nb_rjs, nb_xyz, nb_species, 3, 2, readout, soap_store, tensor6)
   call check_real("add_bond_blocks: polarisability", tensor6, [1.25d0, 1.25d0, 0.5d0, 0.d0, 0.d0, 0.d0])

! add_bond_blocks: Bond blocks: two blocks, bonds sorted by neighbour species, a periodic
! image, and an atom with no block. Unit cell of 5 atoms, every bond end with
! its own SOAP vector, so that taking the wrong atom's kernel changes the sum:
!   atom 1 species 1 (1, 0)      atom 2 species 1 (0.6, 0.8)
!   atom 3 species 2 (0, 1)      atom 4 species 2 (0.8, 0.6)
!   atom 5 species 1 (1, 0)
! This rank owns two atoms:
!   atom 1: bonds at r = 2 to atom 3 (+x), atom 4 (+y), and an IMAGE of atom 2
!           (+z), listed as supercell id 7 = 2 + 5
!   atom 3: species 2, one bond to atom 5 (-x). No block has centre species 2:
!           it must add nothing
! Kernel columns are counted within a species, in atom order: the species-1
! bond ends are atoms 2 and 5, so the image must fold to atom 2 (column 1). A
! fold such as min(7, 5) = 5 would take atom 5's kernel (column 2) instead.
! Block 1, centre 1 / neighbour 2: sparse bond = descriptor of the x bond (the
! y bond's is the same), Qi = (1,0), Qj = (0,1), alpha 2, delta 1, zeta 2:
!   x bond, atom 3: (1 * 1 * 1)**2 * 2   = 2
!   y bond, atom 4: (1 * 1 * 0.6)**2 * 2 = 0.72
! Block 2, centre 1 / neighbour 1: sparse bond = descriptor of the z bond,
! Qi = Qj = (1,0), alpha 4:
!   z bond, atom 2: (1 * 1 * 0.6)**2 * 4 = 1.44
! Total: 0.25*(2, 0.72, 1.44) = (0.5, 0.18, 0.36).
   call get_bond_descriptors([0.d0, 2.d0, 2.d0, 2.d0], &
                             reshape([0.d0, 0.d0, 0.d0, 2.d0, 0.d0, 0.d0, 0.d0, 2.d0, 0.d0, 0.d0, 0.d0, 2.d0], [3, 4]), &
                             [1, 2, 2, 1], 2, 4.d0, 4, 2, n_bonds, bond_entry4, b_xz)
   deallocate (readout%bond)
   allocate (readout%bond(1:2))
   readout%model_type = model_dipole
   readout%n_dim = 3
   readout%n_bond_blocks = 2
   readout%bond_channels = 4
   readout%bond_l_max = 2
   readout%bond(:)%central_species = 1
   readout%bond(1)%neighbor_species = 2
   readout%bond(2)%neighbor_species = 1
   readout%bond(:)%n_sparse = 1
   readout%bond(:)%n_columns = 1
   readout%bond(:)%rcut = 4.d0
   readout%bond(:)%delta = 1.d0
   readout%bond(:)%zeta = 2.d0
   allocate (readout%bond(1)%Qb(1:96, 1:1), readout%bond(1)%Qi(1:2, 1:1), readout%bond(1)%Qj(1:2, 1:1), &
             readout%bond(1)%alphas(1:1, 1:1), readout%bond(2)%Qb(1:96, 1:1), readout%bond(2)%Qi(1:2, 1:1), &
             readout%bond(2)%Qj(1:2, 1:1), readout%bond(2)%alphas(1:1, 1:1))
   readout%bond(1)%Qb(:, 1) = b_xz(:, 1)
   readout%bond(1)%Qi(:, 1) = [1.d0, 0.d0]
   readout%bond(1)%Qj(:, 1) = [0.d0, 1.d0]
   readout%bond(1)%alphas(1, 1) = 2.d0
   readout%bond(2)%Qb(:, 1) = b_xz(:, 3)
   readout%bond(2)%Qi(:, 1) = [1.d0, 0.d0]
   readout%bond(2)%Qj(:, 1) = [1.d0, 0.d0]
   readout%bond(2)%alphas(1, 1) = 4.d0
   soap_store5(:, 1) = [1.d0, 0.d0]
   soap_store5(:, 2) = [0.6d0, 0.8d0]
   soap_store5(:, 3) = [0.d0, 1.d0]
   soap_store5(:, 4) = [0.8d0, 0.6d0]
   soap_store5(:, 5) = [1.d0, 0.d0]
   tensor = 0.d0
   call add_bond_blocks([4, 2], [1, 3, 4, 7, 3, 5], [0.d0, 2.d0, 2.d0, 2.d0, 0.d0, 2.d0], &
                        reshape([0.d0, 0.d0, 0.d0, 2.d0, 0.d0, 0.d0, 0.d0, 2.d0, 0.d0, 0.d0, 0.d0, 2.d0, &
                                 0.d0, 0.d0, 0.d0, -2.d0, 0.d0, 0.d0], [3, 6]), &
                        [1, 2, 2, 1, 2, 1], 5, 2, readout, soap_store5, tensor)
   call check_real("add_bond_blocks: two blocks, image, atom with no block", tensor, [0.5d0, 0.18d0, 0.36d0])

!==============================================================================
! Generic inputs. The checks above mostly use r = rcut/2 (where the warped and
! unwarped radial bases agree and T_1 = T_2), directions along an axis (so the
! xy, yz and zx components are 0), zeta = delta = 2 (delta**2 = 2*delta) and
! kernels of exactly 0 or 1 (where the power has no effect). These repeat the
! routines with none of those: r = 1, the direction u = (2, 3, 6)/7 (three
! different components), zeta = delta = 3, kernels between 0 and 1.
!
! r = 1, rcut = 4: radial basis (radial_basis, r = rcut/4) cut1*(1, 0.125) for C = 2.
! u u^T - I/3 in Voigt order: (u1**2 - 1/3, u2**2 - 1/3, u3**2 - 1/3, u1 u2, u2 u3, u3 u1)
!==============================================================================
   ug = [2.d0, 3.d0, 6.d0]/7.d0
   uu = [ug(1)**2 - 1.d0/3.d0, ug(2)**2 - 1.d0/3.d0, ug(3)**2 - 1.d0/3.d0, ug(1)*ug(2), ug(2)*ug(3), ug(3)*ug(1)]
   cg = cut1*[1.d0, 0.125d0]

! get_readout_geometry: Dipole geometry: one species-2 neighbour at r = 1 along u. C = 2, T = 2:
! column (n-1)*T + t' = 2 and 4 hold R_1 u and R_2 u.
   call get_readout_geometry([2], [0.d0, 1.d0], reshape([0.d0, 0.d0, 0.d0, ug], [3, 2]), [1, 2], 2, &
                             model_dipole, 4.d0, 2, 0, v2(:, :, 1:1))
   call check_real("get_readout_geometry: dipole, generic r and direction", [v2(:, 2, 1), v2(:, 4, 1)], [cg(1)*ug, cg(2)*ug])

! get_readout_geometry: Polarisability geometry, same neighbour. C = 2, C_x = 1, T = 2: K = 11.
! Isotropic n=1 in column 2; traceless n=2 in column T*C + (n-1)*T + t' = 8;
! cross slot 2 holds a = R_1 u, so pair (2,2), column 11, is R_1**2 (u u^T - I/3).
   call get_readout_geometry([2], [0.d0, 1.d0], reshape([0.d0, 0.d0, 0.d0, ug], [3, 2]), [1, 2], 2, &
                             model_polarisability, 4.d0, 2, 1, v11)
   call check_real("get_readout_geometry: pol, generic: isotropic n=1 (column 2)", v11(:, 2, 1), &
                   cg(1)*[1.d0, 1.d0, 1.d0, 0.d0, 0.d0, 0.d0])
   call check_real("get_readout_geometry: pol, generic: traceless n=2 (column 8)", v11(:, 8, 1), cg(2)*uu)
   call check_real("get_readout_geometry: pol, generic: cross (2,2) (column 11)", v11(:, 11, 1), cg(1)**2*uu)

! get_bond_geometry: Bond geometry at r = 1 along u: cutoff function cut1 (as in radial_basis, r = rcut/4)
   call get_bond_geometry(1.d0, ug, 4.d0, model_dipole, g1g)
   call check_real("get_bond_geometry: generic: dipole", g1g(:, 1), cut1*ug)
   call get_bond_geometry(1.d0, ug, 4.d0, model_polarisability, g2g)
   call check_real("get_bond_geometry: generic: pol isotropic", g2g(:, 1), cut1*[1.d0, 1.d0, 1.d0, 0.d0, 0.d0, 0.d0])
   call check_real("get_bond_geometry: generic: pol traceless", g2g(:, 2), cut1*uu)

! get_site_scalars: Site scalars, two atoms, delta = 3, zeta = 3. SOAP (0.6, 0.8) and (1, 0);
! sparse points (1,0), (0,1); alphas(:, 1) = (1, 2), alphas(:, 2) = (3, 4).
!   atom 1: kernels (0.6, 0.8) -> cubed (0.216, 0.512)
!           s = 9 * (0.216*(1, 2) + 0.512*(3, 4)) = (15.768, 22.32)
!   atom 2: kernels (1, 0)     -> s = 9 * (1, 2) = (9, 18)
   soap2(:, 1) = [0.6d0, 0.8d0]
   soap2(:, 2) = [1.d0, 0.d0]
   Qs(:, 1) = [1.d0, 0.d0]
   Qs(:, 2) = [0.d0, 1.d0]
   alphas(:, 1) = [1.d0, 2.d0]
   alphas(:, 2) = [3.d0, 4.d0]
   call get_site_scalars(soap2, Qs, alphas, 3.d0, 3.d0, s22)
   call check_real("get_site_scalars: generic: atom 1", s22(1, :), [15.768d0, 22.32d0])
   call check_real("get_site_scalars: generic: atom 2", s22(2, :), [9.d0, 18.d0])

! contract_readout: Contraction, two atoms: scalars (4, 8) and (1, 2); atom 1's columns
! (1,0,0), (0,1,0), atom 2's (0,0,1), (1,1,1). Added to (1, 1, 1):
! (1,1,1) + (4, 8, 0) + (2, 2, 3) = (7, 11, 4)
   s22(1, :) = [4.d0, 8.d0]
   s22(2, :) = [1.d0, 2.d0]
   v322(:, 1, 1) = [1.d0, 0.d0, 0.d0]
   v322(:, 2, 1) = [0.d0, 1.d0, 0.d0]
   v322(:, 1, 2) = [0.d0, 0.d0, 1.d0]
   v322(:, 2, 2) = [1.d0, 1.d0, 1.d0]
   tensor = 1.d0
   call contract_readout(s22, v322, tensor)
   call check_real("contract_readout: two atoms", tensor, [7.d0, 11.d0, 4.d0])

! get_bond_descriptors: Bond descriptors, two bonds of different length in generic directions.
! One species, C = 2: 2*2*1*3 = 12 entries, index (a-1)*6 + (c-1)*3 + l + 1.
! Bond 1: r = 1 along u = (2,3,6)/7; bond 2: r = 2 along (3,6,2)/7. Each has
! the other as its only partner: cos = (6 + 18 + 12)/49 = 36/49, and
!   b(a, c, l; bond 1) = R_a(1) R_c(2) P_l(cos),  b(a, c, l; bond 2) = R_a(2) R_c(1) P_l(cos)
! scaled to unit length, which is the product of the three unit vectors
!   ea = R(1)/|R(1)| = (1, 0.125)/|.|,  eb = R(2)/|R(2)| = (1, -0.5)/|.|,  pl = P/|P|
! The two lengths differ and neither radial vector reads the same backwards,
! so swapping the bond's own channel a with its partner's c, or reversing the
! channel order, changes the answer; and the partner direction has all three
! components, so every m of l = 2 enters P_2.
   cos12 = 36.d0/49.d0
   ea = [1.d0, 0.125d0]/dsqrt(1.d0 + 0.125d0**2)
   eb = [1.d0, -0.5d0]/dsqrt(1.25d0)
   pl = [1.d0, cos12, 0.5d0*(3.d0*cos12**2 - 1.d0)]
   pl = pl/dsqrt(sum(pl**2))
   do ia = 1, 2
      do ic = 1, 2
         do il = 1, 3
            want12((ia - 1)*6 + (ic - 1)*3 + il, 1) = ea(ia)*eb(ic)*pl(il)
            want12((ia - 1)*6 + (ic - 1)*3 + il, 2) = eb(ia)*ea(ic)*pl(il)
         end do
      end do
   end do
   call get_bond_descriptors([0.d0, 1.d0, 2.d0], reshape([0.d0, 0.d0, 0.d0, ug, 2.d0*[3.d0, 6.d0, 2.d0]/7.d0], [3, 3]), &
                             [1, 1, 1], 1, 4.d0, 2, 2, n_bonds, bond_entry, b12)
   call check_real("get_bond_descriptors: generic: bond 1 (r = 1)", b12(:, 1), want12(:, 1))
   call check_real("get_bond_descriptors: generic: bond 2 (r = 2)", b12(:, 2), want12(:, 2))

! get_bond_descriptors: the same two bonds at l_max = 3 and l_max = 0. 2*2*1*4 = 16
! entries, index (a-1)*8 + (c-1)*4 + l + 1, with P_3 = (5x**3 - 3x)/2 written
! out here rather than taken from legendre_polynomials; at l_max = 0 only P_0 = 1
! is left, so each entry is the product of the two radial unit vectors.
   pl4 = [1.d0, cos12, 0.5d0*(3.d0*cos12**2 - 1.d0), 0.5d0*(5.d0*cos12**3 - 3.d0*cos12)]
   pl4 = pl4/dsqrt(sum(pl4**2))
   do ia = 1, 2
      do ic = 1, 2
         do il = 1, 4
            want16((ia - 1)*8 + (ic - 1)*4 + il, 1) = ea(ia)*eb(ic)*pl4(il)
            want16((ia - 1)*8 + (ic - 1)*4 + il, 2) = eb(ia)*ea(ic)*pl4(il)
         end do
      end do
   end do
   call get_bond_descriptors([0.d0, 1.d0, 2.d0], reshape([0.d0, 0.d0, 0.d0, ug, 2.d0*[3.d0, 6.d0, 2.d0]/7.d0], [3, 3]), &
                             [1, 1, 1], 1, 4.d0, 2, 3, n_bonds, bond_entry, b16)
   call check_real("get_bond_descriptors: l_max = 3: bond 1", b16(:, 1), want16(:, 1))
   call check_real("get_bond_descriptors: l_max = 3: bond 2", b16(:, 2), want16(:, 2))
   call get_bond_descriptors([0.d0, 1.d0, 2.d0], reshape([0.d0, 0.d0, 0.d0, ug, 2.d0*[3.d0, 6.d0, 2.d0]/7.d0], [3, 3]), &
                             [1, 1, 1], 1, 4.d0, 2, 0, n_bonds, bond_entry, b4)
   call check_real("get_bond_descriptors: l_max = 0: bond 1", b4(:, 1), [ea(1)*eb(1), ea(1)*eb(2), ea(2)*eb(1), ea(2)*eb(2)])
   call check_real("get_bond_descriptors: l_max = 0: bond 2", b4(:, 2), [eb(1)*ea(1), eb(1)*ea(2), eb(2)*ea(1), eb(2)*ea(2)])

! get_bond_scalars: Bond scalars, two bonds, delta = 3, zeta = 3, kernels between 0 and 1.
! Sparse bonds Qb = (1,0), (0,1); centre kernels (0.5, 1); neighbour kernels
! (1, 0.5) for bond 1 and (0.8, 1) for bond 2; alphas (1, 2), (3, 4).
!   bond 1, b = (1, 0):     products (1*0.5*1, 0)         = (0.5, 0)
!                           cubed (0.125, 0) -> t = 9*0.125*(1, 2) = (1.125, 2.25)
!   bond 2, b = (0.6, 0.8): products (0.6*0.5*0.8, 0.8*1*1) = (0.24, 0.8)
!                           cubed (0.013824, 0.512)
!                           -> t = 9*(0.013824*(1, 2) + 0.512*(3, 4)) = (13.948416, 18.680832)
   bb2(:, 1) = [1.d0, 0.d0]
   bb2(:, 2) = [0.6d0, 0.8d0]
   Qb(:, 1) = [1.d0, 0.d0]
   Qb(:, 2) = [0.d0, 1.d0]
   kj2(:, 1) = [1.d0, 0.5d0]
   kj2(:, 2) = [0.8d0, 1.d0]
   call get_bond_scalars(bb2, [0.5d0, 1.d0], kj2, Qb, alphas, 3.d0, 3.d0, t2)
   call check_real("get_bond_scalars: generic: bond 1", t2(:, 1), [1.125d0, 2.25d0])
   call check_real("get_bond_scalars: generic: bond 2", t2(:, 2), [13.948416d0, 18.680832d0])

   write (*, *)
   if (n_failed == 0) then
      write (*, *) "All checks passed."
   else
      write (*, '(1X,I0,A)') n_failed, " check(s) failed."
!     Non-zero exit, so that a script or CI step running this sees the failure
      error stop 1
   end if

contains

   subroutine check_int(label, got, want)
      character(len=*), intent(in) :: label
      integer, intent(in) :: got, want
      if (got == want) then
         write (*, '(1X,A,2X,A)') "PASS", label
      else
         write (*, '(1X,A,2X,A,A,I0,A,I0)') "FAIL", label, ": got ", got, ", expected ", want
         n_failed = n_failed + 1
      end if
   end subroutine

   subroutine check_real(label, got, want)
      character(len=*), intent(in) :: label
      real(dp), intent(in) :: got(:), want(:)
      logical :: ok
!     all(... < tol), not maxval(...) < tol: maxval skips a NaN, while a
!     comparison with a NaN is false, so a NaN fails here
      ok = size(got) == size(want)
      if (ok) ok = all(dabs(got - want) < 1.d-12)
      if (ok) then
         write (*, '(1X,A,2X,A)') "PASS", label
      else
         write (*, '(1X,A,2X,A)') "FAIL", label
         if (size(got) /= size(want)) then
            write (*, '(9X,A,I0,A,I0)') "got ", size(got), " values, expected ", size(want)
         else
            write (*, '(9X,A,*(F10.6))') "got     ", got
            write (*, '(9X,A,*(F10.6))') "expected", want
         end if
         n_failed = n_failed + 1
      end if
   end subroutine

end program
