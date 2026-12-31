! Dipole and polarisability readout for SOAP GAP models (forward pass only).
!
! The kernels of a tensor model: plain arrays in, plain arrays out, no MPI and
! no TurboGAP derived types (only the named constants of types.f90).
!
!   cosine_cutoff, radial_basis   cutoff function and radial basis of one pair
!   get_readout_geometry          the geometry v_i the site scalars multiply
!   get_site_scalars              SOAP kernel of one soap_turbo block
!   contract_readout              site scalars times geometry, into the tensor
!   legendre_polynomials          P_0 .. P_l at one point
!   get_bond_descriptors          bond descriptors of one atom
!   get_bond_geometry             the geometry the bond scalars multiply
!   get_soap_kernels              SOAP kernels of a list of atoms
!   get_bond_scalars              the two-ended kernel of one site_bond block
!
! get_readout_sizes is in tensor_io.f90. add_bond_blocks and get_tensor_soap,
! which loop over the model's blocks, are in turbogap_tensor.f90 and call the
! routines here. tests/tensor_readout/tensor_test.f90 checks each routine
! against hand-computed numbers.

module tensor_methods

   use kinds, only: dp
   use types, only: model_dipole, model_polarisability
   use soap_turbo_angular, only: get_plm_array
   use soap_turbo_functions, only: get_preflm

   implicit none

   private
   public :: cosine_cutoff, radial_basis, get_readout_geometry, get_site_scalars, contract_readout, &
             legendre_polynomials, get_bond_descriptors, get_bond_geometry, get_soap_kernels, get_bond_scalars

contains

!**************************************************************************
! Cutoff function: 1 at r = 0, falling smoothly to 0 at r = rcut.
!
!    Returns the SQUARED cosine, ((1 + cos(pi*r/rcut))/2)**2, which is what the
!    models are fitted with (cutoff_function = "cosine2"). All cutoff logic
!    lives here: callers use the value as returned and never square it again,
!    so another cutoff shape can be added later in this one place.
   function cosine_cutoff(r, rcut) result(fcut)

      implicit none

!   Input variables
      real(dp), intent(in) :: r, rcut
!   Output variables
      real(dp) :: fcut
!   Internal variables
      real(dp) :: pi

      pi = dacos(-1.d0)
      fcut = 0.5d0*(1.d0 + dcos((pi*r)/rcut))
      fcut = fcut**2

   end function
!**************************************************************************

!**************************************************************************
! Radial basis for ONE pair: warped Chebyshev polynomials times the cutoff.
!
!    radial(n) = T_{n-1}(x) * cosine_cutoff(r, rcut),   x = 2*(r/rcut - 1)**2 - 1
!    (cosine_cutoff is already the squared cosine)
!
!    Called per neighbour (not for all neighbours at once): nothing is stored,
!    and the caller slices the first C_x channels for the cross group.
   subroutine radial_basis(r, rcut, n_channels, radial)

      implicit none

!   Input variables
      real(dp), intent(in) :: r, rcut
      integer, intent(in) :: n_channels
!   Output variables
      real(dp), intent(out) :: radial(1:n_channels)
!   Internal variables
      integer :: n
      real(dp) :: x
      x = 2.d0*((r/rcut) - 1.d0)**2 - 1.d0
      radial(1) = 1.d0
      if (n_channels > 1) then
         radial(2) = x
      end if
      if (n_channels > 2) then
         do n = 3, n_channels
            radial(n) = 2.d0*x*radial(n - 1) - radial(n - 2)
         end do
      end if
      radial = radial*cosine_cutoff(r, rcut)

   end subroutine
!**************************************************************************

!**************************************************************************
! Readout geometry v_i for every atom this MPI rank owns.
!
!    The neighbour arrays are the slices TurboGAP passes to every pair routine
!    (compare get_2b_energy_and_forces in gap.f90). Inside this routine they all
!    start at index 1:
!      n_neigh(i)           entries of atom i in the pair arrays, INCLUDING itself
!      rjs(k)               distance of pair k; the first entry of each atom is
!                           the atom itself, with rjs = 0 -> skip it
!      xyz(1:3, k)          r_j - r_i, used as stored (no sign flip)
!      neighbor_species(k)  species index t' of the neighbour, 1..n_species
!    The list is longer than the readout cutoff: keep only rjs(k) < rcut.
!
!    model_type, rcut, n_channels (C), cross_channels (C_x): from tensor_readout.
!
!    v(1:D, 1:K, i) = [ bond basis | cross group ] of atom i. The site index is
!    last so that v(:, :, i) is one contiguous block. Column layout:
!      dipole          (n - 1)*T + t'                       n = 1 .. C
!      polarisability  (g - 1)*C*T + (n - 1)*T + t'         g = 1 isotropic, 2 traceless
!                      then 2*C*T + pair, for the pairs p <= q of the K1 = C_x*T
!                      cross vectors a_p = sum R_n(r) u over neighbours of species t'
   subroutine get_readout_geometry(n_neigh, rjs, xyz, neighbor_species, n_species, model_type, rcut, n_channels, &
                                   cross_channels, v)

      implicit none

!   Input variables
      real(dp), intent(in) :: rjs(:), xyz(:, :), rcut
      integer, intent(in) :: n_neigh(:), neighbor_species(:), n_species, model_type, n_channels, cross_channels
!   Output variables
      real(dp), intent(out) :: v(:, :, :)
!   Internal variables
      integer :: i, j, col, n, g, k, p, q, pair, n_cross
      real(dp) :: r_unit(1:3)
      real(dp) :: radial(1:n_channels)
      real(dp) :: geom(1:6, 1:2)
      real(dp) :: cross(1:3, cross_channels*n_species), a(1:3), b(1:3)
      real(dp) :: tr
!   The cross group reads the first C_x of radial's C entries; the reader
!   refuses C_x > C

      v = 0.d0
      n_cross = cross_channels*n_species
      select case (model_type)
      case (model_dipole)
         k = 0
         do i = 1, size(n_neigh)
            do j = 1, n_neigh(i)
               k = k + 1
               if (j == 1) cycle
               if (rjs(k) >= rcut) cycle
               r_unit = xyz(:, k)/rjs(k)
               call radial_basis(rjs(k), rcut, n_channels, radial)
               do n = 1, n_channels
                  col = (n - 1)*n_species + neighbor_species(k)
                  v(1:3, col, i) = v(1:3, col, i) + radial(n)*r_unit
               end do
            end do
         end do
      case (model_polarisability)
         k = 0
         do i = 1, size(n_neigh)
!           This atom's cross vectors, summed over its neighbours
            cross = 0.d0
            do j = 1, n_neigh(i)
               k = k + 1
               if (j == 1) cycle
               if (rjs(k) >= rcut) cycle
               r_unit = xyz(:, k)/rjs(k)
               geom(:, 1) = [1.d0, 1.d0, 1.d0, 0.d0, 0.d0, 0.d0]
               geom(:, 2) = [r_unit(1)**2 - 1.d0/3.d0, r_unit(2)**2 - 1.d0/3.d0, r_unit(3)**2 - 1.d0/3.d0, &
                             r_unit(1)*r_unit(2), r_unit(2)*r_unit(3), r_unit(1)*r_unit(3)]
               call radial_basis(rjs(k), rcut, n_channels, radial)
               do n = 1, cross_channels
                  col = (n - 1)*n_species + neighbor_species(k)
                  cross(1:3, col) = cross(1:3, col) + radial(n)*r_unit
               end do
               do g = 1, 2
                  do n = 1, n_channels
                     col = (g - 1)*n_species*n_channels + (n - 1)*n_species + neighbor_species(k)
                     v(1:6, col, i) = v(1:6, col, i) + radial(n)*geom(:, g)
                  end do
               end do
            end do
!           Each pair p <= q of complete cross vectors: the symmetric product
!           S = (a b^T + b a^T)/2 less a third of its trace, in Voigt order
            pair = 0
            do p = 1, n_cross
               do q = p, n_cross
                  pair = pair + 1
                  col = 2*n_channels*n_species + pair
                  a = cross(:, p)
                  b = cross(:, q)
                  tr = a(1)*b(1) + a(2)*b(2) + a(3)*b(3)
                  v(1:6, col, i) = [a(1)*b(1) - tr/3.d0, a(2)*b(2) - tr/3.d0, a(3)*b(3) - tr/3.d0, &
                                    0.5d0*(a(1)*b(2) + a(2)*b(1)), 0.5d0*(a(2)*b(3) + a(3)*b(2)), 0.5d0*(a(3)*b(1) + a(1)*b(3))]
               end do
            end do

         end do
      end select

   end subroutine
!**************************************************************************

!**************************************************************************
! Site scalars of one SOAP block:  s_i(k) = delta**2 * sum_m (q_i . Q_m)**zeta * alpha(k, m)
!
!      soap(1:n_soap, 1:n_sites)        one COLUMN per atom, unit-normalised
!      Qs(1:n_soap, 1:n_sparse)         sparse points, one column each
!      alphas(1:n_cols, 1:n_sparse)     one column per sparse point
!      site_scalars(1:n_sites, 1:n_cols)
!
!    Two matrix products with an element-wise power in between;
!    local_property_predict (local_properties.f90) is the one-column version.
!    n_sites can be 0 (a chunk with no atom of this species): dgemm must not be
!    called then.
   subroutine get_site_scalars(soap, Qs, alphas, delta, zeta, site_scalars)

      implicit none

!   Input variables
      real(dp), intent(in) :: soap(:, :), Qs(:, :), alphas(:, :), delta, zeta
!   Output variables
      real(dp), intent(out) :: site_scalars(:, :)
!   Internal variables
      integer :: n_sites, n_sparse, n_soap, n_cols
      real(dp), allocatable :: Kmat(:, :)

      site_scalars = 0.d0
      n_soap = size(soap, 1)
      n_sites = size(soap, 2)
      n_sparse = size(Qs, 2)
      n_cols = size(alphas, 1)
!   No atom of this block's species in the chunk: nothing to multiply
      if (n_sites == 0) return
      allocate (Kmat(1:n_sites, 1:n_sparse))
      call dgemm("t", "n", n_sites, n_sparse, n_soap, 1.d0, soap, n_soap, Qs, n_soap, 0.d0, Kmat, n_sites)
      Kmat = Kmat**nint(zeta)
      call dgemm("n", "t", n_sites, n_cols, n_sparse, delta**2, Kmat, n_sites, alphas, n_cols, 0.d0, site_scalars, n_sites)

   end subroutine
!**************************************************************************

!**************************************************************************
! Contraction:  tensor(x) = tensor(x) + sum_i sum_k site_scalars(i, k) * v(x, k, i)
!
!      site_scalars(1:n_sites, 1:n_cols)
!      v(1:D, 1:n_cols, 1:n_sites)       the SAME atoms, in the same order
!      tensor(1:D)                       ADDED to: it is the running total over
!                                        all blocks and chunks (hence inout)
   subroutine contract_readout(site_scalars, v, tensor)

      implicit none

!   Input variables
      real(dp), intent(in) :: site_scalars(:, :), v(:, :, :)
!   In/out variables
      real(dp), intent(inout) :: tensor(:)
!   Internal variables
      integer :: i

      do i = 1, size(site_scalars, 1)
         tensor = matmul(v(:, :, i), site_scalars(i, :)) + tensor
      end do

   end subroutine
!**************************************************************************

!**************************************************************************
! Legendre polynomials P_0 .. P_lmax at one point x (x = cos of an angle).
!
!      P_0 = 1,  P_1 = x,  (l + 1) P_{l+1} = (2l + 1) x P_l - l P_{l-1}
!
!    P is 1-based like every other array here, so the order is offset by one:
!    P(l + 1) holds P_l, and P has l_max + 1 elements (P(1) = P_0, P(2) = P_1).
   subroutine legendre_polynomials(x, l_max, P)

      implicit none

!   Input variables
      real(dp), intent(in) :: x
      integer, intent(in) :: l_max
!   Output variables
      real(dp), intent(out) :: P(1:l_max + 1)
!   Internal variables
      integer :: l

      P = 0.d0
      P(1) = 1.d0
      if (l_max > 0) then
         P(2) = x
      end if
      if (l_max > 1) then
         do l = 2, l_max
            P(l + 1) = ((2*l - 1)*x*P(l) - (l - 1)*P(l - 1))/l
         end do
      end if

   end subroutine
!**************************************************************************

!**************************************************************************
! Bond descriptors of ONE atom i: one unit vector per bond (i, j).
!
!    The arrays are this atom's slice of the neighbour list, as in
!    get_readout_geometry:
!    entry 1 is the atom itself (rjs = 0, skip it). A BOND is every other entry
!    with rjs(k) < rcut. rcut is the bond cutoff, not the readout's.
!
!    For bond j the descriptor describes the bond length and where the atom's
!    OTHER bonds k sit relative to it:
!
!      b(index, j) = R_a(r_ij) * sum_{k /= j} R_c(r_ik) * P_l(cos theta_jik)
!                                 (sum over bonds k whose neighbour is species t)
!
!      index = (a - 1)*C*T*(L + 1) + ((c - 1)*T + (t - 1))*(L + 1) + l + 1
!      a, c = 1 .. C     radial channels, C = n_channels (argument: the model's
!                        bond_channels, passed in by the caller)
!      t    = 1 .. T     species of neighbour k, T = n_species
!      l    = 0 .. L     Legendre order, L = l_max (argument: the model's
!                        bond_l_max)
!                        P_l is element l + 1 of legendre_polynomials' output
!
!    R is radial_basis at THIS rcut with C channels; cos theta_jik is the dot
!    product of the two unit bond vectors, clamped to [-1, 1].
!    Finally scale each column to unit length; a column of zeros (an atom with
!    a single bond) stays zero.
!
!    Output:
!      n_bonds                 number of bonds of this atom
!      bond_entry(1:n_bonds)   position k of each bond in the slice (2 .. n)
!      b(:, 1:n_bonds)         the descriptors, in the same order
!    Entries beyond n_bonds are not read by the caller.
!
!    HOW THE SUM OVER k IS DONE. Looping over k for every j costs n_bonds**2
!    steps. The spherical harmonic addition theorem, the factorisation SOAP's
!    power spectrum rests on (get_soap, soap_turbo.f90), splits the angle into
!    a part of j times a part of k:
!
!      P_l(u_j . u_k) = sum_{m=0..l} w_m (l-m)!/(l+m)! P_lm(z_j) P_lm(z_k) cos(m (phi_j - phi_k))
!                     = sum_{m=0..l} w_m (l-m)!/(l+m)! Re[ Y_lm(u_j) conjg(Y_lm(u_k)) ]
!
!    with Y_lm(u) = P_lm(z) e^{i m phi} (unnormalised; z, phi the polar
!    coordinates of u), w_0 = 1 and w_m = 2 for m > 0 (the m < 0 terms are the
!    complex conjugates of the m > 0 ones, as in soap_turbo). The P_lm are
!    soap_turbo's own (get_plm_array, soap_turbo_angular.f90), and
!    (l-m)!/(l+m)! = 4 pi/(2l+1) * preflm**2 with soap_turbo's get_preflm. So
!    the sum over k becomes, per channel c and species t, ONE set of
!    coefficients accumulated in one pass over the bonds,
!
!      C_lm = sum_k R_c(r_k) conjg(Y_lm(u_k))          (L+1)(L+2)/2 complex numbers
!
!    and then for bond j
!
!      A(l) = sum_m w_m (l-m)!/(l+m)! Re[ Y_lm(u_j) C_lm ]
!
!    This holds for any l_max.
!
!    C includes k = j, which the formula excludes. Bond j's own term is
!    R_c(r_j) * P_l(1) = R_c(r_j) for every l, so it is subtracted from the
!    slot of j's own species.
!
!    That subtraction is exact arithmetic on paper but not in the computer: it
!    leaves rounding noise of about 1e-16 times the size of C. When the other
!    bonds contribute much less than bond j itself (j is the atom's only bond,
!    or the others sit right at the cutoff), the noise is no longer small next
!    to the answer, and scaling to unit length would blow it up. For such a
!    bond, and only then, the sum over k is done directly, as the formula is
!    written. This is rare, so the cost stays linear in the number of bonds.
   subroutine get_bond_descriptors(rjs, xyz, neighbor_species, n_species, rcut, n_channels, l_max, n_bonds, bond_entry, b)

      implicit none

!   Input variables
      real(dp), intent(in) :: rjs(:), xyz(:, :), rcut
      integer, intent(in) :: neighbor_species(:), n_species, n_channels, l_max
!   Output variables
      integer, intent(out) :: n_bonds, bond_entry(:)
      real(dp), intent(out) :: b(:, :)
!   Internal variables
!   Per bond: radial basis, unit vector, species, harmonics. Sized for the
!   whole slice, so nothing is allocated here; only the first n_bonds are used.
!   The (l, m) index is soap_turbo's: k = 1 + l*(l+1)/2 + m, m = 0 .. l.
      real(dp) :: radial(1:n_channels, 1:size(rjs)), u(1:3, 1:size(rjs))
      integer :: species(1:size(rjs)), l_of(1:(l_max + 1)*(l_max + 2)/2), m_of(1:(l_max + 1)*(l_max + 2)/2)
      complex(dp) :: Y(1:(l_max + 1)*(l_max + 2)/2, 1:size(rjs)), coeff(1:(l_max + 1)*(l_max + 2)/2, 1:n_channels, 1:n_species)
      complex(dp) :: eim(0:l_max), e1
      real(dp) :: plm(1:(l_max + 1)*(l_max + 2)/2), preflm(1:(l_max + 1)*(l_max + 2)/2), wlm(1:(l_max + 1)*(l_max + 2)/2)
!   The sum over k for one bond j. Index order (l, t, c) is the order the
!   descriptor index runs in, so A is copied into b as it lies in memory.
      real(dp) :: A(1:l_max + 1, 1:n_species, 1:n_channels)
      real(dp) :: norm_a, norm_r, small_sum, x, phi, P(1:l_max + 1), pi
      integer :: j, k, jb, c, t, a_ch, idx, n_a, l, m, k_max

      k_max = (l_max + 1)*(l_max + 2)/2
      n_bonds = 0
      do j = 2, size(rjs)
         if (rjs(j) < rcut) then
            n_bonds = n_bonds + 1
            bond_entry(n_bonds) = j
         end if
      end do

!   w_m (l-m)!/(l+m)! for each (l, m), from soap_turbo's normalisation
      pi = dacos(-1.d0)
      call get_preflm(preflm, l_max)
      k = 0
      do l = 0, l_max
         do m = 0, l
            k = k + 1
            l_of(k) = l
            m_of(k) = m
            wlm(k) = 4.d0*pi/dble(2*l + 1)*preflm(k)**2
            if (m > 0) wlm(k) = 2.d0*wlm(k)
         end do
      end do

!   Pass 1, once per bond: radial basis, unit vector and harmonics, added to coeff (C above)
      coeff = (0.d0, 0.d0)
      do jb = 1, n_bonds
         j = bond_entry(jb)
         call radial_basis(rjs(j), rcut, n_channels, radial(:, jb))
         u(:, jb) = xyz(:, j)/rjs(j)
         species(jb) = neighbor_species(j)
!       Polar coordinates of u. On the z axis phi is undefined, but there
!       P_lm = 0 for every m > 0, so any value will do; atan2(0, 0) = 0.
         x = max(-1.d0, min(1.d0, u(3, jb)))
         phi = datan2(u(2, jb), u(1, jb))
         call get_plm_array(plm, l_max, x)
         e1 = cmplx(dcos(phi), dsin(phi), kind=dp)
         eim(0) = (1.d0, 0.d0)
         do m = 1, l_max
            eim(m) = eim(m - 1)*e1
         end do
         do k = 1, k_max
            Y(k, jb) = plm(k)*eim(m_of(k))
         end do
         t = species(jb)
         do c = 1, n_channels
            coeff(:, c, t) = coeff(:, c, t) + radial(c, jb)*conjg(Y(:, jb))
         end do
      end do
!   A result below this, after the subtraction in pass 2, has lost more than
!   three of its sixteen digits to rounding: it is then recomputed directly
      small_sum = 1.d-3*dsqrt(sum(abs(coeff(1, :, :))**2))

!   Pass 2, once per bond: each Legendre order from the coefficients
      n_a = size(A)
      do jb = 1, n_bonds
         do c = 1, n_channels
            do t = 1, n_species
               A(:, t, c) = 0.d0
               do k = 1, k_max
                  A(l_of(k) + 1, t, c) = A(l_of(k) + 1, t, c) + wlm(k)*real(Y(k, jb)*coeff(k, c, t), dp)
               end do
            end do
!           Take bond j itself out again: P_l(1) = 1 for every l
            A(:, species(jb), c) = A(:, species(jb), c) - radial(c, jb)
         end do
!       b = (radial of bond j) x A, scaled to unit length. The length of such a
!       product is the product of the two lengths.
         norm_a = dsqrt(sum(A**2))
         if (norm_a < small_sum) then
!           The rare case: the plain sum over the other bonds k
            A = 0.d0
            do k = 1, n_bonds
               if (k == jb) cycle
               x = max(-1.d0, min(1.d0, dot_product(u(:, jb), u(:, k))))
               call legendre_polynomials(x, l_max, P)
               do c = 1, n_channels
                  A(:, species(k), c) = A(:, species(k), c) + radial(c, k)*P
               end do
            end do
            norm_a = dsqrt(sum(A**2))
         end if
         norm_r = dsqrt(sum(radial(:, jb)**2))
         if (norm_a == 0.d0 .or. norm_r == 0.d0) then
!           No other bond: the descriptor stays zero
            b(:, jb) = 0.d0
         else
            idx = 0
            do a_ch = 1, n_channels
               b(idx + 1:idx + n_a, jb) = (radial(a_ch, jb)/(norm_r*norm_a))*reshape(A, [n_a])
               idx = idx + n_a
            end do
         end if
      end do

   end subroutine
!**************************************************************************

!**************************************************************************
! Geometry of ONE bond: what its scalars are multiplied by.
!
!    f = cosine_cutoff(r, rcut)        (already the squared cosine: smooth at
!                                       the long cutoff)
!
!    u = xyz / r, the UNIT bond vector, sign as stored. Unit vectors are used
!    everywhere in this module, so the bond models must be fitted with them too.
!
!    dipole          g(1:3, 1) = f * u
!    polarisability  g(1:6, 1) = f * (1, 1, 1, 0, 0, 0)
!                    g(1:6, 2) = f * (u u^T - I/3)    Voigt order
!                                                     xx yy zz xy yz zx as in get_readout_geometry
!
!    g(1:D, 1:K_b): K_b = 1 for a dipole, 2 for a polarisability.
   subroutine get_bond_geometry(r, xyz, rcut, model_type, g)

      implicit none

!   Input variables
      real(dp), intent(in) :: r, xyz(1:3), rcut
      integer, intent(in) :: model_type
!   Output variables
      real(dp), intent(out) :: g(:, :)
!   Internal variables
      real(dp) :: r_unit(1:3), cut

      g = 0.d0
      cut = cosine_cutoff(r, rcut)
      r_unit(:) = xyz/r
      select case (model_type)
      case (model_dipole)
         g(:, 1) = cut*r_unit(:)
      case (model_polarisability)
         g(:, 1) = cut*[1.d0, 1.d0, 1.d0, 0.d0, 0.d0, 0.d0]
         g(:, 2) = cut*[r_unit(1)**2 - 1.d0/3.d0, r_unit(2)**2 - 1.d0/3.d0, r_unit(3)**2 - 1.d0/3.d0, &
                        r_unit(1)*r_unit(2), r_unit(2)*r_unit(3), r_unit(1)*r_unit(3)]
      end select

   end subroutine
!**************************************************************************

!**************************************************************************
! SOAP kernels of a list of atoms against one set of sparse SOAP vectors.
!
!      kernel(m, a) = q_atoms(a) . Q_m
!
!      soap_store(1:n_soap, :)     SOAP vector of every atom, column = atom id
!      atoms(1:n_atoms)            the atom ids wanted
!      Q(1:n_soap, 1:n_sparse)     Qi or Qj of a site_bond block
!      kernel(1:n_sparse, 1:n_atoms)   allocated here; one COLUMN per atom, so
!                                  that kernel(:, a) is one contiguous block
!
!     One matrix product for all the atoms at once. This is what lets
!     add_bond_blocks compute every atom's dot products ONCE per frame, instead
!     of once for every bond the atom takes part in. n_atoms can be 0.
   subroutine get_soap_kernels(soap_store, atoms, Q, kernel)

      implicit none

!   Input variables
      real(dp), intent(in) :: soap_store(:, :), Q(:, :)
      integer, intent(in) :: atoms(:)
!   Output variables
      real(dp), allocatable, intent(out) :: kernel(:, :)
!   Internal variables
      integer :: n_soap, n_sparse, n_atoms, a
      real(dp), allocatable :: soap(:, :)

      n_soap = size(Q, 1)
      n_sparse = size(Q, 2)
      n_atoms = size(atoms)
      allocate (kernel(1:n_sparse, 1:n_atoms))
      if (n_atoms == 0 .or. n_sparse == 0) return
!   dgemm needs the wanted columns next to each other: copy them out once
      allocate (soap(1:n_soap, 1:n_atoms))
      do a = 1, n_atoms
         soap(:, a) = soap_store(:, atoms(a))
      end do
!   kernel = Q^T soap
      call dgemm("t", "n", n_sparse, n_atoms, n_soap, 1.d0, Q, n_soap, soap, n_soap, 0.d0, kernel, n_sparse)
      deallocate (soap)

   end subroutine
!**************************************************************************

!**************************************************************************
! Bond scalars of one site_bond block: the two-ended kernel.
!
!      t(k, j) = delta**2 * sum_m [ (b_j . Qb_m) * (q_i . Qi_m) * (q_j . Qj_m) ]**zeta * alphas(k, m)
!
!      b(1:n_bond, 1:n_bonds)          bond descriptors of the bonds in this block
!      kernel_i(1:n_sparse)            q_i . Qi_m of the centre atom (the same for
!                                      all bonds)
!      kernel_j(1:n_sparse, 1:n_bonds) q_j . Qj_m of each bond's neighbour atom
!      Qb(1:n_bond, 1:n_sparse)        bond part of each sparse bond m
!      alphas(1:K_b, 1:n_sparse)
!      t(1:K_b, 1:n_bonds)
!
!     The two SOAP dot products arrive READY-MADE (get_soap_kernels, called
!     once per frame by add_bond_blocks): they belong to atoms, not to bonds, so
!     computing them here would repeat the same numbers for every bond of an atom.
!
!     Three dot products MULTIPLIED, then the power: a sparse bond only counts
!     when the bond AND both end atoms resemble it. Like get_site_scalars, this is
!     matrix products with an element-wise step in between. n_bonds can be 0.
   subroutine get_bond_scalars(b, kernel_i, kernel_j, Qb, alphas, delta, zeta, t)

      implicit none

!   Input variables
      real(dp), intent(in) :: b(:, :), kernel_i(:), kernel_j(:, :), Qb(:, :), alphas(:, :), delta, zeta
!   Output variables
      real(dp), intent(out) :: t(:, :)
!   Internal variables
      integer :: n_bond, n_bonds, n_sparse, n_cols, j, power
      real(dp), allocatable :: Kmat(:, :)

      n_bond = size(b, 1)
      n_bonds = size(b, 2)
      n_sparse = size(Qb, 2)
      n_cols = size(alphas, 1)
!   dgemm must not be called with nothing to multiply (as in get_site_scalars)
      if (n_bonds == 0) return
!   Kmat(m, j) = b_j . Qb_m for all bonds and sparse bonds in one product,
!   Kmat = Qb^T b. One column per bond.
      allocate (Kmat(1:n_sparse, 1:n_bonds))
      call dgemm("t", "n", n_sparse, n_bonds, n_bond, 1.d0, Qb, n_bond, b, n_bond, 0.d0, Kmat, n_sparse)
!   Element-wise step: times the two SOAP kernels, then the power. The
!   exponent is converted to an integer once, not once per element.
      power = nint(zeta)
      do j = 1, n_bonds
         Kmat(:, j) = (Kmat(:, j)*kernel_i(:)*kernel_j(:, j))**power
      end do
!   t = delta**2 * alphas Kmat
      call dgemm("n", "n", n_cols, n_bonds, n_sparse, delta**2, alphas, n_cols, Kmat, n_sparse, 0.d0, t, n_cols)
      deallocate (Kmat)

   end subroutine
!**************************************************************************

end module
