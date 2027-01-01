! Dipole and polarisability readout for SOAP GAP models (forward pass only).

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
! Squared cosine cutoff: ((1 + cos(pi*r/rcut))/2)**2.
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
! Radial basis of one pair: radial(n) = T_{n-1}(x) * cosine_cutoff(r, rcut),  x = 2*(r/rcut - 1)**2 - 1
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
! Readout geometry v_i of every local atom.
!    n_neigh(i): pair entries of atom i, the first being the atom itself
!    xyz(1:3, k): r_j - r_i
!    v(1:D, 1:K, i): columns are
!      dipole          (n - 1)*T + t'
!      polarisability  (g - 1)*C*T + (n - 1)*T + t', then 2*C*T + pair of cross vectors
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
!           Traceless symmetric product of each cross pair p <= q, Voigt order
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
!    soap(1:n_soap, 1:n_sites), Qs(1:n_soap, 1:n_sparse), alphas(1:n_cols, 1:n_sparse)
!    site_scalars(1:n_sites, 1:n_cols)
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
      if (n_sites == 0) return
      allocate (Kmat(1:n_sites, 1:n_sparse))
      call dgemm("t", "n", n_sites, n_sparse, n_soap, 1.d0, soap, n_soap, Qs, n_soap, 0.d0, Kmat, n_sites)
      Kmat = Kmat**nint(zeta)
      call dgemm("n", "t", n_sites, n_cols, n_sparse, delta**2, Kmat, n_sites, alphas, n_cols, 0.d0, site_scalars, n_sites)

   end subroutine
!**************************************************************************

!**************************************************************************
! Adds sum_i sum_k site_scalars(i, k) * v(:, k, i) to tensor.
!    v(1:D, 1:n_cols, 1:n_sites)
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
! Legendre polynomials P_0 .. P_lmax at x.
!    P(l + 1) holds P_l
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
! Bond descriptors of one atom, unit-normalised:
!    b(index, j) = R_a(r_ij) * sum_{k /= j, species t} R_c(r_ik) * P_l(cos theta_jik)
!    index = (a - 1)*C*T*(L + 1) + ((c - 1)*T + (t - 1))*(L + 1) + l + 1
!    bond_entry(1:n_bonds): position of each bond in the neighbour slice
   subroutine get_bond_descriptors(rjs, xyz, neighbor_species, n_species, rcut, n_channels, l_max, n_bonds, bond_entry, b)

      implicit none

!   Input variables
      real(dp), intent(in) :: rjs(:), xyz(:, :), rcut
      integer, intent(in) :: neighbor_species(:), n_species, n_channels, l_max
!   Output variables
      integer, intent(out) :: n_bonds, bond_entry(:)
      real(dp), intent(out) :: b(:, :)
!   Internal variables
      real(dp) :: radial(1:n_channels, 1:size(rjs)), u(1:3, 1:size(rjs))
      integer :: species(1:size(rjs)), l_of(1:(l_max + 1)*(l_max + 2)/2), m_of(1:(l_max + 1)*(l_max + 2)/2)
      complex(dp) :: Y(1:(l_max + 1)*(l_max + 2)/2, 1:size(rjs)), coeff(1:(l_max + 1)*(l_max + 2)/2, 1:n_channels, 1:n_species)
      complex(dp) :: eim(0:l_max), e1
      real(dp) :: plm(1:(l_max + 1)*(l_max + 2)/2), preflm(1:(l_max + 1)*(l_max + 2)/2), wlm(1:(l_max + 1)*(l_max + 2)/2)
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

!   Pass 1: harmonic coefficients summed over all bonds
      coeff = (0.d0, 0.d0)
      do jb = 1, n_bonds
         j = bond_entry(jb)
         call radial_basis(rjs(j), rcut, n_channels, radial(:, jb))
         u(:, jb) = xyz(:, j)/rjs(j)
         species(jb) = neighbor_species(j)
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
      small_sum = 1.d-3*dsqrt(sum(abs(coeff(1, :, :))**2))

!   Pass 2: per bond, Legendre sums from the coefficients
      n_a = size(A)
      do jb = 1, n_bonds
         do c = 1, n_channels
            do t = 1, n_species
               A(:, t, c) = 0.d0
               do k = 1, k_max
                  A(l_of(k) + 1, t, c) = A(l_of(k) + 1, t, c) + wlm(k)*real(Y(k, jb)*coeff(k, c, t), dp)
               end do
            end do
!           Remove bond j itself
            A(:, species(jb), c) = A(:, species(jb), c) - radial(c, jb)
         end do
         norm_a = dsqrt(sum(A**2))
         if (norm_a < small_sum) then
!           Direct sum over the other bonds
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
! Geometry of one bond, with f = cosine_cutoff(r, rcut) and u = xyz/r:
!    dipole          g(1:3, 1) = f * u
!    polarisability  g(1:6, 1) = f * (1, 1, 1, 0, 0, 0),  g(1:6, 2) = f * (u u^T - I/3) in Voigt order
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
! SOAP kernels of a list of atoms:  kernel(m, a) = q_atoms(a) . Q_m
!    soap_store(1:n_soap, :): column = atom id
!    kernel(1:n_sparse, 1:n_atoms)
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
      allocate (soap(1:n_soap, 1:n_atoms))
      do a = 1, n_atoms
         soap(:, a) = soap_store(:, atoms(a))
      end do
      call dgemm("t", "n", n_sparse, n_atoms, n_soap, 1.d0, Q, n_soap, soap, n_soap, 0.d0, kernel, n_sparse)
      deallocate (soap)

   end subroutine
!**************************************************************************

!**************************************************************************
! Bond scalars of one site_bond block:
!    t(k, j) = delta**2 * sum_m [ (b_j . Qb_m) * kernel_i(m) * kernel_j(m, j) ]**zeta * alphas(k, m)
!    b(1:n_bond, 1:n_bonds), Qb(1:n_bond, 1:n_sparse), kernel_j(1:n_sparse, 1:n_bonds)
!    t(1:K_b, 1:n_bonds)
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
      if (n_bonds == 0) return
      allocate (Kmat(1:n_sparse, 1:n_bonds))
      call dgemm("t", "n", n_sparse, n_bonds, n_bond, 1.d0, Qb, n_bond, b, n_bond, 0.d0, Kmat, n_sparse)
      power = nint(zeta)
      do j = 1, n_bonds
         Kmat(:, j) = (Kmat(:, j)*kernel_i(:)*kernel_j(:, j))**power
      end do
      call dgemm("n", "n", n_cols, n_bonds, n_sparse, delta**2, alphas, n_cols, Kmat, n_sparse, 0.d0, t, n_cols)
      deallocate (Kmat)

   end subroutine
!**************************************************************************

end module
