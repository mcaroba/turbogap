! MBD-NL dispersion (Hermann and Tkatchenko, PRL 124, 146401 (2020)) in a local, central-atom form.
!
! MBD-NL is plain MBD (no screening step) with atomic parameters from the Vydrov-Van Voorhis polarizability
! functional. With a and c the ratios of the VV static polarizability and C6 of an atom to those of the free atom,
! libMBD (update_vdw_params_nl) sets
!
!    alpha = alpha_free a,   C6 = C6_free c,   R_vdw = 2.5 alpha_free^(1/7) a^(1/3)   (atomic units)
!    omega = 4 C6 / (3 alpha^2)
!
! and the energy is E = 1/2 Tr sqrt(C) - 3/2 sum_j omega_j for the 3N x 3N matrix
!
!    C_jj = omega_j^2,   C_jk = omega_j omega_k sqrt(alpha_j alpha_k) f_jk T_jk,
!    f_jk = 1 / (1 + exp(-a (r_jk / (beta (R_j + R_k)) - 1))),   T_jk = (r^2 delta - 3 r r^T) / r^5.
!
! Here the trace is split by atom, E = sum_i E_i, E_i = 1/2 sum_{a in i} [sqrt(C)]_aa - 3/2 omega_i, and E_i is taken
! from a cluster of the atoms within rcut of atom i. The couplings of member j carry a weight w_j(|r_ij|), one inside
! rcut - buffer and going smoothly to zero at rcut, so E_i is smooth in the positions:
!
!    C_jk = omega_j omega_k sqrt(alpha_j alpha_k) w_j w_k f_jk T_jk.
!
! For a cluster that holds the whole system at full weight the E_i add up to the exact MBD energy. What the clusters
! leave out is mostly the pairwise C6/r^6 tail, which mbd_nl_tail adds at second order: the pairs count with
! 1 - w(r)^2, as the cluster couplings with w^2, out to rcut_2b,
!
!    E_tail = -1/2 sum_i sum_j C6_ij f_ij^2 (1 - w_ij^2) s(r_ij) / r_ij^6,
!    C6_ij = 3/2 alpha_i alpha_j omega_i omega_j / (omega_i + omega_j),
!
! the exact second order of two coupled oscillators, with s the same cosine switch ending at rcut_2b. For amorphous
! Ge2Sb2Te5 with rcut_2b 20 A, rcut 7 A is 2.6 meV/atom below the exact periodic MBD energy, constant to 0.2 meV/atom
! across liquid, glass and densities 28.8-31.5 A^3/atom; forces agree to 2 meV/A and pressure to 2 MPa.
!
! Gradients. With C = V diag(lambda) V^T and s = sqrt(lambda), the derivative of E_i with respect to C is
!
!    G = 1/2 V Y V^T,   Y_pq = (u_p . u_q) / (s_p + s_q),   u_p = the three rows of V that belong to atom i,
!
! (the Daleckii-Krein formula for the square root), and every parameter and position enters through
! dE_i = sum G : dC - 3/2 d omega_i.
!
! Units: the cluster routine works in atomic units; mbd_nl_energies_and_forces takes Angstrom and eV, as the rest of
! TurboGAP, and converts.
!
! mbd_nl_energies_and_forces is three steps, public so that another solver can take some of the clusters:
! mbd_nl_gather (every cluster into flat arrays), mbd_nl_solve (mbd_nl_cluster on host threads, for all centres or
! a subset) and mbd_nl_scatter (into energies, forces, virial and dE/da, dE/dc, in list order). The GPU build hands
! a share of the clusters to src/gpu/gap_mbd_nl.cu and takes its results with mbd_nl_take.
module mbd_nl

   use kinds, only: dp

   implicit none

   private
   public :: mbd_nl_cluster
   public :: mbd_nl_switch
   public :: mbd_nl_energies_and_forces
   public :: mbd_nl_lp_forces
   public :: mbd_nl_tail
   public :: mbd_nl_gather
   public :: mbd_nl_solve
   public :: mbd_nl_scatter
   public :: mbd_nl_take

!  Every centre's cluster, flat: members m_first(i) + 1 .. m_first(i) + n_mem(i) are centre i's neighbours within
!  rcut, in list order, the centre first; slot_k is a member's entry in the neighbour list and site its atom. Atomic
!  units. A solver fills energy (Hartree) and the gradients, and sets info(i) = 1 for a C that is not positive definite.
   type, public :: mbd_nl_clusters_t
      integer :: n_centres = 0
      integer :: n_members = 0
      logical :: do_gradients = .false.
      integer, allocatable :: n_mem(:)
      integer, allocatable :: m_first(:)
      integer, allocatable :: info(:)
      integer, allocatable :: slot_k(:)
      integer, allocatable :: site(:)
      real(dp), allocatable :: xm(:, :)
      real(dp), allocatable :: alpha(:)
      real(dp), allocatable :: c6(:)
      real(dp), allocatable :: r_vdw(:)
      real(dp), allocatable :: w(:)
      real(dp), allocatable :: dw(:)
      real(dp), allocatable :: energy(:)
      real(dp), allocatable :: de_dx(:, :)
      real(dp), allocatable :: de_dalpha(:)
      real(dp), allocatable :: de_dc6(:)
      real(dp), allocatable :: de_dr(:)
      real(dp), allocatable :: de_dw(:)
   end type mbd_nl_clusters_t

   real(dp), parameter :: bohr = 0.5291772105638411_dp
   real(dp), parameter :: hartree = 27.211386024367243_dp
   real(dp), parameter :: pi = 3.141592653589793_dp

contains

!  Weight of a cluster member at distance r from the centre, and its derivative: 1 below rcut - buffer, a cosine
!  down to 0 at rcut.
   subroutine mbd_nl_switch(r, rcut, buffer, w, dw)
      real(dp), intent(in) :: r
      real(dp), intent(in) :: rcut
      real(dp), intent(in) :: buffer
      real(dp), intent(out) :: w
      real(dp), intent(out) :: dw
      real(dp) :: x

      if (r <= rcut - buffer) then
         w = 1.0_dp
         dw = 0.0_dp
      else if (r >= rcut) then
         w = 0.0_dp
         dw = 0.0_dp
      else
         x = (r - rcut + buffer)/buffer
         w = 0.5_dp*(1.0_dp + cos(pi*x))
         dw = -0.5_dp*pi/buffer*sin(pi*x)
      end if
   end subroutine mbd_nl_switch

!  Energy of the centre (member 1) of one cluster and, if asked, its derivatives with respect to the member
!  positions (at fixed weights), alpha, C6, R_vdw and the weights. Atomic units throughout. info = 1 when C is not
!  positive definite.
   subroutine mbd_nl_cluster(x, alpha, c6, r_vdw, w, beta, a_damp, do_gradients, energy, de_dx, de_dalpha, &
                             de_dc6, de_dr, de_dw, info)
      real(dp), intent(in) :: x(:, :)
      real(dp), intent(in) :: alpha(:)
      real(dp), intent(in) :: c6(:)
      real(dp), intent(in) :: r_vdw(:)
      real(dp), intent(in) :: w(:)
      real(dp), intent(in) :: beta
      real(dp), intent(in) :: a_damp
      logical, intent(in) :: do_gradients
      real(dp), intent(out) :: energy
      real(dp), intent(out) :: de_dx(:, :)
      real(dp), intent(out) :: de_dalpha(:)
      real(dp), intent(out) :: de_dc6(:)
      real(dp), intent(out) :: de_dr(:)
      real(dp), intent(out) :: de_dw(:)
      integer, intent(out) :: info
      real(dp), allocatable :: c(:, :)
      real(dp), allocatable :: g(:, :)
      real(dp), allocatable :: y(:, :)
      real(dp), allocatable :: lambda(:)
      real(dp), allocatable :: s(:)
      real(dp), allocatable :: omega(:)
      real(dp), allocatable :: de_domega(:)
      real(dp), allocatable :: work(:)
      integer, allocatable :: iwork(:)
      real(dp) :: t(3, 3)
      real(dp) :: dt(3, 3, 3)
      real(dp) :: rv(3)
      real(dp) :: r
      real(dp) :: f
      real(dp) :: m
      real(dp) :: mw
      real(dp) :: gt
      real(dp) :: gdt(3)
      real(dp) :: df_dr
      real(dp) :: df_ds
      real(dp) :: s_vdw
      real(dp) :: dpair(3)
      integer :: n
      integer :: n3
      integer :: j
      integer :: k
      integer :: p
      integer :: q
      integer :: lwork
      integer :: liwork
      integer :: jb
      integer :: kb

      n = size(alpha)
      n3 = 3*n
      allocate (c(n3, n3))
      allocate (lambda(n3))
      allocate (s(n3))
      allocate (omega(n))
      omega = 4.0_dp*c6/(3.0_dp*alpha**2)

      c = 0.0_dp
      do j = 1, n
         jb = 3*(j - 1)
         do p = 1, 3
            c(jb + p, jb + p) = omega(j)**2
         end do
         do k = j + 1, n
            kb = 3*(k - 1)
            call damped_dipole(x(:, j) - x(:, k), beta*(r_vdw(j) + r_vdw(k)), a_damp, rv, r, f, t)
            m = sqrt(alpha(j)*alpha(k))*omega(j)*omega(k)*w(j)*w(k)
            c(jb + 1:jb + 3, kb + 1:kb + 3) = m*f*t
            c(kb + 1:kb + 3, jb + 1:jb + 3) = m*f*t
         end do
      end do

      lwork = 1 + 6*n3 + 2*n3**2
      liwork = 3 + 5*n3
      allocate (work(lwork))
      allocate (iwork(liwork))
      call dsyevd("V", "U", n3, c, n3, lambda, work, lwork, iwork, liwork, info)
      if (info /= 0 .or. minval(lambda) <= 0.0_dp) then
         info = 1
         energy = 0.0_dp
         return
      end if
      s = sqrt(lambda)
!     c now holds the eigenvectors
      energy = 0.5_dp*sum((c(1, :)**2 + c(2, :)**2 + c(3, :)**2)*s) - 1.5_dp*omega(1)
      if (.not. do_gradients) return

      allocate (y(n3, n3))
      allocate (g(n3, n3))
      call dgemm("T", "N", n3, n3, 3, 1.0_dp, c, n3, c, n3, 0.0_dp, y, n3)
      do q = 1, n3
         do p = 1, n3
            y(p, q) = y(p, q)/(s(p) + s(q))
         end do
      end do
      call dgemm("N", "N", n3, n3, n3, 1.0_dp, c, n3, y, n3, 0.0_dp, g, n3)
      call dgemm("N", "T", n3, n3, n3, 0.5_dp, g, n3, c, n3, 0.0_dp, y, n3)
!     y now holds G = dE/dC

      allocate (de_domega(n))
      de_dx = 0.0_dp
      de_dalpha = 0.0_dp
      de_dr = 0.0_dp
      de_dw = 0.0_dp
      de_domega = 0.0_dp
      do j = 1, n
         jb = 3*(j - 1)
         de_domega(j) = 2.0_dp*omega(j)*(y(jb + 1, jb + 1) + y(jb + 2, jb + 2) + y(jb + 3, jb + 3))
      end do
      do j = 1, n
         jb = 3*(j - 1)
         do k = j + 1, n
            kb = 3*(k - 1)
            s_vdw = beta*(r_vdw(j) + r_vdw(k))
            call damped_dipole(x(:, j) - x(:, k), s_vdw, a_damp, rv, r, f, t)
            call dipole_derivative(rv, r, t, dt)
            gt = sum(y(jb + 1:jb + 3, kb + 1:kb + 3)*t)
            do p = 1, 3
               gdt(p) = sum(y(jb + 1:jb + 3, kb + 1:kb + 3)*dt(:, :, p))
            end do
            mw = sqrt(alpha(j)*alpha(k))*omega(j)*omega(k)
            m = mw*w(j)*w(k)
!           the (j,k) and (k,j) blocks: a factor 2 on every pair term
            df_dr = a_damp/s_vdw*f*(1.0_dp - f)
            df_ds = -a_damp*r/s_vdw**2*f*(1.0_dp - f)
            dpair = 2.0_dp*m*(f*gdt + gt*df_dr*rv/r)
            de_dx(:, j) = de_dx(:, j) + dpair
            de_dx(:, k) = de_dx(:, k) - dpair
            de_domega(j) = de_domega(j) + 2.0_dp*f*gt*m/omega(j)
            de_domega(k) = de_domega(k) + 2.0_dp*f*gt*m/omega(k)
            de_dalpha(j) = de_dalpha(j) + f*gt*m/alpha(j)
            de_dalpha(k) = de_dalpha(k) + f*gt*m/alpha(k)
            de_dw(j) = de_dw(j) + 2.0_dp*f*gt*mw*w(k)
            de_dw(k) = de_dw(k) + 2.0_dp*f*gt*mw*w(j)
            de_dr(j) = de_dr(j) + 2.0_dp*m*gt*df_ds*beta
            de_dr(k) = de_dr(k) + 2.0_dp*m*gt*df_ds*beta
         end do
      end do
      de_domega(1) = de_domega(1) - 1.5_dp
!     omega = 4 C6 / (3 alpha^2)
      de_dalpha = de_dalpha - 2.0_dp*de_domega*omega/alpha
      de_dc6 = de_domega*omega/c6
   end subroutine mbd_nl_cluster

!  Fermi-damped dipole tensor between two points r apart (vector rv, length r).
   subroutine damped_dipole(rv_in, s_vdw, a_damp, rv, r, f, t)
      real(dp), intent(in) :: rv_in(3)
      real(dp), intent(in) :: s_vdw
      real(dp), intent(in) :: a_damp
      real(dp), intent(out) :: rv(3)
      real(dp), intent(out) :: r
      real(dp), intent(out) :: f
      real(dp), intent(out) :: t(3, 3)
      integer :: p
      integer :: q

      rv = rv_in
      r = sqrt(sum(rv**2))
      f = 1.0_dp/(1.0_dp + exp(-a_damp*(r/s_vdw - 1.0_dp)))
      do q = 1, 3
         do p = 1, 3
            t(p, q) = -3.0_dp*rv(p)*rv(q)/r**5
         end do
         t(q, q) = t(q, q) + 1.0_dp/r**3
      end do
   end subroutine damped_dipole

!  dT_pq / dr_c of the bare dipole tensor.
   subroutine dipole_derivative(rv, r, t, dt)
      real(dp), intent(in) :: rv(3)
      real(dp), intent(in) :: r
      real(dp), intent(in) :: t(3, 3)
      real(dp), intent(out) :: dt(3, 3, 3)
      integer :: p
      integer :: q
      integer :: cc

      do cc = 1, 3
         do q = 1, 3
            do p = 1, 3
               dt(p, q, cc) = -5.0_dp*t(p, q)*rv(cc)/r**2
               if (p == q) dt(p, q, cc) = dt(p, q, cc) + 2.0_dp*rv(cc)/r**5
               if (p == cc) dt(p, q, cc) = dt(p, q, cc) - 3.0_dp*rv(q)/r**5
               if (q == cc) dt(p, q, cc) = dt(p, q, cc) - 3.0_dp*rv(p)/r**5
            end do
         end do
      end do
   end subroutine dipole_derivative

!  MBD-NL energies of the centres i of this slice of the neighbour list and, with do_forces, the forces and virial at
!  fixed a and c, and dE/da, dE/dc of every atom (to be summed over ranks and passed to mbd_nl_lp_forces).
!  Angstrom and eV. a and c are per site (1:n_sites0), alpha_free and c6_free per species (A^3, eV A^6).
!  info = 1 when a cluster's C is not positive definite, 2 when an a or c is not positive.
!  Centres run on OpenMP threads, each writing only its own energy and its own slots of the list; the slots are then
!  summed into atoms in list order, so the result does not depend on the thread count.
   subroutine mbd_nl_energies_and_forces(n_neigh, neighbors_list, neighbor_species, rjs, xyz, a, c, alpha_free, &
                                         c6_free, rcut, buffer, beta, a_damp, do_forces, energies, forces, virial, &
                                         de_da, de_dc, info)
      integer, intent(in) :: n_neigh(:)
      integer, intent(in) :: neighbors_list(:)
      integer, intent(in) :: neighbor_species(:)
      real(dp), intent(in) :: rjs(:)
      real(dp), intent(in) :: xyz(:, :)
      real(dp), intent(in) :: a(:)
      real(dp), intent(in) :: c(:)
      real(dp), intent(in) :: alpha_free(:)
      real(dp), intent(in) :: c6_free(:)
      real(dp), intent(in) :: rcut
      real(dp), intent(in) :: buffer
      real(dp), intent(in) :: beta
      real(dp), intent(in) :: a_damp
      logical, intent(in) :: do_forces
      real(dp), intent(inout) :: energies(:)
      real(dp), intent(inout) :: forces(:, :)
      real(dp), intent(inout) :: virial(3, 3)
      real(dp), intent(inout) :: de_da(:)
      real(dp), intent(inout) :: de_dc(:)
      integer, intent(out) :: info
      type(mbd_nl_clusters_t) :: cl

      call mbd_nl_gather(n_neigh, neighbors_list, neighbor_species, rjs, xyz, a, c, alpha_free, c6_free, rcut, buffer, &
                         do_forces, cl)
      call mbd_nl_solve(cl, beta, a_damp)
      call mbd_nl_scatter(cl, xyz, a, c, energies, forces, virial, de_da, de_dc, info)
   end subroutine mbd_nl_energies_and_forces

!  Every centre's cluster from its neighbours within rcut (the centre is the first), flattened into cl in list order,
!  with the outputs zeroed. info(i) = 2 when an a or c in centre i's cluster is not positive. Angstrom in, atomic units
!  in cl.
   subroutine mbd_nl_gather(n_neigh, neighbors_list, neighbor_species, rjs, xyz, a, c, alpha_free, c6_free, rcut, &
                            buffer, do_gradients, cl)
      integer, intent(in) :: n_neigh(:)
      integer, intent(in) :: neighbors_list(:)
      integer, intent(in) :: neighbor_species(:)
      real(dp), intent(in) :: rjs(:)
      real(dp), intent(in) :: xyz(:, :)
      real(dp), intent(in) :: a(:)
      real(dp), intent(in) :: c(:)
      real(dp), intent(in) :: alpha_free(:)
      real(dp), intent(in) :: c6_free(:)
      real(dp), intent(in) :: rcut
      real(dp), intent(in) :: buffer
      logical, intent(in) :: do_gradients
      type(mbd_nl_clusters_t), intent(out) :: cl
      integer, allocatable :: k_first(:)
      real(dp) :: alpha_free_au(size(alpha_free))
      real(dp) :: c6_free_au(size(c6_free))
      integer :: n_sites
      integer :: n_sites0
      integer :: n_slots
      integer :: i
      integer :: k
      integer :: m
      integer :: j2
      integer :: sp

      n_sites = size(n_neigh)
      n_sites0 = size(a)
      alpha_free_au = alpha_free/bohr**3
      c6_free_au = c6_free/(hartree*bohr**6)
      cl%n_centres = n_sites
      cl%do_gradients = do_gradients
      allocate (k_first(n_sites))
      allocate (cl%n_mem(n_sites))
      allocate (cl%m_first(n_sites))
      allocate (cl%info(n_sites))
      allocate (cl%energy(n_sites))
      n_slots = 0
      do i = 1, n_sites
         k_first(i) = n_slots
         n_slots = n_slots + n_neigh(i)
      end do
      !$omp parallel do default(shared) private(i, k)
      do i = 1, n_sites
         cl%n_mem(i) = 0
         do k = k_first(i) + 1, k_first(i) + n_neigh(i)
            if (rjs(k) < rcut) cl%n_mem(i) = cl%n_mem(i) + 1
         end do
      end do
      !$omp end parallel do
      cl%n_members = 0
      do i = 1, n_sites
         cl%m_first(i) = cl%n_members
         cl%n_members = cl%n_members + cl%n_mem(i)
      end do
      allocate (cl%slot_k(cl%n_members))
      allocate (cl%site(cl%n_members))
      allocate (cl%xm(3, cl%n_members))
      allocate (cl%alpha(cl%n_members))
      allocate (cl%c6(cl%n_members))
      allocate (cl%r_vdw(cl%n_members))
      allocate (cl%w(cl%n_members))
      allocate (cl%dw(cl%n_members))
      allocate (cl%de_dx(3, cl%n_members))
      allocate (cl%de_dalpha(cl%n_members))
      allocate (cl%de_dc6(cl%n_members))
      allocate (cl%de_dr(cl%n_members))
      allocate (cl%de_dw(cl%n_members))

      !$omp parallel do default(shared) private(i, k, m, j2, sp)
      do i = 1, n_sites
         cl%info(i) = 0
         cl%energy(i) = 0.0_dp
         m = cl%m_first(i)
         do k = k_first(i) + 1, k_first(i) + n_neigh(i)
            if (rjs(k) >= rcut) cycle
            m = m + 1
            j2 = modulo(neighbors_list(k) - 1, n_sites0) + 1
            sp = neighbor_species(k)
            cl%slot_k(m) = k
            cl%site(m) = j2
            cl%xm(:, m) = xyz(:, k)/bohr
            if (a(j2) <= 0.0_dp .or. c(j2) <= 0.0_dp) then
               cl%info(i) = 2
               cl%alpha(m) = 0.0_dp
               cl%c6(m) = 0.0_dp
               cl%r_vdw(m) = 0.0_dp
            else
               cl%alpha(m) = alpha_free_au(sp)*a(j2)
               cl%c6(m) = c6_free_au(sp)*c(j2)
               cl%r_vdw(m) = 2.5_dp*alpha_free_au(sp)**(1.0_dp/7.0_dp)*a(j2)**(1.0_dp/3.0_dp)
            end if
            call mbd_nl_switch(rjs(k)/bohr, rcut/bohr, buffer/bohr, cl%w(m), cl%dw(m))
         end do
      end do
      !$omp end parallel do
   end subroutine mbd_nl_gather

!  Solves the clusters of cl on host threads: every centre, or only those with todo(i). Skips centres whose info is
!  already set.
   subroutine mbd_nl_solve(cl, beta, a_damp, todo)
      type(mbd_nl_clusters_t), intent(inout) :: cl
      real(dp), intent(in) :: beta
      real(dp), intent(in) :: a_damp
      logical, intent(in), optional :: todo(:)
      integer :: i
      integer :: m0
      integer :: m1

      !$omp parallel do default(shared) schedule(dynamic, 1) private(i, m0, m1)
      do i = 1, cl%n_centres
         if (cl%info(i) /= 0) cycle
         if (present(todo)) then
            if (.not. todo(i)) cycle
         end if
         m0 = cl%m_first(i) + 1
         m1 = cl%m_first(i) + cl%n_mem(i)
         call mbd_nl_cluster(cl%xm(:, m0:m1), cl%alpha(m0:m1), cl%c6(m0:m1), cl%r_vdw(m0:m1), cl%w(m0:m1), beta, &
                             a_damp, cl%do_gradients, cl%energy(i), cl%de_dx(:, m0:m1), cl%de_dalpha(m0:m1), &
                             cl%de_dc6(m0:m1), cl%de_dr(m0:m1), cl%de_dw(m0:m1), cl%info(i))
      end do
      !$omp end parallel do
   end subroutine mbd_nl_solve

!  Takes another solver's results (full length, in cl's layout) for the centres with taken(i).
   subroutine mbd_nl_take(cl, taken, energy, info, de_dx, de_dalpha, de_dc6, de_dr, de_dw)
      type(mbd_nl_clusters_t), intent(inout) :: cl
      logical, intent(in) :: taken(:)
      real(dp), intent(in) :: energy(:)
      integer, intent(in) :: info(:)
      real(dp), intent(in) :: de_dx(:, :)
      real(dp), intent(in) :: de_dalpha(:)
      real(dp), intent(in) :: de_dc6(:)
      real(dp), intent(in) :: de_dr(:)
      real(dp), intent(in) :: de_dw(:)
      integer :: i
      integer :: m0
      integer :: m1

      !$omp parallel do default(shared) private(i, m0, m1)
      do i = 1, cl%n_centres
         if (.not. taken(i)) cycle
         cl%energy(i) = energy(i)
         cl%info(i) = info(i)
         if (.not. cl%do_gradients) cycle
         m0 = cl%m_first(i) + 1
         m1 = cl%m_first(i) + cl%n_mem(i)
         cl%de_dx(:, m0:m1) = de_dx(:, m0:m1)
         cl%de_dalpha(m0:m1) = de_dalpha(m0:m1)
         cl%de_dc6(m0:m1) = de_dc6(m0:m1)
         cl%de_dr(m0:m1) = de_dr(m0:m1)
         cl%de_dw(m0:m1) = de_dw(m0:m1)
      end do
      !$omp end parallel do
   end subroutine mbd_nl_take

!  The solved clusters into energies (eV) and, if cl was gathered with gradients, forces and virial at fixed a and c
!  (eV/A, eV) and dE/da, dE/dc (eV). Each member's terms go to a slot (threads over centres) and the slots are summed
!  into atoms in list order. info is the largest of the centres'.
   subroutine mbd_nl_scatter(cl, xyz, a, c, energies, forces, virial, de_da, de_dc, info)
      type(mbd_nl_clusters_t), intent(inout) :: cl
      real(dp), intent(in) :: xyz(:, :)
      real(dp), intent(in) :: a(:)
      real(dp), intent(in) :: c(:)
      real(dp), intent(inout) :: energies(:)
      real(dp), intent(inout) :: forces(:, :)
      real(dp), intent(inout) :: virial(3, 3)
      real(dp), intent(inout) :: de_da(:)
      real(dp), intent(inout) :: de_dc(:)
      integer, intent(out) :: info
      real(dp), allocatable :: g_slot(:, :)
      real(dp), allocatable :: da_slot(:)
      real(dp), allocatable :: dc_slot(:)
      real(dp) :: g(3)
      real(dp) :: wsum(3)
      integer :: i
      integer :: j
      integer :: j2
      integer :: k
      integer :: m
      integer :: m0
      integer :: p
      integer :: q

      info = 0
      if (cl%n_centres > 0) info = maxval(cl%info)
      if (info /= 0) return
      do i = 1, cl%n_centres
         energies(i) = energies(i) + cl%energy(i)*hartree
      end do
      if (.not. cl%do_gradients) return

      allocate (g_slot(3, cl%n_members))
      allocate (da_slot(cl%n_members))
      allocate (dc_slot(cl%n_members))
      !$omp parallel do default(shared) private(i, j, j2, m, m0, g, wsum)
      do i = 1, cl%n_centres
         m0 = cl%m_first(i)
!        the weights move with |x_j - x_centre|
         wsum = 0.0_dp
         do j = 2, cl%n_mem(i)
            m = m0 + j
            g = cl%de_dw(m)*cl%dw(m)*cl%xm(:, m)/sqrt(sum(cl%xm(:, m)**2))
            cl%de_dx(:, m) = cl%de_dx(:, m) + g
            wsum = wsum + g
         end do
         cl%de_dx(:, m0 + 1) = cl%de_dx(:, m0 + 1) - wsum
         do j = 1, cl%n_mem(i)
            m = m0 + j
            j2 = cl%site(m)
            g_slot(:, m) = -cl%de_dx(:, m)*hartree/bohr
!           alpha = alpha_free a, R_vdw = 2.5 alpha_free^(1/7) a^(1/3), C6 = C6_free c
            da_slot(m) = hartree*(cl%de_dalpha(m)*cl%alpha(m) + cl%de_dr(m)*cl%r_vdw(m)/3.0_dp)/a(j2)
            dc_slot(m) = hartree*cl%de_dc6(m)*cl%c6(m)/c(j2)
         end do
      end do
      !$omp end parallel do

      do m = 1, cl%n_members
         k = cl%slot_k(m)
         j2 = cl%site(m)
         g = g_slot(:, m)
         forces(:, j2) = forces(:, j2) + g
         do q = 1, 3
            do p = 1, 3
               virial(p, q) = virial(p, q) + 0.5_dp*(g(p)*xyz(q, k) + g(q)*xyz(p, k))
            end do
         end do
         de_da(j2) = de_da(j2) + da_slot(m)
         de_dc(j2) = de_dc(j2) + dc_slot(m)
      end do
   end subroutine mbd_nl_scatter

!  Forces and virial from the dependence of a and c on the positions: F_l -= dE/da_i da_i/dr_l + dE/dc_i dc_i/dr_l
!  over the centres i of this slice and their neighbours l. de_da and de_dc are the totals over all clusters and
!  ranks; a_der and c_der the local-property derivatives on this slice's pairs.
   subroutine mbd_nl_lp_forces(n_neigh, neighbors_list, xyz, de_da, de_dc, a_der, c_der, i_beg, forces, virial)
      integer, intent(in) :: n_neigh(:)
      integer, intent(in) :: neighbors_list(:)
      real(dp), intent(in) :: xyz(:, :)
      real(dp), intent(in) :: de_da(:)
      real(dp), intent(in) :: de_dc(:)
      real(dp), intent(in) :: a_der(:, :)
      real(dp), intent(in) :: c_der(:, :)
      integer, intent(in) :: i_beg
      real(dp), intent(inout) :: forces(:, :)
      real(dp), intent(inout) :: virial(3, 3)
      integer, allocatable :: k_first(:)
      integer, allocatable :: n_live(:)
      integer, allocatable :: l_first(:)
      integer, allocatable :: live_k(:)
      real(dp), allocatable :: live_g(:, :)
      real(dp) :: g(3)
      integer :: n_sites
      integer :: n_sites0
      integer :: n_slots
      integer :: n_lives
      integer :: i
      integer :: i_site
      integer :: k
      integer :: l
      integer :: j2
      integer :: p
      integer :: q

      n_sites = size(n_neigh)
      n_sites0 = size(de_da)
      allocate (k_first(n_sites))
      allocate (n_live(n_sites))
      allocate (l_first(n_sites))
      n_slots = 0
      do i = 1, n_sites
         k_first(i) = n_slots
         n_slots = n_slots + n_neigh(i)
      end do
!     the derivatives vanish beyond the ratio models' cutoff, which is most of the vdW list: keep the rest, in order
      !$omp parallel do default(shared) private(i, k)
      do i = 1, n_sites
         n_live(i) = 0
         do k = k_first(i) + 1, k_first(i) + n_neigh(i)
            if (any(a_der(:, k) /= 0.0_dp) .or. any(c_der(:, k) /= 0.0_dp)) n_live(i) = n_live(i) + 1
         end do
      end do
      !$omp end parallel do
      n_lives = 0
      do i = 1, n_sites
         l_first(i) = n_lives
         n_lives = n_lives + n_live(i)
      end do
      allocate (live_k(n_lives))
      allocate (live_g(3, n_lives))
      !$omp parallel do default(shared) private(i, i_site, k, l)
      do i = 1, n_sites
         i_site = i_beg + i - 1
         l = l_first(i)
         do k = k_first(i) + 1, k_first(i) + n_neigh(i)
            if (any(a_der(:, k) /= 0.0_dp) .or. any(c_der(:, k) /= 0.0_dp)) then
               l = l + 1
               live_k(l) = k
               live_g(:, l) = -de_da(i_site)*a_der(:, k) - de_dc(i_site)*c_der(:, k)
            end if
         end do
      end do
      !$omp end parallel do

      do l = 1, n_lives
         k = live_k(l)
         j2 = modulo(neighbors_list(k) - 1, n_sites0) + 1
         g = live_g(:, l)
         forces(:, j2) = forces(:, j2) + g
         do q = 1, 3
            do p = 1, 3
               virial(p, q) = virial(p, q) + 0.5_dp*(g(p)*xyz(q, k) + g(q)*xyz(p, k))
            end do
         end do
      end do
   end subroutine mbd_nl_lp_forces

!  Second-order pair energy beyond the clusters (see the header), for the centres i of this slice, with forces, virial
!  and dE/da, dE/dc at fixed a and c added like mbd_nl_energies_and_forces. Each ordered pair carries half the pair
!  energy, so every pair is counted once over all centres. The list is full and the pair term symmetric in i and j,
!  so the pair (j, i) in j's list gives i what (i, j) gives j: each centre takes twice its own share of the force,
!  dE/da and dE/dc and writes nothing to its neighbours, and the centres run on threads. The virial is a sum over
!  ordered pairs already. Angstrom and eV.
   subroutine mbd_nl_tail(n_neigh, neighbors_list, neighbor_species, rjs, xyz, a, c, alpha_free, c6_free, rcut, &
                          buffer, rcut_2b, buffer_2b, beta, a_damp, i_beg, do_forces, energies, forces, virial, de_da, &
                          de_dc)
      integer, intent(in) :: n_neigh(:)
      integer, intent(in) :: neighbors_list(:)
      integer, intent(in) :: neighbor_species(:)
      real(dp), intent(in) :: rjs(:)
      real(dp), intent(in) :: xyz(:, :)
      real(dp), intent(in) :: a(:)
      real(dp), intent(in) :: c(:)
      real(dp), intent(in) :: alpha_free(:)
      real(dp), intent(in) :: c6_free(:)
      real(dp), intent(in) :: rcut
      real(dp), intent(in) :: buffer
      real(dp), intent(in) :: rcut_2b
      real(dp), intent(in) :: buffer_2b
      real(dp), intent(in) :: beta
      real(dp), intent(in) :: a_damp
      integer, intent(in) :: i_beg
      logical, intent(in) :: do_forces
      real(dp), intent(inout) :: energies(:)
      real(dp), intent(inout) :: forces(:, :)
      real(dp), intent(inout) :: virial(3, 3)
      real(dp), intent(inout) :: de_da(:)
      real(dp), intent(inout) :: de_dc(:)
      real(dp) :: alpha_free_au(size(alpha_free))
      real(dp) :: c6_free_au(size(c6_free))
      real(dp) :: alpha_i
      real(dp) :: alpha_j
      real(dp) :: omega_i
      real(dp) :: omega_j
      real(dp) :: r_i
      real(dp) :: r_j
      real(dp) :: c6ij
      real(dp) :: r
      real(dp) :: s_vdw
      real(dp) :: f
      real(dp) :: w
      real(dp) :: dw
      real(dp) :: s
      real(dp) :: ds
      real(dp) :: q
      real(dp) :: e
      real(dp) :: de_dr
      real(dp) :: de_dc6
      real(dp) :: de_ds
      real(dp) :: g(3)
      real(dp) :: e_sum
      real(dp) :: f_sum(3)
      real(dp) :: da_sum
      real(dp) :: dc_sum
      real(dp), allocatable :: vir_centre(:, :, :)
      integer, allocatable :: k_first(:)
      integer :: n_sites
      integer :: n_sites0
      integer :: n_slots
      integer :: i
      integer :: i_site
      integer :: k
      integer :: j2
      integer :: sp_i
      integer :: sp_j
      integer :: p
      integer :: p2

      n_sites = size(n_neigh)
      n_sites0 = size(a)
      alpha_free_au = alpha_free/bohr**3
      c6_free_au = c6_free/(hartree*bohr**6)
      allocate (k_first(n_sites))
      allocate (vir_centre(3, 3, n_sites))
      n_slots = 0
      do i = 1, n_sites
         k_first(i) = n_slots
         n_slots = n_slots + n_neigh(i)
      end do

      !$omp parallel do default(shared) schedule(dynamic, 16) &
      !$omp private(i, i_site, k, j2, sp_i, sp_j, p, p2, alpha_i, alpha_j, omega_i, omega_j, r_i, r_j, c6ij, r, s_vdw, &
      !$omp f, w, dw, s, ds, q, e, de_dr, de_dc6, de_ds, g, e_sum, f_sum, da_sum, dc_sum)
      do i = 1, n_sites
         i_site = i_beg + i - 1
         sp_i = neighbor_species(k_first(i) + 1)
         alpha_i = alpha_free_au(sp_i)*a(i_site)
         omega_i = 4.0_dp*c6_free_au(sp_i)*c(i_site)/(3.0_dp*alpha_i**2)
         r_i = 2.5_dp*alpha_free_au(sp_i)**(1.0_dp/7.0_dp)*a(i_site)**(1.0_dp/3.0_dp)
         e_sum = 0.0_dp
         f_sum = 0.0_dp
         da_sum = 0.0_dp
         dc_sum = 0.0_dp
         vir_centre(:, :, i) = 0.0_dp
         do k = k_first(i) + 1, k_first(i) + n_neigh(i)
            if (rjs(k) <= rcut - buffer .or. rjs(k) >= rcut_2b) cycle
            j2 = modulo(neighbors_list(k) - 1, n_sites0) + 1
            sp_j = neighbor_species(k)
            alpha_j = alpha_free_au(sp_j)*a(j2)
            omega_j = 4.0_dp*c6_free_au(sp_j)*c(j2)/(3.0_dp*alpha_j**2)
            r_j = 2.5_dp*alpha_free_au(sp_j)**(1.0_dp/7.0_dp)*a(j2)**(1.0_dp/3.0_dp)
            c6ij = 1.5_dp*alpha_i*alpha_j*omega_i*omega_j/(omega_i + omega_j)
            r = rjs(k)/bohr
            s_vdw = beta*(r_i + r_j)
            f = 1.0_dp/(1.0_dp + exp(-a_damp*(r/s_vdw - 1.0_dp)))
            call mbd_nl_switch(r, rcut/bohr, buffer/bohr, w, dw)
            call mbd_nl_switch(r, rcut_2b/bohr, buffer_2b/bohr, s, ds)
            q = f**2*(1.0_dp - w**2)*s/r**6
            e = -0.5_dp*c6ij*q
            e_sum = e_sum + e*hartree
            if (.not. do_forces) cycle
!           d/dr of f^2 (1 - w^2) s / r^6
            de_dr = -0.5_dp*c6ij*(2.0_dp*f*a_damp/s_vdw*f*(1.0_dp - f)*(1.0_dp - w**2)*s/r**6 &
                                  - f**2*2.0_dp*w*dw*s/r**6 + f**2*(1.0_dp - w**2)*ds/r**6 &
                                  - 6.0_dp*q/r)
            g = -de_dr*xyz(:, k)/rjs(k)*hartree/bohr
            f_sum = f_sum - 2.0_dp*g
            do p2 = 1, 3
               do p = 1, 3
                  vir_centre(p, p2, i) = vir_centre(p, p2, i) + 0.5_dp*(g(p)*xyz(p2, k) + g(p2)*xyz(p, k))
               end do
            end do
!           parameters: C6_ij through alpha and omega, f through R_vdw = 2.5 alpha_free^(1/7) a^(1/3)
            de_dc6 = -0.5_dp*q
            de_ds = -0.5_dp*c6ij*2.0_dp*f*(-a_damp*r/s_vdw**2*f*(1.0_dp - f))*(1.0_dp - w**2)*s/r**6*beta
            da_sum = da_sum + 2.0_dp*hartree*(de_dc6*c6ij*(1.0_dp - 2.0_dp*omega_j/(omega_i + omega_j)) &
                                              + de_ds*r_i/3.0_dp)/a(i_site)
            dc_sum = dc_sum + 2.0_dp*hartree*de_dc6*c6ij*omega_j/(omega_i + omega_j)/c(i_site)
         end do
         energies(i) = energies(i) + e_sum
         if (do_forces) then
            forces(:, i_site) = forces(:, i_site) + f_sum
            de_da(i_site) = de_da(i_site) + da_sum
            de_dc(i_site) = de_dc(i_site) + dc_sum
         end if
      end do
      !$omp end parallel do

      if (.not. do_forces) return
      do i = 1, n_sites
         virial = virial + vir_centre(:, :, i)
      end do
   end subroutine mbd_nl_tail

end module mbd_nl
