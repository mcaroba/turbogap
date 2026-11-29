! Checks of src/mbd_nl.f90, run by tests/mbd_nl/run.sh.
!
!   exact <file>  For a cluster that holds the whole molecule at full weight the centre energies add up to the exact
!                 MBD energy. Prints that sum for the molecule in <file> (n, then x y z alpha C6 R_vdw per atom, a.u.,
!                 beta, a), for run.sh to compare against an independent numpy evaluation.
!   hscan         Central differences of one cluster's energy against mbd_nl_cluster's gradients (positions, alpha,
!                 C6, R_vdw, weights), h halved five times.
!   system        Same for mbd_nl_energies_and_forces plus mbd_nl_tail on a periodic cell built here: forces,
!                 virial (homogeneous strain) and dE/da, dE/dc.
program mbdnlverify

   use kinds, only: dp
   use mbd_nl, only: mbd_nl_cluster, mbd_nl_energies_and_forces, mbd_nl_switch, mbd_nl_tail

   implicit none

   character(len=256) :: mode
   character(len=256) :: path
!  the periodic-cell test: cluster radius and switch, tail range and switch (A)
   real(dp), parameter :: rcut = 7.0_dp
   real(dp), parameter :: buffer = 1.5_dp
   real(dp), parameter :: rcut_2b = 11.0_dp
   real(dp), parameter :: buffer_2b = 2.0_dp
   real(dp), parameter :: bohr = 0.5291772105638411_dp
   real(dp), parameter :: hartree = 27.211386024367243_dp

   call get_command_argument(1, mode)
   select case (trim(mode))
   case ("exact")
      call get_command_argument(2, path)
      call check_exact(trim(path))
   case ("hscan")
      call check_cluster_hscan()
   case ("system")
      call check_system_hscan()
   case default
      write (*, *) "usage: mbdnlverify exact <file> | hscan | system"
      error stop 2
   end select

contains

   subroutine check_exact(path)
      character(len=*), intent(in) :: path
      real(dp), allocatable :: x(:, :)
      real(dp), allocatable :: alpha(:)
      real(dp), allocatable :: c6(:)
      real(dp), allocatable :: r_vdw(:)
      real(dp), allocatable :: w(:)
      real(dp), allocatable :: d3(:, :)
      real(dp), allocatable :: d1(:)
      integer, allocatable :: order(:)
      real(dp) :: beta
      real(dp) :: a_damp
      real(dp) :: e
      real(dp) :: total
      integer :: n
      integer :: i
      integer :: j
      integer :: info
      integer :: unit

      open (newunit=unit, file=path, status="old")
      read (unit, *) n
      allocate (x(3, n), alpha(n), c6(n), r_vdw(n), w(n), d3(3, n), d1(n), order(n))
      do i = 1, n
         read (unit, *) x(:, i), alpha(i), c6(i), r_vdw(i)
      end do
      read (unit, *) beta, a_damp
      close (unit)
      w = 1.0_dp
      total = 0.0_dp
      do i = 1, n
!        member 1 is the centre
         order(1) = i
         order(2:n) = pack([(j, j=1, n)], [(j /= i, j=1, n)])
         call mbd_nl_cluster(x(:, order), alpha(order), c6(order), r_vdw(order), w, beta, a_damp, .false., e, &
                             d3, d1, d1, d1, d1, info)
         if (info /= 0) error stop "exact: C not positive definite"
         total = total + e
      end do
      write (*, "(A,ES24.16)") "sum_of_centre_energies_Ha ", total
   end subroutine check_exact

   subroutine random_cluster(n, x, alpha, c6, r_vdw, w)
      integer, intent(in) :: n
      real(dp), intent(out) :: x(3, n)
      real(dp), intent(out) :: alpha(n)
      real(dp), intent(out) :: c6(n)
      real(dp), intent(out) :: r_vdw(n)
      real(dp), intent(out) :: w(n)
      real(dp) :: u(3)
      integer :: i
      integer :: j
      logical :: ok

!     points at least 4.5 bohr apart in a 12 bohr box, GST-like parameters
      i = 0
      do while (i < n)
         call random_number(u)
         u = 12.0_dp*u
         ok = .true.
         do j = 1, i
            if (sqrt(sum((x(:, j) - u)**2)) < 4.5_dp) ok = .false.
         end do
         if (ok) then
            i = i + 1
            x(:, i) = u
         end if
      end do
      x = x - spread(x(:, 1), 2, n)
      call random_number(alpha)
      alpha = 20.0_dp + 15.0_dp*alpha
      call random_number(c6)
      c6 = 150.0_dp + 150.0_dp*c6
      call random_number(r_vdw)
      r_vdw = 3.0_dp + 0.8_dp*r_vdw
      call random_number(w)
      w(1) = 1.0_dp
      w(2:) = 0.3_dp + 0.7_dp*w(2:)
   end subroutine random_cluster

   real(dp) function cluster_energy(x, alpha, c6, r_vdw, w)
      real(dp), intent(in) :: x(:, :)
      real(dp), intent(in) :: alpha(:)
      real(dp), intent(in) :: c6(:)
      real(dp), intent(in) :: r_vdw(:)
      real(dp), intent(in) :: w(:)
      real(dp) :: d3(3, size(alpha))
      real(dp) :: d1(size(alpha))
      integer :: info

      call mbd_nl_cluster(x, alpha, c6, r_vdw, w, 0.81_dp, 6.0_dp, .false., cluster_energy, d3, d1, d1, d1, d1, info)
      if (info /= 0) error stop "hscan: C not positive definite"
   end function cluster_energy

!  Worst |fd - analytic| over every component, for h, h/2, ..., and the ratio between successive ones, which should
!  settle near 4 before round-off takes over.
   subroutine report(label, err)
      character(len=*), intent(in) :: label
      real(dp), intent(in) :: err(:)
      integer :: k

      write (*, "(A)") label
      do k = 1, size(err)
         if (k == 1) then
            write (*, "(A,I1,A,ES10.3)") "  h/2^", k - 1, "  max_err ", err(k)
         else
            write (*, "(A,I1,A,ES10.3,A,F6.2)") "  h/2^", k - 1, "  max_err ", err(k), "  ratio ", err(k - 1)/err(k)
         end if
      end do
   end subroutine report

   subroutine check_cluster_hscan()
      integer, parameter :: n = 12
      integer, parameter :: n_h = 5
      real(dp), parameter :: h0 = 1.0e-2_dp
      real(dp) :: x(3, n)
      real(dp) :: alpha(n)
      real(dp) :: c6(n)
      real(dp) :: r_vdw(n)
      real(dp) :: w(n)
      real(dp) :: e
      real(dp) :: de_dx(3, n)
      real(dp) :: de_dalpha(n)
      real(dp) :: de_dc6(n)
      real(dp) :: de_dr(n)
      real(dp) :: de_dw(n)
      real(dp) :: xp(3, n)
      real(dp) :: vp(n)
      real(dp) :: err(n_h, 5)
      real(dp) :: h
      real(dp) :: fd
      integer :: info
      integer :: i
      integer :: p
      integer :: ih
      integer :: seed(64)

      seed = 7
      call random_seed(put=seed(1:size_seed()))
      call random_cluster(n, x, alpha, c6, r_vdw, w)
      call mbd_nl_cluster(x, alpha, c6, r_vdw, w, 0.81_dp, 6.0_dp, .true., e, de_dx, de_dalpha, de_dc6, de_dr, &
                          de_dw, info)
      if (info /= 0) error stop "hscan: C not positive definite"
      write (*, "(A,ES20.12)") "cluster energy (Ha) ", e
      err = 0.0_dp
      do ih = 1, n_h
         h = h0/2.0_dp**(ih - 1)
         do i = 1, n
            do p = 1, 3
               xp = x
               xp(p, i) = x(p, i) + h
               fd = cluster_energy(xp, alpha, c6, r_vdw, w)
               xp(p, i) = x(p, i) - h
               fd = (fd - cluster_energy(xp, alpha, c6, r_vdw, w))/(2.0_dp*h)
               err(ih, 1) = max(err(ih, 1), abs(fd - de_dx(p, i)))
            end do
            vp = alpha
            vp(i) = alpha(i)*(1.0_dp + h)
            fd = cluster_energy(x, vp, c6, r_vdw, w)
            vp(i) = alpha(i)*(1.0_dp - h)
            fd = (fd - cluster_energy(x, vp, c6, r_vdw, w))/(2.0_dp*h*alpha(i))
            err(ih, 2) = max(err(ih, 2), abs(fd - de_dalpha(i))*alpha(i))
            vp = c6
            vp(i) = c6(i)*(1.0_dp + h)
            fd = cluster_energy(x, alpha, vp, r_vdw, w)
            vp(i) = c6(i)*(1.0_dp - h)
            fd = (fd - cluster_energy(x, alpha, vp, r_vdw, w))/(2.0_dp*h*c6(i))
            err(ih, 3) = max(err(ih, 3), abs(fd - de_dc6(i))*c6(i))
            vp = r_vdw
            vp(i) = r_vdw(i)*(1.0_dp + h)
            fd = cluster_energy(x, alpha, c6, vp, w)
            vp(i) = r_vdw(i)*(1.0_dp - h)
            fd = (fd - cluster_energy(x, alpha, c6, vp, w))/(2.0_dp*h*r_vdw(i))
            err(ih, 4) = max(err(ih, 4), abs(fd - de_dr(i))*r_vdw(i))
            vp = w
            vp(i) = w(i)*(1.0_dp + h)
            fd = cluster_energy(x, alpha, c6, r_vdw, vp)
            vp(i) = w(i)*(1.0_dp - h)
            fd = (fd - cluster_energy(x, alpha, c6, r_vdw, vp))/(2.0_dp*h*w(i))
            err(ih, 5) = max(err(ih, 5), abs(fd - de_dw(i))*w(i))
         end do
      end do
      call report("positions (Ha/bohr)", err(:, 1))
      call report("alpha (relative step, error times alpha)", err(:, 2))
      call report("C6 (relative step, error times C6)", err(:, 3))
      call report("R_vdw (relative step, error times R_vdw)", err(:, 4))
      call report("weights (relative step, error times w)", err(:, 5))
   end subroutine check_cluster_hscan

   integer function size_seed()
      call random_seed(size=size_seed)
   end function size_seed

!  A small periodic cell, its neighbour list built here the way TurboGAP lays it out (centre first, then every image
!  within rcut, vectors from the centre), and the full energies and forces, against differences of the total energy.
   subroutine build_neighbours(pos, cell, rcut, n_neigh, nlist, species_of, nspec, rjs, xyz)
      real(dp), intent(in) :: pos(:, :)
      real(dp), intent(in) :: cell(3, 3)
      real(dp), intent(in) :: rcut
      integer, allocatable, intent(out) :: n_neigh(:)
      integer, allocatable, intent(out) :: nlist(:)
      integer, intent(in) :: species_of(:)
      integer, allocatable, intent(out) :: nspec(:)
      real(dp), allocatable, intent(out) :: rjs(:)
      real(dp), allocatable, intent(out) :: xyz(:, :)
      integer, parameter :: max_pairs = 200000
      integer :: tl(max_pairs)
      integer :: ts(max_pairs)
      real(dp) :: tr(max_pairs)
      real(dp) :: tx(3, max_pairs)
      real(dp) :: d(3)
      integer :: n
      integer :: i
      integer :: j
      integer :: a
      integer :: b
      integer :: c
      integer :: m
      integer :: nimg

      n = size(pos, 2)
      allocate (n_neigh(n))
      nimg = 3
      m = 0
      do i = 1, n
         m = m + 1
         tl(m) = i
         ts(m) = species_of(i)
         tr(m) = 0.0_dp
         tx(:, m) = 0.0_dp
         n_neigh(i) = 1
         do a = -nimg, nimg
            do b = -nimg, nimg
               do c = -nimg, nimg
                  do j = 1, n
                     d = pos(:, j) - pos(:, i) + a*cell(:, 1) + b*cell(:, 2) + c*cell(:, 3)
                     if (sqrt(sum(d**2)) < rcut .and. sqrt(sum(d**2)) > 1.0e-8_dp) then
                        m = m + 1
                        tl(m) = j
                        ts(m) = species_of(j)
                        tr(m) = sqrt(sum(d**2))
                        tx(:, m) = d
                        n_neigh(i) = n_neigh(i) + 1
                     end if
                  end do
               end do
            end do
         end do
      end do
      allocate (nlist(m), nspec(m), rjs(m), xyz(3, m))
      nlist = tl(1:m)
      nspec = ts(1:m)
      rjs = tr(1:m)
      xyz = tx(:, 1:m)
   end subroutine build_neighbours

   subroutine system_eval(pos, cell, species_of, a, c, do_forces, energy, forces, virial, de_da, de_dc)
      real(dp), intent(in) :: pos(:, :)
      real(dp), intent(in) :: cell(3, 3)
      integer, intent(in) :: species_of(:)
      real(dp), intent(in) :: a(:)
      real(dp), intent(in) :: c(:)
      logical, intent(in) :: do_forces
      real(dp), intent(out) :: energy
      real(dp), intent(out) :: forces(3, size(a))
      real(dp), intent(out) :: virial(3, 3)
      real(dp), intent(out) :: de_da(size(a))
      real(dp), intent(out) :: de_dc(size(a))
!     Ge, Sb, Te free-atom alpha_0 (A^3) and C6 (eV A^6), libMBD's TS table
      real(dp), parameter :: alpha_free(3) = [41.0_dp, 43.67197_dp, 37.65_dp]*bohr**3
      real(dp), parameter :: c6_free(3) = [354.0_dp, 459.322_dp, 396.0_dp]*hartree*bohr**6
      integer, allocatable :: n_neigh(:)
      integer, allocatable :: nlist(:)
      integer, allocatable :: nspec(:)
      real(dp), allocatable :: rjs(:)
      real(dp), allocatable :: xyz(:, :)
      real(dp) :: energies(size(a))
      integer :: info

      call build_neighbours(pos, cell, rcut_2b + 0.5_dp, n_neigh, nlist, species_of, nspec, rjs, xyz)
      energies = 0.0_dp
      forces = 0.0_dp
      virial = 0.0_dp
      de_da = 0.0_dp
      de_dc = 0.0_dp
      call mbd_nl_energies_and_forces(n_neigh, nlist, nspec, rjs, xyz, a, c, alpha_free, c6_free, rcut, buffer, &
                                      0.81_dp, 6.0_dp, do_forces, energies, forces, virial, de_da, de_dc, info)
      if (info /= 0) error stop "system: mbd_nl_energies_and_forces failed"
      call mbd_nl_tail(n_neigh, nlist, nspec, rjs, xyz, a, c, alpha_free, c6_free, rcut, buffer, rcut_2b, buffer_2b, &
                       0.81_dp, 6.0_dp, 1, do_forces, energies, forces, virial, de_da, de_dc)
      energy = sum(energies)
   end subroutine system_eval

   real(dp) function system_energy(pos, cell, species_of, a, c)
      real(dp), intent(in) :: pos(:, :)
      real(dp), intent(in) :: cell(3, 3)
      integer, intent(in) :: species_of(:)
      real(dp), intent(in) :: a(:)
      real(dp), intent(in) :: c(:)
      real(dp) :: forces(3, size(a))
      real(dp) :: virial(3, 3)
      real(dp) :: de_da(size(a))
      real(dp) :: de_dc(size(a))

      call system_eval(pos, cell, species_of, a, c, .false., system_energy, forces, virial, de_da, de_dc)
   end function system_energy

!  Strain eps applied to cell and positions: x -> (1 + eps) x.
   real(dp) function strained_energy(pos, cell, species_of, a, c, eps)
      real(dp), intent(in) :: pos(:, :)
      real(dp), intent(in) :: cell(3, 3)
      integer, intent(in) :: species_of(:)
      real(dp), intent(in) :: a(:)
      real(dp), intent(in) :: c(:)
      real(dp), intent(in) :: eps(3, 3)
      real(dp) :: m(3, 3)
      integer :: p

      m = eps
      do p = 1, 3
         m(p, p) = m(p, p) + 1.0_dp
      end do
      strained_energy = system_energy(matmul(m, pos), matmul(m, cell), species_of, a, c)
   end function strained_energy

   subroutine check_system_hscan()
      integer, parameter :: n = 6
      integer, parameter :: n_h = 5
      real(dp), parameter :: h0 = 4.0e-3_dp
      real(dp) :: cell(3, 3)
      real(dp) :: pos(3, n)
      real(dp) :: a(n)
      real(dp) :: c(n)
      real(dp) :: vp(n)
      real(dp) :: pp(3, n)
      real(dp) :: eps(3, 3)
      integer :: species_of(n)
      real(dp) :: energy
      real(dp) :: forces(3, n)
      real(dp) :: virial(3, 3)
      real(dp) :: de_da(n)
      real(dp) :: de_dc(n)
      real(dp) :: err(n_h, 4)
      real(dp) :: h
      real(dp) :: fd
      integer :: i
      integer :: p
      integer :: q
      integer :: ih

      cell = 0.0_dp
      cell(1, 1) = 6.1_dp
      cell(2, 2) = 6.3_dp
      cell(3, 3) = 6.0_dp
      cell(1, 2) = 0.4_dp
!     every pair kept off the switch edges
      pos(:, 1) = [0.1_dp, 0.2_dp, 0.0_dp]
      pos(:, 2) = [3.0_dp, 0.1_dp, 0.3_dp]
      pos(:, 3) = [0.2_dp, 3.1_dp, 0.1_dp]
      pos(:, 4) = [3.2_dp, 3.0_dp, 2.9_dp]
      pos(:, 5) = [2.93_dp, 0.27_dp, 3.08_dp]
      pos(:, 6) = [0.3_dp, 3.3_dp, 3.0_dp]
      species_of = [1, 2, 3, 3, 1, 3]
      a = [0.62_dp, 0.71_dp, 0.66_dp, 0.58_dp, 0.69_dp, 0.64_dp]
      c = [0.41_dp, 0.52_dp, 0.47_dp, 0.39_dp, 0.50_dp, 0.44_dp]

      call system_eval(pos, cell, species_of, a, c, .true., energy, forces, virial, de_da, de_dc)
      write (*, "(A,ES20.12)") "system energy (eV) ", energy
      err = 0.0_dp
      do ih = 1, n_h
         h = h0/2.0_dp**(ih - 1)
         do i = 1, n
            do p = 1, 3
               pp = pos
               pp(p, i) = pos(p, i) + h
               fd = system_energy(pp, cell, species_of, a, c)
               pp(p, i) = pos(p, i) - h
               fd = (fd - system_energy(pp, cell, species_of, a, c))/(2.0_dp*h)
               err(ih, 1) = max(err(ih, 1), abs(-fd - forces(p, i)))
            end do
            vp = a
            vp(i) = a(i) + h
            fd = system_energy(pos, cell, species_of, vp, c)
            vp(i) = a(i) - h
            fd = (fd - system_energy(pos, cell, species_of, vp, c))/(2.0_dp*h)
            err(ih, 2) = max(err(ih, 2), abs(fd - de_da(i)))
            vp = c
            vp(i) = c(i) + h
            fd = system_energy(pos, cell, species_of, a, vp)
            vp(i) = c(i) - h
            fd = (fd - system_energy(pos, cell, species_of, a, vp))/(2.0_dp*h)
            err(ih, 3) = max(err(ih, 3), abs(fd - de_dc(i)))
         end do
!        virial W = -dE/d(eps), symmetric strain
         do q = 1, 3
            do p = 1, q
               eps = 0.0_dp
               eps(p, q) = 0.5_dp*h
               eps(q, p) = eps(q, p) + 0.5_dp*h
               fd = strained_energy(pos, cell, species_of, a, c, eps)
               fd = (fd - strained_energy(pos, cell, species_of, a, c, -eps))/(2.0_dp*h)
               err(ih, 4) = max(err(ih, 4), abs(-fd - virial(p, q)))
            end do
         end do
      end do
      call report("forces (eV/A)", err(:, 1))
      call report("dE/da (eV)", err(:, 2))
      call report("dE/dc (eV)", err(:, 3))
      call report("virial (eV)", err(:, 4))
   end subroutine check_system_hscan

end program mbdnlverify
