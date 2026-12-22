! gap_2b_sums against libm's exp and finite differences.
program gap_2b_sums_verify

   use kinds, only: dp
   use gap_2b_sums, only: tab2b, tab2b_get, gauss_sums_2b, gauss_sums_2b_tab

   implicit none

   integer, parameter :: N_SPARSE = 24
   integer, parameter :: N_R = 5001
   integer, parameter :: N_H = 6
   real(dp), parameter :: RCUT = 5.d0
   real(dp), parameter :: DELTA = 0.7d0
   real(dp), parameter :: SIGMA = 0.5d0
   real(dp), parameter :: NARROW_SIGMA = 1.d-3
   real(dp), parameter :: H_FIRST = 0.05d0
   real(dp), parameter :: EXACT_TOL = 1.d-14
!  The tables are checked at their midpoints only, against 1e-10.
   real(dp), parameter :: TABLE_TOL = 2.d-10
   real(dp) :: alphas(N_SPARSE)
   real(dp) :: cutoff(N_SPARSE)
   real(dp) :: Qs(N_SPARSE)
   real(dp) :: pref(N_SPARSE)
   real(dp) :: r(N_R)
   logical :: ok
   integer :: s
   integer :: l

   do s = 1, N_SPARSE
      Qs(s) = RCUT*(s - 0.5d0)/N_SPARSE
      alphas(s) = sin(1.7d0*s)
      cutoff(s) = 1.d0 - 0.01d0*s
   end do
   pref = DELTA**2*alphas*cutoff
   do l = 1, N_R
      r(l) = RCUT*(l - 1)/(N_R - 1)
   end do

   ok = .true.
   call check_exact(ok)
   call check_derivative(ok)
   call check_table(ok)
   call check_narrow(ok)
   if (.not. ok) then
      write (*, '(A)') "gap_2b_sums: FAIL"
      error stop 1
   end if
   write (*, '(A)') "gap_2b_sums: PASS"

contains

!  Relative to sum_s |pref(s)*g(s)|, so cancellation between signs is not counted as error.
   subroutine check_exact(ok)
      logical, intent(inout) :: ok
      real(dp) :: g(N_R)
      real(dp) :: h(N_R)
      real(dp) :: gt
      real(dp) :: ht
      real(dp) :: scale
      real(dp) :: e
      real(dp) :: worst
      integer :: l
      integer :: s

      call gauss_sums_2b(N_SPARSE, N_R, r, Qs, pref, 1.d0/SIGMA**2, g, h)
      worst = 0.d0
      do l = 1, N_R
         gt = 0.d0
         ht = 0.d0
         scale = 0.d0
         do s = 1, N_SPARSE
            e = pref(s)*exp(-0.5d0*(r(l) - Qs(s))**2/SIGMA**2)
            gt = gt + e
            ht = ht + e*(r(l) - Qs(s))
            scale = scale + abs(e)
         end do
         worst = max(worst, abs(g(l) - gt)/scale, abs(h(l) - ht)/(scale*RCUT))
      end do
      write (*, '(A,ES9.2)') "exact sums against libm exp, worst relative error: ", worst
      if (worst > EXACT_TOL) ok = .false.
   end subroutine check_exact

!  Central differences of G against -H/sigma**2: the error falls 4x per halving of h.
   subroutine check_derivative(ok)
      logical, intent(inout) :: ok
      real(dp) :: err(N_H)
      real(dp) :: rp(N_R)
      real(dp) :: rm(N_R)
      real(dp) :: g(N_R)
      real(dp) :: h(N_R)
      real(dp) :: gp(N_R)
      real(dp) :: gm(N_R)
      real(dp) :: unused(N_R)
      real(dp) :: hh
      real(dp) :: ratio
      integer :: k

      call gauss_sums_2b(N_SPARSE, N_R, r, Qs, pref, 1.d0/SIGMA**2, g, h)
      hh = H_FIRST
      do k = 1, N_H
         rp = r + hh
         rm = r - hh
         call gauss_sums_2b(N_SPARSE, N_R, rp, Qs, pref, 1.d0/SIGMA**2, gp, unused)
         call gauss_sums_2b(N_SPARSE, N_R, rm, Qs, pref, 1.d0/SIGMA**2, gm, unused)
         err(k) = maxval(abs((gp - gm)/(2.d0*hh) + h/SIGMA**2))
         hh = hh/2.d0
      end do
      do k = 2, N_H
         ratio = err(k - 1)/err(k)
         write (*, '(A,ES9.2,A,F6.2)') "dG/dr h-scan: error ", err(k), ", ratio ", ratio
         if (ratio < 3.5d0 .or. ratio > 4.5d0) ok = .false.
      end do
   end subroutine check_derivative

   subroutine check_table(ok)
      logical, intent(inout) :: ok
      real(dp) :: g(N_R)
      real(dp) :: h(N_R)
      real(dp) :: gi(N_R)
      real(dp) :: hi(N_R)
      real(dp) :: err_g
      real(dp) :: err_h
      integer :: it
      integer :: again
      integer :: other

      call tab2b_get(RCUT, DELTA, SIGMA, alphas, cutoff, Qs, it)
      if (.not. tab2b(it)%ok) then
         write (*, '(A)') "table: failed its own check"
         ok = .false.
         return
      end if
      call gauss_sums_2b(N_SPARSE, N_R, r, Qs, pref, 1.d0/SIGMA**2, g, h)
      call gauss_sums_2b_tab(N_R, r, tab2b(it)%n, tab2b(it)%inv_h, tab2b(it)%gh, gi, hi)
      err_g = maxval(abs(gi - g))/maxval(abs(g))
      err_h = maxval(abs(hi - h))/maxval(abs(h))
      write (*, '(A,I0,A,ES9.2,A,ES9.2)') "table of ", tab2b(it)%n, " steps, error relative to max: G ", err_g, &
         ", H ", err_h
      if (err_g > TABLE_TOL .or. err_h > TABLE_TOL) ok = .false.

      call tab2b_get(RCUT, DELTA, SIGMA, alphas, cutoff, Qs, again)
      call tab2b_get(RCUT, DELTA, 1.1d0*SIGMA, alphas, cutoff, Qs, other)
      write (*, '(A,3I3)') "table cache: first, same inputs, other sigma: ", it, again, other
      if (again /= it .or. other == it) ok = .false.
   end subroutine check_table

   subroutine check_narrow(ok)
      logical, intent(inout) :: ok
      integer :: it

      call tab2b_get(RCUT, DELTA, NARROW_SIGMA, alphas, cutoff, Qs, it)
      write (*, '(A,L1)') "sigma too narrow for the finest table, table used: ", tab2b(it)%ok
      if (tab2b(it)%ok) ok = .false.
   end subroutine check_narrow

end program gap_2b_sums_verify
