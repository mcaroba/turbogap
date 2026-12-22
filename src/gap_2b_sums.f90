! distance_2b sums at pair distance r, G = sum_s pref(s)*g(s) and H = sum_s pref(s)*g(s)*(r - Qs(s)),
! g(s) = exp(-(r - Qs(s))**2/(2*sigma**2)), pref = delta**2*alphas*cutoff: summed exactly
! (gauss_sums_2b) or interpolated from a checked table (gauss_sums_2b_tab).
module gap_2b_sums

   use kinds, only: dp, i64

   implicit none

   private
   public :: tab2b_t
   public :: tab2b
   public :: interpolation_tables_on
   public :: tab2b_get
   public :: gauss_sums_2b
   public :: gauss_sums_2b_tab

!  Set from interpolation_tables in turbogap_setup.
   logical, save :: interpolation_tables_on = .false.

!  Grid of the first table and of its finest refinement, the smallest step
!  (sigma/TAB_STEPS_PER_SIGMA), and the error allowed relative to max |G|, |H|.
   integer, parameter :: TAB_N_FIRST = 4096
   integer, parameter :: TAB_N_MAX = 65536
   real(dp), parameter :: TAB_STEPS_PER_SIGMA = 400.d0
   real(dp), parameter :: TAB_TOL = 1.d-10

!  gh(1, i) = G and gh(2, i) = H at r = (i - 3)/inv_h, i = 0..n + 6, so the six
!  nodes around any 0 <= r <= rcut are in the table. ok false: sum exactly.
   type :: tab2b_t
      logical :: ok
      integer :: n
      real(dp) :: rcut
      real(dp) :: delta
      real(dp) :: sigma
      real(dp) :: inv_h
      real(dp), allocatable :: alphas(:)
      real(dp), allocatable :: cutoff(:)
      real(dp), allocatable :: Qs(:)
      real(dp), allocatable :: gh(:, :)
   end type tab2b_t

!  One entry per distinct descriptor, only ever appended: an index stays valid.
   type(tab2b_t), allocatable, target, save :: tab2b(:)

contains

!  The index in tab2b of this descriptor's table, built on first use and
!  reused only for identical inputs. Not thread safe.
   subroutine tab2b_get(rcut, delta, sigma, alphas, cutoff, Qs, it)

      implicit none

      real(dp), intent(in) :: rcut
      real(dp), intent(in) :: delta
      real(dp), intent(in) :: sigma
      real(dp), intent(in) :: alphas(:)
      real(dp), intent(in) :: cutoff(:)
      real(dp), intent(in) :: Qs(:)
      integer, intent(out) :: it

      type(tab2b_t), allocatable :: grown(:)
      real(dp), allocatable :: pref(:)
      real(dp) :: inv_s2
      integer :: n_sparse

      if (allocated(tab2b)) then
         do it = 1, size(tab2b)
            if (same_descriptor(tab2b(it), rcut, delta, sigma, alphas, cutoff, Qs)) return
         end do
         allocate (grown(1:size(tab2b) + 1))
         grown(1:size(tab2b)) = tab2b
         call move_alloc(grown, tab2b)
      else
         allocate (tab2b(1:1))
      end if
      it = size(tab2b)
      tab2b(it)%rcut = rcut
      tab2b(it)%delta = delta
      tab2b(it)%sigma = sigma
      tab2b(it)%alphas = alphas
      tab2b(it)%cutoff = cutoff
      tab2b(it)%Qs = Qs

!     As get_2b_energy_and_forces forms them, so the nodes are its exact sums.
      n_sparse = size(alphas)
      allocate (pref(1:n_sparse))
      pref(1:n_sparse) = delta**2*alphas(1:n_sparse)*cutoff(1:n_sparse)
      inv_s2 = 1.d0/sigma**2
      call tab2b_build(tab2b(it), n_sparse, Qs, pref, inv_s2)

   end subroutine tab2b_get

   logical function same_descriptor(t, rcut, delta, sigma, alphas, cutoff, Qs)

      implicit none

      type(tab2b_t), intent(in) :: t
      real(dp), intent(in) :: rcut
      real(dp), intent(in) :: delta
      real(dp), intent(in) :: sigma
      real(dp), intent(in) :: alphas(:)
      real(dp), intent(in) :: cutoff(:)
      real(dp), intent(in) :: Qs(:)

      same_descriptor = .false.
      if (t%rcut /= rcut .or. t%delta /= delta .or. t%sigma /= sigma) return
      if (size(t%alphas) /= size(alphas) .or. size(t%cutoff) /= size(cutoff) .or. size(t%Qs) /= size(Qs)) return
      same_descriptor = all(t%alphas == alphas) .and. all(t%cutoff == cutoff) .and. all(t%Qs == Qs)

   end function same_descriptor

!  Refined until the interpolant, checked half way between nodes where it is
!  worst, is within TAB_TOL of the exact sums, or the grid is at its finest.
   subroutine tab2b_build(t, n_sparse, Qs, pref, inv_s2)

      implicit none

      integer, intent(in) :: n_sparse
      real(dp), intent(in) :: Qs(:)
      real(dp), intent(in) :: pref(:)
      real(dp), intent(in) :: inv_s2
      type(tab2b_t), intent(inout) :: t

      real(dp), allocatable :: x(:)
      real(dp), allocatable :: g(:)
      real(dp), allocatable :: h(:)
      real(dp), allocatable :: gi(:)
      real(dp), allocatable :: hi(:)
      real(dp) :: hstep
      real(dp) :: err_g
      real(dp) :: err_h
      integer :: n
      integer :: l

      n = TAB_N_FIRST
      do
         hstep = t%rcut/n
         allocate (x(0:n + 6), g(0:n + 6), h(0:n + 6))
         do l = 0, n + 6
            x(l) = (l - 3)*hstep
         end do
         call gauss_sums_2b(n_sparse, n + 7, x, Qs, pref, inv_s2, g, h)
         if (allocated(t%gh)) deallocate (t%gh)
         allocate (t%gh(1:2, 0:n + 6))
         t%gh(1, 0:n + 6) = g(0:n + 6)
         t%gh(2, 0:n + 6) = h(0:n + 6)
         t%n = n
         t%inv_h = 1.d0/hstep
         deallocate (x, g, h)

         allocate (x(1:n), g(1:n), h(1:n), gi(1:n), hi(1:n))
         do l = 1, n
            x(l) = (l - 0.5d0)*hstep
         end do
         call gauss_sums_2b(n_sparse, n, x, Qs, pref, inv_s2, g, h)
         call gauss_sums_2b_tab(n, x, n, t%inv_h, t%gh, gi, hi)
         err_g = maxval(abs(gi(1:n) - g(1:n)))
         err_h = maxval(abs(hi(1:n) - h(1:n)))
         t%ok = err_g <= TAB_TOL*maxval(abs(t%gh(1, 3:n + 3))) .and. &
                err_h <= TAB_TOL*maxval(abs(t%gh(2, 3:n + 3)))
         deallocate (x, g, h, gi, hi)
         if (t%ok .or. hstep <= t%sigma/TAB_STEPS_PER_SIGMA .or. n >= TAB_N_MAX) exit
         n = 2*n
      end do

   end subroutine tab2b_build

!  Lagrange interpolation through the six nodes around u = rb*inv_h = i0 + t,
!  table entries i0 + 1..i0 + 6; inside the table for 0 <= rb <= n/inv_h.
   pure subroutine gauss_sums_2b_tab(m, rb, n, inv_h, gh, gsum, hsum)

      implicit none

      integer, intent(in) :: m
      real(dp), intent(in) :: rb(m)
      integer, intent(in) :: n
      real(dp), intent(in) :: inv_h
      real(dp), intent(in) :: gh(1:2, 0:n + 6)
      real(dp), intent(out) :: gsum(m)
      real(dp), intent(out) :: hsum(m)

      real(dp) :: u
      real(dp) :: t
      real(dp) :: wm2
      real(dp) :: wm1
      real(dp) :: w0
      real(dp) :: w1
      real(dp) :: w2
      real(dp) :: w3
      integer :: i0
      integer :: b

      !$omp simd private(u, t, wm2, wm1, w0, w1, w2, w3, i0)
      do b = 1, m
         u = rb(b)*inv_h
         i0 = int(u)
         t = u - real(i0, dp)
         wm2 = -t*(t - 1.d0)*(t + 1.d0)*(t - 2.d0)*(t - 3.d0)/120.d0
         wm1 = t*(t - 1.d0)*(t + 2.d0)*(t - 2.d0)*(t - 3.d0)/24.d0
         w0 = -(t + 2.d0)*(t + 1.d0)*(t - 1.d0)*(t - 2.d0)*(t - 3.d0)/12.d0
         w1 = t*(t + 2.d0)*(t + 1.d0)*(t - 2.d0)*(t - 3.d0)/12.d0
         w2 = -t*(t + 2.d0)*(t + 1.d0)*(t - 1.d0)*(t - 3.d0)/24.d0
         w3 = t*(t + 2.d0)*(t + 1.d0)*(t - 1.d0)*(t - 2.d0)/120.d0
         gsum(b) = wm2*gh(1, i0 + 1) + wm1*gh(1, i0 + 2) + w0*gh(1, i0 + 3) + w1*gh(1, i0 + 4) + &
                   w2*gh(1, i0 + 5) + w3*gh(1, i0 + 6)
         hsum(b) = wm2*gh(2, i0 + 1) + wm1*gh(2, i0 + 2) + w0*gh(2, i0 + 3) + w1*gh(2, i0 + 4) + &
                   w2*gh(2, i0 + 5) + w3*gh(2, i0 + 6)
      end do

   end subroutine gauss_sums_2b_tab

!  G and H for m pairs over n sparse points. The pairs are the vector loop, so
!  each pair still sums in s order, and exp is written out so that it
!  vectorises: x = k*ln2 + rr, |rr| <= ln2/2, Taylor to degree 13 (6e-18 relative).
   pure subroutine gauss_sums_2b(n, m, rb, Qs, pref, inv_s2, gsum, hsum)

      implicit none

      integer, intent(in) :: n
      integer, intent(in) :: m
      real(dp), intent(in) :: rb(m)
      real(dp), intent(in) :: Qs(n)
      real(dp), intent(in) :: pref(n)
      real(dp), intent(in) :: inv_s2
      real(dp), intent(out) :: gsum(m)
      real(dp), intent(out) :: hsum(m)

      real(dp), parameter :: INVLN2 = 1.44269504088896338700d0
!     ln2 in two parts, so that k*LN2HI is exact.
      real(dp), parameter :: LN2HI = 6.93147180369123816490d-01
      real(dp), parameter :: LN2LO = 1.90821492927058770002d-10
!     Below this exp(x) is subnormal: 2**k stays a normal number.
      real(dp), parameter :: X_MIN = -708.d0
      real(dp), parameter :: c2 = 1.d0/2.d0
      real(dp), parameter :: c3 = c2/3.d0
      real(dp), parameter :: c4 = c3/4.d0
      real(dp), parameter :: c5 = c4/5.d0
      real(dp), parameter :: c6 = c5/6.d0
      real(dp), parameter :: c7 = c6/7.d0
      real(dp), parameter :: c8 = c7/8.d0
      real(dp), parameter :: c9 = c8/9.d0
      real(dp), parameter :: c10 = c9/10.d0
      real(dp), parameter :: c11 = c10/11.d0
      real(dp), parameter :: c12 = c11/12.d0
      real(dp), parameter :: c13 = c12/13.d0
      real(dp) :: qs_s
      real(dp) :: pr
      real(dp) :: d
      real(dp) :: x
      real(dp) :: kd
      real(dp) :: rr
      real(dp) :: p
      real(dp) :: g
      integer(i64) :: k
      integer :: s
      integer :: b

      gsum(1:m) = 0.d0
      hsum(1:m) = 0.d0
      do s = 1, n
         qs_s = Qs(s)
         pr = pref(s)
         !$omp simd private(d, x, kd, rr, p, k, g)
         do b = 1, m
            d = rb(b) - qs_s
            x = max(-0.5d0*inv_s2*d*d, X_MIN)
!           x <= 0: truncating x/ln2 - 1/2 rounds x/ln2 to the nearest integer.
            k = int(x*INVLN2 - 0.5d0, i64)
            kd = real(k, dp)
            rr = (x - kd*LN2HI) - kd*LN2LO
            p = c13
            p = c12 + rr*p
            p = c11 + rr*p
            p = c10 + rr*p
            p = c9 + rr*p
            p = c8 + rr*p
            p = c7 + rr*p
            p = c6 + rr*p
            p = c5 + rr*p
            p = c4 + rr*p
            p = c3 + rr*p
            p = c2 + rr*p
            p = 1.d0 + rr*p
            p = 1.d0 + rr*p
            g = pr*p*transfer(shiftl(k + 1023_i64, 52), 1.d0)
            gsum(b) = gsum(b) + g
            hsum(b) = hsum(b) + g*d
         end do
      end do

   end subroutine gauss_sums_2b

end module gap_2b_sums
