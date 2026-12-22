! HND XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX
! HND X
! HND X   TurboGAP
! HND X
! HND X   TurboGAP is copyright (c) 2019-2023, Miguel A. Caro and others
! HND X
! HND X   TurboGAP is published and distributed under the
! HND X      Academic Software License v1.0 (ASL)
! HND X
! HND X   This file, md.f90, is copyright (c) 2019-2023, Miguel A. Caro
! HND X
! HND X   TurboGAP is distributed in the hope that it will be useful for non-commercial
! HND X   academic research, but WITHOUT ANY WARRANTY; without even the implied
! HND X   warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
! HND X   ASL for more details.
! HND X
! HND X   You should have received a copy of the ASL along with this program
! HND X   (e.g. in a LICENSE.md file); if not, you can write to the original
! HND X   licensor, Miguel Caro (mcaroba@gmail.com). The ASL is also published at
! HND X   http://github.com/gabor1/ASL
! HND X
! HND X   When using this software, please cite the following reference:
! HND X
! HND X   Miguel A. Caro. Phys. Rev. B 100, 024112 (2019)
! HND X
! HND XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX

module md

   use kinds

   use neighbors

   use error, only: turbogap_abort

contains

!  Standard normal deviates by the polar Box-Muller transform, drawn from the
!  intrinsic generator so that they belong to the same stream random_seed
!  fixes. `bussi` carries a gasdev() of its own, but it runs off that module's
!  private ran1(), which random_seed does not reach -- using it here would make
!  a seeded run irreproducible.
   subroutine gaussian_deviates(g)

      implicit none

      real(dp), intent(out) :: g(:)
      real(dp) :: u(1:2)
      real(dp) :: r
      real(dp) :: f
      integer :: n
      integer :: i

      n = size(g)
      i = 1
      do while (i <= n)
         r = 2.d0
         do while (r >= 1.d0 .or. r == 0.d0)
            call random_number(u)
            u = 2.d0*u - 1.d0
            r = u(1)*u(1) + u(2)*u(2)
         end do
         f = dsqrt(-2.d0*dlog(r)/r)
         g(i) = u(1)*f
         if (i + 1 <= n) g(i + 1) = u(2)*f
         i = i + 2
      end do

   end subroutine gaussian_deviates

!  Fresh momenta at t_beg, by one of two draws.
!
!  "uniform" is the historical one: each component uniform on [0,1), the
!  centre-of-mass velocity removed, then everything scaled so that the kinetic
!  energy is exactly (3/2)(N-1)kT. It gets the mean right and the distribution
!  wrong -- the components are a shifted box, not a Gaussian, and fixing the
!  kinetic energy exactly is itself a constraint the canonical ensemble does
!  not have. It remains the default only so that existing trajectories
!  reproduce.
!
!  "maxwell" draws each component from N(0, kT/m_i) and removes the
!  centre-of-mass velocity, with **no rescaling**: the kinetic energy is
!  supposed to fluctuate. This is the draw hybrid Monte Carlo needs. With
!  mc_hamiltonian the momenta are part of the state the Metropolis test accepts
!  or rejects, and detailed balance holds only if they come from the
!  Maxwell-Boltzmann distribution the test assumes. Under "uniform" the walk
!  still runs and still moves, but what it samples is not the canonical
!  ensemble.
!
!  Removing the centre-of-mass velocity after a Maxwell-Boltzmann draw is
!  deliberate and does not spoil it: it projects out the three momentum degrees
!  of freedom that the dynamics conserves anyway, leaving the correct
!  distribution on the remaining 3N-3.
   subroutine randomize_velocities(velocities, n_sites, E_kinetic, masses, instant_temp, t_beg, &
                                   distribution)
      real(dp), allocatable, intent(inout) :: velocities(:, :)
      real(dp), allocatable, intent(inout) :: masses(:)
      integer, intent(in) :: n_sites
      real(dp), intent(in) :: t_beg
      real(dp), intent(inout) :: E_kinetic
      real(dp), intent(inout) :: instant_temp
      character(len=*), intent(in) :: distribution
      real(dp), parameter :: kB = 8.6173303d-5
      real(dp) :: g(1:3)
      integer :: i

      if (allocated(velocities)) then
         if (size(velocities, 2) /= n_sites) then
            deallocate (velocities)
            allocate (velocities(1:3, 1:n_sites))
         end if
      else
         allocate (velocities(1:3, 1:n_sites))
      end if

      velocities = 0.0d0

      if (n_sites < 2) then
!        One atom carries no momentum once the centre of mass is removed
         instant_temp = 0.0d0
         E_kinetic = 0.0d0
         velocities = 0.0d0
         return
      end if

      if (trim(distribution) == "maxwell") then
         do i = 1, n_sites
            call gaussian_deviates(g)
            velocities(1:3, i) = g(1:3)*dsqrt(kB*t_beg/masses(i))
         end do
         call remove_cm_vel(velocities(1:3, 1:n_sites), masses(1:n_sites))
      else
         call random_number(velocities)
         call remove_cm_vel(velocities(1:3, 1:n_sites), masses(1:n_sites))
         E_kinetic = 0.d0
         do i = 1, n_sites
            E_kinetic = E_kinetic + 0.5d0*masses(i)*dot_product(velocities(1:3, i), velocities(1:3, i))
         end do
         ! I assume the instant temperature has this factor of N-1 in the
         ! denominator, (perhaps its to do with the degree of freedom removed
         ! when accounting for removing the centre of mass velocity)
         instant_temp = 2.d0/3.d0/dfloat(n_sites - 1)/kB*E_kinetic
         velocities = velocities*dsqrt(t_beg/instant_temp)
      end if

!     Recompute, do not accumulate. Under "uniform" the draw before rescaling is
!     an absurdly hot configuration -- thousands of eV -- and adding the rescaled
!     energy to it left E_kinetic wrong by that much. With mc_hamiltonian that
!     number goes straight into the Metropolis test, so every "md" and
!     relaxation move was rejected.
      E_kinetic = 0.d0
      do i = 1, n_sites
         E_kinetic = E_kinetic + 0.5d0*masses(i)*dot_product(velocities(1:3, i), velocities(1:3, i))
      end do
      instant_temp = 2.d0/3.d0/dfloat(n_sites - 1)/kB*E_kinetic

   end subroutine randomize_velocities

! Verlet is two subroutines
!
! Regular Verlet
   subroutine verlet(x_in, x_in_prev, F, m, dt, x_out)

      implicit none

      real(dp), intent(in) :: x_in(1:3)
      real(dp), intent(in) :: x_in_prev(1:3)
      real(dp), intent(out) :: x_out(1:3)
      real(dp), intent(in) :: F(1:3)
      real(dp), intent(in) :: m
      real(dp), intent(in) :: dt

      x_out(1:3) = 2.d0*x_in(1:3) - x_in_prev(1:3) + F(1:3)/m*dt**2

   end subroutine
   subroutine regular_verlet(positions, positions_prev, velocities, forces, masses, dt, first_step, &
                             a_box, b_box, c_box)

      implicit none

      real(dp), intent(in) :: forces(:, :)
      real(dp), intent(in) :: masses(:)
      real(dp), intent(in) :: dt
      real(dp), intent(in) :: a_box(1:3)
      real(dp), intent(in) :: b_box(1:3)
      real(dp), intent(in) :: c_box(1:3)
      real(dp), intent(inout) :: positions(:, :)
      real(dp), intent(inout) :: positions_prev(:, :)
      real(dp), intent(inout) :: velocities(:, :)
      logical, intent(in) :: first_step
      integer :: natoms
      integer :: i
      integer :: i_shift(1:3)
      real(dp) :: pos(1:3)
      real(dp) :: d

      natoms = size(positions, 2)

      if (first_step) then
         do i = 1, natoms
            positions_prev(1:3, i) = positions(1:3, i)
            positions(1:3, i) = positions(1:3, i) + velocities(1:3, i)*dt + 0.5d0*forces(1:3, i)/masses(i)*dt**2
            velocities(1:3, i) = (positions(1:3, i) - positions_prev(1:3, i))/dt
         end do
      else
         do i = 1, natoms
!       Make sure that we preserve the minimum image convention for the positions:
            call get_distance(positions_prev(1:3, i), positions(1:3, i), a_box, b_box, c_box, &
                              [.true., .true., .true.], pos(1:3), d, i_shift(1:3))
            positions(1:3, i) = positions_prev(1:3, i) + pos(1:3)
            call verlet(positions(1:3, i), positions_prev(1:3, i), forces(1:3, i), masses(i), dt, pos(1:3))
            positions_prev(1:3, i) = positions(1:3, i)
            positions(1:3, i) = pos(1:3)
!       This gives the velocity at t+dt/2, positions and velocities are not sinchronous in this
!       implementation
            velocities(1:3, i) = (positions(1:3, i) - positions_prev(1:3, i))/dt
         end do
      end if

   end subroutine

   subroutine velocity_verlet(positions, positions_prev, velocities, &
                              forces, forces_prev, masses, dt, dt_prev, &
                              first_step, a_box, b_box, c_box, fix_atom)

      implicit none

      real(dp), intent(inout) :: positions(:, :)
      real(dp), intent(inout) :: positions_prev(:, :)
      real(dp), intent(inout) :: velocities(:, :)
      real(dp), intent(inout) :: forces_prev(:, :)
      real(dp), intent(inout) :: dt_prev
      real(dp), intent(in) :: forces(:, :)
      real(dp), intent(in) :: masses(:)
      real(dp), intent(in) :: dt
      real(dp), intent(in) :: a_box(1:3)
      real(dp), intent(in) :: b_box(1:3)
      real(dp), intent(in) :: c_box(1:3)
      logical, intent(in) :: first_step
      logical, intent(in) :: fix_atom(:, :)
      integer :: n_sites
      integer :: i
      integer :: j

      n_sites = size(masses)

!   After this whole routine, velocities and positions_prev are synchronous. positions
!   is dt ahead of velocities

!   velocities are given at t-dt (except for the first step, when they're given for t); compute for t
      if (.not. first_step) then
!        Each atom on its own: on every thread.
         !$omp parallel do default(shared) schedule(static) private(i, j)
         do i = 1, n_sites
!        velocities(1:3, i) = velocities(1:3, i) + 0.5d0 * (forces(1:3, i) + forces_prev(1:3, i))/masses(i) * dt
            do j = 1, 3
               if (.not. fix_atom(j, i)) then
                  velocities(j, i) = velocities(j, i) + 0.5d0*(forces(j, i) + forces_prev(j, i))/masses(i)*dt_prev        ! dt
               else
                  velocities(j, i) = 0.d0
               end if
            end do
         end do
         !$omp end parallel do
      end if
!   positions are given at t; compute for t+dt
      positions_prev = positions
      forces_prev = forces
      !$omp parallel do default(shared) schedule(static) private(i, j)
      do i = 1, n_sites
!     positions(1:3, i) = positions(1:3, i) + velocities(1:3, i)*dt + 0.5d0*forces(1:3, i)/masses(i)*dt**2
         do j = 1, 3
            if (.not. fix_atom(j, i)) then
               positions(j, i) = positions(j, i) + velocities(j, i)*dt + 0.5d0*forces(j, i)/masses(i)*dt**2
            end if
         end do
      end do
      !$omp end parallel do

      dt_prev = dt        !! minimum modification for variable time-step situations

   end subroutine

! Berendsen's velocity rescaling thermostat
   subroutine berendsen_thermostat(vel, T0, T, tau, dt)

      implicit none

      real(dp), intent(inout) :: vel(:, :)
      real(dp), intent(in) :: T0
      real(dp), intent(in) :: T
      real(dp), intent(in) :: tau
      real(dp), intent(in) :: dt
      real(dp) :: f
      integer :: Np
      integer :: i

      Np = size(vel, 2)

      f = dsqrt(1.d0 + dt/tau*(T0/T - 1.d0))

      if (T > 0.d0) then
         do i = 1, Np
            vel(1:3, i) = vel(1:3, i)*f
         end do
      end if

   end subroutine

   subroutine remove_cm_vel(vel, M)

!   I should adapt this code to mixed boundary conditions, where
!   the CM velocity can be removed per Cartesian dimension independently

      implicit none

      real(dp), intent(inout) :: vel(:, :)
      real(dp), intent(in) :: M(:)
      real(dp) :: cm_pos(1:3)
      real(dp) :: cm_vel(1:3)
      real(dp) :: total_mass
      integer :: Np
      integer :: i

      Np = size(vel, 2)

      cm_vel = 0.d0
      total_mass = 0.d0
      do i = 1, Np
         cm_vel(1:3) = cm_vel(1:3) + M(i)*vel(1:3, i)
         total_mass = total_mass + M(i)
      end do
      cm_vel = cm_vel/total_mass
      do i = 1, Np
         vel(1:3, i) = vel(1:3, i) - cm_vel(1:3)
      end do

   end subroutine

   subroutine wrap_pbc(positions, a_box, b_box, c_box)

      implicit none

      real(dp), intent(inout) :: positions(:, :)
      real(dp), intent(in) :: a_box(1:3)
      real(dp), intent(in) :: b_box(1:3)
      real(dp), intent(in) :: c_box(1:3)
      real(dp) :: dist(1:3)
      real(dp) :: d
      real(dp) :: mid(1:3)
      integer :: Np
      integer :: i
      integer :: i_shift(1:3)

      Np = size(positions, 2)

!    mid(1:3) = 0.5d0 * (a_box(1:3) + b_box(1:3) + c_box(1:3))

!    do i = 1, Np
!      call get_distance( mid(1:3), positions(1:3, i), a_box(1:3), b_box(1:3), c_box(1:3), &
!                         [.true., .true., .true.], dist, d, i_shift(1:3))
!      positions(1:3, i) = mid(1:3) + dist(1:3) &
!                          - i_shift(1)*a_box(1:3) - i_shift(2)*b_box(1:3) - i_shift(3)*c_box(1:3)
!    end do

!     get_distance's orthorhombic branch inline, from the origin: the same bits.
      if (dabs(a_box(2)) < 1.d-6 .and. dabs(a_box(3)) < 1.d-6 .and. dabs(b_box(1)) < 1.d-6 .and. &
          dabs(b_box(3)) < 1.d-6 .and. dabs(c_box(1)) < 1.d-6 .and. dabs(c_box(2)) < 1.d-6) then
         !$omp parallel do default(shared) schedule(static) private(i, i_shift)
         do i = 1, Np
            i_shift = floor([positions(1, i)/a_box(1), positions(2, i)/b_box(2), positions(3, i)/c_box(3)])
            positions(1:3, i) = positions(1:3, i) - i_shift(1)*a_box(1:3) - i_shift(2)*b_box(1:3) - i_shift(3)*c_box(1:3)
         end do
         !$omp end parallel do
         return
      end if
      do i = 1, Np
         call get_distance([0.d0, 0.d0, 0.d0], positions(1:3, i), a_box(1:3), b_box(1:3), c_box(1:3), &
                           [.true., .true., .true.], dist, d, i_shift(1:3))
         positions(1:3, i) = positions(1:3, i) - i_shift(1)*a_box(1:3) - i_shift(2)*b_box(1:3) - i_shift(3)*c_box(1:3)
      end do

   end subroutine

   subroutine berendsen_barostat(positions, P0, P, sym, tau, gamma, dt)
!   Berendsen barostat that takes the bulk moduli ratio to that of water, gamma,
!   and takes P in bar
!   gamma = B / B_water; i.e., if the materials is very "hard", like diamond,
!   gamma >> 1; if the material is a gas, gamma << 1; if you have a liquid, then
!   gamma = 1 is probably a good choice.
      implicit none

      real(dp), intent(inout) :: positions(:, :)
      real(dp), intent(in) :: P0
      real(dp), intent(in) :: P(1:3, 1:3)
      real(dp), intent(in) :: tau
      real(dp), intent(in) :: dt
      real(dp), intent(in) :: gamma
      character(*), intent(in) :: sym
      real(dp) :: P_iso
      integer :: i
      integer :: n

      P_iso = (P(1, 1) + P(2, 2) + P(3, 3))/3.d0

      if (sym(1:3) == "iso") then
         positions = positions*(1.d0 + dt/tau*4.5d-5/gamma*(P_iso - P0))**(1.d0/3.d0)
      else if (sym(1:4) == "diag") then
         n = size(positions, 2)
         do i = 1, 3
            positions(i, 1:n) = positions(i, 1:n)*(1.d0 + dt/tau*4.5d-5/gamma*(P(i, i) - P0))**(1.d0/3.d0)
         end do
      else
         write (*, *) "ERROR: I do not understand the specified barostat_sym keyword: ", trim(sym)
         write (*, *) "Valid options are isotropic and diagonal."
         call turbogap_abort()
      end if

   end subroutine

   subroutine box_scaling(positions, a_box, b_box, c_box, indices, i_step, n_steps, gamma)

      implicit none

      real(dp), intent(inout) :: positions(:, :)
      real(dp), intent(inout) :: a_box(1:3)
      real(dp), intent(inout) :: b_box(1:3)
      real(dp), intent(inout) :: c_box(1:3)
      real(dp), intent(in) :: gamma(3, 3)
      integer, intent(in) :: n_steps
      integer, intent(in) :: indices(:)
      real(dp) :: f(3, 3)
      real(dp) :: identity(3, 3) = reshape([1.d0, 0.d0, 0.d0, 0.d0, 1.d0, 0.d0, 0.d0, 0.d0, 1.d0], [3, 3])
      real(dp), save :: a0(1:3)
      real(dp), save :: b0(1:3)
      real(dp), save :: c0(1:3)
      integer :: i_step
      integer, save :: indices0(1:3)

      if (i_step == 0) then
         a0(1:3) = a_box(1:3)
         b0(1:3) = b_box(1:3)
         c0(1:3) = c_box(1:3)
         indices0(1:3) = indices(1:3)
      end if

      positions = positions + matmul(gamma - identity, positions)/dfloat(n_steps)
      f = identity + (gamma - identity)*dfloat(i_step + 1)/dfloat(n_steps)
      a_box = matmul(f, a0)/dfloat(indices0(1))*dfloat(indices(1))
      b_box = matmul(f, b0)/dfloat(indices0(2))*dfloat(indices(2))
      c_box = matmul(f, c0)/dfloat(indices0(3))*dfloat(indices(3))

   end subroutine

! Custom variable time step algorithm
   subroutine variable_time_step(init, vel, forces, masses, target_pos_step, tau_dt, dt0, dt)

      implicit none

      real(dp), intent(inout) :: dt
      real(dp), intent(in) :: vel(:, :)
      real(dp), intent(in) :: target_pos_step
      real(dp), intent(in) :: dt0
      real(dp), intent(in) :: tau_dt
      real(dp), intent(in) :: forces(:, :)
      real(dp), intent(in) :: masses(:)
      logical, intent(in) :: init
      real(dp), allocatable :: d(:)
      real(dp) :: new_dt
      real(dp) :: d_max
      real(dp) :: dt_prev
      integer :: Np
      integer :: i
      integer :: i_max
      logical :: optimize_time_step
      logical :: too_large

      Np = size(vel, 2)

      if (allocated(d)) then
         if (size(d) /= Np) then
            deallocate (d)
            allocate (d(1:Np))
         end if
      else
         allocate (d(1:Np))
      end if

      do i = 1, Np
         d(i) = sqrt(dot_product(vel(1:3, i)*dt + 0.5d0*forces(1:3, i)/masses(i)*dt**2, &
                                 vel(1:3, i)*dt + 0.5d0*forces(1:3, i)/masses(i)*dt**2))
      end do
      d_max = maxval(d)
      if (d_max > target_pos_step) then
         too_large = .true.
      else
         too_large = .false.
      end if

!   new_dt estimates the optimal time step for this snapshot (within 1% accuracy)
      new_dt = dt
      optimize_time_step = .true.
      do while (optimize_time_step)
         do i = 1, Np
            d(i) = sqrt(dot_product(vel(1:3, i)*new_dt + 0.5d0*forces(1:3, i)/masses(i)*new_dt**2, &
                                    vel(1:3, i)*new_dt + 0.5d0*forces(1:3, i)/masses(i)*new_dt**2))
         end do
         d_max = maxval(d)
!      i_max = maxloc(d)
         if (d_max > target_pos_step .and. too_large) then
            new_dt = new_dt*0.99d0
         else if (d_max < target_pos_step .and. .not. too_large) then
            new_dt = new_dt*1.01d0
         else
            optimize_time_step = .false.
         end if
      end do

      if (init) then
!     If we're at the first step (init) we use new_dt as estimated above
         dt = min(new_dt, dt0)
      else
!     Otherwise we use a Berendsen approach
         new_dt = dt*tau_dt/(tau_dt + dt - new_dt)
         dt = min(new_dt, dt0)
      end if

   end subroutine

   subroutine gradient_descent(positions, positions_prev, velocities, &
                               forces, forces_prev, masses, max_opt_step, &
                               first_step, a_box, b_box, c_box, fix_atom, energy)

      implicit none

      real(dp), intent(inout) :: positions(:, :)
      real(dp), intent(inout) :: positions_prev(:, :)
      real(dp), intent(inout) :: velocities(:, :)
      real(dp), intent(inout) :: forces_prev(:, :)
      real(dp), intent(inout) :: forces(:, :)
      real(dp), intent(in) :: masses(:)
      real(dp), intent(in) :: a_box(1:3)
      real(dp), intent(in) :: b_box(1:3)
      real(dp), intent(in) :: c_box(1:3)
      real(dp), intent(in) :: max_opt_step
      real(dp), intent(in) :: energy
      logical, intent(in) :: fix_atom(:, :)
      logical, intent(in) :: first_step
      real(dp) :: gamma
      real(dp) :: max_force
      real(dp) :: this_force
      real(dp) :: pos(1:3)
      real(dp) :: d
      real(dp), save :: gamma_prev
      real(dp), save :: energy0
      real(dp), save :: m_prev
      real(dp), save :: gamma_back0
      real(dp), allocatable, save :: positions0(:, :)
      real(dp), allocatable, save :: forces0(:, :)
      integer :: n_sites
      integer :: i
      integer :: j
      integer :: i_shift(1:3)
      logical, save :: backtracking
!   Consecutive rejections by the line search, and the point past which it is
!   the Barzilai-Borwein history that is stale rather than the step too big.
      integer, save :: n_backtrack = 0
      integer, parameter :: MAX_BACKTRACK = 10
      logical :: restart_step
      logical, save :: initialized = .false.

      n_sites = size(masses)

!   Here we always set the velocities to zero
      velocities = 0.d0
      restart_step = .false.

      if (first_step) then
         backtracking = .true.
!     `initialized` deliberately survives a restart. It says a previous descent
!     already paid for a backtracking line search and gamma_back0 is the step
!     that came out of it, which is a far better opening guess than
!     max_opt_step/max_force. This branch used to clear it here, one line above
!     the test that reads it, so the reuse was dead code: under `turbogap mc`
!     every relaxation restarted the search from scratch and spent most of its
!     mc_nrelax budget halving the step back down again.
         if (.not. allocated(positions0)) allocate (positions0(1:3, 1:size(positions, 2)))
         if (.not. allocated(forces0)) allocate (forces0(1:3, 1:size(positions, 2)))
         positions0 = positions
         forces0 = forces
         energy0 = energy
!     The first step is (over)estimated from user provided values
         max_force = 0.d0
         do i = 1, n_sites
            this_force = sqrt(dot_product(forces(1:3, i), forces(1:3, i)))
            if (this_force > max_force) then
               max_force = this_force
            end if
         end do

         if (max_force == 0.d0) then
            gamma = 0.d0
         else if (initialized) then
            gamma = gamma_back0
         else
!        gamma = max(gamma0, max_opt_step/max_force)
            gamma = max_opt_step/max_force
         end if
      else if (backtracking) then
!     After the first step, we perform backtracking line search until fullfilling the
!     Armijo-Goldstein condition
         if (energy <= energy0 - gamma_prev*0.5d0*m_prev) then
            backtracking = .false.
            initialized = .true.
            gamma_back0 = gamma_prev
            n_backtrack = 0
         else if (n_backtrack >= MAX_BACKTRACK) then
!       Halving again would only make the step smaller than the one that has
!       already failed ten times. Leave the search and rebuild from a fresh one.
            backtracking = .false.
            initialized = .false.
            n_backtrack = 0
            restart_step = .true.
            positions = positions0
            forces = forces0
         else
!       If the condition is not fulfilled, we restore the original positions and decrease
!       the step by half
            n_backtrack = n_backtrack + 1
            gamma = gamma_prev*0.5d0
            positions = positions0
            forces = forces0
         end if
      end if

      if (.not. first_step .and. .not. backtracking .and. .not. restart_step) then
!     Make sure we use the same image convention for positions and positions_prev
         do i = 1, n_sites
            call get_distance(positions_prev(1:3, i), positions(1:3, i), a_box, b_box, c_box, &
                              [.true., .true., .true.], pos(1:3), d, i_shift(1:3))
            positions_prev(1:3, i) = positions(1:3, i) - pos(1:3)
         end do
!     Barzilai–Borwein method for finding gamma
         if (sum((forces - forces_prev)**2) == 0.d0) then
            gamma = 0.0d0
         else
            gamma = sum((positions - positions_prev)*(forces - forces_prev))/sum((forces - forces_prev)**2)
            gamma = abs(gamma)
         end if
      end if

!   A restart asked for above: size the step from the forces as they stand, the
!   way the first iteration sizes one.
      if (restart_step) then
         max_force = 0.d0
         do i = 1, n_sites
            this_force = sqrt(dot_product(forces(1:3, i), forces(1:3, i)))
            if (this_force > max_force) max_force = this_force
         end do
         if (max_force == 0.d0) then
            gamma = 0.d0
         else
            gamma = max_opt_step/max_force
         end if
      end if

      positions_prev = positions
      forces_prev = forces

      do i = 1, n_sites
         do j = 1, 3
            if (.not. fix_atom(j, i)) then
               positions(j, i) = positions_prev(j, i) + gamma*forces_prev(j, i)
            end if
         end do

      end do

      gamma_prev = gamma
      m_prev = sum(forces**2)

   end subroutine

   subroutine volume_preserving_strain_transformation(a_box, b_box, c_box, gamma)

      implicit none

      real(dp), intent(in) :: a_box(1:3)
      real(dp), intent(in) :: b_box(1:3)
      real(dp), intent(in) :: c_box(1:3)
      real(dp), intent(inout) :: gamma(3, 3)
      real(dp) :: identity(3, 3) = reshape([1.d0, 0.d0, 0.d0, 0.d0, 1.d0, 0.d0, 0.d0, 0.d0, 1.d0], [3, 3])
      real(dp) :: a(1:3)
      real(dp) :: b(1:3)
      real(dp) :: c(1:3)
      real(dp) :: vol
      real(dp) :: vol_p
      real(dp) :: vol_ratio

      a = a_box + matmul(gamma - identity, a_box)
      b = b_box + matmul(gamma - identity, b_box)
      c = c_box + matmul(gamma - identity, c_box)

      vol = dot_product(cross_product(a_box, b_box), c_box)
      vol_p = dot_product(cross_product(a, b), c)

      vol_ratio = (vol/vol_p)**(1.d0/3.d0)

      gamma = gamma*vol_ratio

   end subroutine

   subroutine get_ns_unbiased_volume_proposal(V1, V2, n_sites, V)

!   V1 is the minimal volume, V2 is the maximal volume, V is the volume proposal
!   The likelihood of a volume proposal should scale as V^n_sites. Therefore
!   larger volumes are favored. We use a homogeneous random distribution within
!   (0,1) and scale it so that the integrated probability density matches that
!   of V^n_sites within [V1, V2], before making the assignment between the two
      !   distributions

      implicit none
      real(dp), intent(in) :: V1
      real(dp), intent(in) :: V2
      integer, intent(in) :: n_sites
      real(dp), intent(out) :: V
      real(dp) :: rand
      real(dp) :: log_V_V2
      real(dp) :: v_ratio

      call random_number(rand)

      v_ratio = (V1/V2)**(n_sites + 1)

      log_V_V2 = dlog(rand + (1.d0 - rand)*v_ratio)/dfloat(n_sites + 1)

      V = V2*dexp(log_V_V2)

   end subroutine

!  3x3 inverse and determinant, by cofactors. Only ever applied to lattice
!  matrices, which are well conditioned by construction, so no pivoting.
   pure function determinant_3x3(m) result(det)

      implicit none

      real(dp), intent(in) :: m(1:3, 1:3)
      real(dp) :: det

      det = m(1, 1)*(m(2, 2)*m(3, 3) - m(2, 3)*m(3, 2)) &
            - m(1, 2)*(m(2, 1)*m(3, 3) - m(2, 3)*m(3, 1)) &
            + m(1, 3)*(m(2, 1)*m(3, 2) - m(2, 2)*m(3, 1))

   end function determinant_3x3

   pure function invert_3x3(m) result(inv)

      implicit none

      real(dp), intent(in) :: m(1:3, 1:3)
      real(dp) :: inv(1:3, 1:3)
      real(dp) :: det

      det = determinant_3x3(m)

      inv(1, 1) = m(2, 2)*m(3, 3) - m(2, 3)*m(3, 2)
      inv(1, 2) = m(1, 3)*m(3, 2) - m(1, 2)*m(3, 3)
      inv(1, 3) = m(1, 2)*m(2, 3) - m(1, 3)*m(2, 2)
      inv(2, 1) = m(2, 3)*m(3, 1) - m(2, 1)*m(3, 3)
      inv(2, 2) = m(1, 1)*m(3, 3) - m(1, 3)*m(3, 1)
      inv(2, 3) = m(1, 3)*m(2, 1) - m(1, 1)*m(2, 3)
      inv(3, 1) = m(2, 1)*m(3, 2) - m(2, 2)*m(3, 1)
      inv(3, 2) = m(1, 2)*m(3, 1) - m(1, 1)*m(3, 2)
      inv(3, 3) = m(1, 1)*m(2, 2) - m(1, 2)*m(2, 1)

      inv = inv/det

   end function invert_3x3

!  Variable-cell relaxation: positions and lattice vectors optimized together,
!  in the preconditioned variables of Gubler, Finkler, Schaefer and Goedecker,
!  "Efficient variable cell shape geometry optimization" (2023).
!
!  The naive combined descent over (x_i, A) that gradient_descent_box drives is
!  badly conditioned for two reasons, and the transformation below removes both.
!
!   1. When A changes, the Cartesian x_i must follow it or every atom is
!      displaced relative to its neighbours. Optimizing over
!
!          q_i = A_0 A^-1 x_i
!
!      -- the position the atom would hold in the *reference* cell A_0 -- makes
!      the two blocks independent: a lattice step moves the whole structure
!      affinely and leaves q alone.
!
!   2. The lattice has 9 degrees of freedom against the atoms' 3N, and its
!      gradient carries a factor of the cell volume. A single step length
!      cannot suit both. Optimizing over
!
!          A~ = w sqrt(N) A diag(1/|a_0|, 1/|b_0|, 1/|c_0|) = A M
!
!      puts the lattice block on the same scale as the atomic one, with w a
!      dimensionless weight of order 1 (lattice_weight).
!
!  The gradients transform as
!
!      dE/dq_i = (A A_0^-1)^T dE/dx_i          (note the transpose)
!      dE/dA   = (dE/deps) A^-T = -virial A^-T
!      dE/dA~  = dE/dA M^-1                    (M diagonal)
!
!  What is left is one ordinary descent over the concatenated vector (q, A~):
!  Barzilai-Borwein step length with an Armijo-Goldstein backtracking line
!  search, the same scheme gradient_descent uses for positions alone.
!
!  This replaces the alternating scheme, which relaxed positions to
!  convergence, then the box to convergence, then the positions again. Each
!  half undid part of the other's work, and both halves shared the module-level
!  `initialized`/`gamma_back0` state, so the step length one had tuned was
!  handed to the other.
!
!  Note on constraints: fix_atom is applied to q, not to x. Under a moving cell
!  "this atom does not move" has no frame-independent meaning; holding q fixed
!  holds the atom at fixed fractional coordinates, so it rides the cell.
   subroutine gradient_descent_positions_and_lattice(positions, velocities, forces, virial, &
                                                     energy, a_box, b_box, c_box, indices, &
                                                     fix_atom, lattice_weight, max_opt_step, &
                                                     ortho_only, first_step)

      implicit none

      real(dp), intent(inout) :: positions(:, :)
      real(dp), intent(inout) :: velocities(:, :)
      real(dp), intent(in) :: forces(:, :)
      real(dp), intent(in) :: virial(1:3, 1:3)
      real(dp), intent(in) :: energy
      real(dp), intent(inout) :: a_box(1:3)
      real(dp), intent(inout) :: b_box(1:3)
      real(dp), intent(inout) :: c_box(1:3)
      integer, intent(in) :: indices(1:3)
      logical, intent(in) :: fix_atom(:, :)
      real(dp), intent(in) :: lattice_weight
      real(dp), intent(in) :: max_opt_step
      logical, intent(in) :: ortho_only
      logical, intent(in) :: first_step
      real(dp) :: a_lat(1:3, 1:3)
      real(dp) :: a_lat_inv(1:3, 1:3)
      real(dp) :: a_tilde(1:3, 1:3)
      real(dp) :: f_tilde(1:3, 1:3)
      real(dp) :: to_q(1:3, 1:3)
      real(dp) :: to_x(1:3, 1:3)
      real(dp) :: scale(1:3)
      real(dp) :: gamma
      real(dp) :: max_grad
      real(dp) :: this_grad
      real(dp) :: num
      real(dp) :: den
      real(dp) :: dq(1:3)
      real(dp) :: d
      integer :: i_shift(1:3)
      integer :: n_sites
      integer :: i
      integer :: j
!   Saved state: the reference cell, the previous iterate for Barzilai-Borwein,
!   and the start-of-line-search iterate for the backtracking restore.
      real(dp), allocatable, save :: q(:, :)
      real(dp), allocatable, save :: fq(:, :)
      real(dp), allocatable, save :: q_prev(:, :)
      real(dp), allocatable, save :: fq_prev(:, :)
      real(dp), allocatable, save :: q0(:, :)
      real(dp), allocatable, save :: fq0(:, :)
      real(dp), save :: a_0(1:3, 1:3)
      real(dp), save :: a_0_inv(1:3, 1:3)
      real(dp), save :: len_0(1:3)
      real(dp), save :: a_tilde_prev(1:3, 1:3)
      real(dp), save :: f_tilde_prev(1:3, 1:3)
      real(dp), save :: a_tilde_0(1:3, 1:3)
      real(dp), save :: f_tilde_0(1:3, 1:3)
      real(dp), save :: gamma_prev
      real(dp), save :: gamma_back0
      real(dp), save :: energy0
      real(dp), save :: m_prev
!   Consecutive rejections by the line search, and the point past which it is
!   the Barzilai-Borwein history that is stale rather than the step too big.
!   Ten halvings is a thousandfold reduction.
      integer, save :: n_backtrack = 0
      integer, parameter :: MAX_BACKTRACK = 10
      logical :: restart_step
      logical, save :: backtracking
      logical, save :: initialized = .false.

      n_sites = size(positions, 2)

!   A relaxation carries no momentum
      velocities = 0.d0

!   The lattice of the primitive cell, as columns
      a_lat(1:3, 1) = a_box(1:3)/dfloat(indices(1))
      a_lat(1:3, 2) = b_box(1:3)/dfloat(indices(2))
      a_lat(1:3, 3) = c_box(1:3)/dfloat(indices(3))
      a_lat_inv = invert_3x3(a_lat)

      if (first_step) then
         backtracking = .true.
         a_0 = a_lat
         a_0_inv = a_lat_inv
         do j = 1, 3
            len_0(j) = dsqrt(dot_product(a_0(1:3, j), a_0(1:3, j)))
         end do
         energy0 = energy
!     n_sites changes between relaxations under `turbogap mc`, so these are
!     sized against the current call, not allocated once
         if (allocated(q)) then
            if (size(q, 2) /= n_sites) deallocate (q, fq, q_prev, fq_prev, q0, fq0)
         end if
         if (.not. allocated(q)) then
            allocate (q(1:3, 1:n_sites), fq(1:3, 1:n_sites))
            allocate (q_prev(1:3, 1:n_sites), fq_prev(1:3, 1:n_sites))
            allocate (q0(1:3, 1:n_sites), fq0(1:3, 1:n_sites))
         end if
      end if

!   The scaling that puts the lattice block on the atoms' scale
      scale(1:3) = lattice_weight*dsqrt(dfloat(n_sites))/len_0(1:3)

!   Forward transformations
      to_q = matmul(a_0, a_lat_inv)
      to_x = matmul(a_lat, a_0_inv)

      do i = 1, n_sites
         q(1:3, i) = matmul(to_q, positions(1:3, i))
!        dE/dq = (A A_0^-1)^T dE/dx, and forces are -dE/dx
         fq(1:3, i) = matmul(transpose(to_x), forces(1:3, i))
      end do

!   -dE/dA = virial A^-T. dE/deps = -virial is the convention the strain step in
!   gradient_descent_box already relies on: a cell under positive pressure has a
!   positive virial trace and wants to expand.
      f_tilde = matmul(virial, transpose(a_lat_inv))
      do j = 1, 3
         a_tilde(1:3, j) = a_lat(1:3, j)*scale(j)
         f_tilde(1:3, j) = f_tilde(1:3, j)/scale(j)
      end do

      if (ortho_only) then
!     Keep the cell orthorhombic: only the diagonal of the lattice may move.
         do j = 1, 3
            do i = 1, 3
               if (i /= j) f_tilde(i, j) = 0.d0
            end do
         end do
      end if

!   The caller wraps positions into the cell between steps, so q can jump by a
!   lattice vector of the *reference* cell. Undo that against the previous
!   iterate before either difference below is taken. The lattice block is not
!   periodic and must never be re-imaged.
      if (.not. first_step) then
         do i = 1, n_sites
            call get_distance(q_prev(1:3, i), q(1:3, i), a_0(1:3, 1), a_0(1:3, 2), a_0(1:3, 3), &
                              [.true., .true., .true.], dq(1:3), d, i_shift(1:3))
            q_prev(1:3, i) = q(1:3, i) - dq(1:3)
         end do
      end if

      gamma = 0.d0
      restart_step = .false.
      if (first_step) then
!     Open with a step that moves the largest gradient component by
!     max_opt_step, unless a previous line search already found a good one.
         max_grad = 0.d0
         do i = 1, n_sites
            this_grad = maxval(dabs(fq(1:3, i)))
            if (this_grad > max_grad) max_grad = this_grad
         end do
         max_grad = max(max_grad, maxval(dabs(f_tilde)))

         if (max_grad == 0.d0) then
            gamma = 0.d0
         else if (initialized) then
            gamma = gamma_back0
         else
            gamma = max_opt_step/max_grad
         end if
      else if (backtracking) then
!     Armijo-Goldstein: accept the trial step if it bought enough energy,
!     otherwise rewind to where the search started and halve it.
         if (energy <= energy0 - gamma_prev*0.5d0*m_prev) then
            backtracking = .false.
            initialized = .true.
            gamma_back0 = gamma_prev
            n_backtrack = 0
         else if (n_backtrack >= MAX_BACKTRACK) then
!           Halving again would only make the step smaller than the one that
!           has already failed ten times. Leave the line search and rebuild.
            backtracking = .false.
            initialized = .false.
            n_backtrack = 0
            restart_step = .true.
         else
            n_backtrack = n_backtrack + 1
            gamma = gamma_prev*0.5d0
            q = q0
            fq = fq0
            a_tilde = a_tilde_0
            f_tilde = f_tilde_0
         end if
      end if

      if (.not. first_step .and. .not. backtracking .and. .not. restart_step) then
!     Barzilai-Borwein, over the concatenated (q, A~) vector. The whole point
!     of the scaling above is that one step length can serve both blocks.
         num = sum((q - q_prev)*(fq - fq_prev)) &
               + sum((a_tilde - a_tilde_prev)*(f_tilde - f_tilde_prev))
         den = sum((fq - fq_prev)**2) + sum((f_tilde - f_tilde_prev)**2)
         if (den == 0.d0) then
            gamma = 0.d0
         else
            gamma = dabs(num/den)
         end if
      end if

!   A restart asked for above: size the step from the gradient as it stands,
!   the way the first iteration sizes one.
      if (restart_step) then
         max_grad = 0.d0
         do i = 1, n_sites
            this_grad = maxval(dabs(fq(1:3, i)))
            if (this_grad > max_grad) max_grad = this_grad
         end do
         max_grad = max(max_grad, maxval(dabs(f_tilde)))
         if (max_grad == 0.d0) then
            gamma = 0.d0
         else
            gamma = max_opt_step/max_grad
         end if
      end if

      if (first_step .or. .not. backtracking) then
!     A fresh line search starts here, so this is the point a rejected trial
!     step rewinds to.
         q0 = q
         fq0 = fq
         a_tilde_0 = a_tilde
         f_tilde_0 = f_tilde
         energy0 = energy
         backtracking = .true.
      end if

      q_prev = q
      fq_prev = fq
      a_tilde_prev = a_tilde
      f_tilde_prev = f_tilde

      do i = 1, n_sites
         do j = 1, 3
            if (.not. fix_atom(j, i)) q(j, i) = q(j, i) + gamma*fq(j, i)
         end do
      end do
      a_tilde = a_tilde + gamma*f_tilde

      gamma_prev = gamma
      m_prev = sum(fq**2) + sum(f_tilde**2)

!   Back to the lattice and Cartesian positions
      do j = 1, 3
         a_lat(1:3, j) = a_tilde(1:3, j)/scale(j)
      end do
      to_x = matmul(a_lat, a_0_inv)
      do i = 1, n_sites
         positions(1:3, i) = matmul(to_x, q(1:3, i))
      end do

      a_box(1:3) = a_lat(1:3, 1)*dfloat(indices(1))
      b_box(1:3) = a_lat(1:3, 2)*dfloat(indices(2))
      c_box(1:3) = a_lat(1:3, 3)*dfloat(indices(3))

   end subroutine gradient_descent_positions_and_lattice

   subroutine get_atomic_mass(element, mass, is_in_database)

      implicit none

      character*8, intent(in) :: element
      real(dp), intent(out) :: mass
      logical, intent(out) :: is_in_database
      real(dp) :: masses(1:96)
      character*8 :: elements(1:96)
      integer :: i

      elements = [" H", "He", "Li", "Be", " B", " C", " N", " O", &
                  " F", "Ne", "Na", "Mg", "Al", "Si", " P", " S", &
                  "Cl", " K", "Ar", "Ca", "Sc", "Ti", " V", "Cr", &
                  "Mn", "Fe", "Ni", "Co", "Cu", "Zn", "Ga", "Ge", &
                  "As", "Se", "Br", "Kr", "Rb", "Sr", " Y", "Zr", &
                  "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd", &
                  "In", "Sn", "Sb", " I", "Te", "Xe", "Cs", "Ba", &
                  "La", "Ce", "Pr", "Nd", "Pm", "Sm", "Eu", "Gd", &
                  "Tb", "Dy", "Ho", "Er", "Tm", "Yb", "Lu", "Hf", &
                  "Ta", " W", "Re", "Os", "Ir", "Pt", "Au", "Hg", &
                  "Th", "Pb", "Bi", "Po", "At", "Rn", "Fr", "Ra", &
                  "Ac", "Pa", "Th", "Np", " U", "Pu", "Am", "Cm"]

      masses = [1.00797, 4.00260, 6.941, 9.01218, 10.81, 12.011, 14.0067, 15.9994, &
                18.998403, 20.179, 22.98977, 24.305, 26.98154, 28.0855, 30.97376, 32.06, &
                35.453, 39.0983, 39.948, 40.08, 44.9559, 47.90, 50.9415, 51.996, &
                54.9380, 55.847, 58.70, 58.9332, 63.546, 65.38, 69.72, 72.59, &
                74.9216, 78.96, 79.904, 83.80, 85.4678, 87.62, 88.9059, 91.22, &
                92.9064, 95.94, 98., 101.07, 102.9055, 106.4, 107.868, 112.41, &
                114.82, 118.69, 121.75, 126.9045, 127.60, 131.30, 132.9054, 137.33, &
                138.9055, 140.12, 140.9077, 144.24, 145., 150.4, 151.96, 157.25, &
                158.9254, 162.50, 164.9304, 167.26, 168.9342, 173.04, 174.967, 178.49, &
                180.9479, 183.85, 186.207, 190.2, 192.22, 195.09, 196.9665, 200.59, &
                204.37, 207.2, 208.9804, 209., 210., 222., 223., 226.0254, &
                227.0278, 231.0359, 232.0381, 237.0482, 238.029, 244., 243., 247.]

      is_in_database = .false.

      mass = 0.d0
      do i = 1, size(elements, 1)
         if (trim(adjustl(elements(i))) == trim(adjustl(element))) then
            mass = masses(i)
            is_in_database = .true.
            exit
         end if
      end do

   end subroutine get_atomic_mass

   subroutine get_target_temp(t_beg, t_end, md_istep, md_nsteps, n_t_hold, t_hold, target_temp)
      implicit none
      real(dp), intent(in) :: t_beg
      real(dp), intent(in) :: t_end
      integer, intent(in) :: md_istep
      integer, intent(in) :: md_nsteps
      integer, intent(in) :: n_t_hold
      real(dp), intent(in), allocatable :: t_hold(:)
      real(dp), intent(out) :: target_temp
      real(dp) :: t_h
      real(dp) :: n_start
      real(dp) :: n_end
      real(dp) :: n_end_prev = 0
      integer :: i
      integer :: n_end_tot = 0

      ! This all assumes t_hold is in order
      target_temp = t_beg + (t_end - t_beg)*dfloat(md_istep + 1)/float(md_nsteps)
      if (n_t_hold > 0) then
         do i = 1, n_t_hold
            t_h = t_hold((i - 1)*3 + 1)
            n_start = t_hold((i - 1)*3 + 2)
            n_end = t_hold((i - 1)*3 + 3)

            n_end_tot = n_end_tot + n_end
            if (dfloat(md_istep + 1) > n_start .and. dfloat(md_istep + 1) <= n_end) then
               target_temp = t_beg + (t_end - t_beg)*((n_start)/float(md_nsteps))
            elseif (dfloat(md_istep + 1) >= n_end) then
               t_h = t_beg + (t_end - t_beg)*((n_start)/float(md_nsteps))
               target_temp = t_h + (t_end - t_h)*(dfloat(md_istep + 1) - n_end)/(float(md_nsteps) - n_end)
            end if
            n_end_prev = n_end
         end do
      end if
   end subroutine get_target_temp

end module
