! HND XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX
! HND X
! HND X   TurboGAP
! HND X
! HND X   TurboGAP is copyright (c) 2019-2026, Miguel A. Caro and others
! HND X
! HND X   TurboGAP is published and distributed under the
! HND X      Academic Software License v1.0 (ASL)
! HND X
! HND X   This file, turbogap_md.f90, is copyright (c) 2019-2026, Miguel A. Caro and
! HND X   Tigany Zarrouk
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

!  One MD step: the thermostat and barostat, the velocity-Verlet update, the
!  box scaling, the electronic-stopping and electron-phonon coupling, the
!  trajectory and thermo output, and the broadcast of the new positions.
!
!  Lifted verbatim from turbogap.f90. The block carried its own
!  `#ifdef _MPIF90 / IF (rank == 0)` guard and the position broadcast that
!  follows it, so both moved too and the driver is left with a single call.
module turbogap_md

   use kinds
   use turbogap_comm, only: comm_t, comm_sum_all, comm_bcast, comm_gather
   use turbogap_structure, only: state_t
   use turbogap_loop, only: loop_t
   use turbogap_setup, only: model_t
   use turbogap_results, only: results_t
   use turbogap_domain, only: neighbors_t, domain_t, domain_integrating
   use domain_legacy, only: legacy_gather
   use types
   use md
   use bussi
   use gle
   use exp_utils, only: exp_dissimilarity, exp_dissim_ref
   use xyz_module
   use timing
   use mpi_helper
   use adaptive_time
   use electronic_stopping
   use eph_beta
   use eph_fdm
   use eph_electronic_stopping
   use neighbors_skin, only: skin_accumulate, skin_needs_rebuild, skin_two_largest
#ifdef _MPIF90
   use mpi
#endif

   implicit none

   private
   public :: compute_md
   public :: md_prepare_velocities
   public :: md_step

!  What the integrator carries from step to step: time, the thermodynamic
!  observables, and the electronic-stopping data read at setup.
   type, public :: dynamics_t
      real(dp) :: md_time
      real(dp) :: time_step
      real(dp) :: time_step_prev
      real(dp) :: instant_temp
      real(dp) :: instant_pressure
      real(dp) :: instant_pressure_prev
      real(dp) :: E_kinetic = 0.d0
      real(dp) :: E_kinetic_prev
      real(dp) :: e_kin
      real(dp) :: target_temp
      integer :: gd_istep = 0
      real(dp) :: cum_EEL = 0.0d0
      integer :: nrows
      real(dp), allocatable :: allelstopdata(:)
      type(EPH_Beta_class) :: ephbeta
      type(EPH_FDM_class) :: ephfdm
      type(EPH_LangevinSpatialCorrelation_class) :: ephlsc
      real(dp), allocatable :: masses_types(:)
      real(dp) :: kB = 8.6173303d-5
      real(dp) :: eVperA3tobar = 1602176.6208d0
   end type dynamics_t

contains

   subroutine compute_md(params, rank, ierr, n_sites, n_species, md_istep, md_time, &
                         time_step, positions, positions_prev, positions_diff, velocities, forces, &
                         forces_prev, masses, masses_types, xyz, xyz_species, a_box, b_box, c_box, indices, &
                         v_uc, virial, energy, energy_prev, energies, energies_soap, energies_2b, &
                         energies_3b, energies_core_pot, energies_vdw, energies_lp, energies_exp, &
                         energies_pdf, energies_sf, energies_xrd, energies_nd, local_properties, &
                         local_property_labels, instant_temp, instant_pressure, instant_pressure_prev, &
                         e_kin, e_kinetic, kb, evpera3tobar, fix_atom, exit_loop, rebuild_neighbors_list, &
                         i_image, i_nested, n_pos, nrows, filename, string, allelstopdata, ephbeta, ephfdm, &
                         ephlsc, time, cum_eel, gd_istep, target_temp, time_step_prev, &
                         dipole, local_dipoles, energies_dipole)

      implicit none

      type(input_parameters), intent(inout) :: params
      integer, intent(in) :: rank
      integer, intent(inout) :: ierr
      integer, intent(inout) :: n_sites
      integer, intent(inout) :: n_species
      integer, intent(inout) :: md_istep
      real(dp), intent(inout) :: md_time
      real(dp), intent(inout) :: time_step
      real(dp), allocatable, intent(inout) :: positions(:, :)
      real(dp), allocatable, intent(inout) :: positions_prev(:, :)
      real(dp), allocatable, intent(inout) :: positions_diff(:, :)
      real(dp), allocatable, intent(inout) :: velocities(:, :)
      real(dp), allocatable, intent(inout) :: forces(:, :)
      real(dp), allocatable, intent(inout) :: forces_prev(:, :)
      real(dp), allocatable, intent(in) :: masses(:)
      real(dp), allocatable, intent(in) :: masses_types(:)
      real(dp), allocatable, intent(in) :: xyz(:, :)
      character*8, allocatable, intent(in) :: xyz_species(:)
      real(dp), intent(inout) :: a_box(1:3)
      real(dp), intent(inout) :: b_box(1:3)
      real(dp), intent(inout) :: c_box(1:3)
      integer, intent(inout) :: indices(1:3)
      real(dp), intent(in) :: v_uc
      real(dp), intent(in) :: virial(1:3, 1:3)
      real(dp), intent(in) :: energy
      real(dp), intent(in) :: energy_prev
      real(dp), allocatable, intent(in) :: energies(:)
      real(dp), allocatable, intent(inout) :: energies_soap(:)
      real(dp), allocatable, intent(inout) :: energies_2b(:)
      real(dp), allocatable, intent(inout) :: energies_3b(:)
      real(dp), allocatable, intent(inout) :: energies_core_pot(:)
      real(dp), allocatable, intent(inout) :: energies_vdw(:)
      real(dp), allocatable, intent(inout) :: energies_lp(:)
      real(dp), allocatable, intent(inout) :: energies_exp(:)
      real(dp), allocatable, intent(inout) :: energies_pdf(:)
      real(dp), allocatable, intent(inout) :: energies_sf(:)
      real(dp), allocatable, intent(inout) :: energies_xrd(:)
      real(dp), allocatable, intent(inout) :: energies_nd(:)
      real(dp), allocatable, intent(in) :: local_properties(:, :)
!     Dipole model output, written alongside the trajectory. energies_dipole is
!     the model's fictitious scalar and is reported separately from energy=.
      real(dp), intent(in) :: dipole(1:3)
      real(dp), allocatable, intent(in) :: local_dipoles(:, :)
      real(dp), allocatable, intent(in) :: energies_dipole(:)
      character*1024, allocatable, intent(in) :: local_property_labels(:)
      real(dp), intent(inout) :: instant_temp
      real(dp), intent(inout) :: instant_pressure
      real(dp), intent(in) :: instant_pressure_prev
      real(dp), intent(in) :: e_kin
      real(dp), intent(inout) :: e_kinetic
      real(dp), intent(in) :: kb
      real(dp), intent(in) :: evpera3tobar
      logical, allocatable, intent(in) :: fix_atom(:, :)
      logical, intent(inout) :: exit_loop
      logical, intent(inout) :: rebuild_neighbors_list
      integer, intent(in) :: i_image
      integer, intent(in) :: i_nested
      integer, intent(inout) :: n_pos
      integer, intent(in) :: nrows
      character*1024, intent(inout) :: filename
      character*1024, intent(inout) :: string
      real(dp), allocatable, intent(in) :: allelstopdata(:)
      type(EPH_Beta_class), intent(inout) :: ephbeta
      type(EPH_FDM_class), intent(inout) :: ephfdm
      type(EPH_LangevinSpatialCorrelation_class), intent(inout) :: ephlsc
      type(times_t), intent(inout) :: time
      real(dp), intent(inout) :: cum_eel
!     Counts steps taken by the gd-box relaxation. Only the convergence test
!     below reads it; the optimizer keeps its own state.
      integer, intent(inout) :: gd_istep
      real(dp), intent(inout) :: target_temp
      real(dp), intent(inout) :: time_step_prev

      character*64 :: cjunk
      real(dp) :: instant_pressure_tensor(1:3, 1:3)
      real(dp) :: lv(1:3, 1:3)
!     Status of the generalized Langevin thermostat. Only ever written and read
!     inside the thermostat block below.
      logical :: gle_ok, gle_resumed
      character(len=512) :: gle_msg
!     Assembled once at step zero; long enough for every optional column.
      character(len=1024) :: thermo_hdr
      real(dp) :: thermo_relerr
      real(dp) :: thermo_ek_pre
!     Running total of the kinetic energy discarded with the centre-of-mass
!     drift. Saved because it accumulates across steps; reset at md_istep 0.
      real(dp), save :: e_cm_removed = 0.d0
!     Is a generalized Langevin thermostat in play? Read in two places -- the
!     header and the columns -- and they have to agree, so it is one expression.
      logical :: thermo_has_gle
!     Is this an ensemble, as opposed to a relaxation? A gradient descent has no
!     conserved quantity to report and no bath to report it against.
      logical :: thermo_has_md
!     Work done BY the thermostat ON the atoms, accumulated over the run:
!     positive when it has put energy in. Measured as the kinetic energy across
!     the thermostat call, which is what gle.f90 accumulates internally, so a
!     GLE run reports the same number it did before.
      real(dp), save :: e_thermo_work = 0.d0
      real(dp) :: ek_pre_thermo
!     Is there an experimental observable at all? NOT params%do_exp on its own:
!     that flag gates the per-frame structural prediction pipeline, and an
!     IR-only run switches it back off deliberately because IR is a time-series
!     observable that must not be routed through it. Such a run still has a MAD
!     energy in energies_exp and still has a mismatch worth reporting, and
!     before this it reported neither.
      logical :: thermo_has_exp
!     Has the bath been rebuilt for a changed particle count? Saved, because it
!     has to outlive the call: it suppresses the setup report and the restart
!     read on every rebuild after the first setup.
      logical, save :: gle_rebuilt = .false.
!     Loop scratch. Written before read here; the driver rewrites i and j in
!     do-loops after the call and never reads i2, j2 or k2 again.
      integer :: i, i2, j, j2, k2

      !   Do MD stuff here
#ifdef _MPIF90
      IF (rank == 0) THEN
#endif
         if (params%do_md .and. md_istep > -1) then
            call time_start(time%md)
            thermo_has_gle = (params%thermostat == "gle" .or. params%thermostat == "langevin")
            thermo_has_md = (params%optimize == "vv")
            thermo_has_exp = (params%do_exp .or. params%valid_ir)
            !     Define the time_step and md_time prior to possible scaling (see variable_time_step below)
            if (md_istep > 0) then
               md_time = md_time + time_step
            else
               md_time = 0.d0
               time_step = params%md_step
            end if
            !     We wrap the positions and remoce CM velocity
            call wrap_pbc(positions(1:3, 1:n_sites), a_box&
                 &/dfloat(indices(1)), b_box/dfloat(indices(2)), c_box&
                 &/dfloat(indices(3)))
!           REMOVING THE CENTRE-OF-MASS DRIFT REMOVES ENERGY, and a stochastic
!           thermostat puts energy back into that drift every step, so the two
!           together are a steady leak that nothing else accounts for. It does
!           not affect the sampled temperature -- the estimator already divides
!           by 3(N-1) -- but it is the difference between an energy ledger that
!           balances and one that drifts by ~1 eV over 300 steps, which is what
!           E_cons would otherwise look like. Bracketed here rather than inside
!           remove_cm_vel so that md.f90 and its other callers are untouched.
            if (md_istep == 0) e_cm_removed = 0.d0
            thermo_ek_pre = 0.d0
            do i = 1, n_sites
               thermo_ek_pre = thermo_ek_pre + 0.5d0*masses(i)*dot_product(velocities(1:3, i), velocities(1:3, i))
            end do
            call remove_cm_vel(velocities(1:3, 1:n_sites),&
                 & masses(1:n_sites))
            do i = 1, n_sites
               e_cm_removed = e_cm_removed - 0.5d0*masses(i)*dot_product(velocities(1:3, i), velocities(1:3, i))
            end do
            e_cm_removed = e_cm_removed + thermo_ek_pre

            !     First we check if this is a variable time step simulation
            if (params%variable_time_step) then
               call variable_time_step(md_istep == 0, velocities(1:3, 1:n_sites), forces(1:3, 1:n_sites), masses(1:n_sites), &
                                       params%target_pos_step, params%tau_dt, params%md_step, time_step)
            end if

           !! ------- option for radiation cascade simulation with electronic stopping

            if (params%electronic_stopping) then
               call electron_stopping_velocity_dependent(md_istep, n_species, params%eel_cut, params%eel_freq_out, &
                                                         velocities(1:3, 1:n_sites), forces(1:3, 1:n_sites), masses(1:n_sites), &
                                                   params%masses_types, time_step, md_time, nrows, allelstopdata, cum_EEL, 'forces')
            end if

           !! -----------------------------------        ******** until here for electronic stopping

           !! ------- option for electronic stopping based on eph model

            if (params%nonadiabatic_processes) then
               call ephlsc%eph_LangevinForces(velocities(1:3, 1:n_sites), forces(1:3, 1:n_sites), &
                                              masses(1:n_sites), params%masses_types, md_istep, time_step, md_time, &
                                              positions(1:3, 1:n_sites), n_species, ephbeta, ephfdm)
            end if

          !! -----------------------------------        ******** until here for electronic stopping basd on eph model

          !! ------- option for doing simulation with adaptive time step

            if (params%adaptive_time) then
               if (MOD(md_istep, params%adapt_tstep_interval) == 0) then
                  call variable_time_step_adaptive(md_istep == 0, velocities(1:3, 1:n_sites), forces(1:3, 1:n_sites), &
                                                   masses(1:n_sites), params%adapt_tmin, params%adapt_tmax, params%adapt_xmax, &
                                                   params%adapt_emax, params%md_step, time_step)
               end if
            end if

          !! ----------------------------------        ******** until here for adaptive time

            !     This takes care of NVE
            !     Velocity Verlet takes positions for t, positions_prev for t-dt, and velocities for t-dt and returns everything
            !     dt later. forces are taken at t, and forces_prev at t-dt. forces is left unchanged by the routine, and
            !     forces_prev is returned as equal to forces (both arrays contain the same information on return)
            if (params%optimize == "vv") then
               call velocity_verlet(positions(1:3, 1:n_sites), positions_prev(1:3, 1:n_sites), velocities(1:3, 1:n_sites), &
                                forces(1:3, 1:n_sites), forces_prev(1:3, 1:n_sites), masses(1:n_sites), time_step, time_step_prev, &
                                    md_istep == 0, a_box/dfloat(indices(1)), b_box/dfloat(indices(2)), c_box/dfloat(indices(3)), &
                                    fix_atom(1:3, 1:n_sites))
            else if (params%optimize == "gd") then
               call gradient_descent(positions(1:3, 1:n_sites), positions_prev(1:3, 1:n_sites), velocities(1:3, 1:n_sites), &
                                     forces(1:3, 1:n_sites), forces_prev(1:3, 1:n_sites), masses(1:n_sites), &
                                     params%max_opt_step, md_istep == 0, a_box/dfloat(indices(1)), b_box/dfloat(indices(2)), &
                                     c_box/dfloat(indices(3)), fix_atom(1:3, 1:n_sites), energy)
            else if (params%optimize == "gd-box" .or. params%optimize == "gd-box-ortho") then
               !       Positions and lattice descend together, in the
               !       preconditioned variables of Gubler et al. (2023). The
               !       old scheme alternated -- relax positions to convergence,
               !       then the box to convergence, then back -- and each half
               !       undid part of the other's work. The lattice update that
               !       used to live in the box-rescaling section below is part
               !       of this one call now.
               positions_prev(1:3, 1:n_sites) = positions(1:3, 1:n_sites)
               forces_prev(1:3, 1:n_sites) = forces(1:3, 1:n_sites)
               call gradient_descent_positions_and_lattice(positions(1:3, 1:n_sites), &
                                                           velocities(1:3, 1:n_sites), &
                                                           forces(1:3, 1:n_sites), virial(1:3, 1:3), &
                                                           energy, a_box, b_box, c_box, indices, &
                                                           fix_atom(1:3, 1:n_sites), &
                                                           params%gd_box_weight, params%max_opt_step, &
                                                           params%optimize == "gd-box-ortho", &
                                                           md_istep == 0)
               !       Restarts at zero for each relaxation, so that the
               !       gd_istep > 1 guard on the convergence test below means
               !       "this relaxation has taken a step or two" even under mc,
               !       where compute_md is re-entered once per accepted move.
               if (md_istep == 0) gd_istep = 0
               gd_istep = gd_istep + 1
            else
               !       If nothing happens we still update these variables
               positions_prev(1:3, 1:n_sites) = positions(1:3, 1:n_sites)
               forces_prev(1:3, 1:n_sites) = forces(1:3, 1:n_sites)
            end if

        !! ------- option for radiation cascade simulation with electronic stopping

            if (params%electronic_stopping) then
               call electron_stopping_velocity_dependent(md_istep, n_species, params%eel_cut, params%eel_freq_out, &
                                                         velocities(1:3, 1:n_sites), forces(1:3, 1:n_sites), masses(1:n_sites), &
                                                   params%masses_types, time_step, md_time, nrows, allelstopdata, cum_EEL, 'energy')
            end if

        !! -----------------------------------                ******** until here for electronic stopping

        !! ------- option for electronic stopping based on eph model

            if (params%nonadiabatic_processes) then
               call ephlsc%eph_LangevinEnergyDissipation(md_istep, md_time, velocities(1:3, 1:n_sites), &
                                                         positions(1:3, 1:n_sites), time_step, ephfdm)
            end if

        !! -----------------------------------                ******** until here for electronic stopping basd on eph model

            !     Compute kinetic energy from current velocities. Because Velocity Verlet
            !     works with the velocities at t-dt (except for the first time step) we
            !     have to compute the velocities after call Verlet
            E_kinetic = 0.d0
            do i = 1, n_sites
               E_kinetic = E_kinetic + 0.5d0*masses(i)*dot_product(velocities(1:3, i), velocities(1:3, i))
            end do
            instant_temp = 2.d0/3.d0/dfloat(n_sites - 1)/kB*E_kinetic

            !     Instant pressure in bar
            instant_pressure = (kB*dfloat(n_sites - 1)*instant_temp&
                 &+ (virial(1, 1) + virial(2, 2) + virial(3, 3))/3.d0)&
                 &/v_uc*eVperA3tobar
            instant_pressure_tensor(1:3, 1:3) = virial(1:3, 1:3)/v_uc&
                                               &*eVperA3tobar
            do i = 1, 3
               instant_pressure_tensor(i, i) =&
                    & instant_pressure_tensor(i, i) + (kB&
                    &*dfloat(n_sites - 1)*instant_temp)/v_uc*eVperA3tobar
            end do

            call md_write_thermo(params, md_istep, i_nested, md_time, instant_temp, E_kinetic, sum(energies), &
                                 sum(energies_exp), instant_pressure, a_box, b_box, c_box, indices, &
                                 e_thermo_work, e_cm_removed)
            !     Check if we have converged a relaxation calculation
            !     Check if we have converged a relaxation calculation
            if (params%do_md .and. params%optimize == "gd" .and. md_istep > 0 .and. &
                abs(energy - energy_prev) < params%e_tol*dfloat(n_sites) .and. &
                maxval(abs(forces)) < params%f_tol .and. rank == 0) then
               exit_loop = .true.
               if (params%do_mc) exit_loop = .false.
               !     THIS CONDITION ON INSTANT PRESSURE WILL NEED TO BE FINE TUNED, TO ACCOUNT FOR ARBITRARY TARGET PRESSURES
               !     BUT ALSO TO ACCOMMODATE NON-TRICLINIC TARGET BOX SHAPES, WHERE IT MIGHT NOT BE POSSIBLE TO CONVERGE THE
               !     TOTAL PRESSURE BELOW A CERTAIN MINIMUM (DUE TO THE BOX SHAPE CONSTRAINTS)
            else if (params%do_md .and. (params%optimize == "gd-box"&
                 & .or. params%optimize == "gd-box-ortho") .and.&
                 & gd_istep > 1 .and. abs(energy - energy_prev) < params&
                 &%e_tol*dfloat(n_sites) .and. abs(instant_pressure -&
                 & instant_pressure_prev) < params%p_tol .and.&
                 & maxval(abs(forces)) < params%f_tol .and. rank == 0&
                 & ) then
               exit_loop = .true.
               if (params%do_mc) exit_loop = .false.
            end if

            call md_write_frame(params, n_sites, md_istep, md_time, time_step, instant_temp, instant_pressure, &
                                a_box, b_box, c_box, indices, virial, xyz_species, positions_prev, velocities, &
                                forces, energies, masses, local_property_labels, local_properties, fix_atom, &
                                energies_soap, energies_2b, energies_3b, energies_core_pot, energies_vdw, &
                                energies_exp, energies_lp, energies_pdf, energies_sf, energies_xrd, energies_nd, &
                                dipole, local_dipoles, energies_dipole, exit_loop, i_image, filename, string)
            !     If there are pressure/box rescaling operations they happen here
            if (params%scale_box) then
               call box_scaling(positions(1:3, 1:n_sites), a_box(1:3), b_box(1:3), c_box(1:3), &
                                indices, md_istep, params%md_nsteps, params%box_scaling_factor)
            else if (params%barostat == "berendsen") then
               lv(1:3, 1) = a_box(1:3)
               lv(1:3, 2) = b_box(1:3)
               lv(1:3, 3) = c_box(1:3)
               call berendsen_barostat(lv(1:3, 1:3), &
                                       params%p_beg + (params%p_end - params%p_beg)*dfloat(md_istep + 1)/float(params%md_nsteps), &
                                       instant_pressure_tensor, params%barostat_sym, params%tau_p, params%gamma_p, time_step)
               a_box(1:3) = lv(1:3, 1)
               b_box(1:3) = lv(1:3, 2)
               c_box(1:3) = lv(1:3, 3)
               call berendsen_barostat(positions(1:3, 1:n_sites), &
                                       params%p_beg + (params%p_end - params%p_beg)*dfloat(md_istep + 1)/float(params%md_nsteps), &
                                       instant_pressure_tensor, params%barostat_sym, params%tau_p, params%gamma_p, time_step)
            end if
            !     gd-box has no separate box-rescaling stage any more: the
            !     lattice moved with the positions in the single
            !     gradient_descent_positions_and_lattice call above.
            !     If there are thermostating operations they happen here
!           Bracket every thermostat, so the ledger does not depend on which one
!           is in use or on it keeping its own accounting.
            if (md_istep == 0) e_thermo_work = 0.d0
            ek_pre_thermo = 0.d0
            do i = 1, n_sites
               ek_pre_thermo = ek_pre_thermo + 0.5d0*masses(i)*dot_product(velocities(1:3, i), velocities(1:3, i))
            end do
            if (params%thermostat == "berendsen") then
               call get_target_temp(params%t_beg, params%t_end,&
                    & md_istep, params%md_nsteps, params%n_t_hold, &
                    & params%t_hold, target_temp)
               call berendsen_thermostat(velocities(1:3, 1:n_sites), &
                                         target_temp, &
                                         instant_temp, params%tau_t, time_step)
            else if (params%thermostat == "bussi") then
               call get_target_temp(params%t_beg, params%t_end,&
                    & md_istep, params%md_nsteps, params%n_t_hold, &
                    & params%t_hold, target_temp)
               if (E_kinetic > 0.0d0) then
                  velocities(1:3, 1:n_sites) = velocities(1:3, 1:n_sites) &
                                               *dsqrt(resamplekin(E_kinetic, target_temp, &
                                                                  3*n_sites - 3, params%tau_t, time_step)/E_kinetic)
               else
                  velocities(1:3, 1:n_sites) = 0.0d0
               end if
            else if (params%thermostat == "gle" .or. params%thermostat == "langevin") then
               call get_target_temp(params%t_beg, params%t_end,&
                    & md_istep, params%md_nsteps, params%n_t_hold, &
                    & params%t_hold, target_temp)
!              The auxiliary array is (ns,3,n_atoms), so a run that changes the
!              number of atoms -- mc insertion and removal do -- invalidates it.
!              Dropping it here forces the rebuild below rather than leaving a
!              bath sized for the old system, which gle_thermostat would use for
!              as many atoms as it had and silently leave the rest untouched.
!              The new bath is drawn fresh from the stationary distribution,
!              which is the right answer anyway: after an insertion there is no
!              bath history for the atom that just appeared.
               if (gle_state%active .and. gle_state%n_atoms /= n_sites) then
                  call gle_free(gle_state)
                  gle_rebuilt = .true.
               end if
!              Set up on first use rather than in turbogap_setup: n_sites is
!              not known there, and the auxiliary array is sized by it. The
!              same reason mad_ir's setup is lazy.
               if (.not. gle_state%active) then
!                 Only the first setup reads the restart file. A rebuild after
!                 the particle count changed would be offered a file for the old
!                 count, refused, and would say so once per accepted move.
                  call gle_setup(gle_state, params%thermostat, params%gle_a_file, &
                                 params%gle_c_file, params%gle_restart_file, &
                                 params%gle_restart .and. .not. gle_rebuilt, &
                                 params%tau_t, n_sites, &
                                 target_temp, time_step, gle_ok, gle_resumed, gle_msg)
                  if (.not. gle_ok) then
                     write (*, *) "ERROR: ", trim(gle_msg)
                     stop
                  end if
                  if (.not. gle_rebuilt) then
                     call gle_report(gle_state, time_step, target_temp, gle_resumed, gle_msg)
                  end if
               end if
               call gle_thermostat(gle_state, velocities(1:3, 1:n_sites), &
                                   masses(1:n_sites), fix_atom(1:3, 1:n_sites), &
                                   target_temp, time_step, gle_ok, gle_msg)
               if (.not. gle_ok) then
                  write (*, *) "ERROR: ", trim(gle_msg)
                  stop
               end if
!              Persist the bath alongside the trajectory. The auxiliary momenta
!              are state in the same sense the velocities are, and a restart
!              that drops them throws away the correlation between the bath and
!              the atoms -- which for a kernel whose slowest mode outlasts the
!              restart interval is the whole of what the thermostat was doing.
!              Written on the trajectory's own schedule, so the bath on disk is
!              never newer than the positions it belongs to.
               if (params%gle_restart .and. params%write_xyz > 0 .and. &
                   len_trim(params%gle_restart_file) > 0 .and. &
                   trim(params%gle_restart_file) /= "none") then
                  if (modulo(md_istep, params%write_xyz) == 0 .or. &
                      md_istep == params%md_nsteps .or. exit_loop) then
                     call gle_save(gle_state, params%gle_restart_file, gle_ok, gle_msg)
                     if (.not. gle_ok) write (*, *) "WARNING: ", trim(gle_msg)
                  end if
               end if
            end if
            do i = 1, n_sites
               e_thermo_work = e_thermo_work &
                               + 0.5d0*masses(i)*dot_product(velocities(1:3, i), velocities(1:3, i))
            end do
            e_thermo_work = e_thermo_work - ek_pre_thermo
            !     Displacement since the last neighbours build, under the minimum image
            !     of the primitive cell -- the same cell the positions were wrapped into
            !     a few lines up, so that an atom crossing a boundary contributes its
            !     step and not a box length.
            call skin_accumulate(positions(1:3, 1:n_sites), positions_prev(1:3, 1:n_sites), &
                                 reshape([a_box/dfloat(indices(1)), b_box/dfloat(indices(2)), &
                                          c_box/dfloat(indices(3))], [3, 3]), positions_diff)
            rebuild_neighbors_list = .false.
            ! CHECK THIS OUT and fix it at some point
            ! Here we set the neighbors list rebuild to always true if the supercell and the primitive unit cell are not
            ! the same. This is because of how atoms get wrapped around the PBC during MD (they get wrapped around the
            ! primitive unit cell) making the neighbors lists obsolete. This is an issue with wrapping, not with the neighbors
            ! lists. A possible solution would be to wrap around the supercell, instead of the unit cell, to maintain the
            ! internal consistency of the positions(:,:) array, and then do a wrapping around the primitive unit cell for
            ! printing the XYZ coordinates only (i.e., keeping the other wrapping convention internally for positions(:,:))
            if (any(indices > 1)) then
               rebuild_neighbors_list = .true.
            end if
            if (skin_needs_rebuild(positions_diff, params%neighbors_buffer)) then
               rebuild_neighbors_list = .true.
               positions_diff = 0.d0
            end if
            !       We make sure the atoms in the supercell have the same positions and velocities as in the unit cell
            j = 0
            do i2 = 1, indices(1)
               do j2 = 1, indices(2)
                  do k2 = 1, indices(3)
                     do i = 1, n_sites
                        j = j + 1
                        if (j > n_sites) then
                           positions(1:3, j) = positions(1:3, i) + dfloat(i2 - 1)/dfloat(indices(1))*a_box &
                                               + dfloat(j2 - 1)/dfloat(indices(2))*b_box &
                                               + dfloat(k2 - 1)/dfloat(indices(3))*c_box
                           velocities(1:3, j) = velocities(1:3, i)
                        end if
                     end do
                  end do
               end do
            end do
            call time_end(time%md)
         end if
#ifdef _MPIF90
      END IF
#endif

   end subroutine compute_md

!  One line of thermo.log, and its header on the first step. Shared by the
!  rank-0 integrator and the domain one, so the two cannot write different
!  files; the energies come in already summed over every atom.
   subroutine md_write_thermo(params, md_istep, i_nested, md_time, instant_temp, E_kinetic, e_pot, &
                              e_exp, instant_pressure, a_box, b_box, c_box, indices, e_thermo_work, e_cm_removed)
      type(input_parameters), intent(in) :: params
      integer, intent(in) :: md_istep
      integer, intent(in) :: i_nested
      real(dp), intent(in) :: md_time
      real(dp), intent(in) :: instant_temp
      real(dp), intent(in) :: E_kinetic
      real(dp), intent(in) :: e_pot
      real(dp), intent(in) :: e_exp
      real(dp), intent(in) :: instant_pressure
      real(dp), intent(in) :: a_box(1:3)
      real(dp), intent(in) :: b_box(1:3)
      real(dp), intent(in) :: c_box(1:3)
      integer, intent(in) :: indices(1:3)
      real(dp), intent(in) :: e_thermo_work
      real(dp), intent(in) :: e_cm_removed
      character(len=1024) :: thermo_hdr
      real(dp) :: thermo_relerr
      logical :: thermo_has_gle
      logical :: thermo_has_md
      logical :: thermo_has_exp
      logical :: on_interval

      thermo_has_gle = (params%thermostat == "gle" .or. params%thermostat == "langevin")
      thermo_has_md = (params%optimize == "vv")
      thermo_has_exp = (params%do_exp .or. params%valid_ir)
      !     Here we write thermodynamic information -> THIS NEEDS CLEAN UP AND IMPROVEMENT
      if ((md_istep == 0 .and. .not. params%do_nested_sampling) .or. &
          (md_istep == 0 .and. i_nested == 1)) then
         open (unit=10, file="thermo.log", status="unknown")
!              THE HEADER IS BUILT FROM THE SAME CONDITIONS AS THE COLUMNS.
!              It used to be a fixed string while the columns were already
!              conditional, so a do_exp run wrote an E_exp column the header did
!              not name and every column after it was misread by one. Assembling
!              both from the same `if`s is the only arrangement in which they
!              cannot drift apart again.
         thermo_hdr = "#     Step             Time      Temperature"// &
                      "                E_kin                E_pot"
         if (thermo_has_exp) thermo_hdr = trim(thermo_hdr)//"                E_exp"
         thermo_hdr = trim(thermo_hdr)//"             Pressure"
!              The nine lattice columns have never been named in the header.
!              They are named here ONLY when something follows them, because
!              then the alternative is a header whose trailing names sit nine
!              columns left of the data they describe -- worse than no name at
!              all. When nothing follows, the long-standing output is left
!              exactly as it was: naming them would be a cosmetic improvement
!              that changes thermo.log for every existing write_lv deck, and
!              the regression suite compares that file byte for byte.
         if (params%write_lv .and. (thermo_has_exp .or. thermo_has_gle)) &
            thermo_hdr = trim(thermo_hdr)// &
                         "                   ax                  ay                  az"// &
                         "                  bx                  by                  bz"// &
                         "                  cx                  cy                  cz"
!              Appended last, after the lattice block, so that no existing
!              column moves under any combination of flags. A script reading
!              column 3 for the temperature keeps working whatever is switched
!              on.
         if (thermo_has_exp) thermo_hdr = trim(thermo_hdr)// &
                                          "         Dissimilarity             Rel_error"
!              21 characters each, right-justified, which is what 1X,F20.8
!              gives the values below them.
         if (thermo_has_md) thermo_hdr = trim(thermo_hdr)// &
                                         "             E_thermo              E_cmrem               E_cons"
         write (10, "(A)") trim(thermo_hdr)
      else
         open (unit=10, file="thermo.log", status="old", position="append")
      end if
!     Fortran need not short-circuit .and.: no modulo by a zero write_thermo.
      on_interval = .false.
      if (params%write_thermo > 0) on_interval = modulo(md_istep, params%write_thermo) == 0
      if (.not. params%do_mc .and. (md_istep == 0 .or. md_istep == params%md_nsteps .or. on_interval)) then
         !       Organize this better so that the user can have more freedom about what gets printed to thermo.log
         !       There should also be a header preceded by # specifying what gets printed
         if (thermo_has_exp) then
            write (10, "(I10, 1X, F16.4, 1X, F16.4, 1X, F20.8, 1X, F20.8, 1X, F20.8, 1X, F20.8)", advance="no") &
               md_istep, md_time, instant_temp, E_kinetic, e_pot, e_exp, instant_pressure
         else
            write (10, "(I10, 1X, F16.4, 1X, F16.4, 1X, F20.8, 1X, F20.8, 1X, F20.8)", advance="no") &
               md_istep, md_time, instant_temp, E_kinetic, e_pot, instant_pressure
         end if

         if (params%write_lv) then
            write (10, "(1X, 9F20.8)", advance="no") a_box(1:3)/dfloat(indices(1)), &
               b_box(1:3)/dfloat(indices(2)), &
               c_box(1:3)/dfloat(indices(3))
         end if
!              HOW FAR THE PREDICTION IS FROM THE EXPERIMENT, which the energy
!              alone does not say. exp_energy_scales is ramped through a MAD
!              run, so E_exp mixes the size of the mismatch with the price
!              currently charged for it and can fall while the agreement gets
!              worse. Dissimilarity is sum (y_pred - y_exp)^2 over every
!              observable with no scale on it; Rel_error is its square root
!              relative to the experiment's own norm, which is dimensionless and
!              so comparable between observables and between runs.
         if (thermo_has_exp) then
            if (exp_dissim_ref > 0.d0) then
               thermo_relerr = dsqrt(exp_dissimilarity/exp_dissim_ref)
            else
               thermo_relerr = 0.d0
            end if
            write (10, "(1X, ES21.8, 1X, ES21.8)", advance="no") &
               exp_dissimilarity, thermo_relerr
         end if
!              THE THERMOSTAT'S ENERGY LEDGER. A generalized Langevin run does
!              not conserve E_pot + E_kin and is not meant to; what it conserves
!              is that minus the work the bath has done. E_thermo is the running
!              total the thermostat has put in (positive) or taken out, and
!              E_cons is the combination that should be flat. A drift in E_cons
!              is an integration problem; a drift in E_pot + E_kin alone is just
!              the thermostat doing its job, and without this column the two are
!              indistinguishable.
         if (thermo_has_md) then
            write (10, "(1X, F20.8, 1X, F20.8, 1X, F20.8)", advance="no") &
               e_thermo_work, e_cm_removed, &
               e_pot + E_kinetic - e_thermo_work + e_cm_removed
         end if
         !       Further printouts should go here
         !       <<HERE>>
         !
         !       This is to make the pointer advance
         write (10, *)
      end if
      close (10)
   end subroutine md_write_thermo

!  A frame of trajectory_out.xyz, or of a nested-sampling walker, on the steps
!  that write one. Shared by both integrators; the arrays are whole-system.
   subroutine md_write_frame(params, n_sites, md_istep, md_time, time_step, instant_temp, instant_pressure, &
                             a_box, b_box, c_box, indices, virial, xyz_species, positions_prev, velocities, &
                             forces, energies, masses, local_property_labels, local_properties, fix_atom, &
                             energies_soap, energies_2b, energies_3b, energies_core_pot, energies_vdw, &
                             energies_exp, energies_lp, energies_pdf, energies_sf, energies_xrd, energies_nd, &
                             dipole, local_dipoles, energies_dipole, exit_loop, i_image, filename, string)
      type(input_parameters), intent(in) :: params
      integer, intent(in) :: n_sites
      integer, intent(in) :: md_istep
      real(dp), intent(in) :: md_time
      real(dp), intent(in) :: time_step
      real(dp), intent(in) :: instant_temp
      real(dp), intent(in) :: instant_pressure
      real(dp), intent(in) :: a_box(1:3)
      real(dp), intent(in) :: b_box(1:3)
      real(dp), intent(in) :: c_box(1:3)
      integer, intent(in) :: indices(1:3)
      real(dp), intent(in) :: virial(1:3, 1:3)
      character*8, allocatable, intent(in) :: xyz_species(:)
      real(dp), allocatable, intent(inout) :: positions_prev(:, :)
      real(dp), allocatable, intent(in) :: velocities(:, :)
      real(dp), allocatable, intent(in) :: forces(:, :)
      real(dp), allocatable, intent(in) :: energies(:)
      real(dp), allocatable, intent(in) :: masses(:)
      character*1024, allocatable, intent(in) :: local_property_labels(:)
      real(dp), allocatable, intent(in) :: local_properties(:, :)
      logical, allocatable, intent(in) :: fix_atom(:, :)
      real(dp), allocatable, intent(in) :: energies_soap(:)
      real(dp), allocatable, intent(in) :: energies_2b(:)
      real(dp), allocatable, intent(in) :: energies_3b(:)
      real(dp), allocatable, intent(in) :: energies_core_pot(:)
      real(dp), allocatable, intent(in) :: energies_vdw(:)
      real(dp), allocatable, intent(in) :: energies_exp(:)
      real(dp), allocatable, intent(in) :: energies_lp(:)
      real(dp), allocatable, intent(in) :: energies_pdf(:)
      real(dp), allocatable, intent(in) :: energies_sf(:)
      real(dp), allocatable, intent(in) :: energies_xrd(:)
      real(dp), allocatable, intent(in) :: energies_nd(:)
      real(dp), intent(in) :: dipole(1:3)
      real(dp), allocatable, intent(in) :: local_dipoles(:, :)
      real(dp), allocatable, intent(in) :: energies_dipole(:)
      logical, intent(in) :: exit_loop
      integer, intent(in) :: i_image
      character*1024, intent(inout) :: filename
      character*1024, intent(inout) :: string
      character*64 :: cjunk

      !     We write out the trajectory file. We write positions_prev which is the one for which we have computed
      !     the properties. positions_prev and velocities are synchronous
      if ((md_istep == 0 .and. .not. params%do_nested_sampling) .or. &
          (md_istep == params%md_nsteps .and. .not. params%do_nested_sampling) &
          .or. (modulo(md_istep, params%write_xyz) == 0 .and. .not. params%do_nested_sampling) .or. &
          exit_loop) then
         call wrap_pbc(positions_prev(1:3, 1:n_sites), a_box&
              &/dfloat(indices(1)), b_box/dfloat(indices(2)),&
              & c_box/dfloat(indices(3)))
         call get_xyz_energy_string(energies_soap, energies_2b,&
              & energies_3b, energies_core_pot, energies_vdw, energies_exp&
              &, energies_lp, energies_pdf, energies_sf, energies_xrd, energies_nd,&
              & params%valid_pdf, params%valid_sf, params%valid_xrd, params%valid_nd, params%do_pair_distribution,&
              & params%do_structure_factor, params%do_xrd, params%do_nd, string,&
              & params%do_dipole, dipole, energies_dipole)

         call write_extxyz(n_sites, md_istep, md_time, time_step,&
              & instant_temp, instant_pressure, a_box&
              &/dfloat(indices(1)), b_box/dfloat(indices(2)),&
              & c_box/dfloat(indices(3)), virial, xyz_species,&
              & positions_prev(1:3, 1:n_sites), velocities,&
              & forces, energies(1:n_sites), masses, params&
              &%write_property, params%write_array_property,&
              & params%write_local_properties,&
              & local_property_labels, local_properties,&
              & fix_atom(1:3, 1:n_sites), "trajectory_out.xyz", string, &
              & md_istep == 0, params%do_dipole, local_dipoles(1:3, 1:n_sites))
      else if (md_istep == params%md_nsteps .and. params%do_nested_sampling) then
         write (cjunk, '(I8)') i_image
         write (filename, '(A,A,A)') "walkers/", trim(adjustl(cjunk)), ".xyz"
         call wrap_pbc(positions_prev(1:3, 1:n_sites), &
                       a_box/dfloat(indices(1)), b_box/dfloat(indices(2)), c_box/dfloat(indices(3)))
         call get_xyz_energy_string(energies_soap, energies_2b,&
              & energies_3b, energies_core_pot, energies_vdw, energies_exp&
              &, energies_lp, energies_pdf, energies_sf, energies_xrd, energies_nd,&
              & params%valid_pdf, params%valid_sf, params%valid_xrd, params%valid_nd, params%do_pair_distribution,&
              & params%do_structure_factor, params%do_xrd, params%do_nd, string,&
              & params%do_dipole, dipole, energies_dipole)

         call write_extxyz(n_sites, md_istep, md_time, time_step, instant_temp, instant_pressure, &
              a_box/dfloat(indices(1)), b_box/dfloat(indices(2)), c_box/dfloat(indices(3)), &
              virial, xyz_species, &
              positions_prev(1:3, 1:n_sites), velocities, &
              forces, energies(1:n_sites), masses, &
              params%write_property, params%write_array_property&
              &, params%write_local_properties,&
              & local_property_labels, local_properties,&
              & fix_atom(1:3, 1:n_sites), filename, string, .true.,&
              & params%do_dipole, local_dipoles(1:3, 1:n_sites))

      end if
   end subroutine md_write_frame

!  Rank 0 draws the starting velocities on the first MD step, if asked to.
   subroutine md_prepare_velocities(dyn, state, params, loop, comm)
      type(dynamics_t), intent(inout) :: dyn
      type(state_t), intent(inout) :: state
      type(input_parameters), intent(in) :: params
      type(loop_t), intent(in) :: loop
      type(comm_t), intent(in) :: comm

      if (comm%rank == 0) then
         if (params%randomize_velocities .and. loop%md_istep == 0) then
            call randomize_velocities(state%velocities, state%n_sites, dyn%E_kinetic, state%masses, dyn%instant_temp, &
                                      params%t_beg, &
                                      params%velocity_distribution)
         end if
      end if
   end subroutine md_prepare_velocities

!  One step of the integrator on rank 0. Nested sampling drives it too, which
!  is why the walker indices come in.
   subroutine md_step(dyn, state, res, nl, model, params, loop, i_image, i_nested, comm, time, dom)
      type(dynamics_t), intent(inout) :: dyn
      type(state_t), intent(inout) :: state
      type(results_t), intent(inout) :: res
      type(neighbors_t), intent(inout) :: nl
      type(model_t), intent(inout) :: model
      type(input_parameters), intent(inout) :: params
      type(loop_t), intent(inout) :: loop
      integer, intent(inout) :: i_image
      integer, intent(inout) :: i_nested
      type(comm_t), intent(in) :: comm
      type(times_t), intent(inout) :: time
      type(domain_t), intent(in) :: dom
      character*1024 :: filename
      character*1024 :: string
      integer :: ierr
      integer :: n_pos

      if (domain_integrating(dom)) then
         call md_step_domain(dyn, state, res, nl, model, params, loop, comm, dom, time)
         return
      end if
      call compute_md(params, comm%rank, ierr, state%n_sites, model%n_species, loop%md_istep, dyn%md_time, dyn%time_step, &
                      state%positions, state%positions_prev, state%positions_diff, state%velocities, res%forces, &
                      state%forces_prev, state%masses, &
                      dyn%masses_types, nl%xyz, state%xyz_species, state%a_box, state%b_box, state%c_box, state%indices, &
                      state%v_uc, res%virial, res%energy, &
                      res%energy_prev, res%energies, res%energies_soap, res%energies_2b, res%energies_3b, &
                      res%energies_core_pot, &
                      res%energies_vdw, res%energies_lp, res%energies_exp, res%energies_pdf, res%energies_sf, res%energies_xrd, &
                      res%energies_nd, res%local_properties, model%local_property_labels, dyn%instant_temp, &
                      dyn%instant_pressure, dyn%instant_pressure_prev, dyn%e_kin, dyn%e_kinetic, dyn%kb, dyn%evpera3tobar, &
                      state%fix_atom, loop%exit_loop, nl%rebuild_neighbors_list, i_image, i_nested, n_pos, dyn%nrows, &
                      filename, string, dyn%allelstopdata, dyn%ephbeta, dyn%ephfdm, dyn%ephlsc, time, &
                      dyn%cum_eel, dyn%gd_istep, &
                      dyn%target_temp, dyn%time_step_prev, res%dipole, res%local_dipoles, res%energies_dipole)
   end subroutine md_step

!  dd_integrate = domain: one velocity-Verlet step on each domain's owned
!  atoms, run on the domain roots. Every sum over atoms is taken over all
!  domains. thermo.log and the trajectory frames are written by rank 0 through
!  the same routines as the rank-0 integrator, the frames from arrays gathered
!  for the purpose; the random draw of the Bussi thermostat is made once, on
!  rank 0, as it is there. The Berendsen barostat and box scaling act on the
!  cell on every rank and on each root's owned atoms, from the whole system's
!  pressure. domain_configure lets only what this supports through: velocity
!  Verlet with no, Berendsen or Bussi thermostat.
   subroutine md_step_domain(dyn, state, res, nl, model, params, loop, comm, dom, time)
      type(dynamics_t), intent(inout) :: dyn
      type(state_t), intent(inout) :: state
      type(results_t), intent(inout) :: res
      type(neighbors_t), intent(inout) :: nl
      type(model_t), intent(in) :: model
      type(input_parameters), intent(inout) :: params
      type(loop_t), intent(inout) :: loop
      type(comm_t), intent(in) :: comm
      type(domain_t), intent(in) :: dom
      type(times_t), intent(inout) :: time
!     The ledgers of compute_md, kept the same way across steps.
      real(dp), save :: e_cm_removed = 0.d0
      real(dp), save :: e_thermo_work = 0.d0
      real(dp) :: a(1:3)
      real(dp) :: b(1:3)
      real(dp) :: c(1:3)
      real(dp) :: momentum(1:3)
      real(dp) :: total_mass
      real(dp) :: ek_pre
      real(dp) :: e_pot
      real(dp) :: e_exp
      real(dp) :: f
      real(dp) :: p_target
      real(dp) :: p_tensor(1:3, 1:3)
      real(dp) :: lv(1:3, 1:3)
      real(dp) :: d(1:2)
      real(dp), allocatable :: all_d(:)
      real(dp) :: d1
      real(dp) :: d2
      logical :: rebuild
      logical :: write_frame
      integer :: n
      integer :: n_total
      integer :: i
      integer :: k

      n = 0
      if (dom%legacy%local%rank == 0) n = dom%legacy%n_owned
      n_total = dom%legacy%n_global
      a = state%a_box/dfloat(state%indices(1))
      b = state%b_box/dfloat(state%indices(2))
      c = state%c_box/dfloat(state%indices(3))

      call time_start(time%md)
      if (loop%md_istep > 0) then
         dyn%md_time = dyn%md_time + dyn%time_step
      else
         dyn%md_time = 0.d0
         dyn%time_step = params%md_step
      end if
      call wrap_pbc(state%positions(1:3, 1:n), a, b, c)

!     The centre-of-mass drift, over the whole system.
      if (loop%md_istep == 0) e_cm_removed = 0.d0
      ek_pre = kinetic_energy(comm, state, n)
      momentum = 0.d0
      total_mass = 0.d0
      do i = 1, n
         momentum = momentum + state%masses(i)*state%velocities(1:3, i)
         total_mass = total_mass + state%masses(i)
      end do
      do k = 1, 3
         call comm_sum_all(comm, momentum(k))
      end do
      call comm_sum_all(comm, total_mass)
      !$omp parallel do default(shared) schedule(static) private(i)
      do i = 1, n
         state%velocities(1:3, i) = state%velocities(1:3, i) - momentum/total_mass
      end do
      !$omp end parallel do
      e_cm_removed = e_cm_removed - kinetic_energy(comm, state, n) + ek_pre

      call velocity_verlet(state%positions(1:3, 1:n), state%positions_prev(1:3, 1:n), state%velocities(1:3, 1:n), &
                           res%forces(1:3, 1:n), state%forces_prev(1:3, 1:n), state%masses(1:n), dyn%time_step, &
                           dyn%time_step_prev, loop%md_istep == 0, a, b, c, state%fix_atom(1:3, 1:n))

      dyn%E_kinetic = kinetic_energy(comm, state, n)
      dyn%instant_temp = 2.d0/3.d0/dfloat(n_total - 1)/dyn%kB*dyn%E_kinetic
      dyn%instant_pressure = (dyn%kB*dfloat(n_total - 1)*dyn%instant_temp &
                              + (res%virial(1, 1) + res%virial(2, 2) + res%virial(3, 3))/3.d0)/state%v_uc*dyn%eVperA3tobar

      e_pot = sum(res%energies(1:n))
      e_exp = sum(res%energies_exp(1:n))
      call comm_sum_all(comm, e_pot)
      call comm_sum_all(comm, e_exp)
      if (comm%rank == 0) then
         call md_write_thermo(params, loop%md_istep, 0, dyn%md_time, dyn%instant_temp, dyn%E_kinetic, e_pot, &
                              e_exp, dyn%instant_pressure, state%a_box, state%b_box, state%c_box, state%indices, &
                              e_thermo_work, e_cm_removed)
      end if

      write_frame = loop%md_istep == 0 .or. loop%md_istep == params%md_nsteps .or. &
                    modulo(loop%md_istep, params%write_xyz) == 0 .or. loop%exit_loop
      if (write_frame) call write_frame_gathered(dyn, state, res, model, params, loop, comm, dom)

!     The barostat, where and as compute_md applies it.
      if (params%scale_box) then
         call box_scaling(state%positions(1:3, 1:n), state%a_box(1:3), state%b_box(1:3), state%c_box(1:3), &
                          state%indices, loop%md_istep, params%md_nsteps, params%box_scaling_factor)
      else if (params%barostat == "berendsen") then
         p_tensor(1:3, 1:3) = res%virial(1:3, 1:3)/state%v_uc*dyn%eVperA3tobar
         do k = 1, 3
            p_tensor(k, k) = p_tensor(k, k) + (dyn%kB*dfloat(n_total - 1)*dyn%instant_temp)/state%v_uc*dyn%eVperA3tobar
         end do
         p_target = params%p_beg + (params%p_end - params%p_beg)*dfloat(loop%md_istep + 1)/float(params%md_nsteps)
         lv(1:3, 1) = state%a_box(1:3)
         lv(1:3, 2) = state%b_box(1:3)
         lv(1:3, 3) = state%c_box(1:3)
         call berendsen_barostat(lv(1:3, 1:3), p_target, p_tensor, params%barostat_sym, params%tau_p, params%gamma_p, &
                                 dyn%time_step)
         state%a_box(1:3) = lv(1:3, 1)
         state%b_box(1:3) = lv(1:3, 2)
         state%c_box(1:3) = lv(1:3, 3)
         call berendsen_barostat(state%positions(1:3, 1:n), p_target, p_tensor, params%barostat_sym, params%tau_p, &
                                 params%gamma_p, dyn%time_step)
      end if
      a = state%a_box/dfloat(state%indices(1))
      b = state%b_box/dfloat(state%indices(2))
      c = state%c_box/dfloat(state%indices(3))

!     Thermostat, bracketed for the energy ledger as compute_md does. The
!     velocities are those E_kinetic was summed over; without a thermostat
!     neither sum is taken again.
      if (loop%md_istep == 0) e_thermo_work = 0.d0
      ek_pre = dyn%E_kinetic
      if (params%thermostat == "berendsen") then
         call get_target_temp(params%t_beg, params%t_end, loop%md_istep, params%md_nsteps, params%n_t_hold, &
                              params%t_hold, dyn%target_temp)
         call berendsen_thermostat(state%velocities(1:3, 1:n), dyn%target_temp, dyn%instant_temp, params%tau_t, &
                                   dyn%time_step)
      else if (params%thermostat == "bussi") then
         call get_target_temp(params%t_beg, params%t_end, loop%md_istep, params%md_nsteps, params%n_t_hold, &
                              params%t_hold, dyn%target_temp)
         f = 0.d0
         if (comm%rank == 0 .and. dyn%E_kinetic > 0.d0) then
            f = dsqrt(resamplekin(dyn%E_kinetic, dyn%target_temp, 3*n_total - 3, params%tau_t, dyn%time_step) &
                      /dyn%E_kinetic)
         end if
         call comm_bcast(comm, f)
         state%velocities(1:3, 1:n) = state%velocities(1:3, 1:n)*f
      end if
      if (params%thermostat == "berendsen" .or. params%thermostat == "bussi") &
         e_thermo_work = e_thermo_work + kinetic_energy(comm, state, n) - ek_pre

!     The skin test, over every atom: the two largest displacements anywhere.
      call skin_accumulate(state%positions(1:3, 1:n), state%positions_prev(1:3, 1:n), reshape([a, b, c], [3, 3]), &
                           state%positions_diff(1:3, 1:n))
      call skin_two_largest(state%positions_diff(1:3, 1:n), d(1), d(2))
      allocate (all_d(1:2*comm%size))
      call comm_gather(comm, d, 2, all_d)
      if (comm%rank == 0) then
         d1 = 0.d0
         d2 = 0.d0
         do i = 1, size(all_d)
            if (all_d(i) > d1) then
               d2 = d1
               d1 = all_d(i)
            else if (all_d(i) > d2) then
               d2 = all_d(i)
            end if
         end do
         rebuild = (params%neighbors_buffer <= 0.d0) .or. (d1 + d2 >= params%neighbors_buffer)
      end if
      call comm_bcast(comm, rebuild)
      if (rebuild) state%positions_diff(1:3, 1:n) = 0.d0
      nl%rebuild_neighbors_list = rebuild
      call time_end(time%md)
   end subroutine md_step_domain

!  Kinetic energy of the whole system, from each root's owned atoms.
   function kinetic_energy(comm, state, n) result(ek)
      type(comm_t), intent(in) :: comm
      type(state_t), intent(in) :: state
      integer, intent(in) :: n
      real(dp) :: ek
      integer :: i

      ek = 0.d0
      do i = 1, n
         ek = ek + 0.5d0*state%masses(i)*dot_product(state%velocities(1:3, i), state%velocities(1:3, i))
      end do
      call comm_sum_all(comm, ek)
   end function kinetic_energy

!  A trajectory frame from the domains: the owned sites' data in global
!  order on rank 0, written there by md_write_frame as the rank-0 integrator
!  writes it.
   subroutine write_frame_gathered(dyn, state, res, model, params, loop, comm, dom)
      type(dynamics_t), intent(in) :: dyn
      type(state_t), intent(in) :: state
      type(results_t), intent(in) :: res
      type(model_t), intent(in) :: model
      type(input_parameters), intent(in) :: params
      type(loop_t), intent(in) :: loop
      type(comm_t), intent(in) :: comm
      type(domain_t), intent(in) :: dom
      integer, parameter :: N_FIXED = 30
      real(dp), allocatable :: owned(:, :)
      real(dp), allocatable :: out(:, :)
      real(dp), allocatable :: pos(:, :)
      real(dp), allocatable :: vel(:, :)
      real(dp), allocatable :: frc(:, :)
      real(dp), allocatable :: ene(:)
      real(dp), allocatable :: mass(:)
      real(dp), allocatable :: lp(:, :)
      real(dp), allocatable :: dip(:, :)
      real(dp), allocatable :: edip(:)
      real(dp), allocatable :: fam(:, :)
      real(dp), allocatable :: e_soap(:)
      real(dp), allocatable :: e_2b(:)
      real(dp), allocatable :: e_3b(:)
      real(dp), allocatable :: e_cp(:)
      real(dp), allocatable :: e_vdw(:)
      real(dp), allocatable :: e_exp(:)
      real(dp), allocatable :: e_lp(:)
      real(dp), allocatable :: e_pdf(:)
      real(dp), allocatable :: e_sf(:)
      real(dp), allocatable :: e_xrd(:)
      real(dp), allocatable :: e_nd(:)
      character*8, allocatable :: xyz_species(:)
      logical, allocatable :: fix(:, :)
      character*1024 :: filename
      character*1024 :: string
      integer :: n
      integer :: n_total
      integer :: n_lp
      integer :: nv
      integer :: i

      n = dom%legacy%n_owned
      n_total = dom%legacy%n_global
      n_lp = 0
      if (allocated(res%local_properties)) n_lp = size(res%local_properties, 2)
      nv = N_FIXED + n_lp
      allocate (owned(1:nv, 1:max(n, 1)))
      if (dom%legacy%local%rank == 0) then
         do i = 1, n
            owned(1:3, i) = state%positions_prev(1:3, i)
            owned(4:6, i) = state%velocities(1:3, i)
            owned(7:9, i) = res%forces(1:3, i)
            owned(10, i) = res%energies(i)
            owned(11, i) = state%masses(i)
            owned(12:14, i) = merge(1.d0, 0.d0, state%fix_atom(1:3, i))
            owned(15, i) = transfer(state%xyz_species(i), 0.d0)
            owned(16, i) = res%energies_soap(i)
            owned(17, i) = res%energies_2b(i)
            owned(18, i) = res%energies_3b(i)
            owned(19, i) = res%energies_core_pot(i)
            owned(20, i) = res%energies_vdw(i)
            owned(21, i) = res%energies_exp(i)
            owned(22, i) = res%energies_lp(i)
            owned(23:25, i) = res%local_dipoles(1:3, i)
            owned(26, i) = res%energies_dipole(i)
            if (n_lp > 0) owned(N_FIXED + 1:nv, i) = res%local_properties(i, 1:n_lp)
         end do
!        The observables' energies, which a decomposed run integrating on its
!        domains now carries; 0 for an observable that is off.
         owned(27:30, 1:n) = 0.d0
         if (allocated(res%energies_pdf)) owned(27, 1:n) = res%energies_pdf(1:n)
         if (allocated(res%energies_sf)) owned(28, 1:n) = res%energies_sf(1:n)
         if (allocated(res%energies_xrd)) owned(29, 1:n) = res%energies_xrd(1:n)
         if (allocated(res%energies_nd)) owned(30, 1:n) = res%energies_nd(1:n)
      end if
      if (comm%rank == 0) then
         allocate (out(1:nv, 1:n_total))
      else
         allocate (out(1:nv, 1))
      end if
      call legacy_gather(dom%legacy, comm, owned, out)
      if (comm%rank /= 0) return

      pos = out(1:3, :)
      vel = out(4:6, :)
      frc = out(7:9, :)
      ene = out(10, :)
      mass = out(11, :)
      fix = out(12:14, :) > 0.5d0
      allocate (xyz_species(1:n_total))
      do i = 1, n_total
         xyz_species(i) = transfer(out(15, i), xyz_species(i))
      end do
      fam = out(16:22, :)
      e_soap = fam(1, :)
      e_2b = fam(2, :)
      e_3b = fam(3, :)
      e_cp = fam(4, :)
      e_vdw = fam(5, :)
      e_exp = fam(6, :)
      e_lp = fam(7, :)
      dip = out(23:25, :)
      edip = out(26, :)
      e_pdf = out(27, :)
      e_sf = out(28, :)
      e_xrd = out(29, :)
      e_nd = out(30, :)
      allocate (lp(1:n_total, 1:max(n_lp, 1)))
      do i = 1, n_lp
         lp(:, i) = out(N_FIXED + i, :)
      end do
      call md_write_frame(params, n_total, loop%md_istep, dyn%md_time, dyn%time_step, dyn%instant_temp, &
                          dyn%instant_pressure, state%a_box, state%b_box, state%c_box, state%indices, res%virial, &
                          xyz_species, pos, vel, frc, ene, mass, model%local_property_labels, lp, fix, &
                          e_soap, e_2b, e_3b, e_cp, e_vdw, e_exp, e_lp, e_pdf, e_sf, e_xrd, e_nd, &
                          res%dipole, dip, edip, loop%exit_loop, 0, filename, string)
   end subroutine write_frame_gathered

end module turbogap_md
