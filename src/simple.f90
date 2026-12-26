module simple
    use util, only: c, e_charge, p_mass, ev, ion_mass, twopi
  use new_vmec_stuff_mod, only : netcdffile, multharm, ns_s, ns_tp, &
                                 vmec_B_scale, vmec_RZ_scale

  use parmot_mod, only : rmu, ro0
  use velo_mod,   only : isw_field_type
  use field_can_mod, only : field_can_t
  use orbit_symplectic, only : symplectic_integrator_t, multistage_integrator_t, &
    orbit_sympl_init, orbit_timestep_sympl
  use field, only : vmec_field_t
  use field_can_mod, only : eval_field => evaluate, init_field_can, field_can_t, get_val
  use orbit_fo_boris, only : fo_state_t, fo_init, fo_step, fo_to_gc
  use diag_mod, only : icounter
  use chamb_sub, only : chamb_can

  implicit none

  ! Define real(dp) kind parameter
  integer, parameter :: dp = kind(1.0d0)
save

public

  integer, parameter :: ORBIT_FO_LOSS = 2
  integer, parameter :: ORBIT_FO_NUMERICAL = 3

    type :: tracer_t
        real(dp) :: fper
        real(dp) :: dtau, dtaumin, v0
        integer          :: n_e, n_d

        ! integmode: 0 = RK, 1 = Euler1, 2 = Euler2, 3 = Midpoint, 4-7 = Gauss1-4,
        ! 15 = Lobatto3, 20 = Gauss-Radau, 21 = Bulirsch-Stoer, 22 = Cash-Karp,
        ! 23 = RK4 (fixed step, energy restored), 24 = TDRK (fixed step), 25 = TDRK (adaptive)
        integer :: integmode = 0
        real(dp) :: relerr

        type(field_can_t) :: f
        type(symplectic_integrator_t) :: si
        type(multistage_integrator_t) :: mi
        type(fo_state_t) :: fo   ! full-orbit Boris state (orbit_model=ORBIT_FULL_ORBIT)
    end type tracer_t

  interface tstep
      module procedure timestep
      module procedure timestep_z
      module procedure timestep_sympl_z
   end interface tstep

  public :: encode_symplectic_state

contains

  subroutine encode_symplectic_state(f, z0, zsympl, h0, jperp, psi_star)
    !> Convert the public GC state to the normalization used by the symplectic
    !> Hamiltonian. This is the single source of truth used by initialization,
    !> reseeding, and the invariant API.
    type(field_can_t), intent(inout) :: f
    real(dp), intent(in) :: z0(:)
    real(dp), intent(out) :: zsympl(4)
    real(dp), intent(out), optional :: h0, jperp, psi_star

    real(dp) :: jperp_local, psi_star_local

    call eval_field(f, z0(1), z0(2), z0(3), 0)
    jperp_local = z0(4)**2*(1.0_dp - z0(5)**2)/f%Bmod
    psi_star_local = f%Aph + ro0*z0(4)*z0(5)*f%hph

    f%mu = jperp_local
    f%ro0 = ro0/sqrt(2.0_dp)
    f%vpar = z0(4)*z0(5)*sqrt(2.0_dp)
    zsympl(1:3) = z0(1:3)
    zsympl(4) = f%vpar*f%hph + f%Aph/f%ro0

    if (present(h0)) h0 = z0(4)**2
    if (present(jperp)) jperp = jperp_local
    if (present(psi_star)) psi_star = psi_star_local
  end subroutine encode_symplectic_state


  subroutine init_vmec(vmec_file, ans_s, ans_tp, amultharm, fper)
    use spline_vmec_sub, only : spline_vmec_data, volume_and_B00
    use vmecin_sub, only : stevvo

    character(*), intent(in) :: vmec_file
    integer, intent(in) :: ans_s, ans_tp, amultharm
    real(dp), intent(out) :: fper

    integer             :: L1i
    real(dp)    :: RT0, R0i, cbfi, bz0i, bf0, volume, B00

    ! TODO: Remove side effects
    netcdffile = vmec_file
    ns_s = ans_s
    ns_tp = ans_tp
    multharm = amultharm

    call spline_vmec_data ! initialize splines for VMEC field
    call stevvo(RT0, R0i, L1i, cbfi, bz0i, bf0) ! initialize periods and major radius
    fper = twopi/dble(L1i)   !<= field period
    print *, 'R0 = ', RT0, ' cm, fper = ', fper
    call volume_and_B00(volume,B00)
    print *,'volume = ',volume,' cm^3,  B_00 = ',B00,' G'
  end subroutine init_vmec


  subroutine init_params(self, Z_charge, m_mass, E_kin, npoints, store_step, relerr)
    ! Initializes normalization for velocity and Larmor radius based on kinetic energy
    ! of plasma particles (= temperature for thermal particles).
    use new_vmec_stuff_mod, only : rmajor

    type(tracer_t) :: self
    integer, intent(in), optional :: Z_charge, m_mass
    real(dp), intent(in), optional :: E_kin
    integer, intent(in), optional :: npoints  ! Integrator resolution. Number of
    ! integration points for strongly passing particles around the torus

    integer, intent(in), optional :: store_step       ! Store every X timesteps
    real(dp), intent(in), optional :: relerr  ! Relative error
        real(dp) :: mass

    if (present(Z_charge)) self%n_e = Z_charge
    if (present(m_mass)) self%n_d = m_mass
    if (present(relerr)) self%relerr = relerr

    ! Neglect relativistic effects by large inverse relativistic temperature
    rmu=1d8

    ! Reference velocity and normalized Larmor radius
        mass = ion_mass(real(self%n_d, dp), self%n_e)*p_mass
    if (present(E_kin)) then
            self%v0 = sqrt(2.d0*E_kin*ev/mass)
    else
            self%v0 = sqrt(2.d0*3.5d6*ev/mass)
    end if

    ! Larmor radius times magnetic field:
        ro0 = self%v0*mass*c/(self%n_e*e_charge)

    if (present(npoints)) then
      self%dtaumin=twopi*rmajor*1.0d2/npoints
    else
      self%dtaumin=twopi*rmajor*1.0d2/256.0d0
    end if

   ! timestep where to get results
    if (present(store_step)) then
      self%dtau = store_step*self%dtaumin
    else
      self%dtau = self%dtaumin
    end if

  end subroutine init_params

  subroutine init_sympl(si, f, z0, dtau, dtaumin, rtol_init, mode_init)
    !
    type(symplectic_integrator_t), intent(inout) :: si
    type(field_can_t), intent(inout) :: f
    real(dp), intent(in) :: z0(:)
    real(dp), intent(in) :: dtau, dtaumin
    real(dp), intent(in) :: rtol_init
    integer, intent(in) :: mode_init ! 1 = expl.-impl. Euler, 2 = impl.-expl. Euler, 3 = Midpoint

    real(dp) :: z(4)

    if(min(dabs(mod(dtau, dtaumin)), dabs(mod(dtau, dtaumin)-dtaumin)) > 1d-9*dtaumin) then
      print *, 'dtau = ', dtau, ' dtaumin = ', dtaumin
      error stop 'orbit_sympl_init - error: dtau/dtaumin not integer'
    endif

    ! Initialize symplectic integrator
    si%pabs = z0(4)
    call encode_symplectic_state(f, z0, z)

    ! factor 1/sqrt(2) due to velocity normalisation different from other modules
    call orbit_sympl_init(si, f, z, dtaumin/dsqrt(2d0), nint(dtau/dtaumin), &
                          rtol_init, mode_init)
  end subroutine init_sympl

  subroutine reseed_sympl(si, f, z0, momentum_reference)
    !> Re-seed one particle's symplectic state from standard GC coordinates.
    !>
    !> Unlike init_sympl/orbit_sympl_init this routine does not select the
    !> module-global integration procedure. It is therefore safe to call from
    !> an OpenMP worker after a local RK recovery step: every write is confined
    !> to the caller's per-particle integrator and field objects.
    type(symplectic_integrator_t), intent(inout) :: si
    type(field_can_t), intent(inout) :: f
    real(dp), intent(in) :: z0(:)
    real(dp), intent(in), optional :: momentum_reference
    real(dp) :: z_seed(size(z0))

    z_seed = z0
    if (present(momentum_reference)) z_seed(4) = momentum_reference
    si%pabs = z_seed(4)
    call encode_symplectic_state(f, z_seed, si%z)
    call get_val(f, si%z(4))
    si%pthold = f%pth
    si%last_step_fraction = 1.d0
    si%last_event_radial_residual = 0.d0
    si%last_event_fraction_width = 0.d0
  end subroutine reseed_sympl

    subroutine symplectic_recovery_coordinates(si, f, z)
        type(symplectic_integrator_t), intent(in) :: si
        type(field_can_t), intent(in) :: f
        real(dp), intent(out) :: z(5)
        type(field_can_t) :: physical_field

        physical_field = f
        z(1:3) = si%z(1:3)
        call eval_field(physical_field, z(1), z(2), z(3), 0)
        call get_val(physical_field, si%z(4))
        z(4) = sqrt(physical_field%mu*physical_field%Bmod + &
                    0.5_dp*physical_field%vpar**2)
        z(5) = physical_field%vpar/(sqrt(2.0_dp)*z(4))
        ! The decoded Euler energy carries the map's bounded per-step error;
        ! seeding RK with it lets repeated recoveries random-walk the energy.
        call project_momentum_keep_mu(physical_field%mu, physical_field%Bmod, &
                                      si%pabs, z)
    end subroutine symplectic_recovery_coordinates

    pure subroutine project_momentum_keep_mu(mu, bmod, momentum, z)
        real(dp), intent(in) :: mu, bmod, momentum
        real(dp), intent(inout) :: z(5)

        ! With mu*B above the reference energy no pitch on that shell keeps
        ! mu; keep the carried state, whose momentum the caller validates.
        if (mu*bmod > momentum**2) return
        z(4) = momentum
        z(5) = sign(sqrt(1.0_dp - mu*bmod/momentum**2), z(5))
    end subroutine project_momentum_keep_mu

    subroutine reseed_recovery_sympl(si, f, z, momentum_reference)
        type(symplectic_integrator_t), intent(inout) :: si
        type(field_can_t), intent(inout) :: f
        real(dp), intent(inout) :: z(5)
        real(dp), intent(in) :: momentum_reference

        call reseed_sympl(si, f, z)
        call project_momentum_keep_mu(f%mu, f%Bmod, momentum_reference, z)
        call reseed_sympl(si, f, z)
    end subroutine reseed_recovery_sympl

    !> orbit_timestep_sympl, but with steps that are long against the distance from the axis
    !> taken in Cartesian coordinates with the adaptive Runge-Kutta method. They keep the
    !> magnetic moment and the momentum. A failed step leaves si and f unchanged.
    recursive subroutine orbit_timestep_gc_sympl(si, f, ierr)
        use alpha_lifetime_sub, only: orbit_timestep_axis
        use diag_counters, only: count_event, EVT_AXIS_STEP
        use orbit_symplectic_base, only: SYMPLECTIC_STEP_AXIS
        type(symplectic_integrator_t), intent(inout) :: si
        type(field_can_t), intent(inout) :: f
        integer, intent(out) :: ierr
        real(dp) :: z(5), dtau, momentum
        integer :: status

        call orbit_timestep_sympl(si, f, ierr)
        if (ierr /= SYMPLECTIC_STEP_AXIS) return
        call symplectic_recovery_coordinates(si, f, z)
        momentum = si%pabs
        dtau = si%dt*si%ntau*sqrt(2.0_dp)
        call orbit_timestep_axis(z, dtau, dtau, si%rtol, status)
        if (status /= 0) return
        call reseed_recovery_sympl(si, f, z, momentum)
        call count_event(EVT_AXIS_STEP)
        ierr = 0
    end subroutine orbit_timestep_gc_sympl

  ! Seed the full-orbit Boris pusher from a GC start record, same normalization and
  ! gyrophase reference as the symplectic GC seed so the two integrators start from
  ! the identical particle. fo_init places the Larmor offset itself.
    subroutine init_fo(fo, z0, dtaumin)
        use params, only: orbit_coord, orbit_model, ORBIT_CPP_BORIS, ORBIT_COORD_COILS
        use new_vmec_stuff_mod, only: rmajor
        type(fo_state_t), intent(out) :: fo
        real(dp), intent(in) :: z0(:)
        real(dp), intent(in) :: dtaumin
        real(dp) :: ro0_bar, mu, vpar_bar, vperp0
        real(dp) :: u_gc(3), Bmod
        if (z0(1) <= 0d0 .or. z0(1) >= 1d0) error stop &
            'full-orbit initialization requires 0 < s < 1'

        call guiding_centre_field(z0, u_gc, Bmod)
        if (twopi*1d2*rmajor < full_orbit_min_steps(Bmod)*dtaumin*(1d0 - 1d-9)) &
            call stop_full_orbit_step(full_orbit_min_steps(Bmod))
        mu = .5d0*z0(4)**2*(1.d0 - z0(5)**2)/Bmod*2d0
        ro0_bar = ro0/dsqrt(2d0)
        vpar_bar = z0(4)*z0(5)*dsqrt(2d0)
        vperp0 = dsqrt(max(2d0*mu*Bmod, 0d0))
        call fo_init(fo, [u_gc(1)**2, u_gc(2:3)], vpar_bar, vperp0, mu, 1d0, 1d0, &
                     dtaumin/dsqrt(2d0), ro0_bar, z0(4), &
                     cpp=orbit_model == ORBIT_CPP_BORIS, &
                     coil_field=orbit_coord == ORBIT_COORD_COILS)
    end subroutine init_fo

    !> |B| at the guiding centre u_gc = (rho, theta, phi), rho = sqrt(s).
    subroutine guiding_centre_field(z0, u_gc, Bmod)
        use orbit_fo_field, only: fo_eval_field
        use orbit_fo_coils, only: fo_coils_cart, fo_coils_field
        use params, only: orbit_coord, ORBIT_COORD_BOOZER, ORBIT_COORD_COILS
        real(dp), intent(in) :: z0(:)
        real(dp), intent(out) :: u_gc(3), Bmod
        real(dp) :: Acov(3), dA(3, 3), dBmod(3), hcov(3), x_gc(3), bvec(3)

        select case (orbit_coord)
        case (ORBIT_COORD_BOOZER)
            u_gc = [dsqrt(z0(1)), z0(2), z0(3)]
            call fo_eval_field(u_gc, Acov, dA, Bmod, dBmod, hcov)
        case (ORBIT_COORD_COILS)
            u_gc = z0(1:3)   ! the REFCOORDS chart on VMEC already holds rho
            call fo_coils_cart(u_gc, x_gc)
            call fo_coils_field(x_gc, bvec, Bmod, dBmod)
        case default
            error stop 'full-orbit tracing supports orbit_coord=1 (Boozer) or 2 (coils)'
        end select
    end subroutine guiding_centre_field

    integer function full_orbit_min_steps(Bmod) result(min_steps)
        use params, only: orbit_model, ORBIT_CPP_BORIS
        use new_vmec_stuff_mod, only: nper, rmajor
        use orbit_fo_boris, only: cpp_min_steps, fo_min_steps
        real(dp), intent(in) :: Bmod

        if (orbit_model == ORBIT_CPP_BORIS) then
            min_steps = cpp_min_steps(nper, 1d2*rmajor, ro0/Bmod)
        else
            min_steps = fo_min_steps(1d2*rmajor, ro0/Bmod)
        end if
    end function full_orbit_min_steps

    subroutine stop_full_orbit_step(min_steps)
        use params, only: orbit_model, ORBIT_CPP_BORIS
        integer, intent(in) :: min_steps
        character(200) :: message

        message = 'orbit_model=7 does not resolve the gyration at this step'
        if (orbit_model == ORBIT_CPP_BORIS) &
            message = 'orbit_model=8 is unstable at this step'
        write (message, '(2a,i0,a)') trim(message), ', set npoiper2 >= ', min_steps, &
            ' (DOC/config.md)'
        error stop trim(message)
    end subroutine stop_full_orbit_step

    !> Stop with one step count that suffices for all markers z, before any is traced.
    subroutine check_full_orbit_step(z, dtaumin)
        use new_vmec_stuff_mod, only: rmajor
        real(dp), intent(in) :: z(:, :)
        real(dp), intent(in) :: dtaumin
        real(dp) :: u_gc(3), Bmod
        integer :: i, min_steps

        min_steps = 0
        !$omp parallel do private(u_gc, Bmod) reduction(max:min_steps)
        do i = 1, size(z, 2)
            if (z(1, i) <= 0d0 .or. z(1, i) >= 1d0) cycle
            call guiding_centre_field(z(:, i), u_gc, Bmod)
            min_steps = max(min_steps, full_orbit_min_steps(Bmod))
        end do
        !$omp end parallel do
        if (twopi*1d2*rmajor < min_steps*dtaumin*(1d0 - 1d-9)) &
            call stop_full_orbit_step(min_steps)
    end subroutine check_full_orbit_step

    !> Stop if the spurious gyration of Pauli particles runs away at the step of the run,
    !> and name a step count at which it does not.
    subroutine check_pauli_step(z, dtaumin)
        use new_vmec_stuff_mod, only: rmajor
        real(dp), intent(in) :: z(:, :)
        real(dp), intent(in) :: dtaumin
        real(dp), parameter :: REFINE = 1.1_dp
        integer, parameter :: MAX_REFINE = 20
        real(dp) :: dtau
        integer :: k, n_runaway, n_first
        character(200) :: message

        n_first = pauli_runaways(z, dtaumin)
        if (n_first == 0) return
        dtau = dtaumin
        do k = 1, MAX_REFINE
            dtau = dtau/REFINE
            n_runaway = pauli_runaways(z, dtau)
            if (n_runaway == 0) exit
        end do
        if (n_runaway > 0) error stop 'orbit_model=8: v_perp exceeds 0.1 v at every &
         &tested step, the field varies too fast for the Pauli particle (DOC/config.md)'
       write (message, '(a,i0,a,i0,a)') 'orbit_model=8 is unstable at this step for ', &
            n_first, ' test particles, set npoiper2 >= ', &
            ceiling(twopi*1d2*rmajor/dtau), ' (DOC/config.md)'
        error stop trim(message)
    end subroutine check_pauli_step

    !> Number of test particles whose gyration runs away within 200 field periods. The
    !> test particles are markers of the run in integration coordinates.
    integer function pauli_runaways(z, dtau) result(n_runaway)
        use new_vmec_stuff_mod, only: nper, rmajor
        use pauli_step_check, only: gyration_runs_away
        real(dp), intent(in) :: z(:, :), dtau
        integer, parameter :: MAX_MARKERS = 128, PERIODS = 200
        type(fo_state_t) :: fo
        integer :: i, stride, n_steps

        stride = (size(z, 2) - 1)/MAX_MARKERS + 1
        n_steps = ceiling(PERIODS*twopi*1d2*rmajor/(nper*dtau))
        n_runaway = 0
        !$omp parallel do schedule(dynamic) private(fo) reduction(+:n_runaway)
        do i = 1, size(z, 2), stride
            if (z(1, i) <= 0d0 .or. z(1, i) >= 1d0) cycle
            call init_fo(fo, z(:, i), dtau)
            if (gyration_runs_away(fo, n_steps)) n_runaway = n_runaway + 1
        end do
        !$omp end parallel do
    end function pauli_runaways

    !> The Boris scheme of the Pauli particle is not symplectic. Its secular drift of
    !> second order in the step cancels over an orbit only under stellarator symmetry.
    subroutine warn_pauli_asymmetry
        use new_vmec_stuff_mod, only: nper
        use orbit_fo_field, only: stellarator_asymmetry
        real(dp), parameter :: MAX_ASYMMETRY = 1.0e-3_dp
        real(dp) :: asymmetry

        asymmetry = stellarator_asymmetry(pauli_field_strength, twopi/nper)
        if (asymmetry < MAX_ASYMMETRY) return
        print '(a,es8.1,a)', 'WARNING: |B| deviates from stellarator symmetry by ', &
            asymmetry, '. Pauli particles (orbit_model=8) then drift radially at '// &
            'a rate ~ 1/npoiper2**2. Use orbit_model=0 for long times (DOC/config.md).'
    end subroutine warn_pauli_asymmetry

    function pauli_field_strength(u) result(bmod)
        use orbit_fo_field, only: fo_eval_field
        use orbit_fo_coils, only: fo_coils_cart, fo_coils_field
        use params, only: orbit_coord, ORBIT_COORD_COILS
        real(dp), intent(in) :: u(3)
        real(dp) :: bmod
        real(dp) :: Acov(3), dA(3, 3), dBmod(3), hcov(3), x(3), bvec(3)

        if (orbit_coord == ORBIT_COORD_COILS) then
            call fo_coils_cart(u, x)
            call fo_coils_field(x, bvec, bmod, dBmod)
        else
            call fo_eval_field(u, Acov, dA, bmod, dBmod, hcov)
        end if
    end function pauli_field_strength

  ! Advance the full-orbit Boris pusher one normalized step and write back the
  ! standard SIMPLE z(1:5): z(1)=guiding-centre s, z(2:3)=angles, z(4)=pabs,
  ! z(5)=lambda. The step itself only locates the field (FO_OK / FO_LOCATE_FAIL);
  ! the ONLY confinement loss is the particle reaching s=1, decided in
  ! fo_to_gc (FO_LOSS -> ierr=2, counted fo_loss). A field-locate non-convergence
  ! (FO_LOCATE_FAIL -> ierr=3, counted fo_fault) is a numerical fault, reported
  ! but NEVER counted as a physical loss.
    ! Without report, z may keep an earlier position while the particle is well inside
    ! the plasma, since the conversion costs twice as much as the push.
    subroutine orbit_timestep_fo(fo, z, ierr, report)
        use diag_counters, only: count_event, EVT_FO_LOSS, EVT_FO_FAULT, &
                                 EVT_CPP_RESTART
        use orbit_fo_boris, only: FO_OK, FO_LOSS
        type(fo_state_t), intent(inout) :: fo
        real(dp), intent(inout) :: z(:)
        integer, intent(out) :: ierr
        logical, intent(in), optional :: report
        type(fo_state_t) :: fo_start
        real(dp) :: z_start(size(z))
        integer :: status
        logical :: restarted

        fo_start = fo
        z_start = z
        call push_full_orbit(fo, z, status, restarted, report)
        if (restarted) call count_event(EVT_CPP_RESTART)
        select case (status)
        case (FO_OK)
            ierr = 0
        case (FO_LOSS)
            ierr = ORBIT_FO_LOSS
            call count_event(EVT_FO_LOSS)
        case default
            ! Inversion unresolved (near-axis below chartmap resolution, or a
            ! field-period seam). NOT a physical loss. Roll back both public and hidden
            ! pusher state so warning mode can consume a true held interval and retry
            ! from a meaningful position.
            fo = fo_start
            z = z_start
            ierr = ORBIT_FO_NUMERICAL
            call count_event(EVT_FO_FAULT)
            if (present(report)) call full_orbit_position(fo, z, status)
        end select
    end subroutine orbit_timestep_fo

    !> One step of a full orbit or Pauli particle, which restarts if it began to gyrate.
    !> status is FO_OK, FO_LOSS or a numerical fault, after which fo is undefined. z is set
    !> as described for orbit_timestep_fo.
    subroutine push_full_orbit(fo, z, status, restarted, report)
        use orbit_fo_boris, only: FO_OK, FO_PARASITIC, cpp_restart, fo_is_inside
        type(fo_state_t), intent(inout) :: fo
        real(dp), intent(inout) :: z(:)
        integer, intent(out) :: status
        logical, intent(out) :: restarted
        logical, intent(in), optional :: report

        call fo_step(fo, status)
        restarted = status == FO_PARASITIC
        if (restarted) then
            call cpp_restart(fo, status)
            if (status == FO_OK) call fo_step(fo, status)
        end if
        if (status /= FO_OK) return
        if (present(report)) then
            if (.not. report .and. fo_is_inside(fo)) return
        end if
        call full_orbit_position(fo, z, status)
    end subroutine push_full_orbit

    !> The guiding centre z(1:5) of a full orbit. z is unchanged unless status is FO_OK or
    !> FO_LOSS.
    subroutine full_orbit_position(fo, z, status)
        use orbit_fo_boris, only: FO_OK, FO_LOSS
        type(fo_state_t), intent(inout) :: fo
        real(dp), intent(inout) :: z(:)
        integer, intent(out) :: status
        real(dp) :: s, th, ph, vpar

        call fo_to_gc(fo, s, th, ph, vpar, status)
        if (status /= FO_OK .and. status /= FO_LOSS) return
        if (fo%coil_field) then
            ! The push does not locate the particle, so the reported position seeds
            ! the next inversion. The chart of the coil run is rho = sqrt(s).
            s = sqrt(s)
            fo%u = [s, th, ph]
        end if
        z(1:3) = [s, th, ph]
        z(4) = fo%pabs
        z(5) = vpar/(z(4)*sqrt(2.0_dp))
    end subroutine full_orbit_position

  subroutine timestep(self, s, th, ph, lam, ierr)
    type(tracer_t), intent(inout) :: self
    real(dp), intent(inout) :: s, th, ph, lam
    integer, intent(out) :: ierr

    real(dp), dimension(5) :: z

    z(1) = s
    z(2) = th
    z(3) = ph
    z(4) = 1d0
    z(5) = lam

    call timestep_z(self, z, ierr)

    s = z(1)
    th = z(2)
    ph = z(3)
    lam = z(5)
  end subroutine timestep

  subroutine timestep_z(self, z, ierr)
        use orbit_rk4_general, only: orbit_timestep_gc

    type(tracer_t), intent(inout) :: self
    real(dp), intent(inout) :: z(:)
    integer, intent(out) :: ierr

        call orbit_timestep_gc(z, self%dtau, self%relerr, ierr)
  end subroutine timestep_z

  subroutine timestep_sympl_z(si, f, z, ierr)
    type(symplectic_integrator_t), intent(inout) :: si
    type(field_can_t), intent(inout) :: f
    real(dp), intent(inout) :: z(:)
    integer, intent(out) :: ierr

    if (z(1) < 0.0 .or. z(1) > 1.0) then
      ierr = 1
      return
    end if

        call orbit_timestep_gc_sympl(si, f, ierr)

    z(1:3) = si%z(1:3)
    z(5) = f%vpar/(si%pabs*dsqrt(2d0))  ! alambda

  end subroutine timestep_sympl_z

end module simple
