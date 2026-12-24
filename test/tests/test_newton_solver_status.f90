module linear_radial_field_backend
  use, intrinsic :: iso_fortran_env, only: dp => real64
  use field_can_base, only: field_can_t
  use orbit_symplectic_base, only: symplectic_integrator_t, &
    SYMPLECTIC_STEP_BOUNDARY_LIMITED, SYMPLECTIC_STEP_OK, &
    SYMPLECTIC_STEP_OUTSIDE_DOMAIN, SYMPLECTIC_STEP_MAXITER, &
    SYMPLECTIC_STEP_BOUNDARY

  implicit none

  integer :: retry_calls = 0

contains

  subroutine evaluate_linear_radial(f, r, theta, phi, mode)
    type(field_can_t), intent(inout) :: f
    real(dp), intent(in) :: r, theta, phi
    integer, intent(in) :: mode

    f%Ath = r
    f%Aph = 0.0_dp
    f%hth = 0.0_dp
    f%hph = 1.0_dp
    f%Bmod = 2.0_dp - theta
    f%dAth = [1.0_dp, 0.0_dp, 0.0_dp]
    f%dAph = 0.0_dp
    f%dhth = 0.0_dp
    f%dhph = 0.0_dp
    f%dBmod = [0.0_dp, -1.0_dp, 0.0_dp]
    f%d2Ath = 0.0_dp
    f%d2Aph = 0.0_dp
    f%d2hth = 0.0_dp
    f%d2hph = 0.0_dp
    f%d2Bmod = 0.0_dp
  end subroutine evaluate_linear_radial

  subroutine basin_limited_step(si, f, step_status)
    type(symplectic_integrator_t), intent(inout) :: si
    type(field_can_t), intent(inout) :: f
    integer, intent(out) :: step_status

    if (si%dt >= 0.1_dp) then
      step_status = SYMPLECTIC_STEP_OUTSIDE_DOMAIN
    else if (si%dt >= 0.0625_dp) then
      step_status = SYMPLECTIC_STEP_BOUNDARY_LIMITED
    else
      si%z(1) = 0.5_dp + (0.5_dp - 1.0e-12_dp)* &
        (1.0_dp - ((0.0625_dp - si%dt)/0.0625_dp)**2)
      step_status = SYMPLECTIC_STEP_OK
    end if
  end subroutine basin_limited_step

  subroutine nonlinear_boundary_step(si, f, step_status)
    type(symplectic_integrator_t), intent(inout) :: si
    type(field_can_t), intent(inout) :: f
    integer, intent(out) :: step_status
    real(dp) :: radius

    if (si%dt > 0.4_dp) then
      step_status = SYMPLECTIC_STEP_OUTSIDE_DOMAIN
    else
      radius = 1.0_dp - 1.0e-7_dp - (0.4_dp - si%dt)**2
      si%z(1) = radius
      step_status = SYMPLECTIC_STEP_OK
    end if
  end subroutine nonlinear_boundary_step

  subroutine retryable_step(si, f, step_status)
    type(symplectic_integrator_t), intent(inout) :: si
    type(field_can_t), intent(inout) :: f
    integer, intent(out) :: step_status

    retry_calls = retry_calls + 1
    if (si%dt > 0.5_dp) then
      si%z = 99.0_dp
      f%H = 99.0_dp
      step_status = SYMPLECTIC_STEP_MAXITER
      return
    end if
    si%z(1) = si%z(1) + si%dt
    f%H = f%H + si%dt
    step_status = SYMPLECTIC_STEP_OK
  end subroutine retryable_step

  subroutine failed_boundary_step(si, f, step_status)
    type(symplectic_integrator_t), intent(inout) :: si
    type(field_can_t), intent(inout) :: f
    integer, intent(out) :: step_status

    retry_calls = retry_calls + 1
    si%z = 99.0_dp
    f%H = 99.0_dp
    step_status = SYMPLECTIC_STEP_OUTSIDE_DOMAIN
  end subroutine failed_boundary_step

  subroutine second_half_fails_step(si, f, step_status)
    type(symplectic_integrator_t), intent(inout) :: si
    type(field_can_t), intent(inout) :: f
    integer, intent(out) :: step_status

    retry_calls = retry_calls + 1
    if (si%dt > 0.5_dp .or. si%z(1) > 0.5_dp) then
      step_status = SYMPLECTIC_STEP_MAXITER
      return
    end if
    si%z(1) = si%z(1) + si%dt
    f%H = f%H + si%dt
    step_status = SYMPLECTIC_STEP_OK
  end subroutine second_half_fails_step

  subroutine retryable_boundary_step(si, f, step_status)
    type(symplectic_integrator_t), intent(inout) :: si
    type(field_can_t), intent(inout) :: f
    integer, intent(out) :: step_status

    retry_calls = retry_calls + 1
    if (si%dt > 0.5_dp) then
      step_status = SYMPLECTIC_STEP_MAXITER
      return
    end if
    if (retry_calls == 2) then
      si%z(1) = si%z(1) + si%dt
      f%H = f%H + si%dt
      step_status = SYMPLECTIC_STEP_OK
      return
    end if
    si%z(1) = si%z(1) + 0.25_dp*si%dt
    f%H = f%H + 0.25_dp*si%dt
    si%last_step_fraction = 0.25_dp
    si%last_event_fraction_width = 0.02_dp
    step_status = SYMPLECTIC_STEP_BOUNDARY
  end subroutine retryable_boundary_step
    subroutine second_stage_fails_step(si, f, step_status)
        ! Fails on the second composed stage and advances otherwise.
        type(symplectic_integrator_t), intent(inout) :: si
        type(field_can_t), intent(inout) :: f
        integer, intent(out) :: step_status

        retry_calls = retry_calls + 1
        if (retry_calls == 2) then
            step_status = SYMPLECTIC_STEP_MAXITER
            return
        end if
        si%z(1) = si%z(1) + si%dt
        f%H = f%H + si%dt
        f%pth = f%pth + si%dt
        step_status = SYMPLECTIC_STEP_OK
    end subroutine second_stage_fails_step
end module linear_radial_field_backend

program test_newton_solver_status
  use, intrinsic :: ieee_arithmetic, only: ieee_quiet_nan, ieee_value
  use, intrinsic :: iso_fortran_env, only: dp => real64
  use util, only: twopi
  use field_can_mod, only: field_can_t, eval_field => evaluate
  use linear_radial_field_backend, only: basin_limited_step, &
    evaluate_linear_radial, failed_boundary_step, nonlinear_boundary_step, &
         retryable_boundary_step, retryable_step, retry_calls, second_half_fails_step, &
                                           second_stage_fails_step
  use orbit_symplectic, only: guard_lobatto_stage_radii, boundary_event_converged, &
    advance_symplectic_with_boundary, advance_symplectic_with_retry, &
    newton_midpoint, orbit_sympl_init, &
    orbit_timestep_sympl, matrix3_near_singular, solve_newton_system, &
    get_boundary_event_tolerances, accept_warning_maxiter, &
    accept_warning_axis_crossing, &
                                limit_radial_newton_step, orbit_timestep_sympl_multi
  use orbit_symplectic_base, only: symplectic_integrator_t, sympl_rmax, &
                                     multistage_integrator_t, &
    EXPL_IMPL_EULER, IMPL_EXPL_EULER, MIDPOINT, GAUSS1, GAUSS2, GAUSS3, &
    GAUSS4, LOBATTO3, &
    SYMPLECTIC_STEP_BOUNDARY, &
    SYMPLECTIC_STEP_OK, SYMPLECTIC_STEP_OUTSIDE_DOMAIN, &
    SYMPLECTIC_STEP_MAXITER, SYMPLECTIC_STEP_LINEAR_SOLVE, &
    SYMPLECTIC_STEP_EVENT_NOT_CONVERGED, SYMPLECTIC_STEP_BOUNDARY_LIMITED, &
    boundary_event_fraction_tolerance, boundary_event_radial_tolerance, &
    symplectic_newton_warning_mode

  implicit none

  type(symplectic_integrator_t) :: integrator
  type(field_can_t) :: field
    real(dp) :: x(5), matrix(2, 2), residual(2), matrix3(3, 3)
  real(dp) :: lobatto_state(10), expected_lobatto_state(10)
  integer :: i, status

  field%Aph = 0.0_dp
  field%ro0 = 1.0_dp
  x = [0.5_dp, 0.1_dp, 0.2_dp, 0.3_dp, 0.5_dp]
  symplectic_newton_warning_mode = .false.
  call newton_midpoint(integrator, field, x, 1.0e-15_dp, 1.0e-12_dp, &
                         0, status)
  if (status /= SYMPLECTIC_STEP_MAXITER) then
    error stop 'zero-iteration midpoint solve did not report max iterations'
  end if
    if (any(x /= [0.5_dp, 0.1_dp, 0.2_dp, 0.3_dp, 0.5_dp])) &
        error stop 'zero-iteration solve changed the iterate'

    x(5) = ieee_value(0.0_dp, ieee_quiet_nan)
  symplectic_newton_warning_mode = .true.
  call newton_midpoint(integrator, field, x, 1.0e-15_dp, 1.0e-12_dp, &
                         0, status)
  if (status /= SYMPLECTIC_STEP_MAXITER) then
    error stop 'warning mode accepted a non-finite Newton iterate'
  end if
  symplectic_newton_warning_mode = .false.

    x(5) = 1.1_dp
  call newton_midpoint(integrator, field, x, 1.0e-15_dp, 1.0e-12_dp, &
                         1, status)
  if (status /= SYMPLECTIC_STEP_OUTSIDE_DOMAIN) then
    error stop 'exterior midpoint iterate did not report its domain failure'
  end if

  matrix = 0.0_dp
  residual = 1.0_dp
  call solve_newton_system(matrix, residual, status)
  if (status /= SYMPLECTIC_STEP_LINEAR_SOLVE) then
    error stop 'singular Newton system did not report its linear-solve failure'
  end if

  matrix = 0.0_dp
  matrix(1, 1) = 1.0_dp
  matrix(2, 2) = 1.0_dp
  residual = [2.0_dp, -3.0_dp]
  call solve_newton_system(matrix, residual, status)
  if (status /= SYMPLECTIC_STEP_OK) then
    error stop 'nonsingular Newton system reported a failure'
  end if
  if (any(residual /= [2.0_dp, -3.0_dp])) then
    error stop 'Newton system returned the wrong correction'
  end if

  call test_pivoted_solve

  matrix3 = 0.0_dp
  matrix3(1, 1) = 1.0e-8_dp
  matrix3(2, 2) = 1.0e-8_dp
  matrix3(3, 3) = 1.0e-8_dp
  if (matrix3_near_singular(matrix3, 1.0e-24_dp)) then
    error stop 'scaled well-conditioned Euler system was classified singular'
  end if

  lobatto_state = [(-0.1_dp*real(i, dp), i = 1, 10)]
  lobatto_state(1) = -0.2_dp
  lobatto_state(3) = -0.4_dp
  lobatto_state(7) = 0.7_dp
  ! Negative stage radii are the axis continuation (#370): the guard leaves
  ! them for the field evaluation to map to (|s|, theta+pi), so only the
  ! domain bound applies.
  expected_lobatto_state = lobatto_state
  call guard_lobatto_stage_radii(lobatto_state, 3, status)
  if (status /= SYMPLECTIC_STEP_OK) then
    error stop 'valid Lobatto stage radii reported a domain failure'
  end if
  if (any(lobatto_state /= expected_lobatto_state)) then
    error stop 'Lobatto radius guard changed a nonradial stage component'
  end if

  lobatto_state(7) = 1.1_dp
  call guard_lobatto_stage_radii(lobatto_state, 3, status)
  if (status /= SYMPLECTIC_STEP_OUTSIDE_DOMAIN) then
    error stop 'exterior Lobatto stage did not report its domain failure'
  end if

  if (.not. boundary_event_converged(1.0e-11_dp, 2.0e-9_dp, &
      1.0e-10_dp, 1.0e-8_dp)) then
    error stop 'converged boundary bracket was rejected'
  end if
  if (boundary_event_converged(1.0e-11_dp, 2.0e-5_dp, &
      1.0e-10_dp, 1.0e-8_dp)) then
    error stop 'large boundary radial residual was accepted'
  end if
  if (boundary_event_converged(1.0e-4_dp, 2.0e-9_dp, &
      1.0e-10_dp, 1.0e-8_dp)) then
    error stop 'wide boundary time bracket was accepted'
  end if

  call test_lcfs_location
  call test_configured_event_tolerances
  call test_solver_basin_is_not_boundary
  call test_newton_warning_mode
  call test_warning_radial_limiter
  call test_step_retry
    call test_multistage_stage_failure

contains

  subroutine test_warning_radial_limiter
    real(dp) :: iterate(2), correction(2), step_scale
    logical :: limited

    iterate = [0.172_dp, 0.0_dp]
    correction = [-1.078_dp, 0.0_dp]
    sympl_rmax = 1.0_dp
    symplectic_newton_warning_mode = .true.
    call limit_radial_newton_step(iterate, correction, [1], step_scale, limited)
    if (.not. limited .or. step_scale >= 1.0_dp) then
      error stop 'warning mode disabled bounded radial Newton damping'
    end if
    if (iterate(1) - step_scale*correction(1) >= sympl_rmax) then
      error stop 'bounded radial Newton damping left the field domain'
    end if
  end subroutine test_warning_radial_limiter

  subroutine test_newton_warning_mode
    integer, parameter :: modes(8) = [EXPL_IMPL_EULER, IMPL_EXPL_EULER, &
      MIDPOINT, GAUSS1, GAUSS2, GAUSS3, GAUSS4, LOBATTO3]
    type(symplectic_integrator_t) :: strict_integrator
    type(field_can_t) :: strict_field
    real(dp) :: initial_state(4), accepted(2), previous(2), tolref(2)
        real(dp) :: axis_iterate(4), axis_previous(4), axis_tolref(4)
    integer :: mode_index, step_status

    eval_field => evaluate_linear_radial
    initial_state = [0.5_dp, 0.0_dp, 0.0_dp, 0.0_dp]
    do mode_index = 1, size(modes)
      strict_field%ro0 = 1.0_dp
      strict_field%mu = 1.0_dp
      call orbit_sympl_init(strict_integrator, strict_field, initial_state, &
        0.01_dp, 1, 0.0_dp, modes(mode_index))
      strict_integrator%atol = 0.0_dp
      symplectic_newton_warning_mode = .false.
      call orbit_timestep_sympl(strict_integrator, strict_field, step_status)
      ! A zero tolerance forces a strict failure.  The precise failure can be
      ! MAXITER, an intermediate-domain rejection, or a failed boundary
      ! localization depending on the implicit method's Newton trajectory.
      if (step_status == SYMPLECTIC_STEP_OK) then
        print *, 'strict mode, status:', modes(mode_index), step_status
        error stop 'strict timestep accepted a nonconverged step'
      end if
      if (any(strict_integrator%z /= initial_state)) then
        error stop 'strict solver failure changed the accepted state'
      end if

    end do

    previous = [1.0_dp, 2.0_dp]
    tolref = [1.0_dp, 2.0_dp]
    accepted = previous + [5.0e-12_dp, 1.0e-11_dp]
    symplectic_newton_warning_mode = .true.
        if (.not. accept_warning_maxiter(accepted, previous, tolref, 1.0e-12_dp, &
            10.0_dp)) then
            error stop 'warning mode rejected a bounded Newton correction'
        end if
        accepted = previous + [50.0e-12_dp, 100.0e-12_dp]
        if (.not. accept_warning_maxiter(accepted, previous, tolref, 1.0e-12_dp, &
            100.0_dp)) then
            error stop 'generic warning mode rejected a roundoff plateau correction'
        end if
        if (accept_warning_maxiter(accepted, previous, tolref, 1.0e-12_dp, &
            10.0_dp)) then
            error stop 'SPECTRE warning bound accepted a generic-only correction'
        end if
        accepted(1) = huge(1.0_dp)
        if (accept_warning_maxiter(accepted, previous, tolref, 1.0e-12_dp, &
            100.0_dp)) then
            error stop 'warning mode accepted an unbounded Newton correction'
        end if
    accepted = previous
    accepted(1) = ieee_value(0.0_dp, ieee_quiet_nan)
        if (accept_warning_maxiter(accepted, previous, tolref, 1.0e-12_dp, &
            100.0_dp)) then
      error stop 'warning mode accepted a non-finite Newton correction'
    end if
    accepted = previous
    symplectic_newton_warning_mode = .false.
        if (accept_warning_maxiter(accepted, previous, tolref, 1.0e-12_dp, &
            100.0_dp)) then
      error stop 'strict mode accepted a Newton max-iteration state'
    end if

    strict_integrator%z = [5.0e-7_dp, 1.0_dp, 2.0_dp, 3.0_dp]
        axis_iterate = [-2.0e-7_dp, 1.0_dp, 2.0_dp, 3.0_dp]
        axis_previous = [0.01_dp, 1.0_dp, 2.0_dp, 3.0_dp]
        axis_tolref = [1.0_dp, twopi, twopi, 10.0_dp]
    symplectic_newton_warning_mode = .true.
    if (.not. accept_warning_axis_crossing(strict_integrator, axis_iterate, &
        axis_previous, axis_tolref, 1.0e-12_dp)) then
      error stop 'warning mode rejected a local converged axis crossing'
    end if
        axis_iterate(1) = 4.0e-7_dp
    if (accept_warning_axis_crossing(strict_integrator, axis_iterate, &
        axis_previous, axis_tolref, 1.0e-12_dp)) then
      error stop 'axis recovery accepted a non-crossing max-iteration state'
    end if
        axis_iterate(1) = -2.0e-7_dp
    axis_iterate(2) = axis_iterate(2) + 1.0e-6_dp
    if (accept_warning_axis_crossing(strict_integrator, axis_iterate, &
        axis_previous, axis_tolref, 1.0e-12_dp)) then
      error stop 'axis recovery accepted an unconverged angular correction'
    end if
    axis_iterate(2) = axis_previous(2)
    strict_integrator%z(1) = 0.1_dp
    if (accept_warning_axis_crossing(strict_integrator, axis_iterate, &
        axis_previous, axis_tolref, 1.0e-12_dp)) then
      error stop 'axis recovery accepted a crossing from outside the axis chart'
    end if
    strict_integrator%z(1) = 5.0e-7_dp
    symplectic_newton_warning_mode = .false.
    if (accept_warning_axis_crossing(strict_integrator, axis_iterate, &
        axis_previous, axis_tolref, 1.0e-12_dp)) then
      error stop 'strict mode accepted an axis max-iteration state'
    end if
  end subroutine test_newton_warning_mode

    subroutine test_multistage_stage_failure
        ! A composed step whose second stage fails must report the failure and
        ! leave the state and field at the start of the step.
        type(multistage_integrator_t) :: composed
        type(field_can_t) :: stage_field
        integer :: k, step_status

        composed%s = 2
        do k = 1, 4
            composed%stages(k)%z = [0.1_dp, 0.0_dp, 0.0_dp, 0.0_dp]
            composed%stages(k)%dt = 0.1_dp
        end do
        composed%stages(1)%pthold = 0.0_dp
        stage_field%H = 0.0_dp
        stage_field%pth = 0.0_dp
        retry_calls = 0
        orbit_timestep_sympl => second_stage_fails_step
        call orbit_timestep_sympl_multi(composed, stage_field, step_status)
        if (step_status == SYMPLECTIC_STEP_OK) &
            error stop 'composed step hid a failed stage'
        if (retry_calls /= 2) error stop 'composed step ran stages after a failure'
        if (any(composed%stages(1)%z /= [0.1_dp, 0.0_dp, 0.0_dp, 0.0_dp])) &
            error stop 'failed composed step changed the state'
        if (stage_field%H /= 0.0_dp .or. stage_field%pth /= 0.0_dp .or. &
            composed%stages(1)%pthold /= 0.0_dp) &
            error stop 'failed composed step changed the field'
    end subroutine test_multistage_stage_failure

  subroutine test_step_retry
    type(symplectic_integrator_t) :: retry_integrator
    type(field_can_t) :: retry_field
    real(dp) :: initial_state(4), accepted_fraction
    integer :: step_status

    initial_state = [0.5_dp, 0.0_dp, 0.0_dp, 0.0_dp]
    retry_integrator%z = initial_state
    retry_integrator%dt = 1.0_dp
    retry_field%H = 0.0_dp
    retry_calls = 0
    symplectic_newton_warning_mode = .true.
    call advance_symplectic_with_retry(retry_integrator, retry_field, &
      retryable_step, step_status)
    if (step_status /= SYMPLECTIC_STEP_OK) then
      error stop 'warning mode did not recover a failed full step'
    end if
    if (retry_calls /= 3) error stop 'warning mode used the wrong retry sequence'
    if (abs(retry_integrator%z(1) - 1.5_dp) > 1.0e-14_dp) then
      error stop 'recovered step did not advance the full interval'
    end if
    if (abs(retry_field%H - 1.0_dp) > 1.0e-14_dp) then
      error stop 'recovered field state did not advance the full interval'
    end if
    if (retry_integrator%dt /= 1.0_dp) then
      error stop 'recovered step did not restore the configured timestep'
    end if

    retry_integrator%z = initial_state
    retry_integrator%dt = 1.0_dp
    retry_field%H = 0.0_dp
    retry_calls = 0
    call advance_symplectic_with_retry(retry_integrator, retry_field, &
      second_half_fails_step, step_status, accepted_fraction)
        if (step_status /= SYMPLECTIC_STEP_MAXITER) then
            error stop 'warning mode hid a failed second half'
        end if
        if (any(retry_integrator%z /= initial_state) .or. &
            retry_field%H /= 0.0_dp) then
            error stop 'failed second half did not roll back the full interval'
    end if
    if (retry_integrator%dt /= 1.0_dp) then
      error stop 'partial retry did not restore the configured timestep'
    end if
        if (accepted_fraction /= 0.0_dp) then
            error stop 'failed retry reported an accepted duration'
    end if

    retry_integrator%z = initial_state
    retry_integrator%dt = 1.0_dp
    retry_field%H = 0.0_dp
    retry_calls = 0
    symplectic_newton_warning_mode = .false.
    call advance_symplectic_with_retry(retry_integrator, retry_field, &
      retryable_step, step_status)
    if (step_status /= SYMPLECTIC_STEP_MAXITER .or. retry_calls /= 1) then
      error stop 'strict mode retried a failed step'
    end if
    if (any(retry_integrator%z /= initial_state) .or. retry_field%H /= 0.0_dp) then
      error stop 'failed strict step changed the accepted state'
    end if

    retry_calls = 0
    symplectic_newton_warning_mode = .true.
    call advance_symplectic_with_retry(retry_integrator, retry_field, &
      failed_boundary_step, step_status)
    if (step_status /= SYMPLECTIC_STEP_OUTSIDE_DOMAIN .or. retry_calls /= 1) then
      error stop 'warning mode retried a physical boundary status'
    end if
    if (any(retry_integrator%z /= initial_state) .or. retry_field%H /= 0.0_dp) then
      error stop 'failed boundary step changed the accepted state'
    end if

    retry_calls = 0
    call advance_symplectic_with_retry(retry_integrator, retry_field, &
      retryable_boundary_step, step_status)
    if (step_status /= SYMPLECTIC_STEP_BOUNDARY .or. retry_calls /= 3) then
      error stop 'retry path lost a converged boundary event'
    end if
    if (abs(retry_integrator%z(1) - 1.125_dp) > 1.0e-14_dp .or. &
        abs(retry_field%H - 0.625_dp) > 1.0e-14_dp) then
      error stop 'retry path lost the boundary event state'
    end if
    if (abs(retry_integrator%last_step_fraction - 0.625_dp) > 1.0e-14_dp .or. &
        abs(retry_integrator%last_event_fraction_width - 0.01_dp) > &
        1.0e-14_dp) then
      error stop 'retry path reported the wrong boundary event time'
    end if
  end subroutine test_step_retry

  subroutine test_configured_event_tolerances
    type(symplectic_integrator_t) :: loose_integrator, tight_integrator
    type(field_can_t) :: event_field
    real(dp) :: configured_fraction_tolerance, configured_radial_tolerance
    integer :: event_status

    eval_field => evaluate_linear_radial
    event_field%ro0 = 1.0_dp
    event_field%mu = 1.0_dp

    loose_integrator%z = [0.9_dp, 0.0_dp, 0.0_dp, 0.0_dp]
    loose_integrator%dt = 1.0_dp
    loose_integrator%ntau = 1
    loose_integrator%rtol = 1.0e-12_dp
    boundary_event_fraction_tolerance = 1.0e-4_dp
    boundary_event_radial_tolerance = 1.0e-4_dp
    call get_boundary_event_tolerances(1.0e-12_dp, &
      configured_fraction_tolerance, configured_radial_tolerance)
    if (configured_fraction_tolerance /= 1.0e-4_dp .or. &
        configured_radial_tolerance /= 1.0e-4_dp) then
      error stop 'configured event tolerances were not selected'
    end if
    call advance_symplectic_with_boundary(loose_integrator, event_field, &
      nonlinear_boundary_step, event_status)
    if (event_status /= SYMPLECTIC_STEP_BOUNDARY) then
      error stop 'loose configured event tolerances rejected the crossing'
    end if

    tight_integrator%z = [0.9_dp, 0.0_dp, 0.0_dp, 0.0_dp]
    tight_integrator%dt = 1.0_dp
    tight_integrator%ntau = 1
    tight_integrator%rtol = 1.0e-12_dp
    boundary_event_fraction_tolerance = 1.0e-8_dp
    boundary_event_radial_tolerance = 1.0e-8_dp
    call advance_symplectic_with_boundary(tight_integrator, event_field, &
      nonlinear_boundary_step, event_status)
    boundary_event_fraction_tolerance = -1.0_dp
    boundary_event_radial_tolerance = -1.0_dp
    if (event_status /= SYMPLECTIC_STEP_EVENT_NOT_CONVERGED) then
      error stop 'tight radial tolerance accepted an unresolved crossing'
    end if
    if (any(tight_integrator%z /= [0.9_dp, 0.0_dp, 0.0_dp, 0.0_dp])) then
      error stop 'unresolved configured event changed the accepted state'
    end if
  end subroutine test_configured_event_tolerances

  subroutine test_solver_basin_is_not_boundary
    type(symplectic_integrator_t) :: basin_integrator
    type(field_can_t) :: basin_field
    real(dp) :: initial_state(4)
    integer :: basin_status

    initial_state = [0.5_dp, 0.1_dp, 0.2_dp, 0.3_dp]
    basin_integrator%z = initial_state
    basin_integrator%dt = 0.1_dp
    basin_integrator%ntau = 1
    basin_integrator%rtol = 1.0e-12_dp
    call advance_symplectic_with_boundary(basin_integrator, basin_field, &
      basin_limited_step, basin_status)
    if (basin_status /= SYMPLECTIC_STEP_EVENT_NOT_CONVERGED) then
      error stop 'solver-basin limit was promoted to a physical boundary event'
    end if
    if (any(basin_integrator%z /= initial_state)) then
      error stop 'solver-basin failure changed the accepted state'
    end if
  end subroutine test_solver_basin_is_not_boundary

  subroutine test_pivoted_solve
    ! Gauss3-size system (n = 12) with a zero leading diagonal: needs row
    ! pivoting. Checks the residual of A x = b against a stored copy.
    integer, parameter :: n = 12
    real(dp) :: a(n, n), a0(n, n), b(n), b0(n)
    integer :: i, j, st

    do j = 1, n
      do i = 1, n
        a(i, j) = 1.0_dp/real(i + 2*j - 1, dp) + merge(2.0_dp, 0.0_dp, i == j)
      end do
    end do
    a(1, 1) = 0.0_dp
    a(2, 1) = 3.0_dp
    b = [(sin(real(i, dp)), i = 1, n)]
    a0 = a
    b0 = b
    call solve_newton_system(a, b, st)
    if (st /= SYMPLECTIC_STEP_OK) error stop 'pivoted Newton system failed'
    if (maxval(abs(matmul(a0, b) - b0)) > 1.0e-13_dp) then
      error stop 'pivoted Newton system has a large residual'
    end if
  end subroutine test_pivoted_solve

  subroutine test_lcfs_location
    real(dp), parameter :: timesteps(3) = [0.02_dp, 0.01_dp, 0.005_dp]
    integer, parameter :: modes(4) = [EXPL_IMPL_EULER, IMPL_EXPL_EULER, &
      MIDPOINT, LOBATTO3]
    real(dp), parameter :: exact_event_time = 0.1_dp
    real(dp) :: event_time, current_error, previous_error
    integer :: i, j

    do j = 1, size(modes)
      previous_error = huge(1.0_dp)
      do i = 1, size(timesteps)
        call locate_linear_boundary(modes(j), timesteps(i), event_time)
        current_error = abs(event_time - exact_event_time)
        if (current_error > 2.0_dp*timesteps(i)) then
          print *, 'mode, timestep, event time:', modes(j), timesteps(i), &
            event_time
          error stop 'boundary time disagrees with analytic crossing'
        end if
        if (current_error > previous_error + 256.0_dp*epsilon(1.0_dp)) then
          print *, 'mode, timestep, errors:', modes(j), timesteps(i), &
            previous_error, current_error
          error stop 'boundary time failed to converge under timestep refinement'
        end if
        previous_error = current_error
      end do
    end do
  end subroutine test_lcfs_location

  subroutine locate_linear_boundary(mode, timestep, event_time)
    integer, intent(in) :: mode
    real(dp), intent(in) :: timestep
    real(dp), intent(out) :: event_time
    type(symplectic_integrator_t) :: event_integrator
    type(field_can_t) :: event_field
    real(dp) :: z0(4)
    integer :: event_status, step

    eval_field => evaluate_linear_radial
    event_field%ro0 = 1.0_dp
    event_field%mu = 1.0_dp
    z0 = [0.9_dp, 0.0_dp, 0.0_dp, 0.0_dp]
    call orbit_sympl_init(event_integrator, event_field, z0, &
      timestep, 1, 1.0e-12_dp, mode)

    do step = 1, 1000
      call orbit_timestep_sympl(event_integrator, event_field, event_status)
      if (event_status == SYMPLECTIC_STEP_BOUNDARY) exit
      if (event_status /= SYMPLECTIC_STEP_OK) then
        print *, 'mode, timestep, status, residual, width:', mode, timestep, &
          event_status, event_integrator%last_event_radial_residual, &
          event_integrator%last_event_fraction_width
        error stop 'analytic boundary trace ended with a numerical failure'
      end if
    end do
    if (event_status /= SYMPLECTIC_STEP_BOUNDARY) then
      error stop 'analytic boundary trace did not reach the boundary'
    end if
    if (event_integrator%z(1) /= 1.0_dp) then
      error stop 'boundary event endpoint is not on the boundary'
    end if
    if (.not. boundary_event_converged( &
        event_integrator%last_event_fraction_width, &
        event_integrator%last_event_radial_residual, 1.0e-11_dp, &
        1.0e-10_dp)) then
      error stop 'reported boundary event does not meet its tolerances'
    end if
    event_time = (real(step - 1, dp) + &
      event_integrator%last_step_fraction)*timestep
  end subroutine locate_linear_boundary
end program test_newton_solver_status
