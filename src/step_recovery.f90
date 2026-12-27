!> Checks of a step, and the steps that replace a rejected one.
module step_recovery
    use util, only: sqrt2, twopi
    use simple, only: reseed_recovery_sympl, symplectic_recovery_coordinates, &
                      tracer_t
    use magfie_sub, only: ALBERT
    use field_can_mod, only: field_can_t, evaluate_field => evaluate, integ_to_ref
    use params, only: dtaumin, relerr, isw_field_type, &
                      max_consecutive_warning_holds, radial_electric_potential_slope
    use diag_counters, only: count_event, EVT_WARNING_STEP_SKIP, &
                             EVT_SYMPLECTIC_RK_RECOVERY
    use orbit_symplectic_base, only: symplectic_integrator_t, &
                                     symplectic_newton_warning_mode

    implicit none

    private
    public :: recovery_state_has_valid_phase_space, recovery_state_is_physical, &
              recover_step, locate_linear_lcfs, locate_validated_lcfs, &
              crosses_reference_boundary, locate_reference_crossing, &
              validate_rk_state, validate_rk_step_or_reference_boundary, &
              validate_symplectic_endpoint, record_rk_boundary_event, &
              hold_isolated_warning_failure

    integer, parameter :: dp = kind(1.0d0)
    integer, parameter :: RK_RECOVERY_STEP_LIMIT = 10000
    real(dp), parameter :: MOMENTUM_SANITY_FRACTION = 0.005_dp
    ! Wide enough for the energy oscillation of the first-order methods.
    real(dp), parameter :: SYMPLECTIC_JUMP_FRACTION = 0.2_dp

contains

    logical function recovery_state_has_valid_phase_space(z)
        use finite_check, only: is_finite

        real(dp), intent(in) :: z(5)

        recovery_state_has_valid_phase_space = all(is_finite(z)) .and. &
                                               z(4) > 0.0_dp .and. &
                                          abs(z(5)) <= 1.0_dp + 100.0_dp*epsilon(1.0_dp)
    end function recovery_state_has_valid_phase_space

    logical function recovery_state_is_physical(z, expected_momentum)
        real(dp), intent(in) :: z(5), expected_momentum

        recovery_state_is_physical = recovery_state_has_valid_phase_space(z) .and. &
                                     abs(z(4) - expected_momentum) <= &
                      MOMENTUM_SANITY_FRACTION*max(abs(expected_momentum), tiny(1.0_dp))
    end function recovery_state_is_physical

    !> Take the interval of a failed symplectic step from si_start and f_start with the
    !> adaptive Runge-Kutta method and keep the magnetic moment and the momentum. status is
    !> 0 for a step that the symplectic scheme can continue, 1 for a boundary event at z
    !> after `fraction` of the step, and 2 for a failure.
    subroutine recover_step(orbit, si_start, f_start, z, fraction, status, &
                            reference_boundary)
        use alpha_lifetime_sub, only: orbit_timestep_axis
        type(tracer_t), intent(inout) :: orbit
        type(symplectic_integrator_t), intent(in) :: si_start
        type(field_can_t), intent(in) :: f_start
        real(dp), intent(out) :: z(5), fraction
        integer, intent(out) :: status
        logical, intent(out) :: reference_boundary
        real(dp) :: z_start(5), z_end(5)

        call symplectic_recovery_coordinates(si_start, f_start, z_start)
        z = z_start
        call orbit_timestep_axis(z, dtaumin, dtaumin, relerr, status, &
                                 RK_RECOVERY_STEP_LIMIT)
        z_end = z
        call validate_rk_step_or_reference_boundary(z_start, z_end, orbit%fper, &
                                 si_start%pabs, z, fraction, status, reference_boundary)
        if (status == 1 .and. .not. reference_boundary) then
            z_end = z
            call locate_validated_lcfs(z_start, z_end, orbit%fper, z, fraction, status)
        end if
        if (status /= 0) return
        call reseed_recovery_sympl(orbit%si, orbit%f, z, si_start%pabs)
        call count_event(EVT_SYMPLECTIC_RK_RECOVERY)
    end subroutine recover_step

    pure subroutine locate_linear_lcfs(z_start, z_end, field_period, z_event, &
                                       event_fraction)
        real(dp), intent(in) :: z_start(5), z_end(5), field_period
        real(dp), intent(out) :: z_event(5), event_fraction
        real(dp) :: theta_delta, phi_delta

        event_fraction = 1d0
        if (z_end(1) > z_start(1)) then
            event_fraction = min(1d0, max(0d0, &
                                          (1d0 - z_start(1))/(z_end(1) - z_start(1))))
        end if
        theta_delta = modulo(z_end(2) - z_start(2) + 0.5d0*twopi, twopi) - &
                      0.5d0*twopi
        phi_delta = modulo(z_end(3) - z_start(3) + 0.5d0*field_period, &
                           field_period) - 0.5d0*field_period
        z_event(1) = 1d0
        z_event(2) = z_start(2) + event_fraction*theta_delta
        z_event(3) = z_start(3) + event_fraction*phi_delta
        z_event(4:5) = z_start(4:5) + &
                       event_fraction*(z_end(4:5) - z_start(4:5))
    end subroutine locate_linear_lcfs

    subroutine locate_validated_lcfs(z_start, z_end, field_period, z_event, &
                                     event_fraction, ierr)
        use finite_check, only: is_finite

        real(dp), intent(in) :: z_start(5), z_end(5), field_period
        real(dp), intent(out) :: z_event(5), event_fraction
        integer, intent(inout) :: ierr

        if (.not. all(is_finite(z_start)) .or. &
            .not. all(is_finite(z_end))) then
            z_event = z_start
            event_fraction = 0.0_dp
            ierr = 2
            return
        end if

        call locate_linear_lcfs(z_start, z_end, field_period, z_event, &
                                event_fraction)
        if (all(is_finite(z_event)) .and. &
            event_fraction >= 0.0_dp .and. event_fraction <= 1.0_dp .and. &
            recovery_state_is_physical(z_event, z_start(4))) return

        ! The legacy chamber is the native integration-coordinate surface
        ! z(1)=1, which need not coincide with reference rho=1 for a perturbed
        ! canonical map. Accept only a physical event inside the attempted
        ! microstep; never extrapolate a chamber flag into a loss.
        z_event = z_start
        event_fraction = 0.0_dp
        ierr = 2
    end subroutine locate_validated_lcfs

    logical function crosses_reference_boundary(z_start, z_end)
        use finite_check, only: is_finite
        use field_can_albert, only: integ_to_ref_radius_albert, albert_rho_inside

        real(dp), intent(in) :: z_start(5), z_end(5)
        real(dp) :: s_start, s_end

        crosses_reference_boundary = .false.
        if (.not. all(is_finite(z_start)) .or. &
            .not. all(is_finite(z_end))) return
        ! Most steps end well inside the plasma; no radius map is needed there.
        if (albert_rho_inside(z_end(1))) return
        ! Only the radius decides the crossing; skip the angular splines.
        s_start = integ_to_ref_radius_albert(z_start(1:3))
        s_end = integ_to_ref_radius_albert(z_end(1:3))
        if (.not. is_finite(s_start) .or. .not. is_finite(s_end)) return
        crosses_reference_boundary = s_start < 1.0_dp .and. s_end >= 1.0_dp
    end function crosses_reference_boundary

    subroutine locate_reference_crossing(z_start, z_end, field_period, &
                                         z_event, event_fraction, found)
        use finite_check, only: is_finite
        use field_can_albert, only: integ_to_ref_radius_albert

        real(dp), intent(in) :: z_start(5), z_end(5), field_period
        real(dp), intent(out) :: z_event(5), event_fraction
        logical, intent(out) :: found
        real(dp) :: delta(5), z_trial(5), s_start, s_end, s_trial, u_event(3)
        real(dp) :: fraction_low, fraction_high, fraction_mid
        integer :: iteration

        found = .false.
        z_event = z_start
        event_fraction = 0.0_dp
        if (.not. all(is_finite(z_start)) .or. &
            .not. all(is_finite(z_end))) return
        s_start = integ_to_ref_radius_albert(z_start(1:3))
        s_end = integ_to_ref_radius_albert(z_end(1:3))
        if (.not. is_finite(s_start) .or. .not. is_finite(s_end)) return
        if (s_start >= 1.0_dp .or. s_end < 1.0_dp) return

        delta = z_end - z_start
        delta(2) = modulo(delta(2) + 0.5_dp*twopi, twopi) - 0.5_dp*twopi
        delta(3) = modulo(delta(3) + 0.5_dp*field_period, field_period) - &
                   0.5_dp*field_period
        fraction_low = 0.0_dp
        fraction_high = 1.0_dp
        do iteration = 1, 64
            fraction_mid = 0.5_dp*(fraction_low + fraction_high)
            z_trial = z_start + fraction_mid*delta
            s_trial = integ_to_ref_radius_albert(z_trial(1:3))
            if (.not. is_finite(s_trial)) return
            if (s_trial >= 1.0_dp) then
                fraction_high = fraction_mid
            else
                fraction_low = fraction_mid
            end if
        end do
        event_fraction = fraction_high
        z_event = z_start + event_fraction*delta
        call integ_to_ref(z_event(1:3), u_event)
        if (.not. all(is_finite(u_event))) return
        if (abs(u_event(1) - 1.0_dp) > 0.05_dp) return
        found = .true.
    end subroutine locate_reference_crossing

    subroutine validate_rk_state(z_start, z_end, ierr, expected_momentum, &
                                 momentum_fraction)
        use finite_check, only: is_finite

        real(dp), intent(in) :: z_start(5)
        real(dp), intent(inout) :: z_end(5)
        integer, intent(inout) :: ierr
        real(dp), intent(in), optional :: expected_momentum, momentum_fraction
        real(dp) :: momentum_reference, fraction
        logical :: momentum_valid

        if (ierr /= 0) return
        momentum_reference = z_start(4)
        momentum_valid = .true.
        fraction = MOMENTUM_SANITY_FRACTION
        if (present(momentum_fraction)) fraction = momentum_fraction
        if (present(expected_momentum)) then
            momentum_reference = expected_momentum
            momentum_valid = abs(z_end(4) - momentum_reference) <= &
                fraction*max(abs(momentum_reference), tiny(1.0_dp))
        end if
        if (all(is_finite(z_end)) .and. z_end(4) > 0.0_dp .and. &
            abs(z_end(5)) <= 1.0_dp + 100.0_dp*epsilon(1.0_dp) .and. &
            momentum_valid) return

        z_end = z_start
        ierr = 2
    end subroutine validate_rk_state

    subroutine validate_rk_step_or_reference_boundary(z_start, z_candidate, &
                             field_period, expected_momentum, z, event_fraction, ierr, &
                                                      reference_boundary)
        real(dp), intent(in) :: z_start(5), z_candidate(5), field_period
        real(dp), intent(in), optional :: expected_momentum
        real(dp), intent(inout) :: z(5)
        real(dp), intent(out) :: event_fraction
        integer, intent(inout) :: ierr
        logical, intent(out) :: reference_boundary
        integer :: step_ierr

        reference_boundary = .false.
        event_fraction = 0.0_dp
        step_ierr = ierr
        if (step_ierr /= 0 .and. step_ierr /= 1) return

        if (isw_field_type == ALBERT) then
            if (crosses_reference_boundary(z_start, z_candidate)) then
                call locate_reference_crossing(z_start, z_candidate, &
                                    field_period, z, event_fraction, reference_boundary)
                if (reference_boundary) then
                    ierr = 0
                    call validate_rk_state(z_start, z, ierr, expected_momentum)
                    if (ierr == 0) then
                        ierr = 1
                        return
                    end if
                    reference_boundary = .false.
                end if
            end if
        end if

        if (step_ierr == 1) then
            z = z_candidate
            ierr = step_ierr
            return
        end if

        z = z_candidate
        ierr = 0
        call validate_rk_state(z_start, z, ierr, expected_momentum)
    end subroutine validate_rk_step_or_reference_boundary

    subroutine validate_symplectic_endpoint(si_start, anorb, z_start, &
                               z_candidate, z, event_fraction, ierr, reference_boundary)
        use field_can_mod, only: get_val
        use orbit_symplectic_base, only: MIDPOINT

        type(symplectic_integrator_t), intent(in) :: si_start
        type(tracer_t), intent(in) :: anorb
        real(dp), intent(in) :: z_start(5), z_candidate(5)
        real(dp), intent(inout) :: z(5)
        real(dp), intent(out) :: event_fraction
        integer, intent(out) :: ierr
        logical, intent(out) :: reference_boundary
        type(field_can_t) :: endpoint_field
        real(dp) :: z_physical(5), x_reference(3), pphi, momentum_reference
        integer :: momentum_ierr

        ierr = 0
        call validate_rk_step_or_reference_boundary(z_start, z_candidate, &
                            anorb%fper, z=z, event_fraction=event_fraction, ierr=ierr, &
                                                  reference_boundary=reference_boundary)
        if (ierr /= 0) then
            if (.not. reference_boundary .or. ierr /= 1) return
        end if

        ! The bound only catches non-local jumps, so the carried field is
        ! close enough at an ordinary endpoint; Euler's extrapolation error is
        ! O(dt). A located boundary event needs the field at the event point.
        endpoint_field = anorb%f
        if (reference_boundary) then
            pphi = si_start%z(4) + event_fraction*(anorb%si%z(4) - si_start%z(4))
            call evaluate_field(endpoint_field, z(1), z(2), z(3), 0)
            call get_val(endpoint_field, pphi)
        end if
        z_physical = z
        z_physical(4) = sqrt(endpoint_field%mu*endpoint_field%Bmod + &
                             0.5_dp*endpoint_field%vpar**2)
        z_physical(5) = endpoint_field%vpar/(sqrt2*z_physical(4))
        momentum_reference = si_start%pabs
        ! Kinetic momentum is invariant only without electric work.
        if (abs(radial_electric_potential_slope) > 0.0_dp) &
            momentum_reference = z_physical(4)
        momentum_ierr = 0
        call validate_rk_state(z_start, z_physical, momentum_ierr, &
                               momentum_reference, SYMPLECTIC_JUMP_FRACTION)
        if (momentum_ierr /= 0) then
            z = z_start
            ierr = momentum_ierr
            reference_boundary = .false.
        end if
    end subroutine validate_symplectic_endpoint

    subroutine record_rk_boundary_event(si, z, fraction, reference_radius)
        type(symplectic_integrator_t), intent(inout) :: si
        real(dp), intent(in) :: z(5), fraction
        logical, intent(in) :: reference_radius
        real(dp) :: u_event(3)

        si%last_step_fraction = fraction
        if (reference_radius) then
            call integ_to_ref(z(1:3), u_event)
            si%last_event_radial_residual = abs(u_event(1) - 1.d0)
        else
            si%last_event_radial_residual = abs(z(1) - 1.d0)
        end if
        si%last_event_fraction_width = 1.d0
    end subroutine record_rk_boundary_event

    subroutine hold_isolated_warning_failure(z, z_step_start, ierr_orbit, &
                                        hold_streak, numerical_hold, numerical_hold_any)
        real(dp), intent(inout) :: z(5)
        real(dp), intent(in) :: z_step_start(5)
        integer, intent(inout) :: ierr_orbit, hold_streak
        logical, intent(inout) :: numerical_hold, numerical_hold_any

        z = z_step_start
        if (.not. symplectic_newton_warning_mode) return
        if (hold_streak >= max_consecutive_warning_holds) return

        ! Preserve the historical warning-level behavior for one isolated
        ! unresolved microstep. Unlike the former permanent latch, the next
        ! microstep retries both pushers; a successful step resets the streak.
        call count_event(EVT_WARNING_STEP_SKIP)
        hold_streak = hold_streak + 1
        numerical_hold = .true.
        numerical_hold_any = .true.
        ierr_orbit = 0
    end subroutine hold_isolated_warning_failure

end module step_recovery
