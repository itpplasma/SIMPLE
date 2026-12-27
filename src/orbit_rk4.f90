module orbit_rk4
    !> Explicit Runge-Kutta step of fixed size (explicit_tables) for the guiding-centre
    !> equations in canonical coordinates, for traces of limited length (gc_step_check). After
    !> each step the parallel velocity is moved so that the energy keeps its first value,
    !> except next to a turning point.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use util, only: pi
    use explicit_tables, only: stages, table
    use field_can_mod, only: field_can_t, eval_field => evaluate, get_derivatives, &
                             radius_is_flux
    use orbit_symplectic_base, only: symplectic_integrator_t, sympl_rmax, &
                                     SYMPLECTIC_STEP_OK, SYMPLECTIC_STEP_MAXITER, &
                                     SYMPLECTIC_STEP_OUTSIDE_DOMAIN
    use orbit_systems_generated, only: gc_rates_canonical
    use diag_counters, only: count_event, EVT_R_NEGATIVE

    implicit none
    private
    public :: orbit_timestep_rk4

    ! theta turns arbitrarily fast next to the axis, sqrt(s) (cos theta, sin theta) does not.
    real(dp), parameter :: S_AXIS = 0.05_dp
    real(dp), parameter :: S_MIN = 1.0e-16_dp

contains

    !> si%ntau steps of size si%dt. f holds the field at si%z on entry and on return.
    subroutine orbit_timestep_rk4(si, f, ierr)
        type(symplectic_integrator_t), intent(inout) :: si
        type(field_can_t), intent(inout) :: f
        integer, intent(out) :: ierr
        integer :: ktau
        logical :: flux_radius

        flux_radius = radius_is_flux()
        ierr = SYMPLECTIC_STEP_OK
        do ktau = 1, si%ntau
            if (flux_radius .and. si%z(1) < S_AXIS) then
                call step_axis(si%z, si%dt, f)
            else
                call step_polar(si%z, si%dt, f)
            end if
            ! A comparison with NaN is false, so this also catches a state without value.
            if (.not. all(abs(si%z(1:4)) < huge(1.0_dp))) then
                ierr = SYMPLECTIC_STEP_MAXITER
                return
            end if
            if (si%z(1) < 0.0_dp) then
                call count_event(EVT_R_NEGATIVE)
                si%z(1) = -si%z(1)
                si%z(2) = si%z(2) + pi
            end if
            if (si%z(1) > sympl_rmax) then
                ierr = SYMPLECTIC_STEP_OUTSIDE_DOMAIN
                return
            end if
            call evaluate_state(f, si%z)
            call restore_energy(si, f)
        end do
    end subroutine orbit_timestep_rk4

    subroutine step_polar(z, h, f)
        real(dp), intent(inout) :: z(4)
        real(dp), intent(in) :: h
        type(field_can_t), intent(inout) :: f
        real(dp) :: k(4, stages), z0(4)
        integer :: i

        z0 = z
        call rates_here(f, z, k(:, 1))
        do i = 1, stages
            z = z0 + h*matmul(k(:, :i), table(:i, i))
            if (i < stages) call rates(f, z, k(:, i + 1))
        end do
    end subroutine step_polar

    subroutine step_axis(z, h, f)
        real(dp), intent(inout) :: z(4)
        real(dp), intent(in) :: h
        type(field_can_t), intent(inout) :: f
        real(dp) :: w0(4), w(4), k(4, stages), polar(4)
        integer :: i

        ! The first axis points along theta at the start of the step.
        w0 = [sqrt(max(z(1), S_MIN)), 0.0_dp, z(3:4)]
        w = w0
        call rates_here(f, z, polar)
        do i = 1, stages
            associate (s => max(w(1)**2 + w(2)**2, S_MIN))
               k(:, i) = [0.5_dp*polar(1)/s*w(1:2) + polar(2)*[-w(2), w(1)], polar(3:4)]
            end associate
            w = w0 + h*matmul(k(:, :i), table(:i, i))
            if (i < stages) call rates(f, to_polar(w, z(2)), polar)
        end do
        z(1) = w(1)**2 + w(2)**2
        z(2) = z(2) + atan2(w(2), w(1))
        z(3:4) = w(3:4)
    end subroutine step_axis

    pure function to_polar(w, theta) result(z)
        real(dp), intent(in) :: w(4), theta
        real(dp) :: z(4)

        z = [max(w(1)**2 + w(2)**2, S_MIN), theta + atan2(w(2), w(1)), w(3:4)]
    end function to_polar

    subroutine rates(f, z, zdot)
        type(field_can_t), intent(inout) :: f
        real(dp), intent(in) :: z(4)
        real(dp), intent(out) :: zdot(4)

        call eval_field(f, z(1), z(2), z(3), 0)
        call rates_here(f, z, zdot)
    end subroutine rates

    !> Rates where f already holds the field at z.
    subroutine rates_here(f, z, zdot)
        type(field_can_t), intent(inout) :: f
        real(dp), intent(in) :: z(4)
        real(dp), intent(out) :: zdot(4)

        call get_derivatives(f, z(4))
        call gc_rates_canonical(f, zdot)
    end subroutine rates_here

    subroutine restore_energy(si, f)
        type(symplectic_integrator_t), intent(inout) :: si
        type(field_can_t), intent(inout) :: f
        real(dp) :: vpar2, vpar

        vpar2 = f%vpar**2 + 2.0_dp*(si%energy - f%H)
        if (vpar2 < 0.0_dp .or. f%vpar**2 < 0.01_dp*si%energy) return
        vpar = sign(sqrt(vpar2), f%vpar)
        si%z(4) = si%z(4) + (vpar - f%vpar)*f%hph
        call get_derivatives(f, si%z(4))
    end subroutine restore_energy

    subroutine evaluate_state(f, z)
        type(field_can_t), intent(inout) :: f
        real(dp), intent(in) :: z(4)

        call eval_field(f, z(1), z(2), z(3), 0)
        call get_derivatives(f, z(4))
    end subroutine evaluate_state
end module orbit_rk4
