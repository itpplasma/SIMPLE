module pauli_step_check
    !> Spurious gyration of Pauli particles for the field, markers and step of a run.
    !>
    !> One Boris step turns v_perp of a Pauli particle by almost pi, so v_perp alternates
    !> in sign. The variation of the field along the orbit can amplify it. No formula
    !> covers all harmonics of a real field, so markers of the run are pushed with a small
    !> v_perp added at the start.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use orbit_fo_boris, only: fo_state_t, fo_step, fo_to_gc, FO_OK, FO_PARASITIC

    implicit none
    private
    public :: gyration_runs_away

contains

    !> v_perp = SEED v at the start grows above the bound of fo_step within n steps.
    logical function gyration_runs_away(start, n)
        type(fo_state_t), intent(in) :: start
        integer, intent(in) :: n
        real(dp), parameter :: SEED = 0.02_dp
        ! Steps between two tests for a loss. They cost as much as the push.
        integer, parameter :: LOSS_INTERVAL = 8
        type(fo_state_t) :: st
        real(dp) :: speed, s, theta, phi, vpar
        integer :: i, status

        gyration_runs_away = .false.
        st = start
        speed = sqrt(2.0_dp)*st%pabs
        st%v = st%v + SEED*speed*perpendicular(st%v)
        do i = 1, n
            call fo_step(st, status)
            if (status == FO_PARASITIC) then
                call fo_to_gc(st, s, theta, phi, vpar, status)
                gyration_runs_away = status == FO_OK
                return
            end if
            if (status /= FO_OK) return
            if (mod(i, LOSS_INTERVAL) /= 0) cycle
            call fo_to_gc(st, s, theta, phi, vpar, status)
            if (status /= FO_OK) return
        end do
    end function gyration_runs_away

    pure function perpendicular(v) result(e)
        real(dp), intent(in) :: v(3)
        real(dp) :: e(3)

        e = 0.0_dp
        e(minloc(abs(v), 1)) = 1.0_dp
        e = e - dot_product(e, v)/max(dot_product(v, v), tiny(1.0_dp))*v
        e = e/norm2(e)
    end function perpendicular
end module pauli_step_check
