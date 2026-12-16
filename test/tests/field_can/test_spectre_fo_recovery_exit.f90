program test_spectre_fo_recovery_exit
    ! A recovery full orbit (iface = 0) that starts on an interface must leave
    ! through the gyroaveraged exit. If the guiding centre may cross that
    ! interface directly, the average may straddle it; on a sheet the full
    ! orbit continues until the gyration clears it.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use magfie_sub, only: set_magfie_spectre_field
    use field_spectre, only: spectre_field_t, create_spectre_field
    use spectre_fo_hybrid, only: spectre_fo_state_t, spectre_fo_configure, &
                          spectre_fo_advance_until_exit, spectre_fo_enter, SPECTRE_FO_OK
    implicit none

    type(spectre_field_t) :: sf
    character(len=1024) :: h5file
    real(dp), parameter :: RO = 1.0e4_dp
    real(dp), parameter :: JUMP_TOL(2) = [1.0e3_dp, 0.0_dp]
    integer :: status, k

    call get_command_argument(1, h5file)
    call create_spectre_field(sf, trim(h5file), status)
    if (status /= 0) error stop 'fixture initialization failed'
    call set_magfie_spectre_field(sf)
    do k = 1, 2
        call spectre_fo_configure(1.0e-9_dp, jump_tol=JUMP_TOL(k))
        call check_recoveries(k)
    end do
    print '(a)', 'recovery exits are gyroaveraged'

contains

    subroutine check_recoveries(k)
        integer, intent(in) :: k
        type(spectre_fo_state_t) :: state
        real(dp) :: y(5), used, dt
        integer :: j, n, owner, exits
        logical :: exited

        exits = 0
        do j = 1, 8
            y = [1.0_dp, 8.0_dp*atan(1.0_dp)*real(j - 1, dp)/8.0_dp, 0.0_dp, &
                 1.0_dp, merge(0.3_dp, -0.3_dp, mod(j, 2) == 0)]
            call spectre_fo_enter(state, y, 1, 0, RO, status)
            if (status /= SPECTRE_FO_OK) error stop 'recovery entry failed'
            dt = 1.0_dp
            exited = .false.
            do n = 1, 20000
                call spectre_fo_advance_until_exit(state, dt, RO, used, y, owner, &
                                                   exited, status)
                if (status /= SPECTRE_FO_OK) error stop 'recovery orbit failed'
                if (exited) exit
            end do
            if (.not. exited) cycle
            exits = exits + 1
            if (state%exit_fallback) then
                print '(a,2i3)', 'instantaneous recovery exit, case, marker ', k, j
                error stop 'recovery exit fell back to the instantaneous map'
            end if
        end do
        print '(a,i0,a,i0)', 'case ', k, ': averaged recovery exits ', exits
        if (exits == 0) error stop 'no recovery orbit exited'
    end subroutine check_recoveries

end program test_spectre_fo_recovery_exit
