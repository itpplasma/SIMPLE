program test_spectre_fo_neighbour_sheet
    ! A full-orbit phase of interface 1 whose gyration straddles interface 2
    ! is still on a sheet: it must continue as full orbit rather than leave
    ! through the instantaneous map.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use magfie_sub, only: set_magfie_spectre_field
    use field_spectre, only: spectre_field_t, create_spectre_field
    use spectre_fo_hybrid, only: spectre_fo_state_t, spectre_fo_configure, &
                                 spectre_fo_advance_until_exit, spectre_fo_enter, &
                                 spectre_fo_radial_larmor, SPECTRE_FO_OK
    implicit none

    type(spectre_field_t) :: sf
    type(spectre_fo_state_t) :: state
    character(len=1024) :: h5file
    real(dp), parameter :: RO = 3.0e3_dp
    real(dp) :: y(5), used, rho_r
    integer :: status, j, n, owner, exits, straddling
    logical :: exited

    call get_command_argument(1, h5file)
    call create_spectre_field(sf, trim(h5file), status)
    if (status /= 0) error stop 'fixture initialization failed'
    call set_magfie_spectre_field(sf)
    call spectre_fo_configure(1.0e-9_dp)

    exits = 0
    straddling = 0
    do j = 1, 16
        y = [1.9_dp, 8.0_dp*atan(1.0_dp)*real(j - 1, dp)/16.0_dp, 0.3_dp, 1.0_dp, &
             merge(0.4_dp, -0.4_dp, mod(j, 2) == 0)]
        call spectre_fo_radial_larmor(y, 2, RO, rho_r, status)
        if (status /= SPECTRE_FO_OK) error stop 'larmor sample'
        y(1) = 2.0_dp - 0.5_dp*rho_r
        if (y(1) - 1.0_dp > 4.0_dp*rho_r) straddling = straddling + 1
        call spectre_fo_enter(state, y, 2, 1, RO, status)
        if (status /= SPECTRE_FO_OK) cycle
        exited = .false.
        do n = 1, 4000
            call spectre_fo_advance_until_exit(state, 1.0_dp, RO, used, y, owner, &
                                               exited, status)
            if (status /= SPECTRE_FO_OK) exit
            if (exited) exit
        end do
        if (.not. exited) cycle
        exits = exits + 1
        if (state%exit_fallback) then
            print '(a,i0)', 'instantaneous exit next to a sheet, marker ', j
            error stop 'neighbour sheet exit fell back to the instantaneous map'
        end if
    end do
    print '(a,i0,a,i0)', 'starts half a radial Larmor radius from interface 2: ', &
        straddling, ', averaged exits: ', exits
    if (straddling == 0) error stop 'no start straddles interface 2'
    if (exits == 0) error stop 'no full orbit exited'
end program test_spectre_fo_neighbour_sheet
