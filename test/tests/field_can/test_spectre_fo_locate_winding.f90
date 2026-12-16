program test_spectre_fo_locate_winding
    ! Guiding-centre angles are carried unwrapped and reach 1e5 rad over 0.3 s
    ! of alpha tracing. Locating a Cartesian point from such a guess must
    ! succeed and return the guess's winding.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use magfie_sub, only: set_magfie_spectre_field
    use field_spectre, only: spectre_field_t, create_spectre_field
    use spectre_fo_hybrid, only: spectre_fo_configure
    use spectre_fo_field, only: spectre_fo_field_local, spectre_fo_field_locate, &
                                spectre_fo_local_t
    implicit none

    type(spectre_field_t) :: sf
    type(spectre_fo_local_t) :: loc
    character(len=1024) :: h5file
    real(dp), parameter :: TWOPI = 8.0_dp*atan(1.0_dp)
    real(dp), parameter :: WINDINGS(4) = [0.0_dp, 1.0e4_dp, 3.0e5_dp, 1.0e6_dp]
    real(dp) :: u0(3), u(3), shift(3)
    integer :: status, owner, k, j

    call get_command_argument(1, h5file)
    call create_spectre_field(sf, trim(h5file), status)
    if (status /= 0) error stop 'fixture initialization failed'
    call set_magfie_spectre_field(sf)
    call spectre_fo_configure(1.0e-9_dp)

    do j = 1, 2
        u0 = [0.3_dp + 0.9_dp*real(j - 1, dp), 0.7_dp, 0.4_dp]
        call spectre_fo_field_local(u0, j, loc)
        do k = 1, size(WINDINGS)
            shift = [0.0_dp, -WINDINGS(k)*TWOPI, WINDINGS(k)*TWOPI]
            u = u0 + shift + [0.0_dp, 1.0e-3_dp, -1.0e-3_dp]
            owner = j
            call spectre_fo_field_locate(loc%x, u, owner, status)
            if (status /= 0) then
                print '(a,i0,a,es9.2,a,i0)', 'volume ', j, ', winding ', WINDINGS(k), &
                    ': status ', status
                error stop 'locate failed for wound angles'
            end if
            if (owner /= j .or. maxval(abs(u - u0 - shift)) > 1.0e-8_dp) then
                print '(a,3es12.4)', 'u - u0 - shift: ', u - u0 - shift
                error stop 'locate returned the wrong point or winding'
            end if
        end do
    end do
    print '(a)', 'wound angles are located'
end program test_spectre_fo_locate_winding
