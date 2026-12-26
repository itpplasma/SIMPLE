program test_axis_unique
    !> |B| and h_phi do not depend on the poloidal angle on the axis, and h_theta vanishes
    !> there. A spread that stays finite makes the drift (dB/dtheta)/rho infinite and holds
    !> markers in place next to the axis.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use util, only: twopi
    use simple, only: tracer_t
    use simple_main, only: init_field
    use params, only: field_input, coord_input
    use field_can_mod, only: field_can_t, evaluate
    use velo_mod, only: isw_field_type
    use magfie_sub, only: CANFLUX, BOOZER, MEISS, ALBERT

    implicit none

    integer, parameter :: KINDS(4) = [CANFLUX, BOOZER, MEISS, ALBERT], ANGLES = 7
    !> |B| varies by about rho times the inverse aspect ratio.
    real(dp), parameter :: RHO = 1.0e-9_dp, BOUND = 1.0e-8_dp
    type(tracer_t) :: norb
    type(field_can_t) :: f
    real(dp) :: bmod(ANGLES), hph(ANGLES), hth(ANGLES), radius, spread(3)
    integer :: i, j
    logical :: failed

    field_input = 'wout.nc'
    coord_input = 'wout.nc'
    failed = .false.
    do i = 1, size(KINDS)
        isw_field_type = KINDS(i)
        call init_field(norb, 'wout.nc', 5, 5, 5, 1)
        radius = RHO
        if (any(KINDS(i) == [CANFLUX, BOOZER])) radius = RHO**2
        do j = 1, ANGLES
            call evaluate(f, radius, twopi*j/ANGLES, 0.3_dp, 0)
            bmod(j) = f%Bmod
            hph(j) = f%hph
            hth(j) = f%hth
        end do
        spread = [maxval(bmod)/minval(bmod), maxval(hph)/minval(hph), &
                  1.0_dp + maxval(abs(hth/hph))] - 1.0_dp
        print '(a,i2,3es10.2)', 'coordinates', KINDS(i), spread
        failed = failed .or. any(abs(spread) > BOUND)
    end do
    if (failed) error stop 'the field is not unique on the axis'
end program test_axis_unique
