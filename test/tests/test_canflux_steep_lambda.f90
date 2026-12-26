program test_canflux_steep_lambda
    !> The field in canonical flux coordinates where the stream function lambda is so steep
    !> that B_vartheta has peaks narrower than the grid.
    !>
    !> |B| and h.curl(h), which sets the drift along the field line, do not depend on the
    !> coordinates. The reference is their value from R, Z and lambda in VMEC coordinates,
    !> which never uses the table. With 8 grid points per period of the shortest mode the
    !> errors are 1.2e-3 and 1.6e-2, falling with the grid. Taking dG/dvartheta_c from
    !> differences between grid points gives 0.43 for the second.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use field_can_mod, only: field_can_from_name, ref_to_integ
    use get_can_sub, only: get_canonical_coordinates
    use magfie_sub, only: CANFLUX, init_magfie, magfie, VMEC
    use new_vmec_stuff_mod, only: rmajor, slam
    use simple, only: init_vmec
    use vmec_field_eval, only: vmec_lambda_interpolate

    implicit none

    integer, parameter :: NS = 7, NT = 48, NP = 16
    real(dp), parameter :: TWOPI = 2.0_dp*acos(-1.0_dp)
    ! Smallest d(theta + lambda)/d theta after the scaling, as in strongly shaped devices.
    real(dp), parameter :: SMALLEST = 0.3_dp
    real(dp) :: field_period, lambda, slope, steepest, x(3), x_can(3)
    real(dp) :: b, twist, b_vmec, twist_vmec
    real(dp) :: worst_b, worst_twist
    integer :: i, j, k

    call init_vmec('wout.nc', 5, 5, 8, field_period)
    steepest = 0.0_dp
    do i = 1, 20
        do j = 1, 200
            do k = 1, 50
               call vmec_lambda_interpolate(0.05_dp*i, TWOPI*j/200, field_period*k/50, &
                                             lambda, slope)
                steepest = min(steepest, slope)
            end do
        end do
    end do
    slam = slam*(SMALLEST - 1.0_dp)/steepest
    call get_canonical_coordinates
    call field_can_from_name('flux')

    worst_b = 0.0_dp
    worst_twist = 0.0_dp
    do i = 1, NS
        do j = 1, NT
            do k = 1, NP
                x = [0.2_dp + 0.1_dp*i, TWOPI*j/NT, field_period*k/NP]
                call init_magfie(VMEC)
                call field_at(x, b_vmec, twist_vmec)
                call ref_to_integ(x, x_can)
                call init_magfie(CANFLUX)
                call field_at(x_can, b, twist)
                worst_b = max(worst_b, abs(b/b_vmec - 1.0_dp))
                worst_twist = max(worst_twist, 1d2*rmajor*abs(twist - twist_vmec))
            end do
        end do
    end do
    print '(a,2es10.2)', ' error of |B| and of R h.curl(h):', worst_b, worst_twist
    if (.not. worst_b < 3.0e-3_dp) error stop 'wrong |B|'
    if (.not. worst_twist < 5.0e-2_dp) error stop 'wrong h.curl(h)'
    print *, 'PASS'

contains

    subroutine field_at(x, b, twist)
        real(dp), intent(in) :: x(3)
        real(dp), intent(out) :: b, twist
        real(dp) :: sqrtg, bder(3), hcov(3), hctr(3), hcurl(3)

        call magfie(x, b, sqrtg, bder, hcov, hctr, hcurl)
        twist = dot_product(hcov, hcurl)
    end subroutine field_at
end program test_canflux_steep_lambda
