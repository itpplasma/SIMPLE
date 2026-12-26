program test_canflux_theta_root
    !> The VMEC angle of a straight-field-line angle where the stream function is so steep
    !> that theta + lambda only just increases. The plain Newton iteration cycles there.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
    use get_can_sub, only: vmec_theta
    use new_vmec_stuff_mod, only: slam
    use simple, only: init_vmec
    use vmec_field_eval, only: vmec_lambda_interpolate

    implicit none

    integer, parameter :: NT = 200, NP = 50
    real(dp), parameter :: S = 0.5_dp, TWOPI = 2.0_dp*acos(-1.0_dp)
    ! Smallest d(theta + lambda)/d theta after the scaling.
    real(dp), parameter :: SMALLEST = 0.05_dp
    real(dp) :: field_period, angle, theta, phi, lambda, slope, steepest, error, worst
    integer :: i, j

    call init_vmec('wout.nc', 5, 5, 3, field_period)
    steepest = 0.0_dp
    do i = 1, NT
        do j = 1, NP
            call vmec_lambda_interpolate(S, TWOPI*i/NT, field_period*j/NP, &
                                         lambda, slope)
            steepest = min(steepest, slope)
        end do
    end do
    slam = slam*(SMALLEST - 1.0_dp)/steepest

    worst = 0.0_dp
    do i = 1, NT
        do j = 1, NP
            angle = TWOPI*i/NT
            phi = field_period*j/NP
            theta = vmec_theta(S, angle, phi, start=angle)
            call vmec_lambda_interpolate(S, theta, phi, lambda, slope)
            error = abs(theta + lambda - angle)
            worst = max(worst, error)
        end do
    end do
    ! The angle of a lost marker is NaN and has no root. The search must end.
    angle = ieee_value(1.0_dp, ieee_quiet_nan)
    print *, 'root for NaN', vmec_theta(S, angle, 0.0_dp, start=0.0_dp)
    print *, 'steepest lambda before scaling', steepest, 'largest residual', worst
    if (.not. worst < 1.0e-12_dp) error stop 'the angle is not a root'
    print *, 'PASS'
end program test_canflux_theta_root
