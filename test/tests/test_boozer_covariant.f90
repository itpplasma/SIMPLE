!> The parallel drift term h . curl h in Boozer coordinates against the VMEC field.
!>
!> The scalar is the same in all coordinates. B_theta and B_phi depend on s only, so that
!> without B_s it is far too small in a three-dimensional field.
program test_boozer_covariant
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use boozer_coordinates_mod, only: use_B_r
    use boozer_sub, only: get_boozer_coordinates, vmec_to_boozer
    use magfie_sub, only: init_magfie, magfie, VMEC, BOOZER
    use simple, only: init_vmec

    implicit none

    integer, parameter :: COUNT = 1000
    real(dp), parameter :: TWOPI = 8.0_dp*atan(1.0_dp)
    !> Powers of the root of x**4 = x + 1, for equidistributed points.
    real(dp), parameter :: ROTATION(3) = 1.2207440846057596_dp**[-1, -2, -3]
    !> The two radial interpolations differ by 3 % in this term, a missing B_s by 100 %.
    real(dp), parameter :: TOL_DRIFT = 0.1_dp
    character(len=512) :: file
    real(dp) :: fper, x(3, COUNT), y(3), truth(COUNT), drift(COUNT), error
    integer :: i

    call get_command_argument(1, file)
    call init_vmec(trim(file), 5, 5, 5, fper)
    use_B_r = .true.
    call get_boozer_coordinates
    do i = 1, COUNT
        x(:, i) = modulo(i*ROTATION, 1.0_dp)*[0.8_dp, TWOPI, fper] + &
                  [0.1_dp, 0.0_dp, 0.0_dp]
    end do
    call init_magfie(VMEC)
    do i = 1, COUNT
        call sample(x(:, i), truth(i))
    end do
    call init_magfie(BOOZER)
    do i = 1, COUNT
        y = x(:, i)
        call vmec_to_boozer(x(1, i), x(2, i), x(3, i), y(2), y(3))
        call sample(y, drift(i))
    end do
    error = sqrt(sum((drift - truth)**2)/sum(truth**2))
    print '(a,es9.2)', 'h . curl h, relative difference to VMEC:', error
    if (.not. error < TOL_DRIFT) error stop 'test_boozer_covariant FAILED'

contains

    subroutine sample(position, twist)
        real(dp), intent(in) :: position(3)
        real(dp), intent(out) :: twist
        real(dp) :: bmod, sqrtg, bder(3), direction(3), hctrvr(3), hcurl(3)

        call magfie(position, bmod, sqrtg, bder, direction, hctrvr, hcurl)
        twist = dot_product(direction, hcurl)
    end subroutine sample

end program test_boozer_covariant
