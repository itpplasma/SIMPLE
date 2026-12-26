module recovery_field
    !> Outside of the program, because a nested callback needs an executable stack.
    use, intrinsic :: iso_fortran_env, only: dp => real64

    implicit none

    real(dp), parameter :: DRIFT = 0.1_dp

contains

    subroutine uniform(bmod, sqrtg, bder, hcovar, hctrvr, hcurl)
        real(dp), intent(out) :: bmod, sqrtg, bder(3), hcovar(3), hctrvr(3), hcurl(3)

        bmod = 1.0_dp
        sqrtg = 1.0_dp
        bder = 0.0_dp
        hcovar = [0.0_dp, 0.0_dp, 1.0_dp]
        hctrvr = [0.0_dp, 0.0_dp, 1.0_dp]
        hcurl = [DRIFT, 0.0_dp, 0.0_dp]
    end subroutine uniform

    subroutine blow_up_outside(x, bmod, sqrtg, bder, hcovar, hctrvr, hcurl)
        real(dp), intent(in) :: x(3)
        real(dp), intent(out) :: bmod, sqrtg, bder(3), hcovar(3), hctrvr(3), hcurl(3)

        call uniform(bmod, sqrtg, bder, hcovar, hctrvr, hcurl)
        if (x(1) > 1.0_dp) hcurl(1) = DRIFT/(1.0_dp - (x(1) - 1.0_dp)/0.02_dp)
    end subroutine blow_up_outside
end module recovery_field

program test_recovery_step
    !> The step that replaces a failed one needs no field beyond the edge.
    !> The field has |B| = 1, h along phi with h_phi = 1 and a drift d in the radius, from
    !> the curl of h. All orbits then move with constant velocity.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use magfie_sub, only: magfie
    use recovery_field, only: DRIFT, blow_up_outside
    use parmot_mod, only: rmu, ro0
    use alpha_lifetime_sub, only: orbit_timestep_axis

    implicit none

    real(dp), parameter :: TOLERANCE = 1.0e-13_dp
    integer, parameter :: STEP_LIMIT = 10000
    real(dp), parameter :: Z0(5) = [0.95_dp, 1.0_dp, 2.0_dp, 1.0_dp, 0.5_dp]
    real(dp) :: z(5), expected(5)
    integer :: ierr
    logical :: failed

    rmu = 1.0e30_dp
    ro0 = 1.0_dp
    failed = .false.

    magfie => blow_up_outside
    z = Z0
    call advance(1.0_dp)
    ! The radius grows by p*lambda*p*lambda*DRIFT per unit of time.
    expected = Z0 + [0.25_dp*DRIFT, 0.0_dp, 0.5_dp, 0.0_dp, 0.0_dp]
    call check('inside the edge', ierr == 0 .and. all(abs(z - expected) < 1.0e-12_dp))
    z = Z0
    call advance(4.0_dp)
    expected = Z0 + 4.0_dp*[0.25_dp*DRIFT, 0.0_dp, 0.5_dp, 0.0_dp, 0.0_dp]
    call check('across the edge', ierr == 1 .and. all(abs(z - expected) < 1.0e-12_dp))

    if (failed) error stop 1

contains

    subroutine advance(time)
        real(dp), intent(in) :: time
        real(dp) :: interval, relerr

        interval = time
        relerr = TOLERANCE
        call orbit_timestep_axis(z, interval, interval, relerr, ierr, STEP_LIMIT)
    end subroutine advance

    subroutine check(name, passed)
        character(*), intent(in) :: name
        logical, intent(in) :: passed

        print *, name, merge(' ok    ', ' FAILED', passed), ierr, z
        if (.not. passed) failed = .true.
    end subroutine check
end program test_recovery_step
