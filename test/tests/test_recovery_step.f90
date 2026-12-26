program test_recovery_step
    !> The step that replaces a failed one needs no field beyond the edge, and passes a
    !> point where the guiding-centre equations are singular.
    !> The field has |B| = 1, h along phi with h_phi = 1 and a drift d in the radius, from
    !> the curl of h. All orbits then move with constant velocity.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use magfie_sub, only: magfie
    use parmot_mod, only: rmu, ro0
    use orbit_rk4_general, only: orbit_timestep_recovery

    implicit none

    real(dp), parameter :: DRIFT = 0.1_dp, TOLERANCE = 1.0e-13_dp
    real(dp), parameter :: Z0(5) = [0.95_dp, 1.0_dp, 2.0_dp, 1.0_dp, 0.5_dp]
    real(dp) :: z(5), expected(5)
    integer :: ierr
    logical :: failed

    rmu = 1.0e30_dp
    ro0 = 1.0_dp
    failed = .false.

    magfie => blow_up_outside
    z = Z0
    call orbit_timestep_recovery(z, 1.0_dp, TOLERANCE, ierr)
    ! The radius grows by p*lambda*p*lambda*DRIFT per unit of time.
    expected = Z0 + [0.25_dp*DRIFT, 0.0_dp, 0.5_dp, 0.0_dp, 0.0_dp]
    call check('inside the edge', ierr == 0 .and. all(abs(z - expected) < 1.0e-12_dp))
    z = Z0
    call orbit_timestep_recovery(z, 4.0_dp, TOLERANCE, ierr)
    expected = Z0 + 4.0_dp*[0.25_dp*DRIFT, 0.0_dp, 0.5_dp, 0.0_dp, 0.0_dp]
    call check('across the edge', ierr == 1 .and. all(abs(z - expected) < 1.0e-12_dp))

    magfie => singular_inside
    z = [0.5_dp, Z0(2:5)]
    call orbit_timestep_recovery(z, 1.0_dp, TOLERANCE, ierr)
    call check('through a singular point', ierr == 0 .and. z(1) > 0.5_dp .and. &
               z(1) < 1.0_dp .and. abs(z(5)) <= 1.0_dp)

    if (failed) error stop 1

contains

    subroutine check(name, passed)
        character(*), intent(in) :: name
        logical, intent(in) :: passed

        print *, name, merge(' ok    ', ' FAILED', passed), ierr, z
        if (.not. passed) failed = .true.
    end subroutine check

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

    !> h curl h = -2 at x(1) = 0.51 makes B*_parallel vanish for v_parallel = 1/2.
    subroutine singular_inside(x, bmod, sqrtg, bder, hcovar, hctrvr, hcurl)
        real(dp), intent(in) :: x(3)
        real(dp), intent(out) :: bmod, sqrtg, bder(3), hcovar(3), hctrvr(3), hcurl(3)

        call uniform(bmod, sqrtg, bder, hcovar, hctrvr, hcurl)
        hcurl(3) = -2.0_dp*(x(1) - 0.41_dp)/0.1_dp
    end subroutine singular_inside
end program test_recovery_step
