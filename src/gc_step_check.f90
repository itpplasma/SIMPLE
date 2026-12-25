module gc_step_check
    !> Step and tolerance limits of the guiding-centre integrators from the field alone.
    !>
    !> Near an extremum of |B| on a field line a guiding centre oscillates or recedes at
    !> the rate omega = v sqrt(|d2B/dl2|/(2B)). The implicit midpoint rule turns this
    !> into the rate omega (1 +- (h omega)**2/12 + ...). A solve with h omega > 2 can
    !> have several solutions.
    use, intrinsic :: iso_fortran_env, only: dp => real64

    implicit none
    private
    public :: MAX_STEP_RATE, MAX_TOLERANCE_PHASE, max_step_rate_rk4, max_bounce_rate

    ! Largest h omega at which the loss statistics of 13 equilibria do not depend on h
    ! (DOC/config.md).
    real(dp), parameter :: MAX_STEP_RATE = 0.4_dp

    ! Largest relerr omega T of RK45. Its error of the invariants grows by up to relerr
    ! per step, linearly in the time T (DOC/config.md).
    real(dp), parameter :: MAX_TOLERANCE_PHASE = 1.0e-2_dp

contains

    !> Largest h omega of RK4 for a trace over the phase omega T. RK4 multiplies the energy of
    !> an oscillation by 1 - (h omega)**6/72 + ... per step, omega T (h omega)**5/72 in total.
    !> With this product fixed, (h omega) (omega T)**(1/5) <= 3 keeps the loss statistics of
    !> the equilibria in DOC/config.md from 1 to 100 ms. Above h omega = 1 the rate is wrong.
    elemental real(dp) function max_step_rate_rk4(phase)
        real(dp), intent(in) :: phase

        max_step_rate_rk4 = 1.0_dp
        if (phase > 3.0_dp**5) max_step_rate_rk4 = 3.0_dp/phase**0.2_dp
    end function max_step_rate_rk4

    !> Largest omega/v = sqrt(|d2B/dl2|/(2B)) (1/cm) on 0.01 <= s <= 0.99 in the active
    !> tracing field. The integration coordinates of s come from ref_to_integ.
    real(dp) function max_bounce_rate(nfp, rmajor_cm) result(rate)
        use field_can_mod, only: ref_to_integ
        integer, intent(in) :: nfp
        real(dp), intent(in) :: rmajor_cm
        integer, parameter :: NS = 11, NT = 72, NP = 48
        real(dp), parameter :: TWOPI = 2.0_dp*acos(-1.0_dp)
        real(dp) :: x_ref(3), x(3), square
        integer :: i, j, k

        square = 0.0_dp
        !$omp parallel do collapse(3) private(x_ref, x) reduction(max:square)
        do i = 1, NS
            do j = 1, NT
                do k = 1, NP
                    x_ref = [0.01_dp + 0.98_dp*(i - 1)/(NS - 1), TWOPI*j/NT, &
                             TWOPI*k/(NP*nfp)]
                    call ref_to_integ(x_ref, x)
                    square = max(square, 0.5_dp*abs(curvature(x, 1.0e-3_dp*rmajor_cm)))
                end do
            end do
        end do
        !$omp end parallel do
        rate = sqrt(square)
    end function max_bounce_rate

    !> d2B/dl2 / B along the field line at x, from dB/dl at the distance dl to both sides.
    real(dp) function curvature(x, dl)
        use magfie_sub, only: magfie
        real(dp), intent(in) :: x(3), dl
        real(dp) :: bmod, sqrtg, bder(3), hcov(3), h(3), hcurl(3), slope, ahead, behind

        call magfie(x, bmod, sqrtg, bder, hcov, h, hcurl)
        slope = dot_product(h, bder)
        ahead = log_slope(x + dl*h)
        behind = log_slope(x - dl*h)
        curvature = (ahead - behind)/(2.0_dp*dl) + slope**2
    end function curvature

    real(dp) function log_slope(x)
        use magfie_sub, only: magfie
        real(dp), intent(in) :: x(3)
        real(dp) :: bmod, sqrtg, bder(3), hcov(3), h(3), hcurl(3)

        call magfie(x, bmod, sqrtg, bder, hcov, h, hcurl)
        log_slope = dot_product(h, bder)
    end function log_slope
end module gc_step_check
