module gc_step_check
    !> Step and tolerance limits of the guiding-centre integrators from the field alone.
    !>
    !> Near an extremum of |B| on a field line a guiding centre oscillates or recedes at
    !> the rate omega = v sqrt(|d2B/dl2|/(2B)). The implicit midpoint rule turns this
    !> into the rate omega (1 +- (h omega)**2/12 + ...). A solve with h omega > 2 can
    !> have several solutions.
    !>
    !> Where the field lines are not straight in the integration coordinates, neighbouring
    !> lines d theta/d phi = h^theta/h^phi approach and separate in theta at the rate
    !> h^phi d(h^theta/h^phi)/d theta. The midpoint map is chaotic if a step does not resolve
    !> it. The rate vanishes in canonical flux and Boozer coordinates.
    use, intrinsic :: iso_fortran_env, only: dp => real64

    implicit none
    private
    public :: MAX_STEP_RATE, MAX_STEP_SEPARATION, MAX_TOLERANCE_PHASE, EULER_STEP_RATE
    public :: LARGEST_BOUNCE_STEP
  public :: max_step_rate_rk4, max_bounce_rate, mean_bounce_rate, max_separation_rate, &
              step_margin, max_mean_step_rate

    ! Largest h omega at which the loss statistics of 13 equilibria do not depend on h
    ! (DOC/config.md).
    real(dp), parameter :: MAX_STEP_RATE = 0.4_dp

    ! Largest h omega of any marker where the mean over the markers decides. The equation of
    ! the step has one solution there, and its rate is wrong by at most 1/9.
    real(dp), parameter :: LARGEST_BOUNCE_STEP = 1.0_dp

    ! Largest step times the separation rate for the same.
    real(dp), parameter :: MAX_STEP_SEPARATION = 0.15_dp

    ! Largest h omega at which symplectic Euler, of first order, loses as many alphas as the
    ! midpoint rule within 5 ms (DOC/config.md, comparison of the integrators).
    real(dp), parameter :: EULER_STEP_RATE = 0.06_dp

    ! Largest relerr omega T of RK45. Its error of the invariants grows by up to relerr
    ! per step, linearly in the time T (DOC/config.md).
    real(dp), parameter :: MAX_TOLERANCE_PHASE = 1.0e-2_dp

contains

    !> Factor above the step limit at which the midpoint rule changes the frequency omega of
    !> an oscillation by at most the fraction error. One step turns its phase by exactly
    !> 2 atan(h omega/2) in a well and stretches it by 2 atanh(h omega/2) at a maximum, so
    !> the relative change is at most x**2/12/(1 - x**2/4) for x = h omega < 2.
    elemental real(dp) function step_margin(error)
        real(dp), intent(in) :: error

        step_margin = max(1.0_dp, MAX_STEP_RATE*sqrt((1.0_dp + 3.0_dp*error) &
                                                     /(12.0_dp*error)))
    end function step_margin

    !> Largest root mean square of h omega over the markers whose bounce frequencies then are
    !> wrong by at most the fraction error in the mean. The error of one of them is at most
    !> x**2/12/(1 - x**2/4) <= x**2/9 for x = h omega <= LARGEST_BOUNCE_STEP.
    elemental real(dp) function max_mean_step_rate(error)
        real(dp), intent(in) :: error

        max_mean_step_rate = 3.0_dp*sqrt(error)
    end function max_mean_step_rate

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

    !> Root mean square of omega/v = sqrt((1 - lambda**2) |d2B/dl2|/(2B)) (1/cm) over markers
    !> with the integration coordinates and pitch z(1:3), z(5), each at the radius of the
    !> largest rate on 0.01 <= s <= 0.99, since the radius of a marker changes during the run.
    real(dp) function mean_bounce_rate(z, rmajor_cm) result(rate)
        use field_can_mod, only: ref_to_integ, integ_to_ref
        real(dp), intent(in) :: z(:, :), rmajor_cm
        integer, parameter :: NS = 11
        real(dp) :: x_ref(3), x(3), square, largest
        integer :: i, j

        square = 0.0_dp
        !$omp parallel do private(x_ref, x, largest, j) reduction(+:square)
        do i = 1, size(z, 2)
            call integ_to_ref(z(1:3, i), x_ref)
            largest = 0.0_dp
            do j = 1, NS
                x_ref(1) = 0.01_dp + 0.98_dp*(j - 1)/(NS - 1)
                call ref_to_integ(x_ref, x)
                largest = max(largest, 0.5_dp*abs(curvature(x, 1.0e-3_dp*rmajor_cm)))
            end do
            square = square + (1.0_dp - z(5, i)**2)*largest
        end do
        !$omp end parallel do
        rate = sqrt(square/size(z, 2))
    end function mean_bounce_rate

    !> Largest |h^phi d(h^theta/h^phi)/d theta| (1/cm) in the integration coordinates on
    !> 0.1 <= s <= 0.9, with the contravariant components h^i of B/|B|.
    real(dp) function max_separation_rate(nfp) result(rate)
        use field_can_mod, only: ref_to_integ
        integer, intent(in) :: nfp
        integer, parameter :: NS = 9, NT = 48, NP = 48
        real(dp), parameter :: TWOPI = 2.0_dp*acos(-1.0_dp), STEP = 1.0e-4_dp
        real(dp) :: x_ref(3), x(3), ahead(3), behind(3), h(3)
        integer :: i, j, k

        rate = 0.0_dp
        !$omp parallel do collapse(3) private(x_ref, x, ahead, behind, h) reduction(max:rate)
        do i = 1, NS
            do j = 1, NT
                do k = 1, NP
                    x_ref = [0.1_dp*i, TWOPI*j/NT, TWOPI*k/(NP*nfp)]
                    call ref_to_integ(x_ref, x)
                    h = direction(x)
                    ahead = direction(x + [0.0_dp, STEP, 0.0_dp])
                    behind = direction(x - [0.0_dp, STEP, 0.0_dp])
                   rate = max(rate, abs(h(3)*(ahead(2)/ahead(3) - behind(2)/behind(3)) &
                                         /(2.0_dp*STEP)))
                end do
            end do
        end do
        !$omp end parallel do
    end function max_separation_rate

    function direction(x) result(h)
        use magfie_sub, only: magfie
        real(dp), intent(in) :: x(3)
        real(dp) :: h(3), bmod, sqrtg, bder(3), hcov(3), hcurl(3)

        call magfie(x, bmod, sqrtg, bder, hcov, h, hcurl)
    end function direction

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
