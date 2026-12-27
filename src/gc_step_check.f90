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
    public :: max_step_rate_rk4, max_bounce_rate, max_separation_rate
    public :: bounce_phases, bounce_error, steps_for_bounce, steps_for_separation
    public :: field_table_error

    ! Largest h omega at which the loss statistics of 13 equilibria do not depend on h
    ! (docs/reference/numerical-settings.md).
    real(dp), parameter :: MAX_STEP_RATE = 0.4_dp

    ! Largest step times the separation rate for the same.
    real(dp), parameter :: MAX_STEP_SEPARATION = 0.15_dp

    ! Largest h omega at which symplectic Euler, of first order, loses as many alphas as the
    ! midpoint rule within 5 ms (docs/reference/numerical-settings.md, comparison of the integrators).
    real(dp), parameter :: EULER_STEP_RATE = 0.06_dp

    ! Largest relerr omega T of RK45. Its error of the invariants grows by up to relerr
    ! per step, linearly in the time T (docs/reference/numerical-settings.md).
    real(dp), parameter :: MAX_TOLERANCE_PHASE = 1.0e-2_dp

contains

    !> Relative error of the bounce frequency at x = h omega. One step turns the phase of an
    !> oscillation by 2 atan(x/2) in a well and stretches it by 2 atanh(x/2) at a maximum
    !> instead of x, a relative change of at most x**2/12/(1 - x**2/4) <= x**2/9 for x <= 1.
    !> A marker counts as wrong above that.
    elemental real(dp) function bounce_error(x)
        real(dp), intent(in) :: x

        bounce_error = merge(x**2/9.0_dp, 1.0_dp, x <= 1.0_dp)
    end function bounce_error

    !> Fewest steps with a mean bounce_error of at most `error` for the phases of the bounces
    !> over the length of these steps.
    pure integer function steps_for_bounce(phase, error) result(steps)
        real(dp), intent(in) :: phase(:), error
        integer :: below, middle

        below = 0
        steps = max(1, ceiling(maxval(phase)/min(1.0_dp, 3.0_dp*sqrt(error))))
        do while (steps - below > 1)
            middle = below + (steps - below)/2
            if (sum(bounce_error(phase/middle)) > error*size(phase)) then
                below = middle
            else
                steps = middle
            end if
        end do
    end function steps_for_bounce

    !> Phases length*omega/v of markers with the coordinates (s, theta, phi) and pitch
    !> z(1:3), z(5), at the rate omega/v = sqrt((1 - lambda**2) |d2B/dl2|/(2B)). With spread
    !> each marker counts at 11 values of the radial coordinate from 0.01 to 0.99, since it
    !> may drift there.
    function bounce_phases(z, rmajor_cm, length, spread) result(phase)
        use field_can_mod, only: ref_to_integ
        real(dp), intent(in) :: z(:, :), rmajor_cm, length
        logical, intent(in) :: spread
        integer, parameter :: RADII = 11
        real(dp), allocatable :: phase(:)
        real(dp) :: x_ref(3), x(3)
        integer :: i, j, ns

        ns = merge(RADII, 1, spread)
        allocate (phase(ns*size(z, 2)))
        !$omp parallel do private(x_ref, x, j)
        do i = 1, size(z, 2)
            x_ref = z(1:3, i)
            do j = 1, ns
                if (spread) x_ref(1) = 0.01_dp + 0.98_dp*(j - 1)/(RADII - 1)
                call ref_to_integ(x_ref, x)
                phase(ns*(i - 1) + j) = &
                    length*sqrt(0.5_dp*max(0.0_dp, 1.0_dp - z(5, i)**2)* &
                                abs(curvature(x, 1.0e-3_dp*rmajor_cm)))
            end do
        end do
        !$omp end parallel do
    end function bounce_phases

    !> Largest h omega of RK4 for a trace over the phase omega T. RK4 multiplies the energy of
    !> an oscillation by 1 - (h omega)**6/72 + ... per step, omega T (h omega)**5/72 in total.
    !> With this product fixed, (h omega) (omega T)**(1/5) <= 3 keeps the loss statistics of
    !> the equilibria in docs/reference/numerical-settings.md from 1 to 100 ms. Above h omega = 1 the rate is wrong.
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

    !> Largest |h^phi d(h^theta/h^phi)/d theta| (1/cm) in the integration coordinates on
    !> 0.1 <= s <= 0.9, with the contravariant components h^i of B/|B|.
    real(dp) function max_separation_rate(nfp) result(rate)
        integer, intent(in) :: nfp

        rate = maxval(separation_rates(nfp))
    end function max_separation_rate

    !> Fewest steps per path length `length` that resolve the separation of the field lines
    !> everywhere but in the fraction error of 0.1 <= s <= 0.9.
    integer function steps_for_separation(nfp, length, error) result(steps)
        integer, intent(in) :: nfp
        real(dp), intent(in) :: length, error
        real(dp), allocatable :: needed(:)
        integer :: below, i

        needed = length/MAX_STEP_SEPARATION*separation_rates(nfp)
        below = 0
        steps = max(1, ceiling(maxval(needed)))
        do while (steps - below > 1)
            i = below + (steps - below)/2
            if (count(needed > i) > error*size(needed)) then
                below = i
            else
                steps = i
            end if
        end do
    end function steps_for_separation

    function separation_rates(nfp) result(rate)
        use field_can_mod, only: ref_to_integ
        integer, intent(in) :: nfp
        integer, parameter :: NS = 9, NT = 48, NP = 48
        real(dp), parameter :: TWOPI = 2.0_dp*acos(-1.0_dp), STEP = 1.0e-4_dp
        real(dp) :: rate(NP*NT*NS), x_ref(3), x(3), ahead(3), behind(3), h(3)
        integer :: i, j, k

        !$omp parallel do collapse(3) private(x_ref, x, ahead, behind, h)
        do i = 1, NS
            do j = 1, NT
                do k = 1, NP
                    x_ref = [0.1_dp*i, TWOPI*j/NT, TWOPI*k/(NP*nfp)]
                    call ref_to_integ(x_ref, x)
                    h = direction(x)
                    ahead = direction(x + [0.0_dp, STEP, 0.0_dp])
                    behind = direction(x - [0.0_dp, STEP, 0.0_dp])
                    rate(k + NP*(j - 1 + NT*(i - 1))) = abs(h(3)/(2.0_dp*STEP) &
                                             *(ahead(2)/ahead(3) - behind(2)/behind(3)))
                end do
            end do
        end do
        !$omp end parallel do
    end function separation_rates

    !> Mean relative error of |B| and mean error of rho h.curl(h), the correction of the speed
    !> along the field line, in the table of the integration coordinates `kind`. The
    !> reference is the field in VMEC coordinates at COUNT points of a low-discrepancy
    !> sequence in 0 < s < 1. A point counts as at most 1. rho = larmor/|B|.
    function field_table_error(kind, nfp, larmor) result(error)
        use field_can_mod, only: ref_to_integ
        use magfie_sub, only: init_magfie, VMEC
        integer, intent(in) :: kind, nfp
        real(dp), intent(in) :: larmor
        real(dp) :: error(2)
        integer, parameter :: COUNT = 4096
        real(dp), parameter :: TWOPI = 2.0_dp*acos(-1.0_dp)
        !> Powers of the root of x**4 = x + 1, for equidistributed points in 3 dimensions.
        real(dp), parameter :: ROTATION(3) = 1.2207440846057596_dp**[-1, -2, -3]
        real(dp) :: x_ref(3), x(3), true(2, COUNT), table(2, COUNT)
        integer :: i

        call init_magfie(VMEC)
        !$omp parallel do private(x_ref)
        do i = 1, COUNT
            x_ref = point(i)
            true(:, i) = strength_and_twist(x_ref)
        end do
        !$omp end parallel do
        call init_magfie(kind)
        !$omp parallel do private(x)
        do i = 1, COUNT
            call ref_to_integ(point(i), x)
            table(:, i) = strength_and_twist(x)
        end do
        !$omp end parallel do
        error(1) = sum(min(1.0_dp, abs(table(1, :)/true(1, :) - 1.0_dp)))/COUNT
        error(2) = sum(min(1.0_dp, abs(table(2, :) - true(2, :))))/COUNT

    contains

        pure function point(i)
            integer, intent(in) :: i
            real(dp) :: point(3)

            point = modulo(i*ROTATION, 1.0_dp)*[1.0_dp, TWOPI, TWOPI/nfp]
        end function point

        function strength_and_twist(x) result(value)
            use magfie_sub, only: magfie
            real(dp), intent(in) :: x(3)
            real(dp) :: value(2), sqrtg, bder(3), hcov(3), h(3), hcurl(3)

            call magfie(x, value(1), sqrtg, bder, hcov, h, hcurl)
            value(2) = larmor/value(1)*dot_product(hcov, hcurl)
        end function strength_and_twist
    end function field_table_error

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
