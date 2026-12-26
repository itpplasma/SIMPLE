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
    public :: max_step_rate_rk4, max_bounce_rate, max_separation_rate, step_margin, &
              resonance_free_steps

    ! Largest h omega at which the loss statistics of 13 equilibria do not depend on h
    ! (DOC/config.md).
    real(dp), parameter :: MAX_STEP_RATE = 0.4_dp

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

    !> Smallest number of steps per turn for which steps in resonance with harmonics of the
    !> field change the energy of passing particles by at most the fraction error in the root
    !> mean square over all pitches p = |v_par|/v, over a trace of the length path (cm).
    !>
    !> A particle on a field line follows the Lagrangian v_par**2/2 with the one-form
    !> (h + A/(rho v_par/v)) dx, where rho is the gyroradius of the full speed times |B|. Per
    !> angle phi it is L (1 + sum a_K cos(K phi)). The harmonic K changes the energy at the
    !> relative rate 2 a_K K v p/L. One step advances its phase by 2 pi p K/N. Its changes
    !> average out unless this is a multiple of 2 pi, which needs K >= N.
    !> One resonance catches particles in an island of the width 4 sqrt(a_K) in p. Their energy
    !> changes by at most the fraction 8 sqrt(a_K) in a trace of any length, and the mean over
    !> p of its square is ISLAND a_K**(3/2). If the islands of neighbouring harmonics overlap,
    !> the energy diffuses between the outermost ones. The mean square then is at most
    !> 4 pi (path/L) K a_K**2, which also holds for one resonance and short traces. It ends at
    !> 2/3 (m/K)**3 for m overlapping harmonics at K, where the pitch is uniform between them.
    !>
    !> A is constant along the line in canonical flux and Boozer coordinates. The
    !> other canonical coordinates let it oscillate, and rho is small.
   integer function resonance_free_steps(error, path, nfp, rmajor_cm, rho) result(steps)
        use field_can_mod, only: field_can_t, evaluate, ref_to_integ
        use fortnum_fft, only: fft_r2c
        real(dp), intent(in) :: error, path, rmajor_cm
        integer, intent(in) :: nfp
        !> Without it only the length of the line counts, as in coordinates that are not
        !> canonical.
        real(dp), intent(in), optional :: rho
        integer, parameter :: TURNS = 16, PER_TURN = 512, NLINE = 10, N = TURNS*PER_TURN
        real(dp), parameter :: PI = acos(-1.0_dp), DPHI = 2.0_dp*PI/PER_TURN
        ! Width of the islands over their distance above which the energy diffuses.
        real(dp), parameter :: OVERLAP = 0.5_dp
        ! 24 for one harmonic. Several close ones, taken as one, need more: 64 gives the
        ! energies of traced alphas (DOC/config.md).
        real(dp), parameter :: ISLAND = 64.0_dp
        real(dp) :: x(3), k1(3), k2(3), k3(3), k4(3), form(N, 2), window(N), mean, total
        real(dp) :: square, growth, diffusion
        complex(dp) :: c(N/2 + 1, 2)
        type(field_can_t) :: f
        integer :: i, j, k, chain

        window = [(sin(PI*(i - 0.5_dp)/N)**4, i=1, N)]
        steps = 1
        !$omp parallel do private(x, k1, k2, k3, k4, form, mean, total, square, &
        !$omp growth, diffusion, chain, c, f, i, k) &
        !$omp reduction(max:steps)
        do j = 1, NLINE
            call ref_to_integ([0.1_dp + 0.2_dp*mod(j - 1, 5), 2.4_dp*j, &
                               2.0_dp*PI*j/(NLINE*nfp)], x)
            form = 0.0_dp
            do i = 1, N
                k1 = direction(x)
                form(i, 1) = 1.0_dp/abs(k1(3))
                k1 = k1/k1(3)
                if (present(rho)) then
                    call evaluate(f, x(1), x(2), x(3), 0)
                    form(i, 2) = (f%Aph + f%Ath*k1(2))/rho
                end if
                k2 = per_angle(x + 0.5_dp*DPHI*k1)
                k3 = per_angle(x + 0.5_dp*DPHI*k2)
                k4 = per_angle(x + DPHI*k3)
                x = x + DPHI*(k1 + 2.0_dp*(k2 + k3) + k4)/6.0_dp
            end do
            mean = sum(form(:, 1))/N
            do i = 1, 2
                call fft_r2c(window*(form(:, i) - sum(form(:, i))/N)/mean, c(:, i))
            end do
            total = 0.0_dp
            diffusion = 0.0_dp
            chain = 0
            do k = PER_TURN/2 - 1, 1, -1
                ! The harmonics from k to k + 1. Both parts add or subtract with the sign of
                ! v_par.
                square = 4.0_dp*sum(abs(c(k*TURNS + 1:(k + 1)*TURNS, :))**2) &
                         /(N*sum(window**2))
                growth = 4.0_dp*PI*path/mean*(k + 1)*square
                if (4.0_dp*square**0.25_dp*(k + 1) < OVERLAP) then
                    total = total + energy_spread(diffusion, chain, k + 1) &
                            + min(growth, ISLAND*square**0.75_dp)
                    diffusion = 0.0_dp
                    chain = 0
                else
                    diffusion = diffusion + growth
                    chain = chain + 1
                end if
                if (total + energy_spread(diffusion, chain, k) > error**2) exit
            end do
            ! The harmonic k is in resonance with that many steps of the length mean.
            steps = max(steps, ceiling((k + 1)*rmajor_cm/mean - 1.0e-3_dp))
        end do
        !$omp end parallel do
    end function resonance_free_steps

    !> Mean square energy change by diffusion over `chain` harmonics that end at k.
    pure real(dp) function energy_spread(diffusion, chain, k)
        real(dp), intent(in) :: diffusion
        integer, intent(in) :: chain, k

        energy_spread = min(diffusion, 2.0_dp/3.0_dp*(real(chain, dp)/k)**3)
    end function energy_spread

    function per_angle(x) result(slope)
        real(dp), intent(in) :: x(3)
        real(dp) :: slope(3)

        slope = direction(x)
        slope = slope/slope(3)
    end function per_angle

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
