module shared_program
    ! What the kernel programs of the guiding centre and of the full orbit share: the
    ! collisions, radial profiles and the bookkeeping of the kernels of a device. The
    ! formulas that they call come from generate_orbit_systems.f90.
    use, intrinsic :: iso_fortran_env, only: sp => real32, dp => real64, i8 => int64
    implicit none

    integer, parameter :: wp = sp
    real(dp), parameter :: TWOPI = 6.28318530717958_dp  ! as in libneo and SIMPLE util
    real(dp), parameter :: INV_TWOPI = 1.0_dp/TWOPI

    !> What a call of the kernel of a device does with a marker: up to `steps` of its
    !> `total` steps, of which it has taken `done`, starting without history if `fresh` is
    !> not 0. The kernel returns the number of steps taken in `steps` and the reason for an
    !> earlier end in `stopped`: STEP_REJECTED or TRACE_ENDED. The history stays in
    !> element `slot` of an array on the device.
    type :: trace_range_t
        integer(i8) :: done, total
        integer :: slot, steps, stopped, fresh
    end type trace_range_t

    integer, parameter :: STEP_REJECTED = 1, TRACE_ENDED = 2

    !> Collisions with a Maxwellian background. rows(:, point) over a uniform radial grid
    !> are for each of the three field species strength, speed ratio, energy ratio, log_ratio
    !> and the inverse of the Coulomb logarithm, and last the smallest thermal speed, with
    !> speeds over that at birth. mode is 1 for the full operator, 2 without pitch
    !> scattering, 3 for drag only, 4 for pitch scattering only and 5 for the Lorentz
    !> operator of the constant rate lorentz_rate. substep_fraction is the largest relative
    !> change of the velocity in a substep. A trace ends below E/T = thermal_stop of the
    !> first species.
    type :: collisions_t
        real(sp), pointer :: rows(:)
        real(dp) :: x_min, inv_h_step, lorentz_rate, substep_fraction, thermal_stop
        integer(i8) :: seed
        integer :: num_points, interval, mode
    end type collisions_t

    integer, parameter :: COLUMNS = 16, MAX_SUBSTEPS = 100000
    integer, parameter :: DONE = 0, INVALID_RATE = 1, SUBSTEP_TOO_SHORT = 4, &
                          TOO_MANY_SUBSTEPS = 5
    real(sp), parameter :: SQRT2 = 1.4142135623730951_dp, &
                           INV_SQRT2 = 0.70710678118654752_dp, &
                           INV_SQRT_PI = 0.564189583547756287_dp

contains

    !> Cell and position t in it of x on a uniform grid.
    pure subroutine locate(x, x_min, inv_h_step, num_points, cell, t)
        real(dp), intent(in) :: x, x_min, inv_h_step
        integer, intent(in) :: num_points
        integer, intent(out) :: cell
        real(dp), intent(out) :: t

        t = (x - x_min)*inv_h_step
        cell = max(0, min(num_points - 2, int(t)))
        t = t - real(cell, dp)
    end subroutine locate

    !> nq quintic profiles over grid = (first point, inverse spacing) at x, with three
    !> derivatives. The coefficients belong to the position within a cell of size one.
    pure subroutine evaluate_profiles(nq, table, grid, num_points, x, y, dy)
        integer, intent(in) :: nq
        real(dp), pointer, intent(in) :: table(:)
        real(dp), intent(in) :: grid(2), x
        integer, intent(in) :: num_points
        real(dp), intent(out) :: y(nq)
        real(wp), intent(out) :: dy(3, nq)
        real(dp) :: t
        real(wp) :: c(5), change, slope
        integer :: cell, q, i

        call locate(x, grid(1), grid(2), num_points, cell, t)
        slope = real(grid(2), wp)
        do q = 1, nq
            do i = 1, 5
                c(i) = real(table(cell*(6*nq) + i*nq + q), wp)
            end do
            call quintic_profile(real(t, wp), c, change, dy(:, q))
            dy(1, q) = dy(1, q)*slope
            dy(2, q) = dy(2, q)*(slope*slope)
            dy(3, q) = dy(3, q)*(slope*slope*slope)
            y(q) = table(cell*(6*nq) + q) + real(change, dp)
        end do
    end subroutine evaluate_profiles

    ! The exponential function and the logarithm have the same rounding on all devices.

    pure function exp_sp(a) result(y)
        real(sp), intent(in) :: a
        real(sp) :: y
        real(sp) :: x, k, r
        integer :: n

        x = max(a, -87.0_sp)
        n = int(x*1.44269504_sp - 0.5_sp)
        k = real(n, sp)
        r = (x - k*0.693359375_sp) + k*2.12194440e-4_sp
        y = 1.0_sp + r + r*r*(((((1.9875691500e-4_sp*r + 1.3981999507e-3_sp)*r + &
               8.3334519073e-3_sp)*r + 4.1665795894e-2_sp)*r + 1.6666665459e-1_sp)*r + &
                              5.0000001201e-1_sp)
        y = transfer(transfer(y, 1) + shiftl(n, 23), 1.0_sp)
        y = merge(0.0_sp, y, a < -87.0_sp)
    end function exp_sp

    !> log(a) of a normal number a = 2**n m with sqrt(1/2) <= m < sqrt(2).
    pure function log_sp(a) result(y)
        real(sp), intent(in) :: a
        real(sp) :: y
        integer, parameter :: SQRT_HALF = 1060439283  ! its bits
        real(sp) :: k, r, z
        integer :: bits, n

        bits = transfer(a, 1) - SQRT_HALF
        ! Rounded down also for negative n.
        n = shiftr(bits + 1073741824, 23) - 128
        k = real(n, sp)
        r = transfer(transfer(a, 1) - shiftl(n, 23), 1.0_sp) - 1.0_sp
        z = r*r
        y = ((((((((7.0376836292e-2_sp*r - 1.1514610310e-1_sp)*r + &
               1.1676998740e-1_sp)*r - 1.2420140846e-1_sp)*r + 1.4249322787e-1_sp)*r - &
               1.6668057665e-1_sp)*r + 2.0000714765e-1_sp)*r - 2.4999993993e-1_sp)*r + &
             3.3333331174e-1_sp)*r*z
        y = k*0.693359375_sp + (r + (y - k*2.12194440e-4_sp - 0.5_sp*z))
    end function log_sp

    pure function mix(a) result(z)
        integer(i8), intent(in) :: a
        integer(i8) :: z

        z = a + (-7046029254386353131_i8)
        z = ieor(z, shiftr(z, 30))*(-4658895280553007687_i8)
        z = ieor(z, shiftr(z, 27))*(-7723592293110705685_i8)
        z = ieor(z, shiftr(z, 31))
    end function mix

    !> Three numbers of mean 0 and variance 1, uniform in +-sqrt(3), so that no kick is
    !> large. They depend on the marker, its kick and the substep only.
    pure subroutine noise(seed, id, index, substep, n)
        integer(i8), intent(in) :: seed, id, index
        integer, intent(in) :: substep
        real(sp), intent(out) :: n(3)
        integer(i8), parameter :: STREAM = 4294967296_i8, MASK = 2097151_i8
        real(sp), parameter :: SCALE = 3.46410161513775_dp/2097152.0_dp
        integer(i8) :: r
        integer :: k

        r = mix(STREAM + int(substep, i8))
        r = mix(mix(ieor(seed, mix(ieor(id, mix(ieor(index, r)))))))
        do k = 1, 3
          n(k) = (real(int(iand(shiftr(r, 21*(k - 1)), MASK)), sp) - 1048575.5_sp)*SCALE
        end do
    end subroutine noise

    !> The row of the table at the radius x.
    pure subroutine background(c, x, row)
        type(collisions_t), intent(in) :: c
        real(sp), intent(in) :: x
        real(sp), intent(out) :: row(COLUMNS)
        real(sp) :: at, low
        integer :: i, k

        at = min(max((x - real(c%x_min, sp))*real(c%inv_h_step, sp), 0.0_sp), &
                 real(real(c%num_points - 1, dp) - 1.0e-3_dp, sp))
        i = int(at)
        at = at - real(i, sp)
        do k = 1, COLUMNS
            low = c%rows(i*COLUMNS + k)
            row(k) = low + at*(c%rows((i + 1)*COLUMNS + k) - low)
        end do
    end subroutine background

    !> Diffusion along and across the velocity and drift at the speed p over that at birth.
    pure subroutine sum_rates(row, p, dpar, dperp, drift)
        real(sp), intent(in) :: row(COLUMNS), p
        real(sp), intent(out) :: dpar, dperp, drift
        real(sp) :: velrat, log_ratio, x, x2, gauss, t, small, large, log_q, f, df
        real(sp) :: along, across, slowing
        logical :: classical
        integer :: k

        dpar = 0.0_sp
        dperp = 0.0_sp
        drift = 0.0_sp
        do k = 0, 2
            velrat = row(5*k + 2)
            log_ratio = row(5*k + 4)
            x = p*velrat
            x2 = x*x
            gauss = exp_sp(-x2)
            call chandrasekhar_series(x2, INV_SQRT_PI, small)
            ! erf(x) for x >= 1 to 1.5e-7, Abramowitz and Stegun 7.1.26.
            t = 1.0_sp/(1.0_sp + 0.3275911_sp*x)
           t = 1.0_sp - ((((1.061405429_sp*t - 1.453152027_sp)*t + 1.421413741_sp)*t - &
                           0.284496736_sp)*t + 0.254829592_sp)*t*gauss
            gauss = gauss*INV_SQRT_PI
            call chandrasekhar_closed(x, t, gauss, large)
            log_q = log_sp((1.0_sp + x2)/(1.0_sp + velrat*velrat))
            classical = 0.5_sp*log_q < log_ratio
        call coulomb_logarithm(p, x2, velrat, log_q, merge(1.0_sp, 0.5_sp, classical), &
           merge(log_ratio, 0.0_sp, classical) - max(log_ratio, 0.0_sp), row(5*k + 5), &
                                   f, df)
            call collision_rates(p, x2, merge(small, large, x < 1.0_sp), gauss, &
                      row(5*k + 1), velrat, row(5*k + 3), f, df, along, across, slowing)
            dpar = dpar + along
            dperp = dperp + across
            drift = drift + slowing
        end do
    end subroutine sum_rates

    !> Size h of the next substep and its changes of a velocity of size p, whose
    !> component along the field is lam*p: dp of the size, dlam_p of that component,
    !> along, across1 and across2 in its own direction and the two perpendicular ones,
    !> before the velocity is scaled by 1 - shrink. The change is bounded relative to the
    !> larger of p and the smallest thermal speed.
   pure subroutine collision_substep(c, row, id, index, substep, left, p, lam, h, dp_, &
                                      dpar_, along, across1, across2, shrink, valid)
        type(collisions_t), intent(in) :: c
        real(sp), intent(in) :: row(COLUMNS), left, p, lam
        integer(i8), intent(in) :: id, index
        integer, intent(in) :: substep
        real(sp), intent(out) :: h, dp_, dpar_, along, across1, across2, shrink
        logical, intent(out) :: valid
        real(sp), parameter :: TINY = 1.0e-30_sp
        real(sp) :: dpar, dperp, drift, size, fastest, n(3), dp2, fraction
        logical :: speed_kept

        speed_kept = c%mode >= 4
        if (c%mode == 5) then
            dpar = 0.0_sp
            dperp = real(c%lorentz_rate, sp)*p*p
            drift = 0.0_sp
        else
            call sum_rates(row, p, dpar, dperp, drift)
        end if
        valid = dpar > -TINY .and. dperp > -TINY .and. abs(drift) < 1.0e30_sp
        fraction = real(c%substep_fraction, sp)
        size = merge(p, max(p, row(COLUMNS)), speed_kept)
        fastest = merge(dperp, max(dpar, dperp), speed_kept)
        h = min(left, fraction*fraction*(1.0_sp/6.0_sp)*size*size/(fastest + TINY))
        h = merge(h, min(h, fraction*size/(abs(drift) + TINY)), speed_kept)
        ! At fixed speed the changes along the velocity would only enter the scattering angle.
        dpar = merge(0.0_sp, dpar, speed_kept)
        drift = merge(0.0_sp, drift, speed_kept)
        call noise(c%seed, id, index, substep, n)
        if (c%mode == 3) then
            drift = drift + 2.0_sp*dperp/p
            dpar = 0.0_sp
            dperp = 0.0_sp
        end if
        call collision_kick(p, lam, sqrt(max(0.0_sp, 1.0_sp - lam*lam)), dpar, dperp, &
                            drift, h, n(1), n(2), n(3), along, across1, across2, dp2, &
                            dpar_)
        dp_ = dp2/(p + sqrt(max(p*p + dp2, 0.0_sp)))
        shrink = 0.0_sp
        if (speed_kept) then
            shrink = dp_/(p + dp_)
            dpar_ = (dpar_ - lam*dp_)*(1.0_sp - shrink)
            dp_ = 0.0_sp
        end if
        if (c%mode == 2 .or. c%mode == 3) then
            dpar_ = lam*dp_
            along = dp_
            across1 = 0.0_sp
            across2 = 0.0_sp
        end if
    end subroutine collision_substep

    !> Changes of the speed p0 over that at birth and of its component par0 along the
    !> field by collisions over the path length tau, if `take`. The changes are summed, so
    !> that single precision suffices for them.
    pure subroutine collide(c, x, tau, id, index, take, p0, par0, change, change_par, fast, &
                            status)
        type(collisions_t), intent(in) :: c
        real(sp), intent(in) :: x, tau, p0, par0
        integer(i8), intent(in) :: id, index
        logical, intent(in) :: take
        real(sp), intent(out) :: change, change_par
        logical, intent(out) :: fast
        integer, intent(out) :: status
        real(sp) :: row(COLUMNS), left, p, h, step, step_par, along, across1, across2
        real(sp) :: shrink, end_par
        logical :: valid
        integer :: substep

        change = 0.0_sp
        change_par = 0.0_sp
        left = tau
        status = TOO_MANY_SUBSTEPS
        call background(c, x, row)
        if (take) then
            do substep = 0, MAX_SUBSTEPS - 1
                if (.not. left > 0.0_sp) then
                    status = DONE
                    exit
                end if
                p = p0 + change
                call collision_substep(c, row, id, index, substep, left, p, &
                  min(max((par0 + change_par)/p, -1.0_sp), 1.0_sp), h, step, step_par, &
                                       along, across1, across2, shrink, valid)
                if (.not. (valid .and. left - h < left)) then
                    status = merge(SUBSTEP_TOO_SHORT, INVALID_RATE, valid)
                    exit
                end if
                change = change + step
                change_par = change_par + step_par
                p = p0 + change
                end_par = par0 + change_par
                if (abs(end_par) > p) change_par = merge(p, -p, end_par > 0.0_sp) - par0
                left = left - h
            end do
        end if
        p = p0 + change
        fast = .not. p*p*row(3) < real(c%thermal_stop, sp)
    end subroutine collide

    !> The same for the whole velocity (v1, v2, v3), sqrt(2) times that over the speed at birth. growth
    !> is the change of its size relative to that before.
    pure subroutine collide_velocity(c, x, tau, id, index, take, v1, v2, v3, growth, &
                                     fast, status)
        type(collisions_t), intent(in) :: c
        real(sp), intent(in) :: x, tau
        integer(i8), intent(in) :: id, index
        logical, intent(in) :: take
        real(dp), intent(inout) :: v1, v2, v3
        real(sp), intent(out) :: growth
        logical, intent(out) :: fast
        integer, intent(out) :: status
       real(sp) :: row(COLUMNS), left, p, p0, h, step, step_par, along, across1, across2
        real(sp) :: shrink, start(3), change(3), n(3), e1(3), e2(3), dv(3), axis(3)
        real(dp) :: energy, v(3), end(3)
        logical :: valid, upright
        integer :: substep

        v = [v1, v2, v3]
        start = real(v, sp)
        change = 0.0_sp
        left = tau
        status = TOO_MANY_SUBSTEPS
        call background(c, x, row)
        p0 = INV_SQRT2*sqrt(dot_product(start, start))
        p = p0
        if (take) then
            do substep = 0, MAX_SUBSTEPS - 1
                if (.not. left > 0.0_sp) then
                    status = DONE
                    exit
                end if
                call collision_substep(c, row, id, index, substep, left, p, 0.0_sp, h, &
                                      step, step_par, along, across1, across2, shrink, &
                                       valid)
                if (.not. (valid .and. left - h < left)) then
                    status = merge(SUBSTEP_TOO_SHORT, INVALID_RATE, valid)
                    exit
                end if
                n = (start + change)*(INV_SQRT2/p)
                ! Any two unit vectors across n.
                upright = abs(n(3)) < 0.8_sp
                axis = 0.0_sp
                axis(1) = merge(0.0_sp, 1.0_sp, upright)
                axis(3) = merge(1.0_sp, 0.0_sp, upright)
                call cross(axis, n, e1)
                e1 = e1*(1.0_sp/sqrt(dot_product(e1, e1)))
                call cross(n, e1, e2)
                dv = SQRT2*(along*n + across1*e1 + across2*e2)
                change = change + dv*(1.0_sp - shrink) - (start + change)*shrink
                dv = start + change
                p = INV_SQRT2*sqrt(dot_product(dv, dv))
                left = left - h
            end do
            end = v + real(change, dp)
            if (c%mode >= 4) then
                ! Without the rounding of the changes the speed stays the same.
                energy = dot_product(v, v)
                end = end*sqrt(energy/dot_product(end, end))
            end if
            v1 = end(1)
            v2 = end(2)
            v3 = end(3)
        end if
        growth = (p - p0)/p0
        fast = .not. p*p*row(3) < real(c%thermal_stop, sp)
    end subroutine collide_velocity

    pure subroutine cross(a, b, r)
        real(sp), intent(in) :: a(3), b(3)
        real(sp), intent(out) :: r(3)

        r(1) = a(2)*b(3) - a(3)*b(2)
        r(2) = a(3)*b(1) - a(1)*b(3)
        r(3) = a(1)*b(2) - a(2)*b(1)
    end subroutine cross

    !> Whether collisions follow step k of a call, as the kick number `index` of the
    !> marker, for the `steps` steps since the last ones.
    pure subroutine next_kick(c, range, k, due, steps, index)
        type(collisions_t), intent(in) :: c
        type(trace_range_t), intent(in) :: range
        integer, intent(in) :: k
        logical, intent(out) :: due
        integer, intent(out) :: steps
        integer(i8), intent(out) :: index
        integer(i8) :: done, interval

        interval = int(c%interval, i8)
        done = range%done + int(k, i8)
        index = (done - 1_i8)/interval
        due = done == (index + 1_i8)*interval .or. done == range%total
        steps = int(done - index*interval)
    end subroutine next_kick

end module shared_program
