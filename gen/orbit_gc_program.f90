module orbit_gc_program
    ! The midpoint step of the guiding centre for one marker. generate_orbit_systems reads
    ! this file, puts its formulas in place of the calls to midpoint_*_system and others
    ! and writes the step for the vector registers of the CPU, CUDA and Metal.
    !
    ! Radius, angles, p_phi and p_theta are carried in double precision (dp). The field
    ! and the equations for the increments are evaluated in wp, single precision, except
    ! in double_step, which the generator writes with wp = dp.
    use, intrinsic :: iso_fortran_env, only: sp => real32, dp => real64, i8 => int64
    implicit none

    integer, parameter :: wp = sp
    integer, parameter :: BOOZER = 0, FLUX = 1, MEISS = 2, ALBERT = 3
    real(dp), parameter :: TWOPI = 6.28318530717958_dp  ! as in libneo and SIMPLE util
    real(dp), parameter :: INV_TWOPI = 1.0_dp/TWOPI
    real(wp), parameter :: TOLERANCE = 1.0e-8_dp

    !> Quintic splines of the field. nodes are B-spline coefficients (quantity, x_1, x_2,
    !> x_3), profiles the part of the potentials that depends on x_1 only. aphi and bcov
    !> are the coefficients (quantity, power, cell) of polynomials in s and rho.
    type :: gc_field_t
        real(sp), pointer :: nodes(:)
        real(dp), pointer :: profiles(:), aphi(:), bcov(:)
        real(dp) :: x_min(3), inv_h_step(3), aphi_grid(3), bcov_grid(3)
        real(dp) :: torflux, potential_slope, phi_period, inv_phi_period, rmax
        ! Below r_double the step is taken in double precision, which continues it across
        ! the axis. momentum scales p_phi ro0 in the convergence test.
        real(dp) :: r_double, momentum
        ! Cells that the table is not read again for in one step.
        real(dp) :: reach
        integer :: num_points(3), node_count(2), aphi_points, bcov_points
        real(sp) :: mean(8)
    end type gc_field_t

    !> A marker between two steps: z = (r, theta, phi, p_phi) with an extrapolated r, which
    !> p_theta decides. id selects the random numbers of the collisions.
    type :: gc_marker_t
        real(dp) :: z(4), pth, mu, ro0, dt
        integer(i8) :: id
    end type gc_marker_t

    !> A marker with the history of its steps. z(1) is an extrapolation, p_theta decides the radius.
    !> r_mid is the radius at the last midpoint, r_change its last two changes and
    !> increments(:, k) that of the angles and p_phi k steps ago.
    type :: gc_state_t
        real(dp) :: z(4), pth, mu, inv_ro0, dt, r_mid
        ! The names with _sp are rounded copies, because conversions are slow on a GPU.
      real(sp) :: r_change(2), increments(3, 3), scale, mu_sp, ro0_sp, inv_ro0_sp, dt_sp
        integer :: history
        integer(i8) :: id
    end type gc_state_t

    !> The field at a midpoint: quantities y with derivatives by (r or rho, theta, phi),
    !> those of A_phi (da) and of the covariant components b (db) that depend on the radius
    !> only, gap = A_theta/ro0 - p_theta with its gradient, and pph = p_phi - A_phi/ro0.
    !> label is the radius that decides the losses in Albert coordinates.
    type :: gc_point_t
        real(wp) :: y(5), dy(3, 5), d2y(6, 5), da(3, 1), b(2), db(3, 2)
        real(wp) :: gap, dgap(3), pph, r, rho, sigma, label, dlabel(3), d2label(6)
    end type gc_point_t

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

    !> Values, gradients and with orders = 3 the second derivatives (rr, rt, rp, tt, tp,
    !> pp) of nq quantities at x, of which the first np are potentials without their
    !> profile.
    pure subroutine evaluate_field(nq, np, orders, f, x, y, dy, d2y, cell, t1, w)
        integer, intent(in) :: nq, np, orders
        type(gc_field_t), intent(in) :: f
        real(dp), intent(in) :: x(3)
        real(wp), intent(out) :: y(nq), dy(3, nq), d2y(6, nq), w(6, orders, 3)
        integer, intent(out) :: cell
        real(dp), intent(out) :: t1
        real(dp) :: t
        real(wp) :: sums(nq, 6*orders - 8), h(3)
        integer :: at(3), j, q, row

        do j = 1, 3
            call locate(x(j), f%x_min(j), f%inv_h_step(j), f%num_points(j), at(j), t)
            if (j == 1) t1 = t
            call bspline5_weights(real(t, wp), w(:, 1, j), w(:, 2, j))
            if (orders == 3) call bspline5_curvatures(real(t, wp), w(:, 3, j))
        end do
        cell = at(1)
        row = nq*f%node_count(1)
       call bspline_sums(f%nodes, (at(3)*f%node_count(2) + at(2))*row + at(1)*nq, row, &
                          row*f%node_count(2), w, sums)
        ! The weights of a derivative add up to zero, so the spacing divides the sums only.
        h = real(f%inv_h_step, wp)
        do q = 1, nq
            y(q) = sums(q, 1)
            if (q > np) y(q) = y(q) + real(f%mean(q), wp)
            dy(:, q) = sums(q, 2:4)*h
            if (orders == 3) d2y(:, q) = sums(q, 5:10)* &
                      [h(1)*h(1), h(1)*h(2), h(1)*h(3), h(2)*h(2), h(2)*h(3), h(3)*h(3)]
        end do
    end subroutine evaluate_field

    !> The np potentials: their values, and the derivatives of their profiles added to
    !> those of the rest.
    pure subroutine add_profiles(nq, np, orders, f, cell, t, w, y, dy, d2y, potential)
        integer, intent(in) :: nq, np, orders
        type(gc_field_t), intent(in) :: f
        integer, intent(in) :: cell
        real(dp), intent(in) :: t
        real(wp), intent(in) :: w(6, orders, 3), y(nq)
        real(wp), intent(inout) :: dy(3, nq), d2y(6, nq)
        real(dp), intent(out) :: potential(np)
        real(dp) :: first, change(6), weight(6)
        real(wp) :: rest(6)
        integer :: q, i

        call bspline5_values_dp(t, weight)
        do q = 1, np
            first = f%profiles((q - 1)*f%node_count(1) + cell + 1)
            do i = 2, 6
                change(i) = f%profiles((q - 1)*f%node_count(1) + cell + i) - first
                rest(i) = real(change(i), wp)
            end do
           potential(q) = first + dot_product(weight(2:6), change(2:6)) + real(y(q), dp)
            dy(1, q) = dy(1, q) + dot_product(w(2:6, 2, 1), rest(2:6))* &
                       real(f%inv_h_step(1), wp)
            if (orders == 3) d2y(1, q) = d2y(1, q) + &
                                         dot_product(w(2:6, 3, 1), rest(2:6))* &
                                         real(f%inv_h_step(1)*f%inv_h_step(1), wp)
        end do
    end subroutine add_profiles

    !> nq quintic profiles over grid = (first point, spacing, inverse spacing) at x, with
    !> three derivatives.
    pure subroutine evaluate_profiles(nq, table, grid, num_points, x, y, dy)
        integer, intent(in) :: nq
        real(dp), pointer, intent(in) :: table(:)
        real(dp), intent(in) :: grid(3), x
        integer, intent(in) :: num_points
        real(dp), intent(out) :: y(nq)
        real(wp), intent(out) :: dy(3, nq)
        real(dp) :: t
        real(wp) :: c(5), at, change
        integer :: cell, q, i

        call locate(x, grid(1), grid(3), num_points, cell, t)
        at = real(t, wp)*real(grid(2), wp)
        do q = 1, nq
            do i = 1, 5
                c(i) = real(table(cell*(6*nq) + i*nq + q), wp)
            end do
            call quintic_profile(at, c, change, dy(:, q))
            y(q) = table(cell*(6*nq) + q) + real(change, dp)
        end do
    end subroutine evaluate_profiles

    !> The marker m without a history if `take`.
    pure subroutine gc_start(f, m, take, s)
        type(gc_field_t), intent(in) :: f
        type(gc_marker_t), intent(in) :: m
        logical, intent(in) :: take
        type(gc_state_t), intent(inout) :: s

        if (take) then
            s%z = m%z
            s%pth = m%pth
            s%mu = m%mu
            s%inv_ro0 = 1.0_dp/m%ro0
            s%dt = m%dt
            s%r_mid = m%z(1)
            s%r_change = 0.0_sp
            s%increments = 0.0_sp
            s%scale = real(abs(m%ro0/f%momentum), sp)
            s%mu_sp = real(m%mu, sp)
            s%ro0_sp = real(m%ro0, sp)
            s%inv_ro0_sp = real(1.0_dp/m%ro0, sp)
            s%dt_sp = real(m%dt, sp)
            s%history = 0
            s%id = m%id
        end if
    end subroutine gc_start

    !> The field at the midpoint z of a step from p_theta = pth, with orders = 3 also what
    !> the Jacobian needs. With `precise`, wp = dp and a radius below zero continues the
    !> field across the axis.
    pure subroutine look_up(kind, nq, np, orders, precise, f, s, pth, z, p)
        integer, intent(in) :: kind, nq, np, orders
        logical, intent(in) :: precise
        type(gc_field_t), intent(in) :: f
        type(gc_state_t), intent(in) :: s
        real(dp), intent(in) :: pth, z(4)
        type(gc_point_t), intent(inout) :: p
        real(dp) :: x(3), t1, potential(2), aphi(1), b(2), radius
        real(wp) :: w(6, orders, 3), root, inv_ro0
        integer :: cell

        inv_ro0 = merge(real(s%inv_ro0, wp), real(s%inv_ro0_sp, wp), precise)
        p%label = 0.0_wp
        p%sigma = 1.0_wp
        p%r = real(z(1), wp)
        x(1) = z(1)
        x(2) = z(2) - real(floor(z(2)*INV_TWOPI), dp)*TWOPI
        x(3) = z(3) - real(floor(z(3)*f%inv_phi_period), dp)*f%phi_period
        if (kind == BOOZER .or. kind == FLUX) then
            radius = z(1)
            if (precise) then
                if (z(1) < 0.0_dp) then
                    p%sigma = -1.0_wp
                    x(2) = x(2) + merge(0.5_dp, -0.5_dp, x(2) < 0.5_dp*TWOPI)*TWOPI
                end if
                radius = abs(z(1))
            end if
            ! sqrt(s) from the root in wp and one Newton step.
            root = sqrt(real(radius, wp))
            x(1) = real(root, dp)
            x(1) = x(1) + real(real(radius - x(1)*x(1), wp)*(0.5_wp/root), dp)
            p%rho = root
            call evaluate_field(nq, 0, orders, f, x, p%y(1:nq), p%dy(:, 1:nq), &
                                p%d2y(:, 1:nq), cell, t1, w)
           call evaluate_profiles(1, f%aphi, f%aphi_grid, f%aphi_points, radius, aphi, &
                                   p%da)
            if (kind == BOOZER) then
                call evaluate_profiles(2, f%bcov, f%bcov_grid, f%bcov_points, x(1), b, &
                                       p%db)
                p%b = real(b, wp)
            end if
            p%pph = real(z(4) - aphi(1)*s%inv_ro0, wp)
            p%gap = real(f%torflux*s%inv_ro0*radius - pth, wp)
            p%dgap(1) = real(f%torflux, wp)*inv_ro0*p%sigma
        else
            ! A_theta, A_phi, h_theta, h_phi and |B|. In Albert coordinates A_theta is
            ! linear in the radius and the last quantity is the label.
            p%y = 0.0_wp
            p%dy = 0.0_wp
            p%d2y = 0.0_wp
            if (kind == MEISS) then
                call evaluate_field(5, 2, orders, f, x, p%y, p%dy, p%d2y, cell, t1, w)
            call add_profiles(5, 2, orders, f, cell, t1, w, p%y, p%dy, p%d2y, potential)
                p%gap = real(potential(1)*s%inv_ro0 - pth, wp)
            else
                call evaluate_albert(orders, f, x, p%y, p%dy, p%d2y, potential(2), &
                                     p%label, p%dlabel, p%d2label)
                p%gap = real(f%potential_slope*s%inv_ro0*z(1) - pth, wp)
                p%dy(1, 1) = real(f%potential_slope, wp)
            end if
            p%pph = real(z(4) - potential(2)*s%inv_ro0, wp)
            p%dgap = p%dy(:, 1)*inv_ro0
        end if
    end subroutine look_up

    !> change = y(x + move) - y(x) and dy_new, the gradient there, from the derivatives
    !> (rr, rt, rp, tt, tp, pp) up to the second.
    pure subroutine expand(move, dy, d2y, change, dy_new)
        real(wp), intent(in) :: move(3), dy(3), d2y(6)
        real(wp), intent(out) :: change, dy_new(3)
        real(wp) :: step(3)

        step(1) = d2y(1)*move(1) + d2y(2)*move(2) + d2y(3)*move(3)
        step(2) = d2y(2)*move(1) + d2y(4)*move(2) + d2y(5)*move(3)
        step(3) = d2y(3)*move(1) + d2y(5)*move(2) + d2y(6)*move(3)
        change = dot_product(move, dy + 0.5_wp*step)
        dy_new = dy + step
    end subroutine expand

    !> The field q at a small distance `move` in (r, theta, phi, p_phi) from the point p,
    !> without second derivatives.
    pure subroutine move_point(kind, s, p, move, q)
        integer, intent(in) :: kind
        type(gc_state_t), intent(in) :: s
        type(gc_point_t), intent(in) :: p
        real(wp), intent(in) :: move(4)
        type(gc_point_t), intent(inout) :: q
        real(wp) :: by(3), change, inv_ro0
        integer :: i

        inv_ro0 = real(s%inv_ro0_sp, wp)
        q%sigma = p%sigma
        q%r = p%r + move(1)
        by = move(1:3)
        if (kind == BOOZER .or. kind == FLUX) then
            q%rho = sqrt(q%r)
            by(1) = move(1)/(p%rho + q%rho)
            do i = 1, merge(1, 3, kind == BOOZER)
                call expand(by, p%dy(:, i), p%d2y(:, i), change, q%dy(:, i))
                q%y(i) = p%y(i) + change
            end do
            q%da(3, 1) = p%da(3, 1)
            q%da(2, 1) = p%da(2, 1) + move(1)*p%da(3, 1)
            q%da(1, 1) = p%da(1, 1) + move(1)*(p%da(2, 1) + 0.5_wp*move(1)*p%da(3, 1))
            change = move(1)*(p%da(1, 1) + 0.5_wp*move(1)*(p%da(2, 1) + &
                                                    (1.0_wp/3.0_wp)*move(1)*p%da(3, 1)))
            q%pph = p%pph + (move(4) - change*inv_ro0)
            q%gap = p%gap + move(1)*p%dgap(1)
            q%dgap(1) = p%dgap(1)
            if (kind == BOOZER) then
                do i = 1, 2
                    q%b(i) = p%b(i) + by(1)*(p%db(1, i) + 0.5_wp*by(1)*(p%db(2, i) + &
                                                      (1.0_wp/3.0_wp)*by(1)*p%db(3, i)))
                  q%db(1, i) = p%db(1, i) + by(1)*(p%db(2, i) + 0.5_wp*by(1)*p%db(3, i))
                    q%db(2, i) = p%db(2, i) + by(1)*p%db(3, i)
                end do
            end if
        else
            if (kind == MEISS) then
                call expand(by, p%dy(:, 1), p%d2y(:, 1), change, q%dy(:, 1))
                q%gap = p%gap + change*inv_ro0
            else
                q%dy(:, 1) = p%dy(:, 1)
                q%gap = p%gap + move(1)*p%dgap(1)
                call expand(by, p%dlabel, p%d2label, change, q%dlabel)
                q%label = p%label + change
            end if
            q%dgap = q%dy(:, 1)*inv_ro0
            call expand(by, p%dy(:, 2), p%d2y(:, 2), change, q%dy(:, 2))
            q%pph = p%pph + (move(4) - change*inv_ro0)
            do i = 3, 5
                call expand(by, p%dy(:, i), p%d2y(:, i), change, q%dy(:, i))
                q%y(i) = p%y(i) + change
            end do
        end if
    end subroutine move_point

    !> The midpoint equations fv with the field p and the increments d of the angles and
    !> p_phi over the step, p_theta minus its start value with the gradient, and with
    !> orders = 3 the Jacobian.
 pure subroutine midpoint_system(kind, orders, precise, f, s, p, d, fv, dpth, grad, jac)
        integer, intent(in) :: kind, orders
        logical, intent(in) :: precise
        type(gc_field_t), intent(in) :: f
        type(gc_state_t), intent(in) :: s
        type(gc_point_t), intent(in) :: p
        real(wp), intent(in) :: d(3)
        real(wp), intent(out) :: fv(4), dpth, grad(4), jac(4, 4)
        real(wp) :: mu, ro0, dt, torflux

        if (precise) then
            mu = real(s%mu, wp)
            ro0 = real(1.0_dp/s%inv_ro0, wp)
            dt = real(s%dt, wp)
        else
            mu = real(s%mu_sp, wp)
            ro0 = real(s%ro0_sp, wp)
            dt = real(s%dt_sp, wp)
        end if
        torflux = real(f%torflux, wp)
        if (kind == BOOZER) then
            if (orders == 3) then
               call midpoint_boozer_step_system(p%r, p%pph, p%sigma, mu, ro0, torflux, &
                       dt, p%gap, p%dgap(1), d, 0.0_wp, p%da(:, 1), p%b, p%db, p%y(1), &
                                           p%dy(:, 1), p%d2y(:, 1), fv, dpth, grad, jac)
            else
             call midpoint_boozer_step_residual(p%r, p%pph, p%sigma, mu, ro0, torflux, &
                       dt, p%gap, p%dgap(1), d, 0.0_wp, p%da(:, 1), p%b, p%db, p%y(1), &
                                                   p%dy(:, 1), fv, dpth, grad)
            end if
        else if (kind == FLUX) then
            if (orders == 3) then
             call midpoint_flux_step_system(p%r, p%pph, p%sigma, mu, ro0, torflux, dt, &
                      p%gap, p%dgap(1), d, 0.0_wp, p%da(:, 1), p%y(1:3), p%dy(:, 1:3), &
                                               p%d2y(:, 1:3), fv, dpth, grad, jac)
            else
               call midpoint_flux_step_residual(p%r, p%pph, p%sigma, mu, ro0, torflux, &
                  dt, p%gap, p%dgap(1), d, 0.0_wp, p%da(:, 1), p%y(1:3), p%dy(:, 1:3), &
                                                 fv, dpth, grad)
            end if
        else if (orders == 3) then
            call midpoint_canonical_step_system(p%pph, mu, ro0, dt, p%gap, p%dgap, d, &
                                     0.0_wp, p%y(3:5), p%dy, p%d2y, fv, dpth, grad, jac)
        else
           call midpoint_canonical_step_residual(p%pph, mu, ro0, dt, p%gap, p%dgap, d, &
                                                 0.0_wp, p%y(3:5), p%dy, fv, dpth, grad)
        end if
    end subroutine midpoint_system

   pure subroutine evaluate_albert(orders, f, x, y, dy, d2y, potential, label, dlabel, &
                                    d2label)
        integer, intent(in) :: orders
        type(gc_field_t), intent(in) :: f
        real(dp), intent(in) :: x(3)
        real(wp), intent(inout) :: y(5), dy(3, 5), d2y(6, 5)
        real(dp), intent(out) :: potential
        real(wp), intent(out) :: label, dlabel(3), d2label(6)
        real(wp) :: v(5), dv(3, 5), d2v(6, 5), w(6, orders, 3)
        real(dp) :: t1, a(1)
        integer :: cell

        call evaluate_field(5, 1, orders, f, x, v, dv, d2v, cell, t1, w)
        call add_profiles(5, 1, orders, f, cell, t1, w, v, dv, d2v, a)
        potential = a(1)
        y(2:5) = v(1:4)
        dy(:, 2:5) = dv(:, 1:4)
        label = v(5)
        dlabel = dv(:, 5)
        if (orders == 3) then
            d2y(:, 2:5) = d2v(:, 1:4)
            d2label = d2v(:, 5)
        end if
    end subroutine evaluate_albert

    !> LU factors of a. Each row is exchanged with every lower one that has the larger
    !> pivot, which swap records.
    pure subroutine factor(a, swap)
        real(wp), intent(inout) :: a(4, 4)
        logical, intent(out) :: swap(4, 4)
        real(wp) :: p(4), q(4)
        integer :: i, j, k

        do k = 1, 4
            do i = k + 1, 4
                swap(i, k) = abs(a(i, k)) > abs(a(k, k))
                p = a(k, :)
                q = a(i, :)
                a(k, :) = merge(q, p, swap(i, k))
                a(i, :) = merge(p, q, swap(i, k))
            end do
            a(k, k) = 1.0_wp/a(k, k)
            do i = k + 1, 4
                a(i, k) = a(i, k)*a(k, k)
                do j = k + 1, 4
                    a(i, j) = a(i, j) - a(i, k)*a(k, j)
                end do
            end do
        end do
    end subroutine factor

    pure subroutine solve(a, swap, b)
        real(wp), intent(in) :: a(4, 4)
        logical, intent(in) :: swap(4, 4)
        real(wp), intent(inout) :: b(4)
        real(wp) :: p, q
        integer :: i, k

        do k = 1, 4
            do i = k + 1, 4
                p = b(k)
                q = b(i)
                b(k) = merge(q, p, swap(i, k))
                b(i) = merge(p, q, swap(i, k))
            end do
        end do
        do k = 1, 4
            do i = k + 1, 4
                b(i) = b(i) - a(i, k)*b(k)
            end do
        end do
        do k = 1, 4
            b(5 - k) = b(5 - k)*a(5 - k, 5 - k)
            do i = 1, 4 - k
                b(i) = b(i) - a(i, 5 - k)*b(5 - k)
            end do
        end do
    end subroutine solve

    !> One step if `take`. good tells whether it converged and the marker stayed inside,
    !> else the state is unchanged. p_theta is carried and r solved at the midpoint only,
    !> so no field is evaluated at the end point. The field and the Jacobian of the first
    !> iterate serve the next ones too, which are close: an iterate `move` cells away
    !> has a relative error of the field gradient of move**2/2 times its third
    !> derivatives. The table is read again beyond f%reach and for slow convergence.
    pure subroutine midpoint_step(kind, nq, np, f, s, take, good)
        integer, intent(in) :: kind, nq, np
        type(gc_field_t), intent(in) :: f
        type(gc_state_t), intent(inout) :: s
        logical, intent(in) :: take
        logical, intent(out) :: good
        type(gc_point_t) :: p, q
        real(dp) :: r, r_next, z(4)
        real(wp) :: d(3), fv(4), dpth, grad(4), lu(4, 4), rmin, rmax, move(4), h(3)
        real(wp) :: norm, last, rate, guess, change, label
        logical :: swap(4, 4), refresh
        integer :: kit

        good = .false.
        rmin = real(0.5_dp*f%r_double, wp)
        rmax = real(f%rmax, wp)
        h = real(f%inv_h_step, wp)
        r = s%r_mid
        d = real(s%increments(:, 1), wp)
        if (s%history >= 3) then
            r = r + real(2.0_wp*real(s%r_change(1), wp) - real(s%r_change(2), wp), dp)
            d = 3.0_wp*(real(s%increments(:, 1), wp) - real(s%increments(:, 2), wp)) + &
                real(s%increments(:, 3), wp)
        else if (s%history == 2) then
            r = r + real(s%r_change(1), dp)
            d = 2.0_wp*real(s%increments(:, 1), wp) - real(s%increments(:, 2), wp)
        end if
        guess = real(r, wp)
        move = 0.0_wp
        label = 0.0_wp
        if (take .and. s%z(1) > f%r_double .and. guess > rmin .and. guess < rmax) then
            refresh = .true.
            last = 1.0_wp
            do kit = 1, 8
                if (refresh) then
                    r = r + real(move(1), dp)
                    move = 0.0_wp
                    z(1) = r
                    z(2:4) = s%z(2:4) + real(0.5_wp*d, dp)
                    call look_up(kind, nq, np, 3, .false., f, s, s%pth, z, p)
                  call midpoint_system(kind, 3, .false., f, s, p, d, fv, dpth, grad, lu)
                    call factor(lu, swap)
                    label = p%label
                else
                    call move_point(kind, s, p, move, q)
                  call midpoint_system(kind, 2, .false., f, s, q, d, fv, dpth, grad, lu)
                    label = q%label
                end if
                call solve(lu, swap, fv)
                norm = max(abs(fv(1)), abs(fv(2))*real(INV_TWOPI, wp), &
                           abs(fv(3))*real(INV_TWOPI, wp), abs(fv(4))*real(s%scale, wp))
                rate = 1.0_wp
                if (kit > 1) rate = norm/last
                guess = p%r + (move(1) - fv(1))
                if (.not. (guess > rmin .and. guess < rmax .and. norm < 1.0e30_wp)) exit
                move(1) = move(1) - fv(1)
                move(2:4) = move(2:4) - 0.5_wp*fv(2:4)
                d = d - fv(2:4)
                if (norm < 0.01_wp*TOLERANCE .or. &
                    (rate < 1.0_wp .and. rate*norm < TOLERANCE*(1.0_wp - rate))) then
                    good = .true.
                    exit
                end if
                change = abs(move(1))*h(1)
                if (kind == BOOZER .or. kind == FLUX) change = 0.5_wp*change/p%rho
                refresh = (kit > 1 .and. rate > 0.3_wp) .or. &
                          max(change, abs(move(2))*h(2), abs(move(3))*h(3)) > &
                          real(f%reach, wp)
                last = norm
            end do
        end if
        r = r + real(move(1), dp)
        ! The radius at the end of the step. The step in double precision decides whether
        ! a marker next to the boundary is lost.
        change = real(r - s%r_mid, wp)
        r_next = r + real(merge(1.0_wp, 0.5_wp, s%history == 0)*change, dp)
        guess = real(r_next, wp)
        good = good .and. guess + 0.25_wp*abs(real(r_next - s%z(1), wp)) < rmax .and. &
               guess > rmin
        if (kind == ALBERT) good = good .and. label < 1.0_wp - 1.0e-3_wp
        if (good) then
           s%pth = s%pth + real(2.0_wp*(dpth - grad(1)*fv(1) - 0.5_wp*(grad(2)*fv(2) + &
                                                    grad(3)*fv(3) + grad(4)*fv(4))), dp)
            s%z(1) = r_next
            s%z(2:4) = s%z(2:4) + real(d, dp)
            s%r_mid = r
            s%r_change(2) = s%r_change(1)
            s%r_change(1) = real(change, sp)
            s%increments(:, 3) = s%increments(:, 2)
            s%increments(:, 2) = s%increments(:, 1)
            s%increments(:, 1) = real(d, sp)
            s%history = min(s%history + 1, 3)
        end if
    end subroutine midpoint_step

    !> The radius of z from p_theta. Not found if it lies outside the boundary.
    pure subroutine settle_radius(kind, nq, np, f, s, pth, z, found)
        integer, intent(in) :: kind, nq, np
        type(gc_field_t), intent(in) :: f
        type(gc_state_t), intent(in) :: s
        real(dp), intent(in) :: pth
        real(dp), intent(inout) :: z(4)
        logical, intent(out) :: found
        type(gc_point_t) :: p
        real(wp) :: still(3), fv(4), dpth, grad(4), unused(4, 4)
        real(dp) :: change
        integer :: kit

        found = .false.
        still = 0.0_wp
        do kit = 1, 32
            call look_up(kind, nq, np, 2, .true., f, s, pth, z, p)
           call midpoint_system(kind, 2, .true., f, s, p, still, fv, dpth, grad, unused)
            change = -real(dpth/grad(1), dp)
            if (.not. abs(z(1) + change) < f%rmax) exit
            z(1) = z(1) + change
            if (abs(change) < 1.0e-9_dp) then
                found = kind /= ALBERT .or. p%label < 1.0_wp
                exit
            end if
        end do
    end subroutine settle_radius

    !> The step if `take` with all equations in double precision, for wp = dp, where
    !> midpoint_step cannot decide: across the axis, next to the boundary and where its
    !> iteration fails. good is false for a marker that leaves the domain, and where this
    !> iteration fails too. The state is unchanged then.
    pure subroutine double_step(kind, nq, np, f, s, take, good)
        integer, intent(in) :: kind, nq, np
        type(gc_field_t), intent(in) :: f
        type(gc_state_t), intent(inout) :: s
        logical, intent(in) :: take
        logical, intent(out) :: good
        real(dp) :: start(4), z(4), r, pth
        type(gc_point_t) :: p
        real(wp) :: d(3), fv(4), dpth, grad(4), lu(4, 4), norm, last, rate
        logical :: swap(4, 4)
        integer :: kit

        good = .false.
        if (take) then
            start = s%z
            good = .true.
           if (s%history > 0) call settle_radius(kind, nq, np, f, s, s%pth, start, good)
            if (good) then
                good = .false.
                r = start(1)
                d = 0.0_wp
                last = 1.0_wp
                do kit = 1, 16
                    z(1) = r
                    z(2:4) = start(2:4) + real(0.5_wp*d, dp)
                    call look_up(kind, nq, np, 3, .true., f, s, s%pth, z, p)
                   call midpoint_system(kind, 3, .true., f, s, p, d, fv, dpth, grad, lu)
                    call factor(lu, swap)
                    call solve(lu, swap, fv)
                    norm = max(abs(fv(1)), abs(fv(2))*real(INV_TWOPI, wp), &
                               abs(fv(3))*real(INV_TWOPI, wp), &
                               abs(fv(4))*real(s%scale, wp))
                    if (.not. abs(r - real(fv(1), dp)) < f%rmax) exit
                    r = r - real(fv(1), dp)
                    d = d - fv(2:4)
                    rate = 1.0_wp
                    if (kit > 1) rate = norm/last
                    if (norm < 1.0e-14_wp .or. &
                      (rate < 1.0_wp .and. rate*norm < 1.0e-12_wp*(1.0_wp - rate))) then
                        good = .true.
                        exit
                    end if
                    last = norm
                end do
            end if
            if (good) then
                pth = s%pth + real(2.0_wp*(dpth - grad(1)*fv(1) - 0.5_wp*( &
                                    grad(2)*fv(2) + grad(3)*fv(3) + grad(4)*fv(4))), dp)
                z(1) = 2.0_dp*r - start(1)
                z(2:4) = start(2:4) + real(d, dp)
                good = abs(z(1)) < f%rmax
                if (good) call settle_radius(kind, nq, np, f, s, pth, z, good)
            end if
            if (good) then
                if (z(1) < 0.0_dp) then
                    ! The same point in the chart with a positive radius, where p_theta
                    ! has another value.
                    z(1) = -z(1)
                    z(2) = z(2) + 0.5_dp*TWOPI
                    d = 0.0_wp
                    call look_up(kind, nq, np, 2, .true., f, s, pth, z, p)
                   call midpoint_system(kind, 2, .true., f, s, p, d, fv, dpth, grad, lu)
                    pth = pth + real(dpth, dp)
                end if
                s%z = z
                s%pth = pth
                s%r_mid = z(1)
                s%history = 0
            end if
        end if
    end subroutine double_step

    !> One step if `take`, in single precision wherever that decides. good is false for a
    !> marker that needs another method, whose state is unchanged.
    pure subroutine gc_step(kind, nq, np, f, s, take, good)
        integer, intent(in) :: kind, nq, np
        type(gc_field_t), intent(in) :: f
        type(gc_state_t), intent(inout) :: s
        logical, intent(in) :: take
        logical, intent(out) :: good
        logical :: again, repeated

        call midpoint_step(kind, nq, np, f, s, take, good)
        again = take .and. .not. good
        if (again) then
            call double_step(kind, nq, np, f, s, again, repeated)
            good = repeated
        end if
    end subroutine gc_step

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
    !> before the velocity is scaled by factor. The change is bounded relative to the
    !> larger of p and the smallest thermal speed.
   pure subroutine collision_substep(c, row, id, index, substep, left, p, lam, h, dp_, &
                                      dpar_, along, across1, across2, factor, valid)
        type(collisions_t), intent(in) :: c
        real(sp), intent(in) :: row(COLUMNS), left, p, lam
        integer(i8), intent(in) :: id, index
        integer, intent(in) :: substep
        real(sp), intent(out) :: h, dp_, dpar_, along, across1, across2, factor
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
        factor = 1.0_sp
        if (speed_kept) then
            factor = p/(p + dp_)
            dpar_ = (dpar_ - lam*dp_)*factor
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
        real(sp) :: factor, end_par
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
                                       along, across1, across2, factor, valid)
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

    !> The marker at the radius that p_theta decides: the change dr of that of p, the
    !> parallel velocity, the covariant unit vector of the field and its size.
    pure subroutine settled_point(kind, f, s, p, dr, vpar, hth, hph, bmod)
        integer, intent(in) :: kind
        type(gc_field_t), intent(in) :: f
        type(gc_state_t), intent(in) :: s
        type(gc_point_t), intent(in) :: p
        real(wp), intent(out) :: dr, vpar, hth, hph, bmod
        real(wp) :: still(3), torflux

        still = 0.0_wp
        torflux = real(f%torflux, wp)
        if (kind == BOOZER) then
         call midpoint_boozer_settled(p%r, p%pph, p%sigma, s%mu_sp, s%ro0_sp, torflux, &
              s%dt_sp, p%gap, p%dgap(1), still, 0.0_wp, p%da(:, 1), p%b, p%db, p%y(1), &
                                         p%dy(:, 1), dr, vpar, hth, hph, bmod)
        else if (kind == FLUX) then
           call midpoint_flux_settled(p%r, p%pph, p%sigma, s%mu_sp, s%ro0_sp, torflux, &
                       s%dt_sp, p%gap, p%dgap(1), still, 0.0_wp, p%da(:, 1), p%y(1:3), &
                                       p%dy(:, 1:3), dr, vpar, hth, hph, bmod)
        else
            call midpoint_canonical_settled(p%pph, s%mu_sp, s%ro0_sp, s%dt_sp, p%gap, &
                        p%dgap, still, 0.0_wp, p%y(3:5), p%dy, dr, vpar, hth, hph, bmod)
        end if
    end subroutine settled_point

    !> Collisions if `take` after `steps` steps, as the kick number `index` of the marker.
    !> They change the momentum at the radius that p_theta decides and leave the position,
    !> so p_phi and p_theta change by the parallel velocity times the covariant unit
    !> vector of the field. good is false for a marker that became thermal and for an
    !> error, which status tells.
    pure subroutine gc_kick(kind, nq, np, f, c, s, steps, index, take, good, status)
        integer, intent(in) :: kind, nq, np
        type(gc_field_t), intent(in) :: f
        type(collisions_t), intent(in) :: c
        type(gc_state_t), intent(inout) :: s
        integer, intent(in) :: steps
        integer(i8), intent(in) :: index
        logical, intent(in) :: take
        logical, intent(out) :: good
        integer, intent(out) :: status
        type(gc_point_t) :: p
       real(sp) :: dr, vpar, hth, hph, bmod, radius, par, speed, change, change_par, tau
        integer(i8) :: id
        logical :: fast

        good = .false.
        status = DONE
        if (take) then
            call look_up(kind, nq, np, 2, .false., f, s, s%pth, s%z, p)
            call settled_point(kind, f, s, p, dr, vpar, hth, hph, bmod)
            radius = p%r + dr
            if (kind == ALBERT) radius = p%label
            par = vpar*INV_SQRT2
            speed = sqrt(s%mu_sp*bmod + par*par)
            tau = real(steps, sp)*s%dt_sp*SQRT2
            id = s%id
         call collide(c, radius, tau, id, index, take, speed, par, change, change_par, &
                         fast, status)
            good = status == DONE .and. fast
            s%mu = max(s%mu + real((change*(2.0_sp*speed + change) - &
                                change_par*(2.0_sp*par + change_par))/bmod, dp), 0.0_dp)
            s%mu_sp = real(s%mu, sp)
            s%z(1) = s%z(1) + real(dr, dp)
            s%z(4) = s%z(4) + real(hph*(SQRT2*change_par), dp)
            s%pth = s%pth + real(hth*(SQRT2*change_par), dp)
        end if
    end subroutine gc_kick

    !> The steps of one call of the kernel of a device, with collisions after every
    !> c%interval steps of the trace and after its last one.
    pure subroutine gc_advance(kind, nq, np, collisions, f, c, m, range, s)
        integer, intent(in) :: kind, nq, np
        logical, intent(in) :: collisions
        type(gc_field_t), intent(in) :: f
        type(collisions_t), intent(in) :: c
        type(gc_marker_t), intent(inout) :: m
        type(trace_range_t), intent(inout) :: range
        type(gc_state_t), intent(inout) :: s
        integer :: k, taken, steps, status, allowed
        integer(i8) :: done, index, interval
        logical :: good, take

        take = range%fresh /= 0
        call gc_start(f, m, take, s)
        take = .true.
        interval = int(c%interval, i8)
        allowed = range%steps
        range%stopped = 0
        taken = 0
        do k = 1, allowed
            call gc_step(kind, nq, np, f, s, take, good)
            if (.not. good) then
                range%stopped = STEP_REJECTED
                exit
            end if
            taken = k
            if (collisions) then
                done = range%done + int(k, i8)
                index = (done - 1_i8)/interval
                if (done == (index + 1_i8)*interval .or. done == range%total) then
                    steps = int(done - index*interval)
                    call gc_kick(kind, nq, np, f, c, s, steps, index, take, good, status)
                    if (.not. good) then
                        range%stopped = TRACE_ENDED
                        exit
                    end if
                end if
            end if
        end do
        range%steps = taken
        m%z = s%z
        m%pth = s%pth
        m%mu = s%mu
    end subroutine gc_advance

end module orbit_gc_program
