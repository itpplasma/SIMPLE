module orbit_fo_program
    ! The Boris step of orbit_fo_boris.f90 for one marker, a full orbit or with `pauli` a
    ! Pauli particle, in the language of orbit_gc_program.f90.
    !
    ! The position of a push is known, so its flux coordinates follow from those of the
    ! last push to third order in the step. Newton corrections then remove the rest, and
    ! the last evaluation of the chart yields the field. The coordinates only locate the
    ! field: their rounding does not accumulate.
    use, intrinsic :: iso_fortran_env, only: sp => real32, dp => real64, i8 => int64
    use shared_program
    implicit none

    real(sp), parameter :: CHART_TOLERANCE = 1.0e-5_sp  ! relative to the minor radius
    ! The scalar step takes over next to the axis and where the guiding centre may be lost.
    real(dp), parameter :: INNER = 0.03_dp, OUTER = 0.999_dp

    !> Cubic splines over (rho, theta, phi): nodes are the B-spline coefficients over 6**3 of the
    !> position, rotated by phi and relative to `origin`, and of |B| relative to its mean.
    !> pitch is dtheta/dphi of the field lines, direction the sign of B along them.
    type :: fo_field_t
        real(sp), pointer :: nodes(:)
        real(dp), pointer :: pitch(:)
        real(dp) :: x_min(3), inv_h_step(3), pitch_grid(2), origin(3)
        real(dp) :: phi_period, inv_phi_period, direction
        integer :: num_points(3), node_count(2), pitch_points
        real(sp) :: mean
    end type fo_field_t

    !> u = (rho, theta, phi) are the flux coordinates of the last push, dv is the change of
    !> v in the last step, qm the gyrofrequency per unit of |B|, mu the mirror force per
    !> unit of grad |B|, vperp the limit of the odd-even mode and history the number of
    !> steps before, up to 2.
    type :: fo_marker_t
        real(dp) :: x(3), v(3), u(3), dv(3), dt, qm, mu, vperp
        integer(i8) :: history, id
    end type fo_marker_t

    !> The marker with its last push: the position, the inverse Jacobian of the chart
    !> (rows are the gradients of u) in the frame rotated by the angle with cosine c and
    !> sine s, and the change of u that this did not predict.
    type :: fo_state_t
        real(dp) :: x(3), v(3), u(3), dv(3), push(3), dt, qm, mu, vperp
        real(sp) :: inverse(3, 3), c, s, correction(3)
        integer :: history
        integer(i8) :: id
    end type fo_state_t

    !> The chart at u: |B| with its gradient by u, the direction of the field lines and the
    !> distance du to the given position, all in the rotated frame.
    type :: fo_chart_t
        real(sp) :: bmod, dbmod(3), along(3), inverse(3, 3), c, s, du(3)
    end type fo_chart_t

contains

    !> The marker m without the history of its flux coordinates if `take`.
    pure subroutine fo_start(m, take, s)
        type(fo_marker_t), intent(in) :: m
        logical, intent(in) :: take
        type(fo_state_t), intent(inout) :: s

        if (take) then
            s%x = m%x
            s%v = m%v
            s%u = m%u
            s%dv = m%dv
            s%push = m%x
            s%dt = m%dt
            s%qm = m%qm
            s%mu = m%mu
            s%vperp = m%vperp
            s%inverse = 0.0_sp
            s%c = 1.0_sp
            s%s = 0.0_sp
            s%correction = 0.0_sp
            s%history = 0
            s%id = m%id
        end if
    end subroutine fo_start

    pure subroutine sine_cosine(angle, s, c)
        real(dp), intent(in) :: angle
        real(sp), intent(out) :: s, c
        real(dp), parameter :: HALF_PI = 1.57079632679489662_dp
        real(dp) :: turns
        real(sp) :: x, y, sine, cosine
        integer :: quadrant

        turns = real(floor(angle*(1.0_dp/HALF_PI) + 0.5_dp), dp)
        x = real(angle - turns*HALF_PI, sp)
        y = x*x
        sine = x + x*y*(-1.6666654611e-1_sp + y*(8.3321608736e-3_sp - &
                                                 y*1.9515295891e-4_sp))
        cosine = 1.0_sp - 0.5_sp*y + y*y*(4.166664568298827e-2_sp + &
                               y*(-1.388731625493765e-3_sp + y*2.443315711809948e-5_sp))
        quadrant = int(turns - 4.0_dp*real(floor(turns*0.25_dp), dp))
        s = merge(cosine, sine, quadrant == 1 .or. quadrant == 3)
        c = merge(sine, cosine, quadrant == 1 .or. quadrant == 3)
        s = merge(-s, s, quadrant >= 2)
        c = merge(-c, c, quadrant == 1 .or. quadrant == 2)
    end subroutine sine_cosine

    pure subroutine look_up_chart(f, u, x, g)
        type(fo_field_t), intent(in) :: f
        real(dp), intent(in) :: u(3), x(3)
        type(fo_chart_t), intent(inout) :: g
        real(dp) :: at(3), t, pitch(1)
        real(sp) :: w(4, 2, 3), sums(4, 4), r(3), er(3), et(3), ep(3), dy(3, 4), h(3)
        real(sp) :: volume, slopes(3, 1)
        integer :: cell(3), j, k, row

        at(1) = u(1)
        at(2) = u(2) - real(floor(u(2)*INV_TWOPI), dp)*TWOPI
        at(3) = u(3) - real(floor(u(3)*f%inv_phi_period), dp)*f%phi_period
        do j = 1, 3
            call locate(at(j), f%x_min(j), f%inv_h_step(j), f%num_points(j), cell(j), t)
            call bspline3_weights(real(t, sp), w(:, 1, j), w(:, 2, j))
        end do
        row = 4*f%node_count(1)
       call bspline_sums(f%nodes, (cell(3)*f%node_count(2) + cell(2))*row + cell(1)*4, &
                          row, row*f%node_count(2), w, sums)
        h = real(f%inv_h_step, sp)
        do k = 1, 4
            dy(:, k) = sums(k, 2:4)*h
        end do
        call sine_cosine(u(3), g%s, g%c)
     r(1) = real(real(g%c, dp)*x(1) + real(g%s, dp)*x(2) - f%origin(1), sp) - sums(1, 1)
     r(2) = real(real(g%c, dp)*x(2) - real(g%s, dp)*x(1) - f%origin(2), sp) - sums(2, 1)
        r(3) = real(x(3) - f%origin(3), sp) - sums(3, 1)
        er = dy(1, 1:3)
        et = dy(2, 1:3)
        ep(1) = dy(3, 1) - sums(2, 1) - real(f%origin(2), sp)
        ep(2) = dy(3, 2) + sums(1, 1) + real(f%origin(1), sp)
        ep(3) = dy(3, 3)
        call cross(et, ep, g%inverse(1, :))
        call cross(ep, er, g%inverse(2, :))
        call cross(er, et, g%inverse(3, :))
        volume = 1.0_sp/dot_product(er, g%inverse(1, :))
        g%inverse = g%inverse*volume
        do k = 1, 3
            g%du(k) = dot_product(g%inverse(k, :), r)
        end do
        g%dbmod = dy(:, 4)
        g%bmod = sums(4, 1) + f%mean
        call evaluate_profiles(1, f%pitch, f%pitch_grid, f%pitch_points, &
                               u(1) + real(g%du(1), dp), pitch, slopes)
        g%along = ep + real(pitch(1), sp)*et
    end subroutine look_up_chart

    !> The flux coordinates u of the position x near the last push. turned is the distance
    !> from there in the rotated frame.
    pure subroutine predict(s, x, u, turned)
        type(fo_state_t), intent(in) :: s
        real(dp), intent(in) :: x(3)
        real(dp), intent(out) :: u(3)
        real(sp), intent(out) :: turned(3)
        real(sp) :: dx(3)
        integer :: k

        dx = real(x - s%push, sp)
        turned(1) = s%c*dx(1) + s%s*dx(2)
        turned(2) = s%c*dx(2) - s%s*dx(1)
        turned(3) = dx(3)
        do k = 1, 3
            u(k) = s%u(k)
            if (s%history > 0) u(k) = u(k) + &
                        real(dot_product(s%inverse(k, :), turned) + s%correction(k), dp)
        end do
    end subroutine predict

    !> a in the frame at rest.
    pure subroutine turn_back(g, a, r)
        type(fo_chart_t), intent(in) :: g
        real(sp), intent(in) :: a(3)
        real(sp), intent(out) :: r(3)

        r(1) = g%c*a(1) - g%s*a(2)
        r(2) = g%s*a(1) + g%c*a(2)
        r(3) = a(3)
    end subroutine turn_back

    !> The unit vector of the magnetic field.
    pure subroutine field_direction(f, g, b)
        type(fo_field_t), intent(in) :: f
        type(fo_chart_t), intent(in) :: g
        real(sp), intent(out) :: b(3)

        call turn_back(g, g%along*(real(f%direction, sp)/ &
                                   sqrt(dot_product(g%along, g%along))), b)
    end subroutine field_direction

    !> One step if `take`. good is false for a marker that needs the scalar step, whose
    !> state is unchanged.
    pure subroutine fo_step(pauli, f, s, take, good)
        logical, intent(in) :: pauli
        type(fo_field_t), intent(in) :: f
        type(fo_state_t), intent(inout) :: s
        logical, intent(in) :: take
        logical, intent(out) :: good
        type(fo_chart_t) :: g
      real(dp) :: half_step, x(3), u(3), v(3), kick(3), t(3), w(3), factor, dv(3), found
        real(sp) :: turned(3), b(3), gradrho(3), grad(3), size, vf(3), offset(3), radius
        real(sp) :: rho_end, larmor2, jump(3), across(3), bound, linear
        integer :: kit, k

        good = .false.
        if (take) then
            half_step = 0.5_dp*s%dt
            x = s%x + half_step*s%v
            call predict(s, x, u, turned)
            do kit = 1, 6
                if (.not. (u(1) > INNER .and. u(1) < OUTER)) exit
                call look_up_chart(f, u, x, g)
                size = max(abs(g%du(1)), real(u(1), sp)*abs(g%du(2)), abs(g%du(3)))
                if (size < CHART_TOLERANCE) then
                    good = .true.
                    exit
                end if
                if (.not. size < 0.3_sp) exit
                u = u + real(g%du, dp)
            end do
        end if
        if (good) then
            call field_direction(f, g, b)
            call turn_back(g, g%inverse(1, :), gradrho)
            v = s%v
            kick = 0.0_dp
            if (pauli) then
           call turn_back(g, g%dbmod(1)*g%inverse(1, :) + g%dbmod(2)*g%inverse(2, :) + &
                               g%dbmod(3)*g%inverse(3, :), grad)
                kick = half_step*s%mu*real(grad, dp)
                v = v - kick
            end if
            t = s%qm*half_step*real(b*g%bmod, dp)
            factor = 2.0_dp/(1.0_dp + dot_product(t, t))
            w(1) = (v(1) + v(2)*t(3) - v(3)*t(2))*factor
            w(2) = (v(2) + v(3)*t(1) - v(1)*t(3))*factor
            w(3) = (v(3) + v(1)*t(2) - v(2)*t(1))*factor
            v(1) = v(1) + (w(2)*t(3) - w(3)*t(2))
            v(2) = v(2) + (w(3)*t(1) - w(1)*t(3))
            v(3) = v(3) + (w(1)*t(2) - w(2)*t(1))
            if (pauli) then
                v = v - kick
                dv = v - s%v
                if (s%history > 1) then
                    jump = real(dv - s%dv, sp)
                    call cross(jump, b, across)
                    bound = 4.0_sp*real(s%vperp, sp)
                    good = dot_product(across, across) < bound*bound
                end if
            end if
            ! The guiding centre x - b x v/(qm B) to first order in the gyroradius. The
            ! scalar step decides within twice the second order below the edge.
            vf = real(v, sp)
            call cross(b, vf, offset)
            radius = 1.0_sp/(real(s%qm, sp)*g%bmod)
            rho_end = real(u(1), sp) + g%du(1) + &
                      dot_product(gradrho, vf)*real(half_step, sp) - &
                      dot_product(gradrho, offset)*radius
            larmor2 = dot_product(gradrho, gradrho)*dot_product(vf, vf)*radius*radius
            good = good .and. rho_end + 2.0_sp*larmor2 < real(OUTER, sp)
        end if
        if (good) then
            do k = 1, 3
                ! The curvature of the coordinate lines displaces the prediction by nearly
                ! the same amount in consecutive steps.
                found = u(k) + real(g%du(k), dp)
                linear = real(found - s%u(k), sp) - dot_product(s%inverse(k, :), turned)
                s%correction(k) = merge(linear, 0.0_sp, s%history > 0)
                s%u(k) = found
            end do
            s%push = x
            if (pauli) s%dv = dv
            s%v = v
            s%x = x + half_step*v
            s%inverse = g%inverse
            s%c = g%c
            s%s = g%s
            s%history = min(s%history + 1, 2)
        end if
    end subroutine fo_step

    !> Collisions if `take` after `steps` steps, as the kick number `index` of the marker.
    !> A full orbit has the whole velocity, a Pauli particle that along the field and the
    !> magnetic moment. good is false for a marker that became thermal and for an error,
    !> which status tells.
    pure subroutine fo_kick(pauli, f, c, s, steps, index, take, good, status)
        logical, intent(in) :: pauli
        type(fo_field_t), intent(in) :: f
        type(collisions_t), intent(in) :: c
        type(fo_state_t), intent(inout) :: s
        integer, intent(in) :: steps
        integer(i8), intent(in) :: index
        logical, intent(in) :: take
        logical, intent(out) :: good
        integer, intent(out) :: status
        type(fo_chart_t) :: g
        real(dp) :: u(3), v1, v2, v3
        real(sp) :: turned(3), b(3), x, tau, par, speed, change, change_par, growth
        integer(i8) :: id
        logical :: fast

        good = .false.
        status = DONE
        if (take) then
            id = s%id
            tau = real(steps, sp)*real(s%dt, sp)*SQRT2
            if (pauli) then
                call predict(s, s%x, u, turned)
                u(1) = min(max(u(1), 1.0e-3_dp), OUTER)
                call look_up_chart(f, u, s%x, g)
                call field_direction(f, g, b)
                x = real(u(1), sp)
                par = real(s%v(1)*real(b(1), dp) + s%v(2)*real(b(2), dp) + &
                           s%v(3)*real(b(3), dp), sp)*INV_SQRT2
                speed = sqrt(real(s%mu, sp)*g%bmod + par*par)
              call collide(c, x, tau, id, index, take, speed, par, change, change_par, &
                             fast, status)
                s%mu = max(s%mu + real((change*(2.0_sp*speed + change) - &
                              change_par*(2.0_sp*par + change_par))/g%bmod, dp), 0.0_dp)
                s%v = s%v + real(SQRT2*change_par*b, dp)
                growth = change/speed
            else
                x = real(s%u(1), sp)
                v1 = s%v(1)
                v2 = s%v(2)
                v3 = s%v(3)
                call collide_velocity(c, x, tau, id, index, take, v1, v2, v3, growth, &
                                      fast, status)
                s%v = [v1, v2, v3]
            end if
            ! The limit of the odd-even mode follows the speed.
            s%vperp = s%vperp + s%vperp*real(growth, dp)
            good = status == DONE .and. fast
        end if
    end subroutine fo_kick

    !> As gc_advance.
    pure subroutine fo_advance(pauli, collisions, f, c, m, range, s)
        logical, intent(in) :: pauli, collisions
        type(fo_field_t), intent(in) :: f
        type(collisions_t), intent(in) :: c
        type(fo_marker_t), intent(inout) :: m
        type(trace_range_t), intent(inout) :: range
        type(fo_state_t), intent(inout) :: s
        integer :: k, taken, steps, status, allowed
        integer(i8) :: index
        logical :: good, take, due

        take = range%fresh /= 0
        call fo_start(m, take, s)
        take = .true.
        allowed = range%steps
        range%stopped = 0
        taken = 0
        do k = 1, allowed
            call fo_step(pauli, f, s, take, good)
            if (.not. good) then
                range%stopped = STEP_REJECTED
                exit
            end if
            taken = k
            if (collisions) then
                call next_kick(c, range, k, due, steps, index)
                if (due) then
                    call fo_kick(pauli, f, c, s, steps, index, take, good, status)
                    if (.not. good) then
                        range%stopped = TRACE_ENDED
                        exit
                    end if
                end if
            end if
        end do
        range%steps = taken
        m%x = s%x
        m%v = s%v
        m%u = s%u
        m%dv = s%dv
        m%mu = s%mu
        m%vperp = s%vperp
        m%history = min(m%history + int(s%history, i8), 2_i8)
    end subroutine fo_advance

end module orbit_fo_program
