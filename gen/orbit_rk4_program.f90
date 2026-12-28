module orbit_rk4_program
    ! The explicit fourth-order Runge-Kutta step of fixed size of the guiding centre for one
    ! marker, as orbit_rk4.f90 and orbit_rk4_general.f90 take it in double precision. The
    ! position and the momentum are carried in double precision, the field and the rates in
    ! single precision, whose rounding of 1e-7 to 1e-5 is far below the error of the step.
    use, intrinsic :: iso_fortran_env, only: sp => real32, dp => real64, i8 => int64
    use shared_program
    use orbit_gc_program, only: gc_field_t, gc_marker_t, gc_point_t, look_up, &
                               evaluate_field, add_profiles, BOOZER, FLUX, MEISS, ALBERT
    implicit none

    !> Covariant components of A and of the field direction h, and |B|, in any coordinates.
    integer, parameter :: REFERENCE = 4
    !> Boozer coordinates with the radial component of B, in the radius sqrt(s): |B| and
    !> B_rho in three dimensions, A_phi(s), B_theta(rho) and B_phi(rho) as profiles.
    integer, parameter :: GENERAL = 5
    ! theta turns arbitrarily fast next to the axis, sqrt(s) (cos theta, sin theta) does not.
    real(sp), parameter :: S_AXIS = 0.05_sp, RHO_AXIS = 0.223606797749979_sp
    real(dp), parameter :: S_MIN = 1.0e-16_dp

    !> A marker between two steps. The momentum z(4) is p_phi in Boozer and canonical flux
    !> coordinates. In the others, where p_phi varies fast along the orbit, it is the parallel
    !> velocity. rates are dz/dt, vpar the parallel velocity, hph its share in z(4), bmod |B|
    !> and radius the one that decides losses and collisions, all at z.
    type :: rk4_state_t
        real(dp) :: z(4), mu, energy
        real(sp) :: rates(4), vpar, hph, bmod, radius
        real(sp) :: mu_sp, dt_sp, ro0, inv_ro0
        integer(i8) :: id
    end type rk4_state_t

contains

    pure function root_of(x) result(y)
        real(dp), intent(in) :: x
        real(dp) :: y
        real(sp) :: root

        root = sqrt(real(x, sp))
        y = real(root, dp)
        y = y + real(real(x - y*y, sp)*(0.5_sp/root), dp)
    end function root_of

    !> The angle of the point (x, y), at most 2e-7 from the exact one.
    pure function angle_of(y, x) result(angle)
        real(sp), intent(in) :: y, x
        real(sp) :: angle
        real(sp), parameter :: PI = 3.14159265358979_sp
        real(sp) :: small, large, t, z
        logical :: turned

        small = min(abs(x), abs(y))
        large = max(max(abs(x), abs(y)), 1.0e-20_sp)
        turned = small > 0.41421356_sp*large
        t = merge(small - large, small, turned)/merge(small + large, large, turned)
        z = t*t
        angle = (((8.05374449538e-2_sp*z - 1.38776856032e-1_sp)*z + &
                  1.99777106478e-1_sp)*z - 3.33329491539e-1_sp)*z*t + t
        angle = angle + merge(0.25_sp*PI, 0.0_sp, turned)
        angle = merge(0.5_sp*PI - angle, angle, abs(y) > abs(x))
        angle = merge(PI - angle, angle, x < 0.0_sp)
        angle = merge(-angle, angle, y < 0.0_sp)
    end function angle_of

    !> The field at z, whose momentum is in p%pph, for p_phi less A_phi.
    pure subroutine field_at(kind, nq, np, f, s, z, p)
        integer, intent(in) :: kind, nq, np
        type(gc_field_t), intent(in) :: f
        type(rk4_state_t), intent(in) :: s
        real(dp), intent(in) :: z(4)
        type(gc_point_t), intent(inout) :: p
        real(dp) :: x(3), t1, potential(np)
        real(sp) :: v(nq), dv(3, nq), d2v(6, nq), w(6, 2, 3), rho, da(3, 1), db(3, 2)
        real(dp) :: aphi(1), b(2)
        integer :: cell

        if (kind == BOOZER .or. kind == FLUX) then
            call look_up(kind, nq, np, 2, .false., f, 0.0_dp, z, &
                         p)
            p%label = p%r
        else
            x(1) = z(1)
            x(2) = z(2) - real(floor(z(2)*INV_TWOPI), dp)*TWOPI
            x(3) = z(3) - real(floor(z(3)*f%inv_phi_period), dp)*f%phi_period
            call evaluate_field(nq, np, 2, f, x, v, dv, d2v, cell, t1, w)
            if (kind /= GENERAL) &
                call add_profiles(nq, np, 2, f, cell, t1, w, v, dv, d2v, potential)
            p%pph = real(z(4), sp)
            p%label = real(z(1), sp)
            p%y = 0.0_sp
            p%dy = 0.0_sp
            if (kind == GENERAL) then
                rho = real(z(1), sp)
                call evaluate_profiles(1, f%aphi, f%aphi_grid, f%aphi_points, &
                                       z(1)*z(1), aphi, da)
                call evaluate_profiles(2, f%bcov, f%bcov_grid, f%bcov_points, &
                                       z(1), b, db)
                p%dy(1, 2) = 2.0_sp*real(f%torflux, sp)*rho
                p%dy(1, 3) = 2.0_sp*da(1, 1)*rho
                p%y(7) = v(1)
                p%dy(:, 7) = dv(:, 1)
                call unit_covariant(v(2), real(b(1), sp), real(b(2), sp), &
                                    dv(1, 2), dv(2, 2), dv(3, 2), db(1, 1), db(1, 2), &
                                    v(1), dv(1, 1), dv(2, 1), dv(3, 1), &
                                    p%y(4), p%y(5), p%y(6), &
                                    p%dy(1, 4), p%dy(2, 4), p%dy(3, 4), &
                                    p%dy(1, 5), p%dy(2, 5), p%dy(3, 5), &
                                    p%dy(1, 6), p%dy(2, 6), p%dy(3, 6))
            else if (kind == REFERENCE) then
                p%y(1:7) = v(1:7)
                p%dy(:, 1:7) = dv(:, 1:7)
            else if (kind == MEISS) then
                p%dy(:, 2:3) = dv(:, 1:2)
                p%y(5:7) = v(3:5)
                p%dy(:, 5:7) = dv(:, 3:5)
            else
                p%dy(1, 2) = 2.0_sp*real(f%potential_slope, sp)*real(z(1), sp)
                p%dy(:, 3) = dv(:, 1)
                p%y(5:7) = v(2:4)
                p%dy(:, 5:7) = dv(:, 2:4)
                p%label = v(5)
            end if
        end if
    end subroutine field_at

    pure subroutine rates_at(kind, f, s, p, rates)
        integer, intent(in) :: kind
        type(gc_field_t), intent(in) :: f
        type(rk4_state_t), intent(in) :: s
        type(gc_point_t), intent(in) :: p
        real(sp), intent(out) :: rates(4)
        real(sp) :: torflux

        torflux = real(f%torflux, sp)
        if (kind == BOOZER) then
            call explicit_boozer_rates(p%r, p%pph, 1.0_sp, s%mu_sp, torflux, &
                                    0.0_sp, p%da(:, 1), p%b, p%db, p%y(1), p%dy(:, 1), &
                                       rates)
        else if (kind == FLUX) then
            call explicit_flux_rates(p%r, p%pph, 1.0_sp, s%mu_sp, torflux, &
                                     0.0_sp, p%da(:, 1), p%y(1:3), p%dy(:, 1:3), rates)
        else
            call explicit_covariant_rates(p%pph, s%mu_sp, p%y(1:7), &
                                          p%dy(:, 1:7), rates)
        end if
    end subroutine rates_at

    !> The marker s%z in the field p. With `restore` the momentum moves so that the energy
    !> keeps its value, except next to a turning point, else the energy is set.
    pure subroutine settle(kind, restore, f, p, s)
        integer, intent(in) :: kind
        logical, intent(in) :: restore
        type(gc_field_t), intent(in) :: f
        type(gc_point_t), intent(inout) :: p
        type(rk4_state_t), intent(inout) :: s
        real(sp) :: vpar, hph, bmod, torflux, square, restored, change

        torflux = real(f%torflux, sp)
        if (kind == BOOZER) then
            call explicit_boozer_velocity(p%r, p%pph, 1.0_sp, s%mu_sp, torflux, &
                                          0.0_sp, p%da(:, 1), p%b, p%db, p%y(1), &
                                          p%dy(:, 1), vpar, hph, bmod)
        else if (kind == FLUX) then
            call explicit_flux_velocity(p%r, p%pph, 1.0_sp, s%mu_sp, torflux, &
                                     0.0_sp, p%da(:, 1), p%y(1:3), p%dy(:, 1:3), vpar, &
                                        hph, bmod)
        else
            vpar = p%pph
            hph = 1.0_sp
            bmod = p%y(7)
        end if
        square = vpar*vpar
        if (restore) then
            restored = 2.0_sp*(real(s%energy, sp) - s%mu_sp*bmod)
            change = sqrt(max(restored, 0.0_sp)) - abs(vpar)
            change = merge(-change, change, vpar < 0.0_sp)
            change = merge(0.0_sp, change, restored < 0.0_sp .or. &
                           square < 0.01_sp*real(s%energy, sp))
            vpar = vpar + change
            p%pph = p%pph + change*hph
            s%z(4) = s%z(4) + real(change*hph, dp)
        else
            s%energy = real(0.5_sp*square + s%mu_sp*bmod, dp)
        end if
        s%vpar = vpar
        s%hph = hph
        s%bmod = bmod
        s%radius = p%label
        call rates_at(kind, f, s, p, s%rates)
    end subroutine settle

    !> The marker m if `take`.
    pure subroutine rk4_start(kind, nq, np, f, m, take, s)
        integer, intent(in) :: kind, nq, np
        type(gc_field_t), intent(in) :: f
        type(gc_marker_t), intent(in) :: m
        logical, intent(in) :: take
        type(rk4_state_t), intent(inout) :: s
        type(gc_point_t) :: p

        if (take) then
            s%z = m%z
            s%mu = m%mu
            s%mu_sp = real(m%mu, sp)
            s%ro0 = real(m%ro0, sp)
            s%inv_ro0 = real(1.0_dp/m%ro0, sp)
            s%dt_sp = real(m%dt, sp)
            s%id = m%id
            call field_at(kind, nq, np, f, s, s%z, p)
            call settle(kind, .false., f, p, s)
        end if
    end subroutine rk4_start

    !> One step if `take`. good is false, and the state unchanged, for a marker that leaves
    !> the domain or gets no finite position. The rates at the end serve the next step, so
    !> a step costs four field evaluations.
    pure subroutine rk4_step(kind, nq, np, f, s, take, good)
        integer, intent(in) :: kind, nq, np
        type(gc_field_t), intent(in) :: f
        type(rk4_state_t), intent(inout) :: s
        logical, intent(in) :: take
        logical, intent(out) :: good
        type(gc_point_t) :: p
        real(dp) :: z(4), w0(2), w(2)
        real(sp) :: sums(4, 12), rates(4), step, w1, w2, square, growth, turn
        logical :: flux_radius, axis
        integer :: stage, i, row

        good = .false.
        if (take) then
            flux_radius = kind == BOOZER .or. kind == FLUX
            axis = real(s%z(1), sp) < merge(S_AXIS, RHO_AXIS, flux_radius)
            ! sqrt(s) (cos, sin) of the angle since the start of the step, or (r, theta).
            w0 = s%z(1:2)
            if (axis) then
                if (flux_radius) w0(1) = root_of(max(s%z(1), S_MIN))
                w0(2) = 0.0_dp
            end if
            w = w0
            rates = s%rates
            sums = 0.0_sp
            do stage = 1, f%stages
                if (axis) then
                    w1 = real(w(1), sp)
                    w2 = real(w(2), sp)
                    square = max(w1*w1 + w2*w2, real(S_MIN, sp))
                    if (flux_radius) then
                        growth = 0.5_sp*rates(1)/square
                    else
                        growth = rates(1)/sqrt(square)
                    end if
                    turn = rates(2)
                    rates(1) = growth*w1 - turn*w2
                    rates(2) = growth*w2 + turn*w1
                end if
                ! sums(:, 1) is the increment to the next point, sums(:, i) what the rates so
                ! far add to that i points ahead.
                row = (stage - 1)*12
                do i = 1, 11
                    sums(:, i) = sums(:, i + 1) + f%weights(row + i)*rates
                end do
                sums(:, 12) = f%weights(row + 12)*rates
                rates = sums(:, 1)
                step = s%dt_sp
                w = w0 + real(step*rates(1:2), dp)
                z(1:2) = w
                z(3:4) = s%z(3:4) + real(step*rates(3:4), dp)
                if (axis) then
                    z(1) = max(w(1)*w(1) + w(2)*w(2), S_MIN)
                    if (.not. flux_radius) z(1) = root_of(z(1))
                    z(2) = s%z(2) + real(angle_of(real(w(2), sp), real(w(1), sp)), dp)
                end if
                call field_at(kind, nq, np, f, s, z, p)
                if (stage < f%stages) call rates_at(kind, f, s, p, rates)
            end do
            good = z(1) > 0.0_dp .and. z(1) <= f%rmax .and. &
                   abs(rates(2)) + abs(rates(3)) + abs(rates(4)) < 1.0e30_sp
            if (kind == ALBERT) good = good .and. p%label < 1.0_sp
        end if
        if (good) then
            s%z = z
            call settle(kind, f%restores_energy /= 0, f, p, s)
        end if
    end subroutine rk4_step

    !> Collisions as in gc_kick. They change mu and the momentum at the position of the
    !> marker, and the energy by the change of the speed. The energy of the new state
    !> would add the error of the field and of the rounding there after every collision.
    pure subroutine rk4_kick(kind, nq, np, f, c, s, steps, index, take, good, status)
        integer, intent(in) :: kind, nq, np
        type(gc_field_t), intent(in) :: f
        type(collisions_t), intent(in) :: c
        type(rk4_state_t), intent(inout) :: s
        integer, intent(in) :: steps
        integer(i8), intent(in) :: index
        logical, intent(in) :: take
        logical, intent(out) :: good
        integer, intent(out) :: status
        type(gc_point_t) :: p
        real(sp) :: par, speed, change, change_par, tau, radius
        integer(i8) :: id
        logical :: fast

        good = .false.
        status = DONE
        if (take) then
            par = s%vpar*s%inv_ro0*INV_SQRT2
            speed = sqrt(s%mu_sp*s%inv_ro0*s%inv_ro0*s%bmod + par*par)
            tau = real(steps, sp)*(s%dt_sp*s%ro0)*SQRT2
            id = s%id
            radius = s%radius
         call collide(c, radius, tau, id, index, take, speed, par, change, change_par, &
                         fast, status)
            good = status == DONE .and. fast
            s%mu = max(s%mu + real(s%ro0*s%ro0*(change*(2.0_sp*speed + change) - &
                              change_par*(2.0_sp*par + change_par))/s%bmod, dp), 0.0_dp)
            s%mu_sp = real(s%mu, sp)
            s%z(4) = s%z(4) + real(s%hph*(s%ro0*SQRT2*change_par), dp)
            s%energy = s%energy + real(s%ro0*s%ro0*(change*(2.0_sp*speed + change)), dp)
            call field_at(kind, nq, np, f, s, s%z, p)
            call settle(kind, .true., f, p, s)
        end if
    end subroutine rk4_kick

    !> The steps of one call of the kernel of a device, as in gc_advance.
    pure subroutine rk4_advance(kind, nq, np, collisions, f, c, m, range, s)
        integer, intent(in) :: kind, nq, np
        logical, intent(in) :: collisions
        type(gc_field_t), intent(in) :: f
        type(collisions_t), intent(in) :: c
        type(gc_marker_t), intent(inout) :: m
        type(trace_range_t), intent(inout) :: range
        type(rk4_state_t), intent(inout) :: s
        integer :: k, taken, steps, status, allowed
        integer(i8) :: index
        logical :: good, take, due

        take = range%fresh /= 0
        call rk4_start(kind, nq, np, f, m, take, s)
        take = .true.
        allowed = range%steps
        range%stopped = 0
        taken = 0
        do k = 1, allowed
            call rk4_step(kind, nq, np, f, s, take, good)
            if (.not. good) then
                range%stopped = STEP_REJECTED
                exit
            end if
            taken = k
            if (collisions) then
                call next_kick(c, range, k, due, steps, index)
                if (due) then
                  call rk4_kick(kind, nq, np, f, c, s, steps, index, take, good, status)
                    if (.not. good) then
                        range%stopped = TRACE_ENDED
                        exit
                    end if
                end if
            end if
        end do
        range%steps = taken
        m%z = s%z
        m%mu = s%mu
    end subroutine rk4_advance

end module orbit_rk4_program
