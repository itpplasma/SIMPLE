module orbit_rk4_general
    !> Classical fourth-order Runge-Kutta step of fixed size for the guiding-centre equations of
    !> velo_can, which need no canonical coordinates. The position is stepped in the coordinates
    !> of the field or in Cartesian coordinates. The momentum is constant without an electric
    !> field. After each step the pitch is moved so that the magnetic moment keeps its first
    !> value, except next to a turning point.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use alpha_lifetime_sub, only: gc_field_t, gc_field_at, velo_in_field, &
                                  velo_axis_regularized, axis_polar_to_cartesian, &
                                  axis_cartesian_to_polar, axis_polar_velocity

    implicit none
    private
    public :: orbit_timestep_gc, orbit_timestep_recovery, set_gc_rk4

    integer, parameter, public :: GC_RK45 = 0, GC_RK4_FIELD = 1, GC_RK4_CARTESIAN = 2
    integer :: scheme = GC_RK45

    real(dp), parameter :: TWOPI = 2.0_dp*acos(-1.0_dp)
    real(dp), parameter :: NODE(4) = [0.0_dp, 0.5_dp, 0.5_dp, 1.0_dp]
    real(dp), parameter :: WEIGHT(4) = [1.0_dp, 2.0_dp, 2.0_dp, 1.0_dp]/6.0_dp
    ! In toroidal flux s. theta turns arbitrarily fast next to the axis,
    ! sqrt(s) (cos theta, sin theta) does not.
    real(dp), parameter :: S_AXIS = 0.05_dp, S_FLOOR = 1.0e-8_dp

    ! State at the end of the last step of this thread. The next step starts from its field
    ! and its magnetic moment, if the state has not been changed in between.
    type :: memory_t
        real(dp) :: z(5) = huge(1.0_dp)
        type(gc_field_t) :: field
        real(dp) :: mu = 0.0_dp
    end type memory_t
    type(memory_t) :: last
    !$omp threadprivate(last)

contains

    subroutine set_gc_rk4(new_scheme)
        integer, intent(in) :: new_scheme

        scheme = new_scheme
        !$omp parallel
        last%z = huge(1.0_dp)
        !$omp end parallel
    end subroutine set_gc_rk4

    !> One step of a guiding centre, with RK45 of the tolerance relerr or with RK4.
    !> ierr: 0 inside, 1 crossed the boundary, 2 numerical failure (z is then unchanged)
    subroutine orbit_timestep_gc(z, dtau, relerr, ierr)
        use alpha_lifetime_sub, only: orbit_timestep_axis
        real(dp), intent(inout) :: z(5)
        real(dp), intent(in) :: dtau, relerr
        integer, intent(out) :: ierr
        real(dp) :: interval, tolerance

        if (scheme == GC_RK45) then
            interval = dtau
            tolerance = relerr
            call orbit_timestep_axis(z, interval, interval, tolerance, ierr)
        else
            call orbit_timestep_rk4_general(z, dtau, ierr)
        end if
    end subroutine orbit_timestep_gc

    !> One step in place of a failed one, with RK45. Next to a point where the equations are
    !> singular no step meets relerr. A step of RK4 passes it, as in a run with RK4.
    !> ierr as in orbit_timestep_gc
    subroutine orbit_timestep_recovery(z, dtau, relerr, ierr)
        use alpha_lifetime_sub, only: orbit_timestep_axis
        real(dp), intent(inout) :: z(5)
        real(dp), intent(in) :: dtau, relerr
        integer, intent(out) :: ierr
        integer, parameter :: STEP_LIMIT = 10000
        real(dp) :: z_start(5), interval, tolerance

        z_start = z
        interval = dtau
        tolerance = relerr
        call orbit_timestep_axis(z, interval, interval, tolerance, ierr, STEP_LIMIT)
        if (ierr /= 2) return
        z = z_start
        call orbit_timestep_rk4_general(z, dtau, ierr)
    end subroutine orbit_timestep_recovery

    subroutine orbit_timestep_rk4_general(z, h, ierr)
        use finite_check, only: is_finite
        use magfie_sub, only: axis_radial_coordinate
        real(dp), intent(inout) :: z(5)
        real(dp), intent(in) :: h
        integer, intent(out) :: ierr
        type(gc_field_t) :: field
        real(dp) :: z_new(5), mu
        logical :: radial_is_rho, done

        call axis_radial_coordinate(radial_is_rho, ierr)
        if (ierr /= 0) return
        if (z(1) >= 1.0_dp) then
            ierr = 1
            return
        end if

        if (all(z == last%z)) then
            field = last%field
            mu = last%mu
        else
            call gc_field_at(z(1:3), field)
            mu = z(4)**2*(1.0_dp - z(5)**2)/(2.0_dp*field%bmod)
        end if

        done = .false.
       if (scheme == GC_RK4_CARTESIAN) call step_cartesian(z, h, field, radial_is_rho, &
                                                            z_new, done)
        if (.not. done .and. z(1) >= native_radius(S_AXIS, radial_is_rho)) &
            call step_polar(z, h, field, z_new, done)
        if (.not. done) call step_axis(z, h, field, radial_is_rho, z_new)

        ierr = 2
        if (.not. all(is_finite(z_new))) return
        call gc_field_at(z_new(1:3), field)
        call restore_magnetic_moment(z_new, field%bmod, mu)
        z = z_new
        last%z = z
        last%field = field
        last%mu = mu
        ierr = merge(1, 0, z(1) >= 1.0_dp)
    end subroutine orbit_timestep_rk4_general

    !> Fails when a stage has a negative radius.
    subroutine step_polar(z, h, field, z_new, done)
        real(dp), intent(in) :: z(5), h
        type(gc_field_t), intent(in) :: field
        real(dp), intent(out) :: z_new(5)
        logical, intent(out) :: done
        type(gc_field_t) :: stage
        real(dp) :: k(5), z_stage(5)
        integer :: i

        done = .false.
        call velo_in_field(z, field, k)
        z_new = z + h*WEIGHT(1)*k
        do i = 2, 4
            z_stage = z + NODE(i)*h*k
            if (.not. z_stage(1) > 0.0_dp) return
            call gc_field_at(z_stage(1:3), stage)
            call velo_in_field(z_stage, stage, k)
            z_new = z_new + h*WEIGHT(i)*k
        end do
        done = z_new(1) > 0.0_dp
    end subroutine step_polar

    subroutine step_axis(z, h, field, radial_is_rho, z_new)
        real(dp), intent(in) :: z(5), h
        type(gc_field_t), intent(in) :: field
        logical, intent(in) :: radial_is_rho
        real(dp), intent(out) :: z_new(5)
        real(dp) :: w0(5), w(5), k(5), polar(5), floor_radius
        integer :: i

        floor_radius = native_radius(S_FLOOR, radial_is_rho)
        call axis_polar_to_cartesian(z, w0, radial_is_rho)
        if (z(1) > floor_radius) then
            call velo_in_field(z, field, polar)
            call axis_polar_velocity(w0, polar, k, radial_is_rho)
        else
            call velo_axis_regularized(0.0_dp, w0, k, floor_radius)
        end if
        w = w0 + h*WEIGHT(1)*k
        do i = 2, 4
            call velo_axis_regularized(0.0_dp, w0 + NODE(i)*h*k, k, floor_radius)
            w = w + h*WEIGHT(i)*k
        end do
        call axis_cartesian_to_polar(w, z_new, radial_is_rho)
        z_new(2) = z_new(2) + TWOPI*anint((z(2) - z_new(2))/TWOPI)
    end subroutine step_axis

    !> Fails when a stage has no image in the chart, for instance outside the plasma.
    subroutine step_cartesian(z, h, field, radial_is_rho, z_new, done)
        real(dp), intent(in) :: z(5), h
        type(gc_field_t), intent(in) :: field
        logical, intent(in) :: radial_is_rho
        real(dp), intent(out) :: z_new(5)
        logical, intent(out) :: done
        type(gc_field_t) :: stage
    real(dp) :: x0(3), y_new(5), k(5), v(5), vw(5), w0(3), w(3), basis(3, 3), z_stage(5)
        integer :: i

        done = .false.
        z_new = z
        call axis_polar_to_cartesian(z, z_stage, radial_is_rho)
        w0 = z_stage(1:3)
        if (sum(w0(1:2)**2) < S_FLOOR) return
        call position_and_basis(w0, x0, basis)
        z_stage = z
        w = w0
        stage = field
        y_new = [x0, z(4:5)]
        do i = 1, 4
            if (i > 1) then
                w = w0 + NODE(i)*h*vw(1:3)
                call locate(x0 + NODE(i)*h*k(1:3), w, basis, done)
                if (.not. done) return
                call axis_cartesian_to_polar([w, z(4:5) + NODE(i)*h*k(4:5)], z_stage, &
                                             radial_is_rho)
                call gc_field_at(z_stage(1:3), stage)
            end if
            call velo_in_field(z_stage, stage, v)
            call axis_polar_velocity([w, z_stage(4:5)], v, vw, radial_is_rho)
            k = [matmul(basis, vw(1:3)), v(4:5)]
            y_new = y_new + h*WEIGHT(i)*k
        end do
        w = w0 + h*vw(1:3)
        call locate(y_new(1:3), w, basis, done)
        if (.not. done) return
        call axis_cartesian_to_polar([w, y_new(4:5)], z_new, radial_is_rho)
        z_new(2) = z_new(2) + TWOPI*anint((z(2) - z_new(2))/TWOPI)
    end subroutine step_cartesian

    !> Newton iteration for w = (sqrt(s) cos theta, sqrt(s) sin theta, phi) at the Cartesian
    !> position x, from the guess in w. basis is that of the solution up to the last, negligible
    !> correction.
    subroutine locate(x, w, basis, found)
        real(dp), intent(in) :: x(3)
        real(dp), intent(inout) :: w(3)
        real(dp), intent(out) :: basis(3, 3)
        logical, intent(out) :: found
        integer, parameter :: MAX_ITERATIONS = 10
        ! The error after a Newton correction dw is of the order dw**2.
        real(dp), parameter :: LAST_CORRECTION = 1.0e-7_dp
        real(dp) :: x_here(3), dw(3)
        integer :: i

        found = .false.
        do i = 1, MAX_ITERATIONS
            if (.not. sum(w(1:2)**2) < 1.0_dp .or. sum(w(1:2)**2) < S_FLOOR) return
            call position_and_basis(w, x_here, basis)
            dw = solve3(basis, x - x_here)
            w = w + dw
            if (maxval(abs(dw)) < LAST_CORRECTION) then
                found = sum(w(1:2)**2) < 1.0_dp
                return
            end if
        end do
    end subroutine locate

    !> Cartesian position and its derivatives with respect to w. Charts of one field period
    !> return the position in the first period.
    subroutine position_and_basis(w, x, basis)
        use libneo_coordinates, only: chartmap_coordinate_system_t
        use reference_coordinates, only: ref_coords
        real(dp), intent(in) :: w(3)
        real(dp), intent(out) :: x(3), basis(3, 3)
        real(dp) :: u(3), e(3, 3), rho, period, angle, c, s, rotation(3, 3)

        rho = sqrt(w(1)**2 + w(2)**2)
        c = w(1)/rho
        s = w(2)/rho
        select type (ref_coords)
        class is (chartmap_coordinate_system_t)
            period = TWOPI/ref_coords%num_field_periods
            angle = period*floor(w(3)/period)
            u = [rho, atan2(w(2), w(1)), w(3) - angle]
            call ref_coords%cart_and_covariant_basis(u, x, e)
          rotation = reshape([cos(angle), sin(angle), 0.0_dp, -sin(angle), cos(angle), &
                                0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp], [3, 3])
            x = matmul(rotation, x)
            e = matmul(rotation, e)
        class default
            u = [rho**2, atan2(w(2), w(1)), w(3)]
            call ref_coords%cart_and_covariant_basis(u, x, e)
            e(:, 1) = 2.0_dp*rho*e(:, 1)
        end select
        basis(:, 1) = e(:, 1)*c - e(:, 2)*s/rho
        basis(:, 2) = e(:, 1)*s + e(:, 2)*c/rho
        basis(:, 3) = e(:, 3)
    end subroutine position_and_basis

    pure function solve3(a, b) result(x)
        real(dp), intent(in) :: a(3, 3), b(3)
        real(dp) :: x(3), rows(3, 3)

        rows(1, :) = cross(a(:, 2), a(:, 3))
        rows(2, :) = cross(a(:, 3), a(:, 1))
        rows(3, :) = cross(a(:, 1), a(:, 2))
        x = matmul(rows, b)/dot_product(a(:, 1), rows(1, :))
    end function solve3

    pure function cross(a, b) result(c)
        real(dp), intent(in) :: a(3), b(3)
        real(dp) :: c(3)

        c = [a(2)*b(3) - a(3)*b(2), a(3)*b(1) - a(1)*b(3), a(1)*b(2) - a(2)*b(1)]
    end function cross

    pure subroutine restore_magnetic_moment(z, bmod, mu)
        real(dp), intent(inout) :: z(5)
        real(dp), intent(in) :: bmod, mu
        real(dp) :: square

        square = 1.0_dp - 2.0_dp*mu*bmod/z(4)**2
        ! The threshold of restore_energy in orbit_rk4, vpar**2 < 0.01 H = 0.01 v**2/v0**2
        ! with vpar = sqrt(2) v_par/v0.
        if (square < 0.0_dp .or. z(5)**2 < 0.005_dp) return
        z(5) = sign(sqrt(square), z(5))
    end subroutine restore_magnetic_moment

    pure real(dp) function native_radius(s, radial_is_rho) result(radius)
        real(dp), intent(in) :: s
        logical, intent(in) :: radial_is_rho

        radius = merge(sqrt(s), s, radial_is_rho)
    end function native_radius
end module orbit_rk4_general
