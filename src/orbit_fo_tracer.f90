module orbit_fo_tracer
    ! The field and the markers of orbit_tracer for full orbits and Pauli particles.
    use, intrinsic :: iso_fortran_env, only: dp => real64, i8 => int64
    use orbit_fo_boris, only: fo_state_t, field_period, CPP_MAX_VPERP
    use orbit_tracer, only: orbit_tracer_t, fo_marker_t, collisions_t, &
                            finish_fo_tracer, in_single, rounded_table
    use batch_interpolate_types, only: BatchSplineData1D

    implicit none
    private

    public :: fo_simd_supported, create_fo_tracer, marker_of_state, state_of_marker

contains

    !> The kernel needs the Boozer field on a chartmap with Cartesian splines.
    logical function fo_simd_supported()
        use libneo_coordinates, only: chartmap_coordinate_system_t
        use reference_coordinates, only: ref_coords

        fo_simd_supported = .false.
        if (.not. allocated(ref_coords)) return
        select type (cs => ref_coords)
        class is (chartmap_coordinate_system_t)
            fo_simd_supported = .not. cs%has_spl_rz .and. cs%axis_winding == 1 .and. &
                                all(cs%spl_cart%order == 3)
        end select
    end function fo_simd_supported

    !> The position and |B| are those of the scalar step on the grid of the chart. `exists`
    !> is false without such a chart.
    subroutine create_fo_tracer(t, pauli, collisions, exists)
        use interpolate, only: construct_batch_splines_1d
        use libneo_coordinates, only: chartmap_coordinate_system_t
        use orbit_fo_field, only: fo_eval_field
        use reference_coordinates, only: ref_coords
        use spline_nodes, only: cubic_nodes
        type(orbit_tracer_t), target, intent(out) :: t
        logical, intent(in) :: pauli
        type(collisions_t), intent(in) :: collisions
        logical, intent(out) :: exists

        integer, parameter :: PITCH_POINTS = 257
        real(dp), parameter :: RHO_MIN = 1.0e-6_dp, RHO_MAX = 1.0_dp - 1.0e-9_dp
        real(dp), allocatable :: values(:, :, :, :), nodes(:, :, :, :)
        real(dp) :: slope(PITCH_POINTS, 1)
        type(BatchSplineData1D) :: pitch
        real(dp) :: u(3), x(3), basis(3, 3), a(3), da(3, 3), bmod, dbmod(3), h(3), angle
        real(dp) :: jacobian
        integer :: i, j, k, n(3)

        exists = .false.
        select type (cs => ref_coords)
        class is (chartmap_coordinate_system_t)
            exists = .true.
            n = cs%spl_cart%num_points
            allocate (values(4, n(1), n(2), n(3)))
            !$omp parallel do collapse(2) private(u, x, a, da, bmod, dbmod, h, angle)
            do k = 1, n(3)
                do j = 1, n(2)
                    do i = 1, n(1)
                        u = cs%spl_cart%x_min + cs%spl_cart%h_step*([i, j, k] - 1)
                        call cs%evaluate_cart(u, x)
                        angle = u(3)
                        values(1, i, j, k) = cos(angle)*x(1) + sin(angle)*x(2)
                        values(2, i, j, k) = cos(angle)*x(2) - sin(angle)*x(1)
                        values(3, i, j, k) = x(3)
                        u(1) = min(max(u(1), RHO_MIN), RHO_MAX)
                        call fo_eval_field(u, a, da, bmod, dbmod, h)
                        values(4, i, j, k) = bmod
                    end do
                end do
            end do
            !$omp end parallel do
            t%fo%x_min = cs%spl_cart%x_min
            t%fo%inv_h_step = 1.0_dp/cs%spl_cart%h_step
            t%fo%num_points = n
            t%fo%node_count = n(:2) + 2
            do i = 1, PITCH_POINTS
                u = [real(i - 1, dp)/(PITCH_POINTS - 1), 0.0_dp, 0.0_dp]
                u(1) = min(max(u(1), RHO_MIN), RHO_MAX)
                call fo_eval_field(u, a, da, bmod, dbmod, h)
                ! B = curl A with A = (0, A_theta(rho), A_phi(rho)).
                slope(i, 1) = -da(3, 1)/da(2, 1)
            end do
            call construct_batch_splines_1d(0.0_dp, 1.0_dp, slope, 5, .false., pitch)
            t%pitch = rounded_table(pitch%coeff, pitch%h_step)
            t%fo%pitch_grid = [pitch%x_min, in_single(1.0_dp/pitch%h_step)]
            t%fo%pitch_points = PITCH_POINTS
            u = [0.5_dp, 0.0_dp, 0.0_dp]
            call fo_eval_field(u, a, da, bmod, dbmod, h)
            call cs%covariant_basis(u, basis)
            h(1) = basis(2, 2)*basis(3, 3) - basis(3, 2)*basis(2, 3)
            h(2) = basis(3, 2)*basis(1, 3) - basis(1, 2)*basis(3, 3)
            h(3) = basis(1, 2)*basis(2, 3) - basis(2, 2)*basis(1, 3)
            jacobian = dot_product(basis(:, 1), h)
            t%fo%direction = sign(1.0_dp, da(2, 1)*jacobian)
            t%fo%phi_period = 8.0_dp*atan(1.0_dp)/cs%num_field_periods
            t%fo%inv_phi_period = 1.0_dp/t%fo%phi_period
            call cubic_nodes(values, nodes)
            call finish_fo_tracer(t, nodes, pauli, collisions)
        end select
    end subroutine create_fo_tracer

    function marker_of_state(st, id) result(m)
        type(fo_state_t), intent(in) :: st
        integer(i8), intent(in) :: id
        type(fo_marker_t) :: m
        real(dp) :: period

        m%x = st%x
        m%v = st%v
        ! The scalar step rotates the position into the first field period.
        m%u = st%u
        period = field_period()
        m%u(3) = m%u(3) + period*floor(atan2(st%x(2), st%x(1))/period)
        m%dv = st%dv_last
        m%dt = st%dt
        m%qm = st%charge/(st%ro0*st%mass)
        m%mu = st%mu/st%mass
        m%vperp = CPP_MAX_VPERP*sqrt(2.0_dp)*st%pabs
        m%history = st%n_last
        m%id = id
    end function marker_of_state

    pure subroutine state_of_marker(m, st)
        type(fo_marker_t), intent(in) :: m
        type(fo_state_t), intent(inout) :: st

        st%x = m%x
        st%v = m%v
        st%mu = m%mu*st%mass
        st%pabs = m%vperp/(CPP_MAX_VPERP*sqrt(2.0_dp))
        st%u = m%u
        st%dv_last = m%dv
        st%n_last = int(m%history)
        ! The scalar step extrapolates from these. Equal ones give the last position.
        st%w_last = spread([m%u(1)*cos(m%u(2)), m%u(1)*sin(m%u(2)), m%u(3)], 2, 2)
    end subroutine state_of_marker
end module orbit_fo_tracer
