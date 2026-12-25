module orbit_fo_simd
    ! The vectorised Boris step (orbit_fo_simd.h) and the splines that it evaluates.
   use, intrinsic :: iso_c_binding, only: c_double, c_int, c_int64_t, c_ptr, c_funptr, &
                                                                       c_loc, c_null_ptr
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use batch_interpolate_types, only: BatchSplineData1D
    use orbit_fo_boris, only: fo_state_t, field_period, CPP_MAX_VPERP

    use orbit_simd, only: trace_callbacks_t, collision_table_t

    implicit none
    private

    public :: fo_marker_t
    public :: fo_simd_supported, create_fo_tracer, marker_of_state, state_of_marker
    public :: simple_fo_trace, simple_fo_destroy
#ifdef SIMPLE_ENABLE_CUDA_NATIVE
    public :: simple_fo_trace_cuda
#endif

    type, bind(c) :: fo_marker_t
        real(c_double) :: x(3), v(3), u(3), dv(3), dt, qm, mu, vperp
        integer(c_int64_t) :: history, id
    end type fo_marker_t

    type, bind(c) :: fo_field_t
        type(c_ptr) :: values, pitch
        integer(c_int) :: num_points(3), pitch_points
        real(c_double) :: x_min(3), h_step(3), pitch_x_min, pitch_h_step
        real(c_double) :: phi_period, direction
        integer(c_int) :: pauli
    end type fo_field_t

    interface
        type(c_ptr) function simple_fo_create(field, collisions) &
            bind(c, name='simple_fo_create')
            import :: c_ptr, fo_field_t, collision_table_t
            type(fo_field_t), intent(in) :: field
            type(collision_table_t), intent(in) :: collisions
        end function simple_fo_create

        subroutine simple_fo_destroy(tracer) bind(c, name='simple_fo_destroy')
            import :: c_ptr
            type(c_ptr), value :: tracer
        end subroutine simple_fo_destroy

        subroutine simple_fo_trace(tracer, callbacks, context) &
            bind(c, name='simple_fo_trace')
            import :: c_ptr, trace_callbacks_t
            type(c_ptr), value :: tracer, context
            type(trace_callbacks_t), intent(in) :: callbacks
        end subroutine simple_fo_trace
#ifdef SIMPLE_ENABLE_CUDA_NATIVE

        integer(c_int) function simple_fo_trace_cuda(tracer, callbacks, threads, &
                                                     lanes, contexts) &
            bind(c, name='simple_fo_trace_cuda')
            import :: c_int, c_ptr, trace_callbacks_t
            type(c_ptr), value :: tracer
            type(trace_callbacks_t), intent(in) :: callbacks
            integer(c_int), value :: threads, lanes
            type(c_ptr), intent(in) :: contexts(*)
        end function simple_fo_trace_cuda
#endif
    end interface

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

    !> The position and |B| are those of the scalar step on the grid of the chart.
    !> pitch, the direction dtheta/dphi of the field lines, must outlive the tracer.
    function create_fo_tracer(pitch, pauli, collisions) result(tracer)
        use interpolate, only: construct_batch_splines_1d
        use libneo_coordinates, only: chartmap_coordinate_system_t
        use orbit_fo_field, only: fo_eval_field
        use reference_coordinates, only: ref_coords
        type(BatchSplineData1D), target, intent(out) :: pitch
        logical, intent(in) :: pauli
        type(collision_table_t), intent(in) :: collisions
        type(c_ptr) :: tracer

        integer, parameter :: PITCH_POINTS = 257
        real(dp), parameter :: RHO_MIN = 1.0e-6_dp, RHO_MAX = 1.0_dp - 1.0e-9_dp
        type(fo_field_t) :: field
        real(dp), allocatable, target :: values(:, :, :, :)
        real(dp) :: slope(PITCH_POINTS, 1)
        real(dp) :: u(3), x(3), basis(3, 3), a(3), da(3, 3), bmod, dbmod(3), h(3), angle
        real(dp) :: jacobian
        integer :: i, j, k, n(3)

        tracer = c_null_ptr
        select type (cs => ref_coords)
        class is (chartmap_coordinate_system_t)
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
            field%x_min = cs%spl_cart%x_min
            field%h_step = cs%spl_cart%h_step
            do i = 1, PITCH_POINTS
                u = [real(i - 1, dp)/(PITCH_POINTS - 1), 0.0_dp, 0.0_dp]
                u(1) = min(max(u(1), RHO_MIN), RHO_MAX)
                call fo_eval_field(u, a, da, bmod, dbmod, h)
                ! B = curl A with A = (0, A_theta(rho), A_phi(rho)).
                slope(i, 1) = -da(3, 1)/da(2, 1)
            end do
            call construct_batch_splines_1d(0.0_dp, 1.0_dp, slope, 5, .false., pitch)
            u = [0.5_dp, 0.0_dp, 0.0_dp]
            call fo_eval_field(u, a, da, bmod, dbmod, h)
            call cs%covariant_basis(u, basis)
            h(1) = basis(2, 2)*basis(3, 3) - basis(3, 2)*basis(2, 3)
            h(2) = basis(3, 2)*basis(1, 3) - basis(1, 2)*basis(3, 3)
            h(3) = basis(1, 2)*basis(2, 3) - basis(2, 2)*basis(1, 3)
            jacobian = dot_product(basis(:, 1), h)
            field%direction = sign(1.0_dp, da(2, 1)*jacobian)
            field%phi_period = 8.0_dp*atan(1.0_dp)/cs%num_field_periods
        class default
            return
        end select
        field%values = c_loc(values)
        field%pitch = c_loc(pitch%coeff)
        field%num_points = n
        field%pitch_points = PITCH_POINTS
        field%pitch_x_min = pitch%x_min
        field%pitch_h_step = pitch%h_step
        field%pauli = merge(1, 0, pauli)
        tracer = simple_fo_create(field, collisions)
    end function create_fo_tracer

    function marker_of_state(st, id) result(m)
        type(fo_state_t), intent(in) :: st
        integer(c_int64_t), intent(in) :: id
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
end module orbit_fo_simd
