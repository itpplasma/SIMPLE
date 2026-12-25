module orbit_simd
    ! Interface of the vectorised midpoint tracer (orbit_simd.h).
   use, intrinsic :: iso_c_binding, only: c_double, c_int, c_int64_t, c_ptr, c_funptr, &
                                                                              c_null_ptr
    use spline_field, only: field_c_t

    implicit none
    private

    public :: simd_marker_t, trace_callbacks_t, collision_table_t
    public :: simple_collide, simple_collide_velocity
    public :: simple_simd_lanes, simple_simd_create, simple_simd_destroy, &
              simple_simd_trace
#ifdef SIMPLE_ENABLE_CUDA_NATIVE
    public :: simple_simd_trace_cuda
#endif

    !> A marker between two steps: z = (r, theta, phi, p_phi) with an extrapolated r,
    !> which p_theta = pth decides.
    type, bind(c) :: simd_marker_t
        real(c_double) :: z(4), pth, mu, ro0, dt
        integer(c_int64_t) :: id
    end type simd_marker_t

    type, bind(c) :: trace_callbacks_t
        type(c_funptr) :: next, step, done
    end type trace_callbacks_t

    !> simple_collision_table of orbit_simd.h. Without rows and with interval = 0 the
    !> markers do not collide.
    type, bind(c) :: collision_table_t
        type(c_ptr) :: rows = c_null_ptr
        integer(c_int) :: num_points = 0, interval = 0, mode = 1
        real(c_double) :: x_min = 0.0_c_double, inv_h_step = 1.0_c_double
        real(c_double) :: lorentz_rate = 0.0_c_double, substep_fraction = 0.1_c_double
        real(c_double) :: thermal_stop = 0.0_c_double
        integer(c_int64_t) :: seed = 0
    end type collision_table_t

    interface
        integer(c_int) function simple_collide(collisions, x, tau, id, index, p, par) &
            bind(c, name='simple_collide')
            import :: c_int, c_double, c_int64_t, collision_table_t
            type(collision_table_t), intent(in) :: collisions
            real(c_double), value :: x, tau
            integer(c_int64_t), value :: id, index
            real(c_double), intent(inout) :: p, par
        end function simple_collide

        integer(c_int) function simple_collide_velocity(collisions, x, tau, id, index, &
                                                        v) &
            bind(c, name='simple_collide_velocity')
            import :: c_int, c_double, c_int64_t, collision_table_t
            type(collision_table_t), intent(in) :: collisions
            real(c_double), value :: x, tau
            integer(c_int64_t), value :: id, index
            real(c_double), intent(inout) :: v(3)
        end function simple_collide_velocity

        integer(c_int) function simple_simd_lanes() bind(c, name='simple_simd_lanes')
            import :: c_int
        end function simple_simd_lanes

        type(c_ptr) function simple_simd_create(field, rmax, collisions) &
            bind(c, name='simple_simd_create')
            import :: c_ptr, c_double, field_c_t, collision_table_t
            type(field_c_t), intent(in) :: field
            real(c_double), value :: rmax
            type(collision_table_t), intent(in) :: collisions
        end function simple_simd_create

        subroutine simple_simd_destroy(tracer) bind(c, name='simple_simd_destroy')
            import :: c_ptr
            type(c_ptr), value :: tracer
        end subroutine simple_simd_destroy

        subroutine simple_simd_trace(tracer, callbacks, context) &
            bind(c, name='simple_simd_trace')
            import :: c_ptr, trace_callbacks_t
            type(c_ptr), value :: tracer, context
            type(trace_callbacks_t), intent(in) :: callbacks
        end subroutine simple_simd_trace
#ifdef SIMPLE_ENABLE_CUDA_NATIVE

        integer(c_int) function simple_simd_trace_cuda(tracer, callbacks, threads, &
                                                       lanes, contexts) &
            bind(c, name='simple_simd_trace_cuda')
            import :: c_int, c_ptr, trace_callbacks_t
            type(c_ptr), value :: tracer
            type(trace_callbacks_t), intent(in) :: callbacks
            integer(c_int), value :: threads, lanes
            type(c_ptr), intent(in) :: contexts(*)
        end function simple_simd_trace_cuda
#endif
    end interface
end module orbit_simd
