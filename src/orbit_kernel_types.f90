module orbit_kernel_types
    ! Fields, markers and states of the generated orbit steps, and the interfaces of the
    ! steps for a block of LANES markers. A condition is an integer with all bits set or
    ! none (see fortgen_program_emit).
    use, intrinsic :: iso_c_binding, only: c_ptr, c_null_ptr
    use, intrinsic :: iso_fortran_env, only: int32, sp => real32, dp => real64, &
                                                                             i8 => int64
    implicit none

    !> Two vector registers of AVX2 or NEON hold the double-precision values of 8 lanes.
    integer, parameter :: lanes = 8
    integer(int32), parameter :: LANE_ON = -1_int32, LANE_OFF = 0_int32

    include 'generated/orbit_shared_types.inc'
    include 'generated/orbit_gc_types.inc'
    include 'generated/orbit_rk4_types.inc'
    include 'generated/orbit_fo_types.inc'

    type(collisions_t), parameter :: NO_COLLISIONS = collisions_t( &
                rows=c_null_ptr, x_min=0.0_dp, inv_h_step=1.0_dp, lorentz_rate=0.0_dp, &
                substep_fraction=0.1_dp, thermal_stop=0.0_dp, seed=0_i8, num_points=0, &
                                     interval=0, mode=1)

    abstract interface
        subroutine collide_i(c, x, tau, id, index, take, p, par, change, change_par, &
                             fast, status)
            import :: collisions_t, sp, i8, int32, lanes
            type(collisions_t), intent(in) :: c
            real(sp), intent(in) :: x(lanes), tau(lanes)
            integer(i8), intent(in) :: id(lanes), index(lanes)
            integer(int32), intent(in) :: take(lanes)
            real(sp), intent(in) :: p(lanes), par(lanes)
            real(sp), intent(inout) :: change(lanes), change_par(lanes)
            integer(int32), intent(inout) :: fast(lanes), status(lanes)
        end subroutine collide_i

        subroutine collide_velocity_i(c, x, tau, id, index, take, v1, v2, v3, growth, &
                                      fast, status)
            import :: collisions_t, sp, dp, i8, int32, lanes
            type(collisions_t), intent(in) :: c
            real(sp), intent(in) :: x(lanes), tau(lanes)
            integer(i8), intent(in) :: id(lanes), index(lanes)
            integer(int32), intent(in) :: take(lanes)
            real(dp), intent(inout) :: v1(lanes), v2(lanes), v3(lanes)
            real(sp), intent(inout) :: growth(lanes)
            integer(int32), intent(inout) :: fast(lanes), status(lanes)
        end subroutine collide_velocity_i

        subroutine gc_start_i(f, m, take, s)
            import :: gc_field_t, gc_marker_t_lanes, gc_state_t_lanes, int32, lanes
            type(gc_field_t), intent(in) :: f
            type(gc_marker_t_lanes), intent(in) :: m
            integer(int32), intent(in) :: take(lanes)
            type(gc_state_t_lanes), intent(inout) :: s
        end subroutine gc_start_i

        subroutine gc_step_i(f, s, take, good)
            import :: gc_field_t, gc_state_t_lanes, int32, lanes
            type(gc_field_t), intent(in) :: f
            type(gc_state_t_lanes), intent(inout) :: s
            integer(int32), intent(in) :: take(lanes)
            integer(int32), intent(inout) :: good(lanes)
        end subroutine gc_step_i

        subroutine gc_kick_i(f, c, s, steps, index, take, good, status)
            import :: gc_field_t, collisions_t, gc_state_t_lanes, i8, int32, lanes
            type(gc_field_t), intent(in) :: f
            type(collisions_t), intent(in) :: c
            type(gc_state_t_lanes), intent(inout) :: s
            integer(int32), intent(in) :: steps(lanes)
            integer(i8), intent(in) :: index(lanes)
            integer(int32), intent(in) :: take(lanes)
            integer(int32), intent(inout) :: good(lanes), status(lanes)
        end subroutine gc_kick_i

        subroutine rk4_start_i(f, m, take, s)
            import :: gc_field_t, gc_marker_t_lanes, rk4_state_t_lanes, int32, lanes
            type(gc_field_t), intent(in) :: f
            type(gc_marker_t_lanes), intent(in) :: m
            integer(int32), intent(in) :: take(lanes)
            type(rk4_state_t_lanes), intent(inout) :: s
        end subroutine rk4_start_i

        subroutine rk4_step_i(f, s, take, good)
            import :: gc_field_t, rk4_state_t_lanes, int32, lanes
            type(gc_field_t), intent(in) :: f
            type(rk4_state_t_lanes), intent(inout) :: s
            integer(int32), intent(in) :: take(lanes)
            integer(int32), intent(inout) :: good(lanes)
        end subroutine rk4_step_i

        subroutine rk4_kick_i(f, c, s, steps, index, take, good, status)
            import :: gc_field_t, collisions_t, rk4_state_t_lanes, i8, int32, lanes
            type(gc_field_t), intent(in) :: f
            type(collisions_t), intent(in) :: c
            type(rk4_state_t_lanes), intent(inout) :: s
            integer(int32), intent(in) :: steps(lanes)
            integer(i8), intent(in) :: index(lanes)
            integer(int32), intent(in) :: take(lanes)
            integer(int32), intent(inout) :: good(lanes), status(lanes)
        end subroutine rk4_kick_i

        subroutine fo_start_i(m, take, s)
            import :: fo_marker_t_lanes, fo_state_t_lanes, int32, lanes
            type(fo_marker_t_lanes), intent(in) :: m
            integer(int32), intent(in) :: take(lanes)
            type(fo_state_t_lanes), intent(inout) :: s
        end subroutine fo_start_i

        subroutine fo_step_i(f, s, take, good)
            import :: fo_field_t, fo_state_t_lanes, int32, lanes
            type(fo_field_t), intent(in) :: f
            type(fo_state_t_lanes), intent(inout) :: s
            integer(int32), intent(in) :: take(lanes)
            integer(int32), intent(inout) :: good(lanes)
        end subroutine fo_step_i

        subroutine fo_kick_i(f, c, s, steps, index, take, good, status)
            import :: fo_field_t, collisions_t, fo_state_t_lanes, i8, int32, lanes
            type(fo_field_t), intent(in) :: f
            type(collisions_t), intent(in) :: c
            type(fo_state_t_lanes), intent(inout) :: s
            integer(int32), intent(in) :: steps(lanes)
            integer(i8), intent(in) :: index(lanes)
            integer(int32), intent(in) :: take(lanes)
            integer(int32), intent(inout) :: good(lanes), status(lanes)
        end subroutine fo_kick_i
    end interface

    !> The steps for one instruction set. The guiding centre has the midpoint step (gc) and
    !> the explicit step (rk4) for each kind of field, without the midpoint step in reference
    !> coordinates, the full orbit one for a full orbit and one for a Pauli particle.
    type :: kernels_t
        procedure(collide_i), pointer, nopass :: collide => null()
        procedure(collide_velocity_i), pointer, nopass :: collide_velocity => null()
        procedure(gc_start_i), pointer, nopass :: gc_start => null()
        procedure(gc_step_i), pointer, nopass :: gc_step => null()
        procedure(gc_kick_i), pointer, nopass :: gc_kick => null()
        procedure(rk4_start_i), pointer, nopass :: rk4_start => null()
        procedure(rk4_step_i), pointer, nopass :: rk4_step => null()
        procedure(rk4_kick_i), pointer, nopass :: rk4_kick => null()
        procedure(fo_start_i), pointer, nopass :: fo_start => null()
        procedure(fo_step_i), pointer, nopass :: fo_step => null()
        procedure(fo_kick_i), pointer, nopass :: fo_kick => null()
    end type kernels_t
end module orbit_kernel_types
