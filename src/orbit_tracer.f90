module orbit_tracer
    ! Trace many markers at once with the generated single-precision steps: on the vector
    ! lanes of the threads of the CPU, or on a GPU. The caller supplies the markers and the
    ! double-precision step that takes over where a step of the kernels fails.
    use, intrinsic :: iso_c_binding, only: c_ptr, c_int, c_size_t, c_loc, c_null_ptr, &
                                                               c_f_pointer, c_associated
    use orbit_kernel_types
    use orbit_kernels, only: best_kernels
    use spline_nodes, only: quintic_nodes
    implicit none
    private

    public :: orbit_tracer_t, marker_source_t
    public :: gc_marker_t, fo_marker_t, collisions_t
    public :: create_gc_tracer, finish_fo_tracer, in_single, rounded_table
    public :: trace_on_lanes, lanes
#ifdef SIMPLE_ENABLE_GPU
    public :: trace_on_device
#endif

    !> What the steps read. The pointers in the fields refer to the arrays below, so a
    !> tracer needs the target attribute.
    type :: orbit_tracer_t
        logical :: full_orbit = .false., pauli = .false.
        !> The explicit Runge-Kutta step of the guiding centre instead of the midpoint step.
        logical :: explicit = .false.
        !> As in spline_field.
        integer :: kind = 0
        type(gc_field_t) :: gc
        type(fo_field_t) :: fo
        type(collisions_t) :: collisions
        real(sp), allocatable :: nodes(:), weights(:)
        real(dp), allocatable :: profiles(:), aphi(:), bcov(:), pitch(:)
        type(kernels_t) :: kernels
    end type orbit_tracer_t

    !> The markers of one thread, of which gc or fo passes the one of a lane between the
    !> source and the tracer.
    type, abstract :: marker_source_t
        type(gc_marker_t), allocatable :: gc(:)
        type(fo_marker_t), allocatable :: fo(:)
    contains
        !> Set the next marker on a lane. Its number of steps, or 0 if none is left.
        procedure(next_i), deferred :: next
        !> One step of the marker in double precision. False, without a change of the
        !> marker, if its trace ends.
        procedure(step_i), deferred :: step
        !> Take the marker back after `steps` steps.
        procedure(finish_i), deferred :: finish
        !> True if the traces of all markers end now.
        procedure(stopped_i), deferred :: stopped
    end type marker_source_t

    abstract interface
        integer(i8) function next_i(self, lane)
            import :: marker_source_t, i8
            class(marker_source_t), intent(inout) :: self
            integer, intent(in) :: lane
        end function next_i

        logical function step_i(self, lane)
            import :: marker_source_t
            class(marker_source_t), intent(inout) :: self
            integer, intent(in) :: lane
        end function step_i

        subroutine finish_i(self, lane, steps)
            import :: marker_source_t, i8
            class(marker_source_t), intent(inout) :: self
            integer, intent(in) :: lane
            integer(i8), intent(in) :: steps
        end subroutine finish_i

        logical function stopped_i(self)
            import :: marker_source_t
            class(marker_source_t), intent(in) :: self
        end function stopped_i
    end interface

#ifdef SIMPLE_ENABLE_GPU
    !> The device of the build (orbit_device.h).
    interface
        type(c_ptr) function simple_device_open(method, kind, field, nodes, profiles, &
                                                collisions, markers, steps, ierr) &
            bind(c, name='simple_device_open')
            import :: c_ptr, c_int, c_size_t, collisions_t
            integer(c_int), value :: method, kind, markers
            type(c_ptr), value :: field
            integer(c_size_t), value :: nodes, profiles
            type(collisions_t), intent(in) :: collisions
            integer(c_int), intent(out) :: steps, ierr
        end function simple_device_open

        integer(c_int) function simple_device_run(device, n, markers, ranges) &
            bind(c, name='simple_device_run')
            import :: c_ptr, c_int, trace_range_t
            type(c_ptr), value :: device, markers
            integer(c_int), value :: n
            type(trace_range_t), intent(inout) :: ranges(*)
        end function simple_device_run

        subroutine simple_device_close(device) bind(c, name='simple_device_close')
            import :: c_ptr
            type(c_ptr), value :: device
        end subroutine simple_device_close
    end interface
 integer(c_int), parameter :: DEVICE_MIDPOINT = 0, DEVICE_FULL_ORBIT = 1, DEVICE_RK4 = 2
    !> Reasons for the end of a trace on the device (gen/orbit_shared_program.f90).
    integer(int32), parameter :: STEP_REJECTED = 1, TRACE_ENDED = 2
#endif

    !> The markers on the lanes of one thread. The one of the model in use is set.
    type :: block_t
        type(gc_state_t_lanes) :: gc
        type(rk4_state_t_lanes) :: rk4
        type(fo_state_t_lanes) :: fo
    end type block_t

    !> The kernels load whole registers from the end of a row of nodes.
    integer, parameter :: PADDING = 32

contains

    !> A tracer of guiding centres in the active field, up to the radius rmax, with the
    !> midpoint step or the explicit one. `exists` is false if the fourth derivatives of the
    !> splines jump.
    subroutine create_gc_tracer(t, rmax, explicit, collisions, exists)
        use spline_field, only: field_c_t, fill_field, GENERAL_BOOZER
        use explicit_tables, only: kernel_weights, stages
        type(orbit_tracer_t), target, intent(out) :: t
        real(dp), intent(in) :: rmax
        logical, intent(in) :: explicit
        type(collisions_t), intent(in) :: collisions
        logical, intent(out) :: exists
        real(dp), parameter :: TWOPI = 6.28318530717958_dp  ! as in libneo and util
        integer, parameter :: QUANTITIES(0:5) = [1, 3, 5, 5, 7, 2], &
                              POTENTIALS(0:5) = [0, 0, 2, 1, 3, 0]
        !> Largest change of the radius for which the step expands the field about the
        !> prediction. The error of the expansion always points along the prediction, so
        !> passing markers gain energy in proportion to REACH**2, at 1e-2 up to 1.4 % of the
        !> speed per second with 32 steps per turn.
        real(dp), parameter :: REACH = 1.0e-3_dp
        type(field_c_t) :: field
        real(dp), pointer, contiguous :: coeff(:, :, :, :, :, :, :)
        real(dp), pointer, contiguous :: table(:, :, :)
        real(dp), allocatable :: nodes(:, :, :, :), profile(:, :), three(:, :, :, :)
        integer :: n(3), nq, np, q, j1, j2, j3, at

        call fill_field(field)
        t%kind = field%kind
        exists = t%kind >= 0 .and. t%kind <= merge(5, 3, explicit)
        if (.not. exists) return
        t%explicit = explicit
        t%kernels = best_kernels(t%kind, .false.)
        t%collisions = collisions
        nq = QUANTITIES(t%kind)
        np = POTENTIALS(t%kind)
        n = field%field_num_points
        allocate (nodes(nq, 0:n(1) + 3, 0:n(2) + 3, 0:n(3) + 3))
        q = nq
        if (c_associated(field%label_coeff)) then
            q = nq - 1
            call c_f_pointer(field%label_coeff, coeff, [1, 6, 6, 6, n])
            call quintic_nodes(coeff, field%field_h_step, nq, nodes, exists)
            if (.not. exists) return
        end if
        if (t%kind == GENERAL_BOOZER) then
            allocate (three(3, 0:n(1) + 3, 0:n(2) + 3, 0:n(3) + 3))
            call c_f_pointer(field%field_coeff, coeff, [3, 6, 6, 6, n])
            call quintic_nodes(coeff, field%field_h_step, 1, three, exists)
            nodes(1, :, :, :) = three(1, :, :, :)
            nodes(2, :, :, :) = three(3, :, :, :)
            deallocate (three)
        else
            call c_f_pointer(field%field_coeff, coeff, [q, 6, 6, 6, n])
            call quintic_nodes(coeff, field%field_h_step, 1, nodes, exists)
        end if
        if (.not. exists) return

        ! The derivative of the mean radial profile of the potentials far exceeds that of
        ! the rest, so it stays in double precision.
        allocate (profile(nq, 0:n(1) + 3))
        profile = sum(sum(nodes, 4), 3)/real((n(2) + 4)*(n(3) + 4), dp)
        t%gc%mean = 0.0_sp
        do q = np + 1, nq
            t%gc%mean(q) = real(sum(profile(q, :))/(n(1) + 4), sp)
            profile(q, :) = real(t%gc%mean(q), dp)
        end do
        ! The weights of the kernels are 120 times those of the B-splines.
        profile = profile/120.0_dp
        do q = 1, np
            call round_profile(profile(q, :))
        end do
        t%profiles = reshape(transpose(profile(:np, :)), [np*(n(1) + 4)])
        allocate (t%nodes(size(nodes) + PADDING), source=0.0_sp)
        !$omp parallel do collapse(2) private(j1, at)
        do j3 = 0, n(3) + 3
            do j2 = 0, n(2) + 3
                do j1 = 0, n(1) + 3
                    at = nq*(j1 + (n(1) + 4)*(j2 + (n(2) + 4)*j3))
                    t%nodes(at + 1:at + nq) = real((nodes(:, j1, j2, j3)/120.0_dp - &
                                                    profile(:, j1))/120.0_dp**2, sp)
                end do
            end do
        end do
        !$omp end parallel do

        associate (f => t%gc)
            f%nodes = c_loc(t%nodes)
            f%profiles = c_null_ptr
            if (np > 0) f%profiles = c_loc(t%profiles)
            t%weights = kernel_weights()
            f%weights = c_loc(t%weights)
            f%stages = stages
            f%restores_energy = 1
            f%aphi = c_null_ptr
            f%bcov = c_null_ptr
            f%aphi_grid = [0.0_dp, 1.0_dp]
            f%bcov_grid = f%aphi_grid
            f%aphi_points = 0
            f%bcov_points = 0
            if (c_associated(field%aphi_coeff)) then
                f%aphi_grid = [field%aphi_x_min, in_single(1/field%aphi_h_step)]
                f%aphi_points = field%aphi_num_points
                call c_f_pointer(field%aphi_coeff, table, [1, 6, f%aphi_points])
                t%aphi = rounded_table(table, field%aphi_h_step)
                f%aphi = c_loc(t%aphi)
            end if
            if (c_associated(field%bcov_coeff)) then
                f%bcov_grid = [field%bcov_x_min, in_single(1/field%bcov_h_step)]
                f%bcov_points = field%bcov_num_points
                call c_f_pointer(field%bcov_coeff, table, [2, 6, f%bcov_points])
                t%bcov = rounded_table(table, field%bcov_h_step)
                f%bcov = c_loc(t%bcov)
            end if
            f%num_points = n
            f%node_count = n(:2) + 4
            f%x_min = field%field_x_min
            f%inv_h_step = field%field_inv_h_step
            f%inv_h_step(1) = in_single(f%inv_h_step(1))
            f%torflux = in_single(field%torflux)
            f%potential_slope = in_single(field%potential_slope)
            f%phi_period = TWOPI/field%nper
            f%inv_phi_period = 1.0_dp/f%phi_period
            f%rmax = rmax
            f%reach = REACH
            ! Below r_double a step is taken in double precision, which continues it across
            ! the axis. momentum is the flux that scales p_phi in the convergence test.
            select case (t%kind)
            case (3)
                f%r_double = 1.0e-1_dp  ! the radius is rho
                f%momentum = abs(f%potential_slope)
            case (2)
                f%r_double = 1.0e-1_dp  ! the radius is rho
                f%momentum = maxval(abs(t%profiles(:n(1) + 4)))
            case (4, GENERAL_BOOZER)
                f%r_double = 0.0_dp  ! the explicit step reads neither
                f%momentum = 0.0_dp
            case default
                f%r_double = 1.0e-2_dp
                f%momentum = abs(f%torflux)
            end select
        end associate
    end subroutine create_gc_tracer

    !> The steps take the slopes of the potentials in single precision and the potentials in
    !> double precision. Both must belong to the same function, see gc_marker_t, so the
    !> numbers that enter both are rounded for both.
    pure real(dp) function in_single(x)
        real(dp), intent(in) :: x

        in_single = real(real(x, sp), dp)
    end function in_single

    !> The coefficients (quantity, power, cell) of profiles over the position within a cell
    !> of size one instead of h, rounded, with the constants that make them continuous.
    pure function rounded_table(coeff, h) result(table)
        real(dp), intent(in) :: coeff(:, 0:, :), h
        real(dp), allocatable :: table(:)
        real(dp) :: c(size(coeff, 1), 0:5, size(coeff, 3))
        integer :: cell, i

        c(:, 0, 1) = coeff(:, 0, 1)
        do cell = 1, size(coeff, 3)
            if (cell > 1) c(:, 0, cell) = sum(c(:, :, cell - 1), 2)
            do i = 1, 5
                c(:, i, cell) = real(real(coeff(:, i, cell)*h**i, sp), dp)
            end do
        end do
        table = reshape(c, [size(c)])
    end function rounded_table

    !> Round the nodes of a profile so that their differences within a cell are exact in
    !> single precision.
    pure subroutine round_profile(nodes)
        real(dp), intent(inout) :: nodes(:)
        real(dp) :: unit

    unit = real(spacing(real(maxval(abs(nodes(6:) - nodes(:size(nodes) - 5))), sp)), dp)
        nodes = anint(nodes/unit)*unit
    end subroutine round_profile

    !> A marker in the units of the kernels, see gc_marker_t, and back.
    elemental function to_kernel(m) result(k)
        type(gc_marker_t), intent(in) :: m
        type(gc_marker_t) :: k

        k = m
        k%z(4) = m%z(4)*m%ro0
        k%pth = m%pth*m%ro0
        k%mu = m%mu*m%ro0**2
        k%dt = m%dt/m%ro0
    end function to_kernel

    elemental function from_kernel(k) result(m)
        type(gc_marker_t), intent(in) :: k
        type(gc_marker_t) :: m

        m = k
        m%z(4) = k%z(4)/k%ro0
        m%pth = k%pth/k%ro0
        m%mu = k%mu/k%ro0**2
        m%dt = k%dt*k%ro0
    end function from_kernel

    !> Complete a tracer of full orbits, whose field and pitch are set, with the nodes of
    !> the position and |B|.
    subroutine finish_fo_tracer(t, nodes, pauli, collisions)
        type(orbit_tracer_t), target, intent(inout) :: t
        real(dp), intent(in), contiguous :: nodes(:, :, :, :)
        logical, intent(in) :: pauli
        type(collisions_t), intent(in) :: collisions
        real(dp) :: mean(4)
        integer :: i, j, k, at

        t%full_orbit = .true.
        t%pauli = pauli
        t%kernels = best_kernels(0, pauli)
        t%collisions = collisions
        mean = sum(sum(sum(nodes, 4), 3), 2)/real(size(nodes)/4, dp)
        allocate (t%nodes(size(nodes) + PADDING), source=0.0_sp)
        !$omp parallel do collapse(2) private(i, at)
        do k = 1, size(nodes, 4)
            do j = 1, size(nodes, 3)
                do i = 1, size(nodes, 2)
                    at = 4*(i - 1 + size(nodes, 2)*(j - 1 + size(nodes, 3)*(k - 1)))
                    ! The weights of the kernels are 6 times those of the B-splines.
                 t%nodes(at + 1:at + 4) = real((nodes(:, i, j, k) - mean)/6.0_dp**3, sp)
                end do
            end do
        end do
        !$omp end parallel do
        t%fo%nodes = c_loc(t%nodes)
        t%fo%pitch = c_loc(t%pitch)
        t%fo%origin = mean(:3)
        t%fo%mean = real(mean(4), sp)
    end subroutine finish_fo_tracer

    !> Trace markers on the lanes of the calling thread until the source has none left.
    !> All lanes collide together: a new marker waits for the next collisions.
    subroutine trace_on_lanes(t, source)
        type(orbit_tracer_t), intent(in) :: t
        class(marker_source_t), intent(inout) :: source
        type(block_t) :: b
        !> Steps between two looks at source%stopped().
        integer(i8), parameter :: STOP_INTERVAL = 4096
        integer(i8), dimension(lanes) :: left, done, index
        integer(i8) :: phase, run, until, interval
        integer(int32), dimension(lanes) :: moving, good, due, steps, status
        logical, dimension(lanes) :: waiting, over
        logical :: stopped, ended
        integer :: l

        interval = t%collisions%interval
        waiting = .false.
        phase = 0
        call fill_idle(t, b)
        do l = 1, lanes
            call refill(l)
        end do
        do while (any(left > 0))
            if (phase == 0 .or. .not. any(left > 0 .and. .not. waiting)) then
                phase = 0
                waiting = .false.
            end if
            moving = merge(LANE_ON, LANE_OFF, left > 0 .and. .not. waiting)
            until = huge(until)
            if (interval > 0) until = interval - phase
            until = min(until, minval(left, mask=moving /= 0), STOP_INTERVAL)
            good = moving
            run = 0
            do while (run < until .and. all(good == moving))
                call step_block(t, b, moving, good)
                good = iand(good, moving)
                run = run + 1
            end do

            over = .false.
            do l = 1, lanes
                if (moving(l) == 0) cycle
                done(l) = done(l) + run
                left(l) = left(l) - run
                if (good(l) /= 0) cycle
                call store(t, b, l, source, l)
                over(l) = .not. source%step(l)
                if (over(l)) then
                    done(l) = done(l) - 1
                    left(l) = left(l) + 1
                else
                    call load(t, b, l, source, l)
                end if
            end do
            if (interval > 0) then
                phase = mod(phase + run, interval)
              due = merge(moving, LANE_OFF,.not. over .and. (phase == 0 .or. left == 0))
                if (any(due /= 0)) then
                    index = (done - 1)/interval
                    steps = int(done - index*interval, int32)
                    call kick_block(t, b, steps, index, due, good, status)
                    over = over .or. (due /= 0 .and. good == 0)
                end if
            end if
            stopped = source%stopped()
            do l = 1, lanes
                ended = moving(l) /= 0 .and. (over(l) .or. left(l) == 0)
                if (.not. (ended .or. (stopped .and. left(l) > 0))) cycle
                call store(t, b, l, source, l)
                call source%finish(l, done(l))
                call refill(l)
            end do
        end do

    contains

        subroutine refill(l)
            integer, intent(in) :: l

            done(l) = 0
            left(l) = source%next(l)
            if (left(l) <= 0) return
            waiting(l) = interval > 0
            call load(t, b, l, source, l)
        end subroutine refill

    end subroutine trace_on_lanes

    subroutine step_block(t, b, take, good)
        type(orbit_tracer_t), intent(in) :: t
        type(block_t), intent(inout) :: b
        integer(int32), intent(in) :: take(lanes)
        integer(int32), intent(inout) :: good(lanes)

        if (t%full_orbit) then
            call t%kernels%fo_step(t%fo, b%fo, take, good)
        else if (t%explicit) then
            call t%kernels%rk4_step(t%gc, b%rk4, take, good)
        else
            call t%kernels%gc_step(t%gc, b%gc, take, good)
        end if
    end subroutine step_block

    subroutine kick_block(t, b, steps, index, take, good, status)
        type(orbit_tracer_t), intent(in) :: t
        type(block_t), intent(inout) :: b
        integer(int32), intent(in) :: steps(lanes), take(lanes)
        integer(i8), intent(in) :: index(lanes)
        integer(int32), intent(inout) :: good(lanes), status(lanes)

        if (t%full_orbit) then
            call t%kernels%fo_kick(t%fo, t%collisions, b%fo, steps, index, take, good, &
                                   status)
        else if (t%explicit) then
          call t%kernels%rk4_kick(t%gc, t%collisions, b%rk4, steps, index, take, good, &
                                    status)
        else
            call t%kernels%gc_kick(t%gc, t%collisions, b%gc, steps, index, take, good, &
                                   status)
        end if
    end subroutine kick_block

    subroutine start_gc(t, b, gc, take)
        type(orbit_tracer_t), intent(in) :: t
        type(block_t), intent(inout) :: b
        type(gc_marker_t_lanes), intent(in) :: gc
        integer(int32), intent(in) :: take(lanes)

        if (t%explicit) then
            call t%kernels%rk4_start(t%gc, gc, take, b%rk4)
        else
            call t%kernels%gc_start(t%gc, gc, take, b%gc)
        end if
    end subroutine start_gc

    !> Lanes without a marker compute as well. Keep them at a point inside.
    subroutine fill_idle(t, b)
        type(orbit_tracer_t), intent(in) :: t
        type(block_t), intent(inout) :: b
        type(gc_marker_t_lanes) :: gc
        type(fo_marker_t_lanes) :: fo
        integer(int32) :: take(lanes)

        take = LANE_ON
        if (t%full_orbit) then
            fo%x = 1.0_dp
            fo%v = 0.0_dp
            fo%u = 0.5_dp
            fo%dv = 0.0_dp
            fo%dt = 0.0_dp
            fo%qm = 1.0_dp
            fo%mu = 0.0_dp
            fo%vperp = 1.0_dp
            fo%history = 0
            fo%id = 0
            call t%kernels%fo_start(fo, take, b%fo)
        else
            gc%z = 0.5_dp
            gc%pth = 0.0_dp
            gc%mu = 0.0_dp
            gc%ro0 = 1.0_dp
            gc%dt = 0.0_dp
            gc%id = 0
            call start_gc(t, b, gc, take)
        end if
    end subroutine fill_idle

    !> Put marker number `slot` of the source on a lane.
    subroutine load(t, b, lane, source, slot)
        type(orbit_tracer_t), intent(in) :: t
        type(block_t), intent(inout) :: b
        integer, intent(in) :: lane, slot
        class(marker_source_t), intent(in) :: source
        type(gc_marker_t_lanes) :: gc
        type(fo_marker_t_lanes) :: fo
        integer(int32) :: take(lanes)

        take = LANE_OFF
        take(lane) = LANE_ON
        if (t%full_orbit) then
            associate (m => source%fo(slot))
                fo%x = spread(m%x, 1, lanes)
                fo%v = spread(m%v, 1, lanes)
                fo%u = spread(m%u, 1, lanes)
                fo%dv = spread(m%dv, 1, lanes)
                fo%dt = m%dt
                fo%qm = m%qm
                fo%mu = m%mu
                fo%vperp = m%vperp
                fo%history = m%history
                fo%id = m%id
            end associate
            call t%kernels%fo_start(fo, take, b%fo)
        else
            associate (m => to_kernel(source%gc(slot)))
                gc%z = spread(m%z, 1, lanes)
                gc%pth = m%pth
                gc%mu = m%mu
                gc%ro0 = m%ro0
                gc%dt = m%dt
                gc%id = m%id
            end associate
            call start_gc(t, b, gc, take)
        end if
    end subroutine load

    !> Give the marker on a lane back to the source.
    subroutine store(t, b, lane, source, slot)
        type(orbit_tracer_t), intent(in) :: t
        type(block_t), intent(in) :: b
        integer, intent(in) :: lane, slot
        class(marker_source_t), intent(inout) :: source
        type(gc_marker_t) :: gc

        if (t%full_orbit) then
            associate (m => source%fo(slot), s => b%fo)
                m%x = s%x(lane, :)
                m%v = s%v(lane, :)
                m%u = s%u(lane, :)
                m%dv = s%dv(lane, :)
                m%mu = s%mu(lane)
                m%vperp = s%vperp(lane)
                m%history = min(m%history + int(s%history(lane), i8), 2_i8)
            end associate
        else if (t%explicit) then
            gc = to_kernel(source%gc(slot))
            gc%z = b%rk4%z(lane, :)
            gc%mu = b%rk4%mu(lane)
            source%gc(slot) = from_kernel(gc)
        else
            gc = to_kernel(source%gc(slot))
            gc%z = b%gc%z(lane, :)
            gc%pth = b%gc%pth(lane)
            gc%mu = b%gc%mu(lane)
            source%gc(slot) = from_kernel(gc)
        end if
    end subroutine store

#ifdef SIMPLE_ENABLE_GPU
    !> Trace markers on the GPU until the sources, one per thread with `slots` markers at
    !> once, have none left. ierr is the error code of the device.
    subroutine trace_on_device(t, sources, slots, ierr)
        type(orbit_tracer_t), target, intent(in) :: t
        class(marker_source_t), intent(inout) :: sources(:)
        integer, intent(in) :: slots
        integer, intent(out) :: ierr
        !> Steps on the CPU after the device gave a marker back. They double each time the
        !> marker comes back at once, as it does while it stays next to the axis.
        integer, parameter :: HOST_STEPS = 64
        type(gc_marker_t), allocatable, target :: gc(:)
        type(fo_marker_t), allocatable, target :: fo(:)
        type(trace_range_t), allocatable :: range(:)
        integer(i8), allocatable :: left(:, :), done(:, :)
        integer, allocatable :: host_steps_of(:, :)
        logical, allocatable :: fresh(:, :)
        type(c_ptr) :: device, field, markers
        integer(i8) :: interval
        integer(c_int) :: device_steps
        integer :: first(size(sources) + 1), i, l, n, threads
        logical :: stopped

        threads = size(sources)
        interval = t%collisions%interval
        allocate (left(slots, threads), done(slots, threads), fresh(slots, threads))
        allocate (host_steps_of(slots, threads))
        allocate (range(slots*threads))
        if (t%full_orbit) then
            allocate (gc(0), fo(slots*threads))
            field = c_loc(t%fo)
            markers = c_loc(fo)
        else
            allocate (gc(slots*threads), fo(0))
            field = c_loc(t%gc)
            markers = c_loc(gc)
        end if
        device = simple_device_open(device_method(t), &
                                    merge(merge(1, 0, t%pauli), t%kind, t%full_orbit), &
                                    field, size(t%nodes, kind=c_size_t), &
                                    profile_size(), t%collisions, size(range), &
                                    device_steps, ierr)
        !$omp parallel do num_threads(threads) schedule(static, 1) private(l)
        do i = 1, threads
            do l = 1, slots
                call refill(i, l)
            end do
        end do
        !$omp end parallel do
        do while (ierr == 0)
            first(1) = 0
            do i = 1, threads
                first(i + 1) = first(i) + count(left(:, i) > 0)
            end do
            n = first(threads + 1)
            if (n == 0) exit
            !$omp parallel do num_threads(threads) schedule(static, 1)
            do i = 1, threads
                call pack_markers(i, first(i))
            end do
            !$omp end parallel do
            ierr = simple_device_run(device, n, markers, range)
            if (ierr /= 0) exit
            stopped = sources(1)%stopped()
            !$omp parallel do num_threads(threads) schedule(static, 1)
            do i = 1, threads
                call unpack_markers(i, first(i) + 1, first(i + 1))
            end do
            !$omp end parallel do
        end do
        call simple_device_close(device)

    contains

        pure integer(c_size_t) function profile_size()
            profile_size = 0
            if (allocated(t%profiles)) profile_size = size(t%profiles, kind=c_size_t)
        end function profile_size

        subroutine refill(i, l)
            integer, intent(in) :: i, l

            done(l, i) = 0
            fresh(l, i) = .true.
            host_steps_of(l, i) = HOST_STEPS
            left(l, i) = sources(i)%next(l)
        end subroutine refill

        !> The markers of thread i that are still tracing, behind entry `at`.
        subroutine pack_markers(i, at)
            integer, intent(in) :: i, at
            integer :: k, l

            k = at
            do l = 1, slots
                if (left(l, i) <= 0) cycle
                k = k + 1
                if (t%full_orbit) then
                    fo(k) = sources(i)%fo(l)
                else
                    gc(k) = to_kernel(sources(i)%gc(l))
                end if
                range(k)%done = done(l, i)
                range(k)%total = done(l, i) + left(l, i)
                range(k)%slot = l - 1 + slots*(i - 1)
                range(k)%steps = int(min(left(l, i), int(device_steps, i8)), int32)
                range(k)%stopped = 0
                range(k)%fresh = merge(1, 0, fresh(l, i))
            end do
        end subroutine pack_markers

        subroutine unpack_markers(i, from, to)
            integer, intent(in) :: i, from, to
            integer :: back(to - from + 1), k, l, returned

            returned = 0
            do k = from, to
                l = range(k)%slot - slots*(i - 1) + 1
                if (t%full_orbit) then
                    sources(i)%fo(l) = fo(k)
                else
                    sources(i)%gc(l) = from_kernel(gc(k))
                end if
                done(l, i) = done(l, i) + range(k)%steps
                left(l, i) = left(l, i) - range(k)%steps
                fresh(l, i) = range(k)%stopped == STEP_REJECTED
                if (range(k)%stopped == TRACE_ENDED) left(l, i) = 0
                if (range(k)%steps >= HOST_STEPS) host_steps_of(l, i) = HOST_STEPS
                if (.not. fresh(l, i)) cycle
                returned = returned + 1
                back(returned) = l
            end do
            do k = 1, returned, lanes
                call take_over(i, back(k:min(k + lanes - 1, returned)))
            end do
            do k = from, to
                l = range(k)%slot - slots*(i - 1) + 1
                if (left(l, i) > 0 .and. .not. stopped) cycle
                call sources(i)%finish(l, done(l, i))
                call refill(i, l)
            end do
        end subroutine unpack_markers

        !> Continue the markers `back` of thread i on the lanes of the CPU.
        subroutine take_over(i, back)
            integer, intent(in) :: i, back(:)
            type(block_t) :: b
            integer(int32), dimension(lanes) :: moving, good, due, steps, status
            integer(i8) :: index(lanes)
            integer :: run(lanes), j, l

            call fill_idle(t, b)
            run = 0
            do j = 1, size(back)
                l = back(j)
                call load(t, b, j, sources(i), l)
                run(j) = int(min(left(l, i), int(host_steps_of(l, i), i8)))
                host_steps_of(l, i) = min(2*host_steps_of(l, i), int(device_steps))
            end do
            index = 0
            steps = 0
            do while (any(run > 0))
                moving = merge(LANE_ON, LANE_OFF, run > 0)
                good = moving
                call step_block(t, b, moving, good)
                due = LANE_OFF
                do j = 1, size(back)
                    if (moving(j) == 0) cycle
                    l = back(j)
                    if (good(j) == 0) then
                        call store(t, b, j, sources(i), l)
                        if (.not. sources(i)%step(l)) then
                            left(l, i) = 0
                            run(j) = 0
                            cycle
                        end if
                        call load(t, b, j, sources(i), l)
                    end if
                    done(l, i) = done(l, i) + 1
                    left(l, i) = left(l, i) - 1
                    run(j) = run(j) - 1
                    if (interval > 0) then
                        index(j) = (done(l, i) - 1)/interval
                        steps(j) = int(done(l, i) - index(j)*interval, int32)
                        if (steps(j) == interval .or. left(l, i) == 0) due(j) = LANE_ON
                    end if
                   if (run(j) == 0 .and. due(j) == 0) call store(t, b, j, sources(i), l)
                end do
                if (all(due == 0)) cycle
                call kick_block(t, b, steps, index, due, good, status)
                do j = 1, size(back)
                    if (due(j) == 0) cycle
                    l = back(j)
                    if (good(j) == 0) then
                        left(l, i) = 0
                        run(j) = 0
                    end if
                    if (run(j) == 0) call store(t, b, j, sources(i), l)
                end do
            end do
        end subroutine take_over

    end subroutine trace_on_device

    pure integer(c_int) function device_method(t)
        type(orbit_tracer_t), intent(in) :: t

        device_method = DEVICE_MIDPOINT
        if (t%explicit) device_method = DEVICE_RK4
        if (t%full_orbit) device_method = DEVICE_FULL_ORBIT
    end function device_method
#endif

end module orbit_tracer
