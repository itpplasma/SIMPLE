!> Traces particles on the lanes of the vector registers and on GPUs.
module vector_trace
    use simple, only: init_sympl, init_fo, orbit_timestep_gc_sympl, tracer_t
    use simple_mpi, only: mpi_rank, mpi_ranks, mpi_owned_count
    use field_can_mod, only: field_can_t, ref_to_integ
    use callback, only: output_orbits_macrostep
    use params, only: swcoll, ntestpart, dtaumin, v0, kpart, confpart_pass, &
                      confpart_trap, times_lost, integmode, relerr, zstart, &
                      trap_par, perp_inv, ntimstep, should_skip, particle_stream_id, &
                      n_microsteps_total, orbit_model, gc_rk4_general, gpu_mode, &
                      gpu_backend, max_weighted_loss, ORBIT_GC, ORBIT_CPP_BORIS, &
                      max_rk_recoveries
    use diag_counters, only: count_event, EVT_CPP_RESTART, EVT_LEFT_VECTOR_PATH
    use progress_monitor, only: progress_tick
    use orbit_tracer, only: gc_marker_t, marker_source_t
    use restart_mod, only: particle_done
    use orbit_symplectic_base, only: symplectic_integrator_t, RK4, &
                                     SYMPLECTIC_STEP_BOUNDARY, &
                                     symplectic_newton_warning_mode
!$  use omp_lib
    use run_collisions, only: collisions_of_radius, trace_steps
    use run_method, only: fixed_step_method, require_gpu_build, &
                          simd_tracing_applies, fo_simd_tracing_applies
    use step_recovery, only: recover_step, validate_rk_step_or_reference_boundary, &
                             validate_symplectic_endpoint
    use marker_state, only: general_marker, general_coordinates, take_marker, &
                            to_standard_z_coordinates, compute_pitch_angle_params
    use scalar_trace, only: weighted_losses, trace_orbit, confined_until

    implicit none

    private
    public :: trace_parallel, worker_t, last_started

    integer, parameter :: dp = kind(1.0d0)

    !> The markers on the lanes of one thread of trace_parallel_simd.
    type, extends(marker_source_t) :: worker_t
        type(tracer_t), allocatable :: orbit(:)
        integer, allocatable :: marker(:)
        !> Failed steps of the marker on a lane that the adaptive method took.
        integer, allocatable :: recoveries(:)
    contains
        procedure :: next => next_marker
        procedure :: step => double_step
        procedure :: finish => finish_marker
        procedure :: stopped => loss_limit_reached
    end type worker_t

    !> Last marker given to a lane.
    integer, save :: last_started = 0

contains

    subroutine trace_parallel(norb)
        use netcdf_orbit_output, only: init_orbit_netcdf, close_orbit_netcdf, &
                                       write_orbit_to_netcdf
#ifdef SIMPLE_ENABLE_DEBUG_OUTPUT
        use params, only: debug
#endif

        type(tracer_t), intent(inout) :: norb
        integer :: i
        logical :: traced
        real(dp), allocatable :: traj(:, :), times(:)
#ifdef SIMPLE_ENABLE_DEBUG_OUTPUT
        integer :: debug_thread
#endif

        if (output_orbits_macrostep) then
            call init_orbit_netcdf(ntestpart, ntimstep)
        end if

        trace_steps = n_microsteps_total
        if (simd_tracing_applies() .or. fo_simd_tracing_applies()) then
            call trace_parallel_simd(norb, traced)
            if (traced) return
        end if
        if (trim(gpu_mode) == 'production') error stop 'gpu_mode=production needs '// &
            'quintic splines for guiding centres, orbit_coord = ''boozer'' for full orbits, '// &
            "cpu_method='midpoint', no radial electric field and with collisions "// &
            "collision_scheme='adaptive' and profiles over the radius"

        !$omp parallel firstprivate(norb) private(traj, times, i)
        if (output_orbits_macrostep) allocate (traj(5, ntimstep), times(ntimstep))

        ! Independent markers have highly nonuniform trace costs. One-marker
        ! dynamic chunks keep unfinished work available to every thread instead
        ! of queueing it behind a pathological marker in a static block.
        !$omp do schedule(dynamic, 1)
        do i = mpi_rank + 1, ntestpart, mpi_ranks
            if (allocated(particle_done)) then
                if (particle_done(i)) then
                    call progress_tick
                    cycle
                end if
            end if

#ifdef SIMPLE_ENABLE_DEBUG_OUTPUT
            if (debug) then
                !$omp critical
                kpart = kpart + 1
                debug_thread = 0
!$              debug_thread = omp_get_thread_num()
                print *, kpart, ' / ', ntestpart, 'particle: ', i, 'thread: ', &
                    debug_thread
                !$omp end critical
            end if
#endif

            if (.not. output_orbits_macrostep) then
                call trace_orbit(norb, i)
            else
                call trace_orbit(norb, i, traj, times)
                !$omp critical
                call write_orbit_to_netcdf(i, traj, times)
                !$omp end critical
            end if

            call progress_tick
        end do
        !$omp end do
        !$omp end parallel

        if (output_orbits_macrostep) then
            call close_orbit_netcdf()
        end if
    end subroutine trace_parallel

    !> trace_parallel with the steps shared by the vector registers of the CPU and the
    !> GPU: the lanes of each thread take the next markers as others finish.
    !> traced is false if the splines do not allow it.
    subroutine trace_parallel_simd(norb, traced)
        use orbit_symplectic_base, only: sympl_rmax
        use orbit_tracer, only: orbit_tracer_t, create_gc_tracer, trace_on_lanes, lanes
        use orbit_fo_tracer, only: create_fo_tracer
        use run_record, only: tracing_path
        type(tracer_t), intent(in) :: norb
        logical, intent(out) :: traced
        type(orbit_tracer_t), target :: tracer
        type(worker_t) :: worker
        integer :: i

        if (orbit_model == ORBIT_GC) then
            call create_gc_tracer(tracer, sympl_rmax, fixed_step_method() == RK4, &
                                  collisions_of_radius, traced)
        else
            call create_fo_tracer(tracer, orbit_model == ORBIT_CPP_BORIS, &
                                  collisions_of_radius, traced)
        end if
        if (.not. traced) return
        last_started = mpi_rank + 1 - mpi_ranks
        allocate (confined_until(ntimstep, 2), source=0)
        if (trim(gpu_mode) == 'production') then
            tracing_path = gpu_backend
            call trace_on_devices(tracer, norb)
        else
            tracing_path = 'vector'
            print '(a,i0,a)', ' Tracing ', lanes, ' markers per thread at once'
            !$omp parallel private(worker)
            call allocate_worker(worker, norb, lanes)
            call trace_on_lanes(tracer, worker)
            !$omp end parallel
        end if
        do i = ntimstep - 1, 1, -1
            confined_until(i, :) = confined_until(i, :) + confined_until(i + 1, :)
        end do
        confpart_pass = confpart_pass + confined_until(:, 1)
        confpart_trap = confpart_trap + confined_until(:, 2)
        deallocate (confined_until)
    end subroutine trace_parallel_simd

    subroutine allocate_worker(worker, norb, slots)
        type(worker_t), intent(out) :: worker
        type(tracer_t), intent(in) :: norb
        integer, intent(in) :: slots

        allocate (worker%orbit(slots), source=norb)
        allocate (worker%marker(slots), worker%recoveries(slots))
        if (orbit_model == ORBIT_GC) then
            allocate (worker%gc(slots))
        else
            allocate (worker%fo(slots))
        end if
    end subroutine allocate_worker

    !> Trace on every device in use. The host threads are shared out among the devices, and
    !> each serves its part of the markers that its device holds at once.
    subroutine trace_on_devices(tracer, norb)
        use orbit_tracer, only: orbit_tracer_t
#ifdef SIMPLE_ENABLE_GPU
        use orbit_tracer, only: trace_on_device
        use run_record, only: devices_in_use
#endif
#ifdef SIMPLE_ENABLE_CUDA_NATIVE
        use cuda_devices, only: device_count, select_device
#endif
        type(orbit_tracer_t), target, intent(in) :: tracer
        type(tracer_t), intent(in) :: norb
#ifdef SIMPLE_ENABLE_GPU
        integer, parameter :: MAX_MARKERS = 65536
        type(worker_t), allocatable :: worker(:)
        integer :: dev, ndev, first, team, i, threads, slots, markers, ierr

        markers = mpi_owned_count(mpi_rank, ntestpart)
        ndev = 1
#ifdef SIMPLE_ENABLE_CUDA_NATIVE
        ndev = device_count(markers)
#endif
        threads = 1
!$      threads = max(1, omp_get_max_threads()/ndev)
!$      if (ndev > 1) call omp_set_max_active_levels(2)
        devices_in_use = ndev
        slots = (min((markers - 1)/ndev + 1, MAX_MARKERS) - 1)/threads + 1
        !$omp parallel num_threads(ndev) if(ndev > 1) default(shared) &
        !$omp&   private(worker, dev, first, team, i, ierr)
        first = 0
        team = 1
!$      first = omp_get_thread_num()
!$      team = omp_get_num_threads()
        ! OpenMP may grant fewer threads than devices, so threads share them.
        do dev = first, ndev - 1, team
            allocate (worker(threads))
            do i = 1, threads
                call allocate_worker(worker(i), norb, slots)
            end do
#ifdef SIMPLE_ENABLE_CUDA_NATIVE
            call select_device(dev, ndev)
#endif
            call trace_on_device(tracer, worker, slots, ierr)
            if (ierr /= 0) then
                print *, 'GPU error ', ierr
                error stop 'gpu_mode=production: the trace on the device failed'
            end if
            deallocate (worker)
        end do
        !$omp end parallel
#else
        call require_gpu_build
#endif
    end subroutine trace_on_devices

    !> Start the next marker of this rank on a lane and return the number of its steps, or
    !> 0 if none is left.
    integer(8) function next_marker(self, lane) result(nsteps)
        use orbit_fo_tracer, only: marker_of_state
        class(worker_t), intent(inout) :: self
        integer, intent(in) :: lane
        real(dp) :: z(5)
        logical :: passing
        integer :: i

        nsteps = n_microsteps_total
        associate (orbit => self%orbit(lane))
            do
                !$omp atomic capture
                last_started = last_started + mpi_ranks
                i = last_started
                !$omp end atomic
                if (i > ntestpart) then
                    nsteps = 0
                    return
                end if
                if (allocated(particle_done)) then
                    if (particle_done(i)) then
                        call progress_tick
                        cycle
                    end if
                end if
                call ref_to_integ(zstart(1:3, i), z(1:3))
                z(4:5) = zstart(4:5, i)
                if (orbit_model == ORBIT_GC) then
                    if (.not. gc_rk4_general) call init_sympl(orbit%si, orbit%f, z, &
                                                    dtaumin, dtaumin, relerr, integmode)
                else
                    call init_fo(orbit%fo, z, dtaumin)
                end if
                call compute_pitch_angle_params(z, passing, trap_par(i), perp_inv(i))
                if (nsteps > 0 .and. .not. (passing .and. should_skip(i)) .and. &
                    .not. self%stopped()) exit
                call trace_orbit(orbit, i)
                call progress_tick
            end do
            self%marker(lane) = i
            self%recoveries(lane) = 0
            if (orbit_model == ORBIT_GC .and. gc_rk4_general) then
                self%gc(lane) = general_marker(z, int(particle_stream_id(i), 8))
            else if (orbit_model == ORBIT_GC) then
                self%gc(lane) = gc_marker_t(z=orbit%si%z, pth=orbit%f%pth, &
                                            mu=orbit%f%mu, ro0=orbit%f%ro0, &
                                       dt=orbit%si%dt, id=int(particle_stream_id(i), 8))
            else
                self%fo(lane) = marker_of_state(orbit%fo, int(particle_stream_id(i), 8))
            end if
        end associate
    end function next_marker

    !> One accepted step of the double-precision path, or false without a change of the
    !> marker if it reaches the boundary or the step fails.
    logical function double_step(self, lane) result(accepted)
        class(worker_t), intent(inout) :: self
        integer, intent(in) :: lane

        if (orbit_model == ORBIT_GC .and. gc_rk4_general) then
            accepted = double_step_general(self%orbit(lane)%fper, self%gc(lane))
        else if (orbit_model == ORBIT_GC) then
            accepted = double_step_gc(self%orbit(lane), self%gc(lane), &
                                      self%recoveries(lane))
        else
            accepted = double_step_fo(self%orbit(lane), self%fo(lane))
        end if
    end function double_step

    logical function double_step_fo(orbit, marker) result(accepted)
        use orbit_fo_boris, only: fo_state_t, FO_OK
        use orbit_fo_tracer, only: marker_of_state, state_of_marker
        use orbit_tracer, only: fo_marker_t
        use simple, only: push_full_orbit
        type(tracer_t), intent(in) :: orbit
        type(fo_marker_t), intent(inout) :: marker
        type(fo_state_t) :: fo
        real(dp) :: z(5)
        integer :: status
        logical :: restarted

        fo = orbit%fo
        call state_of_marker(marker, fo)
        call push_full_orbit(fo, z, status, restarted, report=.false.)
        accepted = status == FO_OK
        if (.not. accepted) return
        if (restarted) call count_event(EVT_CPP_RESTART)
        marker = marker_of_state(fo, marker%id)
    end function double_step_fo

    logical function double_step_general(field_period, marker) result(accepted)
        use orbit_rk4_general, only: orbit_timestep_gc
        real(dp), intent(in) :: field_period
        type(gc_marker_t), intent(inout) :: marker
        real(dp) :: z(5), z_start(5), z_end(5), fraction
        integer :: ierr
        logical :: reference_boundary

        z_start = general_coordinates(marker)
        z = z_start
        call orbit_timestep_gc(z, dtaumin, relerr, ierr)
        z_end = z
        call validate_rk_step_or_reference_boundary(z_start, z_end, field_period, &
                                      z_start(4), z, fraction, ierr, reference_boundary)
        accepted = ierr == 0
        if (accepted) marker = general_marker(z, marker%id)
    end function double_step_general

    logical function double_step_gc(orbit, marker, recoveries) result(accepted)
        use orbit_symplectic, only: advance_symplectic_with_retry
        type(tracer_t), intent(inout) :: orbit
        type(gc_marker_t), intent(inout) :: marker
        integer, intent(inout) :: recoveries
        type(symplectic_integrator_t) :: si_start
        type(field_can_t) :: f_start
        real(dp) :: z_start(5), z_end(5), z(5), fraction
        logical :: reference_boundary
        integer :: ierr

        call take_marker(orbit, marker)
        call to_standard_z_coordinates(orbit, z_start)
        if (swcoll) orbit%si%pabs = z_start(4)
        si_start = orbit%si
        f_start = orbit%f
        reference_boundary = .false.
  call advance_symplectic_with_retry(orbit%si, orbit%f, orbit_timestep_gc_sympl, ierr, &
                                           fraction)
        if (ierr == 0) then
            call to_standard_z_coordinates(orbit, z_end)
            z = z_end
            call validate_symplectic_endpoint(si_start, orbit, z_start, z_end, z, &
                                              fraction, ierr, reference_boundary)
        end if
        accepted = ierr == 0
        if (.not. (accepted .or. reference_boundary .or. &
                   ierr == SYMPLECTIC_STEP_BOUNDARY)) then
            ! Beyond the limit trace_orbit reports the marker as unresolved.
            if (.not. symplectic_newton_warning_mode .or. &
                recoveries >= max_rk_recoveries) return
            recoveries = recoveries + 1
            call recover_step(orbit, si_start, f_start, z, fraction, ierr, &
                              reference_boundary)
            accepted = ierr == 0
        end if
        if (.not. accepted) return
        marker%z = orbit%si%z
        marker%pth = orbit%f%pth
    end function double_step_gc

    !> True once the weighted losses end the trace of all markers.
    logical function loss_limit_reached(self) result(reached)
        class(worker_t), intent(in) :: self
        reached = weighted_losses() > max_weighted_loss
    end function loss_limit_reached

    !> Record a marker, whose last step, if it was rejected, trace_orbit repeats.
    subroutine finish_marker(self, lane, steps)
        use orbit_fo_tracer, only: state_of_marker
        class(worker_t), intent(inout) :: self
        integer, intent(in) :: lane
        integer(8), intent(in) :: steps

        if (orbit_model == ORBIT_GC) then
            call trace_orbit(self%orbit(lane), self%marker(lane), &
                             resume=self%gc(lane), resume_steps=steps)
        else
            call state_of_marker(self%fo(lane), self%orbit(lane)%fo)
            call trace_orbit(self%orbit(lane), self%marker(lane), resume_steps=steps)
        end if
        if (steps < n_microsteps_total .and. times_lost(self%marker(lane)) > &
           (real(steps, dp) + 1.5_dp)*dtaumin/v0) call count_event(EVT_LEFT_VECTOR_PATH)
        call progress_tick
    end subroutine finish_marker

end module vector_trace
