!> Traces one particle at a time through a run.
module scalar_trace
    use simple, only: init_sympl, init_fo, orbit_timestep_fo, &
                      orbit_timestep_gc_sympl, tracer_t, ORBIT_FO_LOSS, &
                      ORBIT_FO_NUMERICAL, full_orbit_position
    use field_can_mod, only: field_can_t, integ_to_ref, ref_to_integ
    use params, only: swcoll, ntestpart, dtaumin, v0, kpart, confpart_pass, &
                      confpart_trap, unresolved_orbits, times_lost, orbit_exit_code, &
                      boundary_event_radial_residual, boundary_event_time_width, &
                      integmode, relerr, trace_time, class_plot, zstart, zend, &
                      trap_par, perp_inv, ntimstep, should_skip, reset_seed, &
                      particle_stream_id, classification_enabled, isw_field_type, &
                      ntau_macro, kt_macro, orbit_model, gc_rk4_general, loss_tau, &
                      max_weighted_loss, ORBIT_GC, ORBIT_FULL_ORBIT, &
                      ORBIT_CPP_BORIS, ORBIT_EXIT_COMPLETED, ORBIT_EXIT_LCFS, &
                      ORBIT_EXIT_WALL, ORBIT_EXIT_SKIPPED, ORBIT_EXIT_STOPPED, &
                      ORBIT_EXIT_NUMERICAL_DOMAIN, ORBIT_EXIT_NUMERICAL_MAXITER, &
                      ORBIT_EXIT_NUMERICAL_LINEAR, ORBIT_EXIT_NUMERICAL_EVENT, &
                      ORBIT_EXIT_NUMERICAL_FULL_ORBIT, ORBIT_EXIT_THERMALIZED, &
                      max_rk_recoveries, ORBIT_EXIT_RECOVERY_STORM, &
                      orbit_warning_hold_count, orbit_first_warning_step, &
                      orbit_terminal_exit_code, orbit_terminal_time
    use nbi_torque, only: nbi_tally_enabled, nbi_tally_begin, nbi_tally_drift, &
                          nbi_tally_collision, nbi_tally_end
    use thermal_ntv, only: ntv_tally_enabled, ntv_tally_begin, ntv_tally_drift, &
                           ntv_tally_collision
    use diag_counters, only: count_event, EVT_WARNING_STEP_SKIP, EVT_RECOVERY_STORM
    use orbit_tracer, only: gc_marker_t
    use reference_coordinates, only: ref_coords
    use orbit_symplectic_base, only: symplectic_integrator_t, &
                                     SYMPLECTIC_STEP_BOUNDARY, &
                                     SYMPLECTIC_STEP_OUTSIDE_DOMAIN, &
                                     SYMPLECTIC_STEP_MAXITER, &
                                     SYMPLECTIC_STEP_LINEAR_SOLVE, &
                                     SYMPLECTIC_STEP_EVENT_NOT_CONVERGED, &
                                     SYMPLECTIC_STEP_BOUNDARY_LIMITED, &
                                     symplectic_newton_warning_mode
!$  use omp_lib
    use run_wall, only: query_wall_segment, wall_enabled, map_boundary_exit_code, &
                        chartmap_cart_scale_to_m
    use run_field, only: outside_meiss_domain
    use run_collisions, only: collisions_due, collide, collide_full_orbit, &
                              thermalized, COLLISIONS_FULL, collision_kind
    use step_recovery, only: recover_step, locate_linear_lcfs, &
                             locate_validated_lcfs, &
                             validate_rk_step_or_reference_boundary, &
                             validate_symplectic_endpoint, record_rk_boundary_event, &
                             hold_isolated_warning_failure
    use marker_state, only: general_coordinates, take_marker, &
                            to_standard_z_coordinates, carried_z_coordinates, &
                            carried_momentum, compute_pitch_angle_params, &
                            update_momentum, carried_field_valid

    implicit none

    private
    public :: weighted_losses, classify_parallel, classify_orbit_exit, trace_orbit, &
              record_spectre_warning_holds, finalize_spectre_warning_holds, &
              macrostep, weighted_loss, confined_until

    integer, parameter :: dp = kind(1.0d0)
    ! Macrostep return code of a marker stopped by thermal_stop_factor.
    integer, parameter :: THERMALIZED_EXIT = 78
    ! Macrostep return code of a marker stopped by the STL wall.
    integer, parameter :: WALL_HIT_EXIT = 77

    !> Sum of exp(-t/loss_tau) over the losses so far, divided by the number of markers.
    real(dp), save :: weighted_loss = 0.0_dp

    !> Passing and trapped markers whose steps on the lanes ended after each output time.
    integer, allocatable, save :: confined_until(:, :)

contains

    real(dp) function weighted_losses()
        !$omp atomic read
        weighted_losses = weighted_loss
    end function weighted_losses

    subroutine classify_parallel(norb)
        use classification, only: trace_orbit_with_classifiers, classification_result_t
        use params, only: class_passing, class_lost
#ifdef SIMPLE_ENABLE_DEBUG_OUTPUT
        use params, only: debug
#endif

        type(tracer_t), intent(inout) :: norb
        integer :: i
        type(classification_result_t) :: class_result
#ifdef SIMPLE_ENABLE_DEBUG_OUTPUT
        integer :: debug_thread
#endif

        !$omp parallel firstprivate(norb) private(class_result, i)
        ! Classification costs differ by orders of magnitude between markers.
        !$omp do schedule(dynamic, 1)
        do i = 1, ntestpart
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

            if (swcoll) call reset_seed(particle_stream_id(i))
            call trace_orbit_with_classifiers(norb, i, class_result)

            ! Store classification flags in params arrays
            class_passing(i) = class_result%passing
            class_lost(i) = class_result%lost
            ! iclass already populated by trace_orbit_with_classifiers
            ! Other results (zend, times_lost, trap_par, perp_inv) also already stored
        end do
        !$omp end do
        !$omp end parallel
    end subroutine classify_parallel

    pure integer function classify_orbit_exit(ierr_orbit, model, mode, &
                                              boundary_exit_code)
        integer, intent(in) :: ierr_orbit, model, mode
        integer, intent(in) :: boundary_exit_code

        if (ierr_orbit == 0) then
            classify_orbit_exit = ORBIT_EXIT_COMPLETED
        else if (ierr_orbit == THERMALIZED_EXIT) then
            classify_orbit_exit = ORBIT_EXIT_THERMALIZED
        else if (ierr_orbit == WALL_HIT_EXIT) then
            classify_orbit_exit = ORBIT_EXIT_WALL
        else if (model == ORBIT_FULL_ORBIT .or. model == ORBIT_CPP_BORIS) then
            if (ierr_orbit == ORBIT_FO_LOSS) then
                classify_orbit_exit = boundary_exit_code
            else
                classify_orbit_exit = ORBIT_EXIT_NUMERICAL_FULL_ORBIT
            end if
        else if (mode <= 0) then
            if (ierr_orbit == 1) then
                classify_orbit_exit = boundary_exit_code
            else
                classify_orbit_exit = ORBIT_EXIT_NUMERICAL_EVENT
            end if
        else
            select case (ierr_orbit)
            case (SYMPLECTIC_STEP_BOUNDARY)
                classify_orbit_exit = boundary_exit_code
            case (SYMPLECTIC_STEP_OUTSIDE_DOMAIN)
                classify_orbit_exit = ORBIT_EXIT_NUMERICAL_DOMAIN
            case (SYMPLECTIC_STEP_MAXITER)
                classify_orbit_exit = ORBIT_EXIT_NUMERICAL_MAXITER
            case (SYMPLECTIC_STEP_LINEAR_SOLVE)
                classify_orbit_exit = ORBIT_EXIT_NUMERICAL_LINEAR
            case (SYMPLECTIC_STEP_EVENT_NOT_CONVERGED)
                classify_orbit_exit = ORBIT_EXIT_NUMERICAL_EVENT
            case (SYMPLECTIC_STEP_BOUNDARY_LIMITED)
                classify_orbit_exit = ORBIT_EXIT_NUMERICAL_EVENT
            case default
                classify_orbit_exit = ORBIT_EXIT_NUMERICAL_EVENT
            end select
        end if
    end function classify_orbit_exit

    !> Trace marker ipart. resume is its state after resume_steps accepted steps, whose
    !> trajectory is not known. The trajectory is not needed then and may be left out.
    subroutine trace_orbit(anorb, ipart, orbit_traj, orbit_times, resume, resume_steps)
        use classification, only: trace_orbit_with_classifiers, &
                                  classification_result_t, &
                                  write_classification_results
        use magfie_sub, only: SPECTRE
        use orbit_symplectic_base, only: symplectic_spectre_newton_warning_factor
        use finite_check, only: quiet_nan

        type(tracer_t), intent(inout) :: anorb
        integer, intent(in) :: ipart
        real(dp), intent(out), optional :: orbit_traj(:, :) ! (5, ntimstep)
        real(dp), intent(out), optional :: orbit_times(:) ! (ntimstep)
        type(gc_marker_t), intent(in), optional :: resume
        integer(8), intent(in), optional :: resume_steps

        real(dp), dimension(5) :: z
        real(dp) :: u_ref_prev(3), x_prev(3), x_prev_m(3), exit_step
        integer :: it, ierr_orbit, it_final, it_f
        integer :: first_unresolved_it, hold_streak, recoveries
        integer(8) :: kt, kt_end
        logical :: passing, faulted, numerical_hold, physical_exit
        logical :: thermalized_exit, recovery_storm, stopped
        type(classification_result_t) :: class_result

        ierr_orbit = 0
        faulted = .false.
        physical_exit = .false.
        thermalized_exit = .false.
        recovery_storm = .false.
        stopped = .false.
        first_unresolved_it = 0
        hold_streak = 0
        recoveries = 0
        exit_step = -1d0
        if (present(orbit_traj)) then
            orbit_traj = quiet_nan()
            orbit_times = quiet_nan()
        end if

        if (swcoll) call reset_seed(particle_stream_id(ipart))

        if (classification_enabled()) then
            call trace_orbit_with_classifiers(anorb, ipart, class_result)
            if (class_plot) then
                call write_classification_results(ipart, class_result)
            end if
            return
        end if

        call ref_to_integ(zstart(1:3, ipart), z(1:3))
        z(4:5) = zstart(4:5, ipart)
        if (present(orbit_traj)) then
            orbit_traj(:, 1) = z
            orbit_times(1) = 0.0_dp
        end if
        zend(:, ipart) = 0d0

        if (wall_enabled) then
            u_ref_prev = zstart(1:3, ipart)
            call ref_coords%evaluate_cart(u_ref_prev, x_prev)
            x_prev_m = x_prev*chartmap_cart_scale_to_m
        end if

        if (orbit_model == ORBIT_FULL_ORBIT .or. orbit_model == ORBIT_CPP_BORIS) then
            if (wall_enabled) error stop &
                'orbit_model=ORBIT_FULL_ORBIT does not support wall loss yet'
            if (.not. present(resume_steps)) call init_fo(anorb%fo, z, dtaumin)
        else if (integmode > 0) then
            call init_sympl(anorb%si, anorb%f, z, dtaumin, dtaumin, relerr, integmode)
            if (isw_field_type == SPECTRE) &
                anorb%si%warning_factor = symplectic_spectre_newton_warning_factor
        end if

        call compute_pitch_angle_params(z, passing, trap_par(ipart), perp_inv(ipart))

        if (isw_field_type == SPECTRE) then
            if (integmode > 0) then
                call trace_orbit_spectre_sympl(anorb, ipart, z, passing, &
                                               orbit_traj, orbit_times)
                call finalize_spectre_warning_holds(ipart)
            else
                call trace_orbit_spectre(ipart, z, passing, orbit_traj, orbit_times)
            end if
            return
        end if

        if (passing .and. should_skip(ipart) .and. isw_field_type /= SPECTRE) then
            zend(:, ipart) = zstart(:, ipart)
            times_lost(ipart) = -1.d0
            orbit_exit_code(ipart) = ORBIT_EXIT_SKIPPED
            do it = 1, ntimstep
                !$omp atomic update
                confpart_pass(it) = confpart_pass(it) + 1.d0
            end do
            return
        end if

        kt = 0
        kt_end = 0
        it_final = 0
        if (present(resume_steps)) kt = resume_steps
        if (present(resume_steps) .and. orbit_model /= ORBIT_GC) then
            ! The step that follows decides about a particle that has reached the edge.
            call full_orbit_position(anorb%fo, z, ierr_orbit)
            ierr_orbit = 0
        else if (present(resume) .and. gc_rk4_general) then
            z = general_coordinates(resume)
        else if (present(resume)) then
            call take_marker(anorb, resume)
            call to_standard_z_coordinates(anorb, z)
            if (swcoll) anorb%si%pabs = z(4)
        end if
        if (nbi_tally_enabled) call nbi_tally_begin(ipart, z)
        if (ntv_tally_enabled) call ntv_tally_begin(ipart, z)
        if (present(resume_steps)) then
            it_final = count(kt_macro <= kt)
            kt_end = kt_macro(it_final)
            !$omp atomic update
            confined_until(it_final, merge(1, 2, passing)) = &
                confined_until(it_final, merge(1, 2, passing)) + 1
        end if
        do it = it_final + 1, ntimstep
            if (it >= 2) kt_end = kt_end + ntau_macro(it)
            if (kt < kt_end) then
                stopped = weighted_losses() > max_weighted_loss
                if (stopped) then
                    first_unresolved_it = it
                    exit
                end if
                if (wall_enabled) then
                    ! Use microstep-level wall checking for STL walls
                    call macrostep(anorb, z, kt, ierr_orbit, int(kt_end - kt), &
                                   exit_step, hold_streak=hold_streak, &
                                   numerical_hold_any=numerical_hold, &
                                   recoveries=recoveries, ipart=ipart, &
                                   x_prev_m=x_prev_m)
                else
                    call macrostep(anorb, z, kt, ierr_orbit, int(kt_end - kt), &
                                   exit_step, hold_streak=hold_streak, &
                                   numerical_hold_any=numerical_hold, &
                                   recoveries=recoveries, ipart=ipart)
                end if
                if (recoveries > max_rk_recoveries .and. &
                    .not. recovery_storm) then
                    recovery_storm = .true.
                    call count_event(EVT_RECOVERY_STORM)
                    if (first_unresolved_it == 0) first_unresolved_it = it
                end if
            end if

            if (ierr_orbit .ne. 0) then
                orbit_exit_code(ipart) = classify_orbit_exit( &
                             ierr_orbit, orbit_model, integmode, map_boundary_exit_code)
                it_final = it
                thermalized_exit = orbit_exit_code(ipart) == ORBIT_EXIT_THERMALIZED
                if (thermalized_exit) then
                    ! Joined the thermal population: confined from here on.
                    do it_f = it, ntimstep
                        call increase_confined_count(it_f, passing)
                    end do
                end if
                physical_exit = orbit_exit_code(ipart) == ORBIT_EXIT_LCFS .or. &
                                orbit_exit_code(ipart) == ORBIT_EXIT_WALL
                if (physical_exit) then
                    if (present(orbit_traj)) then
                        orbit_traj(:, it) = z
                        orbit_times(it) = exit_step*dtaumin/v0
                    end if
                    if (orbit_exit_code(ipart) == ORBIT_EXIT_LCFS .and. &
                        orbit_model == ORBIT_GC .and. integmode > 0 .and. &
                        ierr_orbit == SYMPLECTIC_STEP_BOUNDARY) then
                        boundary_event_radial_residual(ipart) = &
                            anorb%si%last_event_radial_residual
                        boundary_event_time_width(ipart) = &
                            anorb%si%last_event_fraction_width*dtaumin/v0
                    end if
                else if (.not. thermalized_exit) then
                    if (first_unresolved_it == 0) first_unresolved_it = it
                    faulted = .true.
                end if
                exit
            end if

            ! Store trajectory data (after macrostep so time is correct)
            if (present(orbit_traj)) then
                orbit_traj(:, it) = z
                orbit_times(it) = kt*dtaumin/v0
            end if

            if (first_unresolved_it == 0) call increase_confined_count(it, passing)
            it_final = it
        end do

        if (first_unresolved_it > 0) then
            do it_f = first_unresolved_it, ntimstep
                !$omp atomic update
                unresolved_orbits(it_f) = unresolved_orbits(it_f) + 1
            end do
            physical_exit = .false.
            faulted = .true.
            if (orbit_exit_code(ipart) < ORBIT_EXIT_NUMERICAL_DOMAIN) &
                orbit_exit_code(ipart) = ORBIT_EXIT_NUMERICAL_EVENT
            if (recovery_storm) orbit_exit_code(ipart) = ORBIT_EXIT_RECOVERY_STORM
            if (stopped) orbit_exit_code(ipart) = ORBIT_EXIT_STOPPED
        end if

        if (nbi_tally_enabled) then
            ! An accepted boundary step exits before the regular drift tally.
            if (physical_exit .and. orbit_model == ORBIT_GC) &
                call nbi_tally_drift(ipart, z, (exit_step - real(kt, dp))*dtaumin/v0)
            call nbi_tally_end(ipart, thermalized_exit, physical_exit)
        end if
        !$omp critical
        call integ_to_ref(z(1:3), zend(1:3, ipart))
        zend(4:5, ipart) = z(4:5)
        if (physical_exit) then
            times_lost(ipart) = exit_step*dtaumin/v0
            !$omp atomic update
            weighted_loss = weighted_loss + &
                            exp(-times_lost(ipart)/loss_tau)/ntestpart
        else if (thermalized_exit) then
            times_lost(ipart) = trace_time
        else if (faulted) then
            times_lost(ipart) = quiet_nan()
        else
            times_lost(ipart) = kt*dtaumin/v0
        end if
        !$omp end critical
    end subroutine trace_orbit

    subroutine record_spectre_warning_holds(ipart, hold_count, it, first_unresolved_it)
        ! Each tracing worker owns one marker slot; global fractions remain atomic.
        integer, intent(in) :: ipart, hold_count, it
        integer, intent(inout) :: first_unresolved_it

        orbit_warning_hold_count(ipart) = hold_count
        if (hold_count == 0) return
        if (orbit_first_warning_step(ipart) == 0) orbit_first_warning_step(ipart) = it
        if (first_unresolved_it == 0) first_unresolved_it = it
    end subroutine record_spectre_warning_holds

    subroutine finalize_spectre_warning_holds(ipart)
        ! Preserve the terminal event, but do not accept unresolved history as a
        ! resolved trajectory, even if it later reaches a physical boundary.
        use finite_check, only: quiet_nan
        integer, intent(in) :: ipart

        orbit_terminal_exit_code(ipart) = orbit_exit_code(ipart)
        orbit_terminal_time(ipart) = times_lost(ipart)
        if (orbit_warning_hold_count(ipart) == 0) return
        orbit_exit_code(ipart) = ORBIT_EXIT_NUMERICAL_EVENT
        times_lost(ipart) = quiet_nan()
    end subroutine finalize_spectre_warning_holds

    subroutine trace_orbit_spectre_sympl(anorb, ipart, z, passing, orbit_traj, &
                                         orbit_times)
        !> Per-volume guiding centres switch to full orbit at interior sheets.
        use spectre_sympl_orbit, only: sympl_spectre_state_t, sympl_spectre_reset, &
                                       orbit_microstep_sympl_spectre, &
                                       SYMPL_SPECTRE_OK, SYMPL_SPECTRE_LOSS, &
                                       SYMPL_SPECTRE_STOP
        use field_can_spectre, only: spectre_mvol, set_spectre_volume_lock
        use params, only: crossing_level
        use finite_check, only: quiet_nan

        type(tracer_t), intent(inout) :: anorb
        integer, intent(in) :: ipart
        real(dp), intent(inout) :: z(5)
        logical, intent(in) :: passing
        real(dp), intent(out) :: orbit_traj(:, :)
        real(dp), intent(out) :: orbit_times(:)

        type(sympl_spectre_state_t) :: state
        integer :: it, it_f, ktau, ierr_orbit, it_final
        integer :: first_unresolved_it
        integer(8) :: kt
        real(dp) :: t_stop, t_frac

        call sympl_spectre_reset(state, anorb%si, spectre_mvol, integmode, &
                                 crossing_level)
        orbit_warning_hold_count(ipart) = 0
        orbit_first_warning_step(ipart) = 0

        kt = 0
        it_final = 0
        ierr_orbit = SYMPL_SPECTRE_OK
        t_frac = 1.0d0
        first_unresolved_it = 0

        do it = 1, ntimstep
            if (it >= 2) then
                do ktau = 1, ntau_macro(it)
                    call orbit_microstep_sympl_spectre(state, anorb%si, anorb%f, &
                                                       ierr_orbit, t_frac)
                    if (ierr_orbit /= SYMPL_SPECTRE_OK) exit
                    kt = kt + 1
                end do
            end if

            call record_spectre_warning_holds(ipart, state%warning_hold_count, &
                                              it, first_unresolved_it)
            if (ierr_orbit /= SYMPL_SPECTRE_OK) then
                it_final = it
                select case (ierr_orbit)
                case (SYMPL_SPECTRE_LOSS)
                    orbit_exit_code(ipart) = ORBIT_EXIT_LCFS
                case (SYMPL_SPECTRE_STOP)
                    orbit_exit_code(ipart) = ORBIT_EXIT_NUMERICAL_FULL_ORBIT
                case default
                    orbit_exit_code(ipart) = ORBIT_EXIT_NUMERICAL_EVENT
                end select
                if (ierr_orbit /= SYMPL_SPECTRE_LOSS .and. &
                    first_unresolved_it == 0) first_unresolved_it = it
                exit
            end if

            if (state%fo%active .and. state%fo%has_y) then
                z = state%fo%last_y
            else
                call to_standard_z_coordinates(anorb, z)
            end if
            orbit_traj(:, it) = z
            orbit_times(it) = kt*dtaumin/v0
            if (first_unresolved_it == 0) call increase_confined_count(it, passing)
            it_final = it
        end do

        if (first_unresolved_it > 0) then
            do it_f = first_unresolved_it, ntimstep
                !$omp atomic update
                unresolved_orbits(it_f) = unresolved_orbits(it_f) + 1
            end do
        end if

        if (it_final < ntimstep) then
            do it = it_final + 1, ntimstep
                orbit_traj(:, it) = quiet_nan()
                orbit_times(it) = quiet_nan()
            end do
        end if

        if (ierr_orbit == SYMPL_SPECTRE_OK) then
            t_stop = real(kt, dp)*dtaumin/v0
            orbit_exit_code(ipart) = ORBIT_EXIT_COMPLETED
        else if (ierr_orbit /= SYMPL_SPECTRE_LOSS) then
            t_stop = quiet_nan()
        else
            t_stop = (real(kt, dp) + t_frac)*dtaumin/v0
        end if

        if (state%fo%active .and. state%fo%has_y) then
            z = state%fo%last_y
        else
            call to_standard_z_coordinates(anorb, z)
        end if
        ! The next marker on this thread starts with an unlocked field dispatch.
        call set_spectre_volume_lock(0)
        carried_field_valid = .false.

        !$omp critical
        call integ_to_ref(z(1:3), zend(1:3, ipart))
        zend(4:5, ipart) = z(4:5)
        times_lost(ipart) = t_stop
        !$omp end critical
    end subroutine trace_orbit_spectre_sympl

    subroutine trace_orbit_spectre(ipart, z, passing, orbit_traj, orbit_times)
        !> Single-volume RK45 guiding-center trace for SPECTRE.
        use spectre_orbit, only: orbit_timestep_spectre, SPECTRE_OK, &
                                 SPECTRE_BOUNDARY, SPECTRE_FAULT
        use finite_check, only: quiet_nan

        integer, intent(in) :: ipart
        real(dp), intent(inout) :: z(5)
        logical, intent(in) :: passing
        real(dp), intent(out) :: orbit_traj(:, :)
        real(dp), intent(out) :: orbit_times(:)

        integer :: it, it_f, ktau, ierr_orbit, it_final
        integer(8) :: kt
        real(dp) :: t_stop, t_frac

        kt = 0
        it_final = 0
        ierr_orbit = SPECTRE_OK
        do it = 1, ntimstep
            if (it >= 2) then
                do ktau = 1, ntau_macro(it)
                    call orbit_timestep_spectre(z, dtaumin, relerr, ierr_orbit, t_frac)
                    if (ierr_orbit == SPECTRE_FAULT .and. &
                        symplectic_newton_warning_mode) then
                        ! orbit_timestep_spectre rolls back to the last accepted
                        ! position. Consume this held interval and retry the same
                        ! marker on the next microstep; warning mode never turns an
                        ! isolated RK failure into a terminal marker.
                        call count_event(EVT_WARNING_STEP_SKIP)
                        ierr_orbit = SPECTRE_OK
                        kt = kt + 1
                        cycle
                    end if
                    if (ierr_orbit /= SPECTRE_OK) exit
                    kt = kt + 1
                end do
            end if

            if (ierr_orbit /= SPECTRE_OK) then
                it_final = it
                if (ierr_orbit == SPECTRE_BOUNDARY) then
                    orbit_exit_code(ipart) = ORBIT_EXIT_LCFS
                else
                    orbit_exit_code(ipart) = ORBIT_EXIT_NUMERICAL_EVENT
                    do it_f = it, ntimstep
                        !$omp atomic update
                        unresolved_orbits(it_f) = unresolved_orbits(it_f) + 1
                    end do
                end if
                exit
            end if

            orbit_traj(:, it) = z
            orbit_times(it) = kt*dtaumin/v0
            call increase_confined_count(it, passing)
            it_final = it
        end do

        if (it_final < ntimstep) then
            do it = it_final + 1, ntimstep
                orbit_traj(:, it) = quiet_nan()
                orbit_times(it) = quiet_nan()
            end do
        end if

        if (ierr_orbit == SPECTRE_BOUNDARY) then
            t_stop = (real(kt, dp) + t_frac)*dtaumin/v0
        else if (ierr_orbit /= SPECTRE_OK) then
            t_stop = quiet_nan()
        else
            t_stop = real(kt, dp)*dtaumin/v0
            orbit_exit_code(ipart) = ORBIT_EXIT_COMPLETED
        end if

        !$omp critical
        call integ_to_ref(z(1:3), zend(1:3, ipart))
        zend(4:5, ipart) = z(4:5)
        times_lost(ipart) = t_stop
        !$omp end critical
    end subroutine trace_orbit_spectre

    subroutine macrostep(anorb, z, kt, ierr_orbit, ntau_local, exit_step, &
                         hold_streak, numerical_hold_any, recoveries, ipart, x_prev_m)
        use orbit_rk4_general, only: orbit_timestep_gc
        use profile_radius, only: profile_s
        use orbit_fo_boris, only: fo_state_t
        use orbit_symplectic, only: advance_symplectic_with_retry

        type(tracer_t), intent(inout) :: anorb
        real(dp), intent(inout) :: z(5)
        integer(8), intent(inout) :: kt
        integer, intent(out) :: ierr_orbit
        integer, intent(in) :: ntau_local
        real(dp), intent(out), optional :: exit_step
        integer, intent(inout), optional :: hold_streak
        logical, intent(out), optional :: numerical_hold_any
        !> Failed steps of the marker that the adaptive Runge-Kutta method took.
        integer, intent(inout), optional :: recoveries
        ! Marker index and last accepted Cartesian position (m) enable STL
        ! wall queries; both are present exactly when a wall is loaded.
        integer, intent(in), optional :: ipart
        real(dp), intent(inout), optional :: x_prev_m(3)

        integer :: hold_streak_local, ktau, symplectic_status
        integer :: ierr_coll, collision_hold_start
        real(dp) :: z_step_start(5), z_step_end(5), loss_fraction
        real(dp) :: s_collision
        real(dp) :: z_nbi_drift(5)
        real(dp) :: u_ref_prev(3), u_ref_cur(3), x_cur_m(3)
        real(dp) :: segment_duration, wall_exit_step
        logical :: kick, hit, wall_query, numerical_hold, numerical_hold_any_local
        logical :: reference_boundary, tally_nbi_step
        type(symplectic_integrator_t) :: si_step_start
        type(field_can_t) :: f_step_start
        type(symplectic_integrator_t) :: collision_si_start
        type(field_can_t) :: collision_field_start
        type(fo_state_t) :: collision_fo_start

        wall_query = present(ipart) .and. present(x_prev_m)
        tally_nbi_step = nbi_tally_enabled .and. present(ipart)
        if (wall_query) call integ_to_ref(z(1:3), u_ref_prev)
        if (present(exit_step)) exit_step = real(kt, dp)
        hold_streak_local = 0
        if (present(hold_streak)) hold_streak_local = hold_streak
        numerical_hold_any_local = .false.

        do ktau = 1, ntau_local
            numerical_hold = .false.
            reference_boundary = .false.
            hit = .false.
            segment_duration = 1.0_dp
            z_step_start = z
            kick = collisions_due(kt + 1)
            if (kick) then
                collision_si_start = anorb%si
                collision_field_start = anorb%f
                collision_fo_start = anorb%fo
                collision_hold_start = hold_streak_local
            end if
            ! Full orbit with a wall is rejected before tracing.
           if (orbit_model == ORBIT_FULL_ORBIT .or. orbit_model == ORBIT_CPP_BORIS) then
                call orbit_timestep_fo(anorb%fo, z, ierr_orbit, &
                                       report=ktau == ntau_local)
                if (ierr_orbit .ne. 0) then
                    if (ierr_orbit == ORBIT_FO_LOSS) then
                        z_step_end = z
                        call locate_linear_lcfs(z_step_start, z_step_end, &
                                                anorb%fper, &
                                                z, loss_fraction)
                        if (present(exit_step)) then
                            exit_step = real(kt, dp) + loss_fraction
                        end if
                    else if (symplectic_newton_warning_mode) then
                        call hold_isolated_warning_failure(z, z_step_start, &
                                        ierr_orbit, hold_streak_local, numerical_hold, &
                                                           numerical_hold_any_local)
                    end if
                    if (ierr_orbit .ne. 0) exit
                end if
                if (numerical_hold) then
                    kt = kt + 1
                    cycle
                end if
                hold_streak_local = 0
                if (kick) then
                    call collide_full_orbit(anorb%fo, z, kt + 1, ipart, ierr_orbit)
                    if (ierr_orbit /= 0) then
                        z = z_step_start
                        anorb%fo = collision_fo_start
                        ierr_orbit = ORBIT_FO_NUMERICAL
                        exit
                    end if
                    if (thermalized(z, z(1))) then
                        ierr_orbit = THERMALIZED_EXIT
                        kt = kt + 1
                        exit
                    end if
                end if
                kt = kt + 1
                cycle
            end if
            if (integmode <= 0) then
                call orbit_timestep_gc(z, dtaumin, relerr, ierr_orbit)
                z_step_end = z
                call validate_rk_step_or_reference_boundary(z_step_start, z_step_end, &
                                        anorb%fper, z_step_start(4), z, loss_fraction, &
                                                         ierr_orbit, reference_boundary)
                if (ierr_orbit == 1 .and. .not. reference_boundary) then
                    z_step_end = z
                    call locate_validated_lcfs(z_step_start, z_step_end, &
                                               anorb%fper, z, loss_fraction, ierr_orbit)
                end if
                if (ierr_orbit == 1) then
                    if (wall_query) call query_wall_segment(z, z_step_start, ipart, &
                                                     x_prev_m, u_ref_prev, anorb%fper, &
                                                     real(kt, dp), loss_fraction, hit, &
                                                     wall_exit_step, x_cur_m, u_ref_cur)
                    if (present(exit_step)) then
                        if (hit) then
                            exit_step = wall_exit_step
                        else
                            exit_step = real(kt, dp) + loss_fraction
                        end if
                    end if
                    if (hit) ierr_orbit = WALL_HIT_EXIT
                else if (ierr_orbit /= 0) then
                    call hold_isolated_warning_failure(z, z_step_start, &
                                        ierr_orbit, hold_streak_local, numerical_hold, &
                                                       numerical_hold_any_local)
                else
                    hold_streak_local = 0
                end if
            else
                si_step_start = anorb%si
                f_step_start = anorb%f
                call advance_symplectic_with_retry(anorb%si, anorb%f, &
                                  orbit_timestep_gc_sympl, ierr_orbit, segment_duration)
                if (ierr_orbit == 0 .or. &
                    ierr_orbit == SYMPLECTIC_STEP_BOUNDARY) then
                    symplectic_status = ierr_orbit
                    ierr_orbit = 0
                    call to_standard_z_coordinates(anorb, z)
                    z_step_end = z
                    call validate_symplectic_endpoint(si_step_start, anorb, &
                               z_step_start, z_step_end, z, loss_fraction, ierr_orbit, &
                                                      reference_boundary)
                    if (reference_boundary .and. ierr_orbit == 1) then
                        call record_rk_boundary_event(anorb%si, z, loss_fraction, &
                                                      .true.)
                        ierr_orbit = SYMPLECTIC_STEP_BOUNDARY
                    else if (ierr_orbit /= 0) then
                        ierr_orbit = SYMPLECTIC_STEP_EVENT_NOT_CONVERGED
                        anorb%si = si_step_start
                        anorb%f = f_step_start
                    else if (symplectic_status == SYMPLECTIC_STEP_BOUNDARY) then
                        ierr_orbit = SYMPLECTIC_STEP_BOUNDARY
                    end if
                end if
                if (ierr_orbit == SYMPLECTIC_STEP_BOUNDARY) then
                    if (.not. reference_boundary) &
                        call to_standard_z_coordinates(anorb, z)
                    if (swcoll) call carried_momentum(anorb, z)
                    if (wall_query) then
                        segment_duration = anorb%si%last_step_fraction
                        call query_wall_segment(z, z_step_start, ipart, x_prev_m, &
                                                u_ref_prev, anorb%fper, real(kt, dp), &
                                                segment_duration, hit, wall_exit_step, &
                                                x_cur_m, u_ref_cur)
                        if (hit) ierr_orbit = WALL_HIT_EXIT
                    end if
                    if (present(exit_step)) then
                        if (hit) then
                            exit_step = wall_exit_step
                        else
                            exit_step = real(kt, dp) + anorb%si%last_step_fraction
                        end if
                    end if
                    exit
                end if
                if (ierr_orbit .ne. 0 .and. &
                    symplectic_newton_warning_mode) then
                    if (present(recoveries)) recoveries = recoveries + 1
                    call recover_step(anorb, si_step_start, f_step_start, z, &
                                      loss_fraction, ierr_orbit, reference_boundary)
                    if (ierr_orbit == 0) then
                        hold_streak_local = 0
                    else if (ierr_orbit == 1) then
                        if (wall_query) call query_wall_segment(z, z_step_start, &
                                              ipart, x_prev_m, u_ref_prev, anorb%fper, &
                                                     real(kt, dp), loss_fraction, hit, &
                                                     wall_exit_step, x_cur_m, u_ref_cur)
                        if (hit) then
                            ierr_orbit = WALL_HIT_EXIT
                        else
                            call record_rk_boundary_event(anorb%si, z, loss_fraction, &
                                                          reference_boundary)
                            ierr_orbit = SYMPLECTIC_STEP_BOUNDARY
                        end if
                        if (present(exit_step)) then
                            if (hit) then
                                exit_step = wall_exit_step
                            else
                                exit_step = real(kt, dp) + loss_fraction
                            end if
                        end if
                        exit
                    else
                        z = z_step_start
                        anorb%si = si_step_start
                        anorb%f = f_step_start
                        call hold_isolated_warning_failure(z, z_step_start, &
                                        ierr_orbit, hold_streak_local, numerical_hold, &
                                                           numerical_hold_any_local)
                    end if
                else if (ierr_orbit == 0) then
                    call to_standard_z_coordinates(anorb, z)
                    hold_streak_local = 0
                end if
                if (ierr_orbit .ne. 0) exit
            end if
            if (ierr_orbit .ne. 0) exit
            if (numerical_hold) then
                kt = kt + 1
                cycle
            end if
            if (wall_query) then
                call query_wall_segment(z, z_step_start, ipart, x_prev_m, u_ref_prev, &
                                        anorb%fper, real(kt, dp), segment_duration, &
                                        hit, wall_exit_step, x_cur_m, u_ref_cur)
                if (hit) then
                    if (swcoll .and. integmode > 0) call carried_momentum(anorb, z)
                    ierr_orbit = WALL_HIT_EXIT
                    if (present(exit_step)) exit_step = wall_exit_step
                    exit
                end if
                if (outside_meiss_domain(z)) then
                    ierr_orbit = SYMPLECTIC_STEP_OUTSIDE_DOMAIN
                    exit
                end if
            end if
            if (ntv_tally_enabled .and. present(ipart)) &
                call ntv_tally_drift(ipart, z, real(kt + 1, dp)*dtaumin/v0, &
                                     anorb%si%z(4))
            if (kick) then
                if (integmode > 0) call carried_z_coordinates(anorb, z)
                if (tally_nbi_step) z_nbi_drift = z
                ! Collisions change only the momentum, so the profile radius
                ! of this position serves both the collision and the stop test.
                s_collision = 0.0_dp
                if (collision_kind == COLLISIONS_FULL) s_collision = profile_s(z(1:3))
                call collide(z, s_collision, ierr_coll, ipart, kt + 1)
                if (ierr_coll /= 0) then
                    ! Reject the complete drift-plus-collision microstep.
                    ! A collision fault is numerical, never a boundary or hold.
                    z = z_step_start
                    anorb%si = collision_si_start
                    anorb%f = collision_field_start
                    anorb%fo = collision_fo_start
                    hold_streak_local = collision_hold_start
                    ierr_orbit = SYMPLECTIC_STEP_EVENT_NOT_CONVERGED
                    exit
                end if
                if (integmode > 0) call update_momentum(anorb, z)
                ! A failed collision rejects the drift as well.
                if (tally_nbi_step) then
                    call nbi_tally_drift(ipart, z_nbi_drift, dtaumin/v0)
                    call nbi_tally_collision(ipart, z)
                end if
                if (ntv_tally_enabled .and. present(ipart)) &
                    call ntv_tally_collision(ipart, z)
                if (thermalized(z, s_collision)) then
                    ierr_orbit = THERMALIZED_EXIT
                    kt = kt + 1
                    exit
                end if
            else if (tally_nbi_step) then
                call nbi_tally_drift(ipart, z, dtaumin/v0)
            end if
            kt = kt + 1
            if (wall_query) then
                x_prev_m = x_cur_m
                u_ref_prev = u_ref_cur
            end if
        end do
        if (present(hold_streak)) hold_streak = hold_streak_local
        if (present(numerical_hold_any)) &
            numerical_hold_any = numerical_hold_any_local
    end subroutine macrostep

    subroutine increase_confined_count(it, passing)
        integer, intent(in) :: it
        logical, intent(in) :: passing

        if (passing) then
            !$omp atomic update
            confpart_pass(it) = confpart_pass(it) + 1.d0
        else
            !$omp atomic update
            confpart_trap(it) = confpart_trap(it) + 1.d0
        end if
    end subroutine increase_confined_count

end module scalar_trace
