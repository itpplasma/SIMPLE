module simple_main
    use, intrinsic :: iso_c_binding, only: c_int64_t, c_float
    use, intrinsic :: iso_fortran_env, only: int8
    use neo_random, only: random_number
!$  use omp_lib
    use timing, only: get_wtime
    use util, only: sqrt2, twopi
    use simple, only: init_vmec, init_sympl, init_fo, orbit_timestep_fo, &
                      reseed_sympl, reseed_recovery_sympl, orbit_timestep_gc_sympl, &
                      symplectic_recovery_coordinates, tracer_t, ORBIT_FO_LOSS, &
                      ORBIT_FO_NUMERICAL, full_orbit_position
    use diag_mod, only: icounter
    use collis_alp, only: loacol_alpha, stost, init_collision_profiles, &
                          configure_lorentz_nustar, stost_lorentz, stost_euler, &
                          collision_noise_normal, collide_state, tabulate_collisions, &
                          lorentz_dhh, COLLISIONS_LORENTZ
    use orbit_kernel_types, only: collisions_t, NO_COLLISIONS
    use magfie_sub, only: ALBERT, SPECTRE
    use samplers, only: sample
    use simple_mpi, only: mpi_rank, mpi_ranks, mpi_is_root, mpi_owned_count, &
                          mpi_broadcast_r64, mpi_sum_r64, mpi_gather_r64, &
                          mpi_gather_int, mpi_reduce_sum_r64, mpi_reduce_sum_int
    use field_can_mod, only: field_can_t, evaluate_field => evaluate, &
                             integ_to_ref, ref_to_integ, init_field_can
    use callback, only: output_orbits_macrostep
    use params, only: swcoll, collision_model, ntestpart, startmode, &
                      special_ants_file, num_surf, &
                      grid_density, dtau, dtaumin, ntau, v0, kpart, confpart_pass, &
                      confpart_trap, unresolved_orbits, times_lost, orbit_exit_code, &
                      boundary_event_radial_residual, &
                 boundary_event_time_width, integmode, relerr, trace_time, class_plot, &
                   fast_class, generate_start_only, ntcut, iclass, bmin, bmax, zstart, &
                      zend, trap_par, perp_inv, class_scores, sbeg, ntimstep, &
                      should_skip, &
                      reset_seed, particle_stream_id, &
                      classification_enabled, field_input, &
                      isw_field_type, reuse_batch, &
                      max_consecutive_warning_holds, &
                     coord_input, wall_input, wall_units, wall_hit, wall_hit_triangle, &
                      wall_hit_cart, &
                      wall_query_min_rho, wall_query_rho_lcfs, &
                      chart_boundary_kind, chart_boundary_kind_effective, &
                     wall_hit_normal_cart, wall_hit_cos_incidence, wall_hit_angle_rad, &
                      ntau_macro, kt_macro, orbit_model, orbit_coord, &
                      gc_rk4_general, &
                      gpu_mode, gpu_backend, gpu_method, &
                      loss_tau, max_weighted_loss, &
   ORBIT_GC, ORBIT_FULL_ORBIT, ORBIT_CPP_BORIS, ORBIT_EXIT_COMPLETED, ORBIT_EXIT_LCFS, &
                      ORBIT_EXIT_WALL, ORBIT_EXIT_SKIPPED, &
                      ORBIT_EXIT_STOPPED, &
                      ORBIT_EXIT_NUMERICAL_DOMAIN, &
                      ORBIT_EXIT_NUMERICAL_MAXITER, ORBIT_EXIT_NUMERICAL_LINEAR, &
                      ORBIT_EXIT_NUMERICAL_EVENT, ORBIT_EXIT_NUMERICAL_FULL_ORBIT
    use params, only: radial_electric_potential_slope
use params, only: thermal_stop_factor, ORBIT_EXIT_THERMALIZED, notrace_passing, contr_pp
    use nbi_torque, only: nbi_tally_enabled, nbi_tally_begin, nbi_tally_drift, &
                          nbi_tally_collision, nbi_tally_end, nbi_tally_write
    use thermal_ntv, only: ntv_tally_enabled, ntv_tally_begin, ntv_tally_drift, &
                           ntv_tally_collision, ntv_tally_write
    use params, only: max_rk_recoveries, ORBIT_EXIT_RECOVERY_STORM
    use params, only: orbit_warning_hold_count, orbit_first_warning_step, &
                      orbit_terminal_exit_code, orbit_terminal_time
    use params, only: canonical_grid_nr, canonical_grid_ntheta, &
                      canonical_grid_nphi, canonical_ode_relerr
    use diag_counters, only: diag_counters_init, count_event, &
                EVT_WARNING_STEP_SKIP, EVT_SYMPLECTIC_RK_RECOVERY, EVT_RECOVERY_STORM, &
                             EVT_CPP_RESTART, EVT_LEFT_VECTOR_PATH
    use progress_monitor, only: progress_init, progress_tick, progress_finalize
    use orbit_tracer, only: gc_marker_t, fo_marker_t, marker_source_t
    use restart_mod, only: particle_done, read_restart_data, restore_confined_counts
    use chartmap_metadata, only: chartmap_metadata_t, read_chartmap_metadata
    use reference_coordinates, only: ref_coords
    use stl_wall_intersection, only: stl_wall_t, stl_wall_init, &
                                     stl_wall_finalize, &
                                     stl_wall_first_hit_segment_with_normal
    use libneo_coordinates, only: chartmap_coordinate_system_t
    use orbit_symplectic_base, only: symplectic_integrator_t, RK4, &
                                     SYMPLECTIC_STEP_BOUNDARY, &
                              SYMPLECTIC_STEP_OUTSIDE_DOMAIN, SYMPLECTIC_STEP_MAXITER, &
                    SYMPLECTIC_STEP_LINEAR_SOLVE, SYMPLECTIC_STEP_EVENT_NOT_CONVERGED, &
                        SYMPLECTIC_STEP_BOUNDARY_LIMITED, symplectic_newton_warning_mode

    implicit none

    ! Define real(dp) kind parameter
    integer, parameter :: dp = kind(1.0d0)
    ! Macrostep return code of a marker stopped by thermal_stop_factor.
    integer, parameter :: THERMALIZED_EXIT = 78
    ! Macrostep return code of a marker stopped by the STL wall.
    integer, parameter :: WALL_HIT_EXIT = 77

    logical, save :: wall_enabled = .false.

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

    !> The markers of a short trace that measures the energy error of a step.
    type, extends(worker_t) :: pilot_t
    contains
        procedure :: next => next_pilot
        procedure :: finish => finish_pilot
        procedure :: stopped => pilot_ends
    end type pilot_t

    type pilot_marker_t
        integer :: index
        real(dp) :: energy_start, energy
        type(gc_marker_t) :: gc
        type(fo_marker_t) :: fo
    end type pilot_marker_t

    !> Losses of a complete run, kept while a comparison traces markers again.
    type :: losses_t
        real(dp), allocatable :: time(:), end(:, :), passing(:), trapped(:)
        integer, allocatable :: code(:), unresolved(:)
    contains
        procedure :: restore => restore_losses
    end type losses_t
    type(pilot_marker_t), allocatable, save :: pilot_marker(:)
    !> False for the markers that have left the plasma.
    logical, allocatable, save :: pilot_on(:)
    logical, save :: pilot_from_start
    !> Steps of the current stage.
    integer(8), save :: pilot_steps
    !> Sum of exp(-t/loss_tau) over the losses so far, divided by the number of markers.
    real(dp), save :: weighted_loss = 0.0_dp
    !> Last marker given to a lane.
    integer, save :: last_started = 0
    !> Passing and trapped markers whose steps on the lanes ended after each output time.
    integer, allocatable, save :: confined_until(:, :)
    integer, save :: map_boundary_exit_code = ORBIT_EXIT_LCFS
    real(dp), save :: chartmap_cart_scale_to_m = -1.0d0
    real(dp), save :: invariant_edge_radius = 1.0_dp
    real(dp), save :: reference_rho_lcfs = 1.0_dp
    type(stl_wall_t), save :: wall
    ! Field at the carried position, evaluated for the collision read and
    ! reused by the following momentum update at the same position.
    type(field_can_t), save :: carried_field
    real(dp), save :: carried_x(3)
    logical, save :: carried_field_valid = .false.
    !$omp threadprivate(carried_field, carried_x, carried_field_valid)

    integer, parameter :: INPUT_VMEC = 0
    integer, parameter :: INPUT_TEST = 1
    integer, parameter :: INPUT_SPECTRE = 2
    integer, parameter :: INPUT_CHARTMAP = 3
    integer, parameter :: INPUT_VMECPP = 4

    integer, parameter :: RK_RECOVERY_STEP_LIMIT = 10000
    real(dp), parameter :: MOMENTUM_SANITY_FRACTION = 0.005_dp
    ! Error of the bounce frequency of each marker in its last trace.
    real(dp), allocatable, save :: bounce_part(:)
    ! Wide enough for the energy oscillation of the first-order methods.
    real(dp), parameter :: SYMPLECTIC_JUMP_FRACTION = 0.2_dp

    ! Collision operator, fixed by init_collisions from collision_model.
    integer, parameter :: COLLISIONS_FULL = 0, COLLISIONS_LORENTZ_NUSTAR = 1
    integer :: collision_kind = COLLISIONS_FULL
    !> stost mode of the full operator: 1 all terms, 2 without pitch
    !> scattering, 4 pitch scattering only (collision_model full_no_pitch,
    !> pitch_only), for isolating one term against another code.
    integer :: full_operator_mode = 1
    !> The background over s for the scalar path and over the radius of the tracer for the
    !> vector paths, and the number of steps of a trace.
    type(collisions_t) :: collisions_of_s = NO_COLLISIONS, &
                          collisions_of_radius = NO_COLLISIONS
    real(c_float), allocatable, target :: background_of_s(:, :), &
                                          background_of_radius(:, :)
    integer(8) :: trace_steps = 0

contains

    logical function recovery_state_has_valid_phase_space(z)
        use finite_check, only: is_finite

        real(dp), intent(in) :: z(5)

        recovery_state_has_valid_phase_space = all(is_finite(z)) .and. &
                                               z(4) > 0.0_dp .and. &
                                          abs(z(5)) <= 1.0_dp + 100.0_dp*epsilon(1.0_dp)
    end function recovery_state_has_valid_phase_space

    logical function recovery_state_is_physical(z, expected_momentum)
        real(dp), intent(in) :: z(5), expected_momentum

        recovery_state_is_physical = recovery_state_has_valid_phase_space(z) .and. &
                                     abs(z(4) - expected_momentum) <= &
                      MOMENTUM_SANITY_FRACTION*max(abs(expected_momentum), tiny(1.0_dp))
    end function recovery_state_is_physical

    subroutine main
        use params, only: restart
        use timing, only: init_timer, print_phase_time
        use version, only: simple_version
#ifdef SIMPLE_ENABLE_CUDA_NATIVE
        use cuda_devices, only: prepare_devices
#endif

        character(256) :: config_file
        type(tracer_t) :: norb

        print '(A,A)', 'SIMPLE version ', simple_version()
        call init_timer()

        if (command_argument_count() == 0) then
            config_file = 'simple.in'
        else
            call get_command_argument(1, config_file)
        end if

        call load_config(config_file)
        call validate_mpi_config
#ifdef SIMPLE_ENABLE_CUDA_NATIVE
        if (trim(gpu_mode) == 'production') &
            call prepare_devices(mpi_owned_count(mpi_rank, ntestpart))
#endif
        call init_run(norb)
        call init_sampling_field
        call sample_start
        ! Different processors may round the start points differently.
        if (mpi_ranks > 1) call mpi_broadcast_r64(zstart, size(zstart))
        if (generate_start_only) stop 'stopping after generating start.dat'
        call init_tracing_field
        if (orbit_model /= ORBIT_GC) then
            call check_full_orbit_markers
            call print_phase_time('Full-orbit step check completed')
        end if
        call init_counters
        call print_phase_time('Counter initialization completed')

        if (restart) then
            call read_restart_data()
            call restore_confined_counts()
            call print_phase_time('Restart data loaded')
        end if

        call diag_counters_init
        if (isw_field_type == SPECTRE) then
            block
                use spectre_sympl_orbit, only: sympl_landing_stats_reset
                call sympl_landing_stats_reset
            end block
        end if
        if (mpi_ranks > 1) print '(a,i0,a,i0)', ' MPI ranks = ', mpi_ranks, &
            ', particles on this rank = ', mpi_owned_count(mpi_rank, ntestpart)
        call progress_init(mpi_owned_count(mpi_rank, ntestpart))
        do
            call trace_parallel(norb)
            if (.not. markers_to_repeat()) exit
        end do
        call progress_finalize
        if (max_weighted_loss < 1.0_dp) print '(a,f0.4,a,es11.4,a,i0,a)', &
            ' Losses weighted with exp(-t/', loss_tau, ' s): ', weighted_loss, ', ', &
            count(orbit_exit_code == ORBIT_EXIT_STOPPED), ' markers stopped early'
        call print_phase_time('Particle tracing completed')
        if (isw_field_type == SPECTRE) call print_fo_switch_stats

        do
            call gather_results
            if (mpi_is_root()) then
                call write_output
                call print_phase_time('Output writing completed')
            end if
            if (.not. finer_steps_taken(norb)) exit
        end do
        call report_radial_effect(norb)
        if (mpi_is_root() .and. losses_comparable()) call write_results_file

        call stl_wall_finalize(wall)
    end subroutine main

    subroutine print_fo_switch_stats
        use spectre_sympl_orbit, only: sympl_fo_stats, sympl_fo_fallback_stats
        integer :: entries, exits, losses, failures, statuses(5)
        integer :: entry_fallbacks, exit_fallbacks

        call sympl_fo_stats(entries, exits, losses, failures, statuses)
        if (entries == 0) return
        call sympl_fo_fallback_stats(entry_fallbacks, exit_fallbacks)
        print '(a,6(1x,i0))', ' SPECTRE full-orbit entries, exits, losses, '// &
            'failures, instantaneous entries, instantaneous exits:', entries, &
            exits, losses, failures, entry_fallbacks, exit_fallbacks
    end subroutine print_fo_switch_stats

    !> Read and validate a simple.in file, including its &profiles group.
    subroutine load_config(config_file)
        use params, only: read_config
        use run_record, only: record_config_file
        use timing, only: print_phase_time

        character(*), intent(in) :: config_file

        call read_config(config_file)
        call record_config_file(config_file)
        call validate_orbit_model_config
        call validate_skipped_physics
        call validate_restart_starts
        call validate_gpu_production_config
        call validate_loss_limit
        call print_phase_time('Configuration reading completed')
        call read_profiles_config(config_file)
        call print_phase_time('Profiles configuration reading completed')
    end subroutine load_config

    !> Load the field and derive run parameters from the current &config values.
    subroutine init_run(norb)
        use params, only: netcdffile, ns_s, ns_tp, multharm, params_init
        use run_record, only: record_input_files
        use timing, only: print_phase_time

        type(tracer_t), intent(inout) :: norb

        call record_input_files
        call init_field(norb, netcdffile, ns_s, ns_tp, multharm, integmode)
        call print_phase_time('Field initialization completed')
        call params_init
        call print_phase_time('Parameter initialization completed')
        call print_parameters
        if (swcoll) then
            call init_collisions
            call print_phase_time('Collision initialization completed')
        end if
    end subroutine init_run

    !> Classify the configured input as TEST, SPECTRE, Boozer chartmap, VMEC or
    !> direct VMEC++ (a .json input).
    integer function run_input_kind()
        use magfie_sub, only: TEST
        use field_boozer_chartmap, only: is_boozer_chartmap
        use field, only: is_spectre_file
        use params, only: netcdffile

        run_input_kind = INPUT_VMEC
        if (isw_field_type == TEST) then
            run_input_kind = INPUT_TEST
        else if (is_vmecpp_input(netcdffile)) then
            run_input_kind = INPUT_VMECPP
        else if (len_trim(field_input) > 0) then
            if (is_spectre_file(field_input)) then
                run_input_kind = INPUT_SPECTRE
            else if (is_boozer_chartmap(field_input)) then
                run_input_kind = INPUT_CHARTMAP
            end if
        end if
    end function run_input_kind

    !> Select the field used for sampling and integrate the starting field line.
    subroutine init_sampling_field
        use magfie_sub, only: TEST, VMEC, BOOZER, SPECTRE, init_magfie
#ifdef SIMPLE_ENABLE_VMECPP
        use magfie_sub, only: VMECPP
#endif
        use samplers, only: init_starting_surf
        use timing, only: print_phase_time

        if (startmode == 8 .and. run_input_kind() /= INPUT_VMEC) &
            error stop 'neutral beam births require a VMEC equilibrium'
        ! Skipped passing markers would drop the torque they carry.
        if (startmode == 8 .and. (notrace_passing == 1 .or. contr_pp > -1.0d10)) &
      error stop 'neutral beam births require notrace_passing = 0 and contr_pp <= -1e10'
        if (startmode == 7) then
            if (run_input_kind() == INPUT_TEST .or. &
                run_input_kind() == INPUT_SPECTRE) &
                error stop 'fusion births require VMEC or a Boozer chartmap'
            if (run_input_kind() == INPUT_CHARTMAP .and. isw_field_type /= BOOZER) &
                error stop 'fusion births on a chartmap require Boozer coordinates'
        end if
        select case (run_input_kind())
        case (INPUT_TEST)
            call init_magfie(TEST)
        case (INPUT_SPECTRE)
            call init_magfie(SPECTRE)
        case (INPUT_CHARTMAP)
            call init_magfie(isw_field_type)
            call init_starting_surf
        case (INPUT_VMECPP)
#ifdef SIMPLE_ENABLE_VMECPP
            call init_magfie(VMECPP)
#else
            error stop 'SIMPLE was built without SIMPLE_ENABLE_VMECPP'
#endif
            call init_starting_surf
        case default
            call init_magfie(VMEC)
            call init_starting_surf
        end select
        call print_phase_time('Sampling field initialization completed')
    end subroutine init_sampling_field

    !> Fill zstart according to startmode. Requires init_sampling_field.
    subroutine sample_start
        use samplers, only: sample_spectre_surface, init_spectre_start_bounds
        use timing, only: print_phase_time

        select case (run_input_kind())
        case (INPUT_TEST)
            call sample_particles_test_field
        case (INPUT_SPECTRE)
            if (startmode == 1) then
                call sample_spectre_surface(zstart)
            else
                call sample_particles(.true.)
                if (startmode == 2) call init_spectre_start_bounds(zstart)
            end if
        case (INPUT_CHARTMAP)
            call sample_particles(.true.)
        case default
            call sample_particles
        end select
        call print_phase_time('Particle sampling completed')
    end subroutine sample_start

    !> Select the integration field and the bmin/bmax cache for tracing.
    subroutine init_tracing_field
        use orbit_rk4_general, only: set_gc_rk4, GC_RK45, GC_RK4_FIELD, GC_RK4_CARTESIAN
        use params, only: ORBIT_COORD_CARTESIAN
        use magfie_sub, only: TEST, BOOZER, SPECTRE, init_magfie, spectre_field
        use boozer_radial_bound, only: report_radial_component
        use simple, only: warn_pauli_asymmetry
        use find_bminmax_sub, only: find_bminmax
        use params, only: ro0
        use timing, only: print_phase_time

        real(dp) :: x_start(3)

        ! Library callers can activate tracing after sampling-only initialization.
        if (run_input_kind() == INPUT_SPECTRE) then
            if (spectre_field%data%Mvol > 1 .and. integmode <= 0) error stop &
      'multi-volume SPECTRE tracing requires integmode > 0 and crossing_level = 3; '// &
                'see docs/development/design/spectre-rejected-interface-models.md'
        end if
        if (run_input_kind() == INPUT_VMEC .or. run_input_kind() == INPUT_VMECPP) then
            call init_magfie(isw_field_type)
            call print_phase_time('Field type initialization completed')
        end if
        if ((isw_field_type /= TEST) .and. needs_bminmax_cache()) then
            call init_bminmax
            call print_phase_time('Bmin/Bmax initialization completed')
        else if (isw_field_type /= TEST) then
            ! Sampling extrema are not mirror thresholds: a short field-line
            ! sample can miss the maximum, and uses a different representation.
            ! Use surface extrema of the active tracing field for all consumers.
            call ref_to_integ(zstart(1:3, 1), x_start)
            call find_bminmax(x_start(1), bmin, bmax)
        end if
        if (isw_field_type == BOOZER .and. orbit_model == ORBIT_GC) &
            call report_radial_component(ro0)
        call check_field_table
        call set_gc_rk4(merge(merge(GC_RK4_CARTESIAN, GC_RK4_FIELD, &
                                    orbit_coord == ORBIT_COORD_CARTESIAN), &
                              GC_RK45, gc_rk4_general))
        ! The surfaces of the excluded fields are not labelled by 0 < s < 1.
        if (orbit_model == ORBIT_GC .and. &
            isw_field_type /= TEST .and. isw_field_type /= SPECTRE) &
            call check_guiding_centre_step
        if (swcoll .and. orbit_model == ORBIT_GC) call set_collision_interval
        if (orbit_model == ORBIT_CPP_BORIS) call warn_pauli_asymmetry
    end subroutine init_tracing_field

    !> Compares the table of a canonical field with the VMEC file. The energy of the orbits
    !> does not show such an error, since they conserve it in the wrong field as well.
    subroutine check_field_table
        use gc_step_check, only: field_table_error
        use magfie_sub, only: CANFLUX, BOOZER, MEISS, ALBERT
        use new_vmec_stuff_mod, only: nper
        use params, only: netcdffile, coord_input, field_input, ro0
        real(dp) :: error(2)

        if (run_input_kind() /= INPUT_VMEC) return
        if (all(isw_field_type /= [CANFLUX, BOOZER, MEISS, ALBERT])) return
        if (field_input /= '' .and. field_input /= netcdffile) return
        if (coord_input /= '' .and. coord_input /= netcdffile) return
        error = field_table_error(isw_field_type, nper, ro0)
        ! The Boozer field leaves out B_s, see report_radial_component.
        if (isw_field_type == BOOZER) error(2) = 0.0_dp
        print '(a,2es8.1)', ' Mean error of |B| and of the parallel drift in the'// &
            ' field table: ', error
        if (maxval(error) <= accepted_error()) return
        print '(a,f0.4)', ' WARNING: this field table error is above the accepted'// &
            ' error ', accepted_error()
        print '(a)', ' Increase multharm, or canonical_grid_ntheta and'// &
            ' canonical_grid_nphi for integ_coords = 3 and 4'
    end subroutine check_field_table

    !> Fewest steps per path length 2 pi R0 of the midpoint rule for guiding centres.
    integer function midpoint_steps() result(steps)
        use gc_step_check, only: bounce_phases, steps_for_bounce, steps_for_separation
        use new_vmec_stuff_mod, only: nper, rmajor
        real(dp) :: error, turn
        real(dp), allocatable :: phase(:)

        error = accepted_error()
        turn = twopi*1d2*rmajor
        phase = bounce_phases(zstart(:, pilot_indices(error)), 1d2*rmajor, turn, &
                              spread=.true.)
        steps = max(steps_for_separation(nper, turn, error), &
                    steps_for_bounce(phase, error))
    end function midpoint_steps

    !> Steps per path length 2 pi R0 of a run with npoiper2 = 0: at least min_steps, and as
    !> many as the energy of the markers needs.
    integer function automatic_steps(min_steps) result(steps)
        use orbit_tracer, only: orbit_tracer_t
        use params, only: allow_poor_equilibrium, DEFAULT_STEPS, ntv_tally, &
                          set_steps
        integer, intent(in) :: min_steps
        ! A passing particle then moves by at most 1/5 of a radian around the torus per step.
        integer, parameter :: FEWEST = 32
        real(dp), parameter :: INCREASE = 1.2_dp
        ! A few markers carry most of the energy change, so the pilot can miss part of it.
        real(dp), parameter :: MARGIN = 0.5_dp
        ! 1.2**12 = 9 times as many steps divide the error of a resolved field by 80.
        integer, parameter :: PILOTS = 13
        real(dp) :: error, change(PILOTS)
        type(orbit_tracer_t), target :: tracer
        logical :: vector
        integer :: first, i, given(PILOTS)
        character(300) :: message

        error = accepted_error()
        first = max(FEWEST, min_steps)
        ! Walls are hit between two steps, and classifiers and tallies count single steps.
        if (.not. whole_traces_suffice() .or. startmode == 8 .or. ntv_tally) &
            first = max(first, DEFAULT_STEPS)
        steps = first
        if (radial_electric_potential_slope /= 0.0_dp) return
        call create_pilot_tracer(tracer, vector)
        do i = 1, PILOTS
            given(i) = steps
            call set_steps(steps)
            change(i) = pilot_energy_change(error, tracer, vector)
            print '(a,i0,a,es8.1)', &
                ' Pilot: energy change of the markers with npoiper2 = ', steps, &
                ', mean at the end of the run: ', change(i)
            if (change(i) <= MARGIN*error) return
            steps = ceiling(INCREASE*steps)
        end do

        ! More steps do not help where the grid does not resolve the field.
        steps = given(findloc(change <= 2.0_dp*minval(change), .true., dim=1))
        call set_steps(steps)
        if (minval(change) <= error) return
        write (message, '(a,f0.4,a)') &
            'The grid does not resolve the field for about ', &
            minval(change), ' of the markers at any step. Increase multharm or use '// &
            'integ_coords = 2 (docs/reference/numerical-settings.md)'
        if (.not. allow_poor_equilibrium) error stop trim(message)
        print '(a)', ' WARNING: '//trim(message)
    end function automatic_steps

    !> Markers of the pilot, spread over all markers. An error that none of n markers shows
    !> affects less than the fraction 3/n of all at a confidence of 95 %, which is at most the
    !> accepted error.
    pure function pilot_indices(error) result(indices)
        real(dp), intent(in) :: error
        integer, allocatable :: indices(:)
        integer :: count, i

        count = min(ntestpart, ceiling(3.0_dp/error))
        indices = [(1 + int((i - 1)*int(ntestpart, 8)/count), i=1, count)]
    end function pilot_indices

    !> Mean relative energy change by the steps at the end of the run, from a short trace of
    !> some of its markers without collisions. A marker counts as at most 1, a wrong one.
    !>
    !> Steps in resonance with harmonics of the field scatter the energy. The mean square
    !> over the pitch grows at most linearly with time, and the bounded oscillation of the
    !> other steps does not grow. RK4 loses energy at a constant rate.
    real(dp) function pilot_energy_change(error, tracer, vector) result(change)
        use orbit_tracer, only: orbit_tracer_t
        use params, only: dtaumin
        use new_vmec_stuff_mod, only: rmajor
        real(dp), intent(in) :: error
        type(orbit_tracer_t), target, intent(in) :: tracer
        logical, intent(in) :: vector
        ! Part of the steps of the run that one pilot takes.
        real(dp), parameter :: SHARE = 0.01_dp
        real(dp), parameter :: FEWEST_TURNS = 10.0_dp
        integer, parameter :: STAGES = 3
        real(dp) :: length, path, mean, before, growth
        integer :: count, stage
        integer(8) :: steps
        integer, allocatable :: indices(:)

        indices = pilot_indices(error)
        count = size(indices)
        path = trace_time*v0
        length = max(SHARE*path*ntestpart/count, FEWEST_TURNS*twopi*1d2*rmajor)
        length = min(length, path)
        if (allocated(pilot_marker)) deallocate (pilot_marker, pilot_on)
        allocate (pilot_marker(count), pilot_on(count))
        pilot_marker%index = indices
        pilot_marker%energy = 0.0_dp
        pilot_on = .true.
        mean = 0.0_dp
        steps = 0
        do stage = 1, STAGES
            ! Stages end at 1/4, 1/2 and all of the pilot.
            pilot_steps = nint(length/dtaumin/2.0_dp**(STAGES - stage), 8)
            pilot_steps = max(1_8, pilot_steps - steps)
            call trace_pilot(stage == 1, tracer, vector)
            before = mean
            mean = sum(wrong_part(pilot_marker%energy/pilot_marker%energy_start))/count
            change = mean
            if (change > error) return
            if (stage == 1) then
                steps = pilot_steps
                cycle
            end if
            growth = max(0.0_dp, mean**2 - before**2)/pilot_steps
            steps = steps + pilot_steps
            if (fixed_step_method() == RK4) then
                change = mean*path/(steps*dtaumin)
            else
                change = sqrt(mean**2 + growth*max(0.0_dp, path/dtaumin - steps))
            end if
        end do
    end function pilot_energy_change

    !> The vectorised steps for the pilot. exists is false if the field has none.
    subroutine create_pilot_tracer(tracer, exists)
        use orbit_symplectic_base, only: sympl_rmax
        use orbit_tracer, only: orbit_tracer_t, create_gc_tracer
        use orbit_fo_tracer, only: create_fo_tracer
        type(orbit_tracer_t), target, intent(out) :: tracer
        logical, intent(out) :: exists

        exists = simd_tracing_applies() .or. fo_simd_tracing_applies()
        if (.not. exists) return
        if (orbit_model == ORBIT_GC) then
            call create_gc_tracer(tracer, sympl_rmax, fixed_step_method() == RK4, &
                                  NO_COLLISIONS, exists)
        else
            call create_fo_tracer(tracer, orbit_model == ORBIT_CPP_BORIS, &
                                  NO_COLLISIONS, exists)
        end if
    end subroutine create_pilot_tracer

    subroutine trace_pilot(from_start, tracer, vector)
        use orbit_tracer, only: orbit_tracer_t, trace_on_lanes, lanes
        logical, intent(in) :: from_start, vector
        type(orbit_tracer_t), target, intent(in) :: tracer
        type(pilot_t) :: worker
        integer(8) :: left

        pilot_from_start = from_start
        last_started = 0
        !$omp parallel private(worker, left)
        allocate (worker%orbit(lanes), worker%marker(lanes), worker%recoveries(lanes))
        allocate (worker%gc(lanes), worker%fo(lanes))
        if (vector) then
            call trace_on_lanes(tracer, worker)
        else
            do
                left = worker%next(1)
                if (left == 0) exit
                do while (left > 0)
                    if (.not. worker%step(1)) exit
                    left = left - 1
                end do
                call worker%finish(1, pilot_steps - left)
            end do
        end if
        !$omp end parallel
    end subroutine trace_pilot

    !> For the cost n N of n markers with N steps the error is smallest if the bias, as
    !> 1/N**2, is half the statistical error sqrt(f (1 - f)/n) <= 1/(2 sqrt(n)).
    real(dp) function accepted_error() result(error)
        use params, only: step_error

        error = step_error
        if (error <= 0.0_dp) error = 0.25_dp/sqrt(real(ntestpart, dp))
    end function accepted_error

    !> Relative energy change of a marker without collisions from the ratio of its energies.
    !> A marker without a finite energy or with a larger change counts as 1, a wrong marker.
    elemental real(dp) function wrong_part(ratio)
        real(dp), intent(in) :: ratio

        wrong_part = 1.0_dp
        if (abs(ratio - 1.0_dp) < 1.0_dp) wrong_part = abs(ratio - 1.0_dp)
    end function wrong_part

    !> Without collisions the energy is constant, so its change measures the error of the
    !> steps in this field, whatever the field is. If the loss probability of a marker changes
    !> by at most C >= 1 times its relative change of energy, the losses change by at most C
    !> times the mean of wrong_part over the markers. The bounce frequencies count at the end
    !> points, a sample of the places where the markers stay, or at the birth of a lost one.
    !>
    !> If a run that chose its steps itself exceeds the accepted error, the markers whose own
    !> error exceeds it are traced again with twice the steps, which this prepares and returns
    !> true. It stops where that does not halve the mean, since the steps are not the cause.
    logical function markers_to_repeat() result(repeat)
        use gc_step_check, only: bounce_error, bounce_phases
        use params, only: dtaumin, npoiper2, ORBIT_EXIT_NUMERICAL_DOMAIN, restart, &
                          set_steps
        use new_vmec_stuff_mod, only: rmajor
        use orbit_symplectic_base, only: MIDPOINT
        real(dp) :: change, bounce, error, traced, turn
        real(dp), allocatable :: energy_part(:), now(:), z(:, :)
        logical, allocatable :: fresh(:)
        integer, allocatable :: indices(:)
        real(dp), save :: last = huge(1.0_dp)
        integer :: i, steps

        repeat = .false.
        if (swcoll .or. radial_electric_potential_slope /= 0.0_dp) return
        indices = [(i, i=mpi_rank + 1, ntestpart, mpi_ranks)]
        indices = pack(indices, orbit_exit_code(indices) /= ORBIT_EXIT_SKIPPED &
                       .and. zstart(4, indices) > 0.0_dp)
        traced = mpi_sum_r64(real(size(indices), dp))
        if (traced == 0.0_dp) return
        error = accepted_error()
        turn = twopi*1d2*rmajor
        steps = nint(turn/dtaumin)

        energy_part = wrong_part((zend(4, indices)/zstart(4, indices))**2)
    where (orbit_exit_code(indices) >= ORBIT_EXIT_NUMERICAL_DOMAIN) energy_part = 1.0_dp
        change = mpi_sum_r64(sum(energy_part))/traced
        if (mpi_is_root()) print '(a,es8.1)', &
            ' Energy change of the markers by the steps, mean: ', change

      if (.not. allocated(bounce_part)) allocate (bounce_part(ntestpart), source=0.0_dp)
        if (npoiper2 == 0 .and. orbit_model == ORBIT_GC .and. &
            fixed_step_method() == MIDPOINT) then
            z = zstart(:, indices)
            do i = 1, size(indices)
                if (orbit_exit_code(indices(i)) == ORBIT_EXIT_COMPLETED) &
                    z(:, i) = zend(:, indices(i))
            end do
            ! Only the markers of the last trace took the present steps.
            fresh = [(.true., i=1, size(indices))]
            if (allocated(particle_done)) fresh = .not. particle_done(indices)
            now = bounce_error(bounce_phases(z, 1d2*rmajor, turn, spread=.false.)/steps)
            bounce_part(indices) = merge(now, bounce_part(indices), fresh)
        end if
        bounce = mpi_sum_r64(sum(bounce_part(indices)))/traced
        if (max(change, bounce) <= error) return

        repeat = npoiper2 == 0 .and. orbit_model == ORBIT_GC .and. .not. restart &
                 .and. whole_traces_suffice() .and. max_weighted_loss >= 1.0_dp &
                 .and. max(change, bounce) <= 0.5_dp*last
        last = max(change, bounce)
        if (.not. repeat) then
            if (mpi_is_root()) print '(a,es8.1,a)', &
                ' WARNING: the error of the steps exceeds the accepted', error, &
                ' (docs/reference/numerical-settings.md)'
            return
        end if
        if (.not. allocated(particle_done)) allocate (particle_done(ntestpart))
        particle_done = .false.
        particle_done(indices) = &
            .not. (change > error .and. energy_part > error) .and. &
            .not. (bounce > error .and. bounce_part(indices) > error)
        call set_steps(2*steps)
        call forget_unfinished_markers
        if (mpi_is_root()) print '(a,2es8.1,a,es8.1,a,i0)', &
            ' The errors of energy and bounce frequency', change, bounce, &
            ' exceed the accepted ', error, &
            ', tracing the wrong markers again with npoiper2 = ', 2*steps
    end function markers_to_repeat

    !> Whether compare_losses describes the losses of this run.
    logical function losses_comparable()
        use orbit_symplectic_base, only: RK45
        use params, only: check_losses, restart
        !> Fewer markers have a statistical error above 5 %.
        integer, parameter :: FEWEST_MARKERS = 100

        losses_comparable = check_losses .and. ntestpart >= FEWEST_MARKERS .and. &
                            orbit_model == ORBIT_GC .and. .not. swcoll .and. &
                            radial_electric_potential_slope == 0.0_dp .and. &
                            .not. restart .and. whole_traces_suffice() .and. &
                            max_weighted_loss >= 1.0_dp .and. &
                            fixed_step_method() /= RK45
    end function losses_comparable

    !> Doubles the steps, after the output is written, and writes by how much this changes the
    !> lost fraction. No model of the error enters. Half the steps would be cheaper, but the
    !> losses can grow by 20 % there while the error of the run is 0.1 %.
    !>
    !> A run that chose its steps itself takes the finer ones for all markers if the change
    !> exceeds both the accepted error and twice its own standard error. The result is then
    !> true, and the output has to be written again.
    logical function finer_steps_taken(norb) result(taken)
        use params, only: npoiper2, set_steps, steps_per_turn
        type(tracer_t), intent(inout) :: norb
        !> The error falls at least fourfold each time. More doublings do not help.
        integer, parameter :: MOST_DOUBLINGS = 3
        integer, save :: doublings = 0
        logical, allocatable :: traced(:)
        logical :: large
        type(losses_t) :: kept

        taken = .false.
        if (.not. losses_comparable()) return
        kept = losses_of_run()
        call set_steps(2*steps_per_turn)
        call compare_losses(norb, 'loss_error.dat', 'twice the steps', traced, large)
        if (large .and. (npoiper2 /= 0 .or. doublings == MOST_DOUBLINGS)) then
            if (mpi_is_root()) print '(a)', &
                ' WARNING: the steps change the losses by more than the accepted error'
            large = .false.
        end if
        if (.not. large) then
            call kept%restore
            call set_steps(steps_per_turn/2)
            return
        end if
        doublings = doublings + 1
        taken = .true.
        if (mpi_is_root()) print '(a,i0)', &
            ' This exceeds the accepted error, all markers take npoiper2 = ', &
            steps_per_turn
        particle_done = traced
        call forget_unfinished_markers
        call trace_parallel(norb)
    end function finer_steps_taken

    !> Writes by how much the radial covariant field component changes the lost fraction,
    !> which Boozer coordinates leave out and canonical flux coordinates keep. The bound of
    !> the drift tells where it can matter, but not how many markers change their fate.
    subroutine report_radial_effect(norb)
        use boozer_radial_bound, only: radial_drift_bound
        use field_can_mod, only: init_field_can
        use magfie_sub, only: BOOZER, CANFLUX
        use params, only: coord_input, field_input, netcdffile, ro0, set_steps, &
                          steps_per_turn
        type(tracer_t), intent(inout) :: norb
        !> Relative change of the radial drift that no loss fraction shows.
        real(dp), parameter :: NEGLIGIBLE = 1.0e-3_dp
        logical, allocatable :: traced(:)
        logical :: large
        integer :: steps
        type(losses_t) :: kept

        if (isw_field_type /= BOOZER .or. .not. losses_comparable()) return
        if (run_input_kind() /= INPUT_VMEC) return
        if (field_input /= '' .and. field_input /= netcdffile) return
        if (coord_input /= '' .and. coord_input /= netcdffile) return
        if (radial_drift_bound(ro0) < NEGLIGIBLE) return
        steps = steps_per_turn
        kept = losses_of_run()
        isw_field_type = CANFLUX
        call init_field_can(CANFLUX)
        call init_tracing_field
        ! Twice the steps keep the error of the steps out of the comparison, since a few
        ! markers may need more of them in this field.
        call set_steps(2*max(steps, steps_per_turn))
        call compare_losses(norb, 'loss_error_radial.dat', &
                            'the radial field component', traced, large)
        if (large .and. mpi_is_root()) print '(a)', &
            ' WARNING: Boozer coordinates change the losses by more than the'// &
            ' accepted error, use integ_coords = 0'
        ! The results file describes the run in Boozer coordinates.
        call kept%restore
        isw_field_type = BOOZER
        call set_steps(steps)
    end subroutine report_radial_effect

    type(losses_t) function losses_of_run() result(kept)
        kept%time = times_lost
        kept%end = zend
        kept%code = orbit_exit_code
        kept%passing = confpart_pass
        kept%trapped = confpart_trap
        kept%unresolved = unresolved_orbits
    end function losses_of_run

    subroutine restore_losses(self)
        class(losses_t), intent(in) :: self

        times_lost = self%time
        zend = self%end
        orbit_exit_code = self%code
        confpart_pass = self%passing
        confpart_trap = self%trapped
        unresolved_orbits = self%unresolved
    end subroutine restore_losses

    !> Traces markers again with other steps or another field, which the caller has set, and
    !> writes the change of the lost fraction. It is large if it exceeds both the accepted
    !> error and twice its own standard error.
    !>
    !> All lost and unresolved markers are traced again, since they take little time and most
    !> changes are among the late losses, but only a random part of the confined ones. Each
    !> of these stands for 1/CONFINED_PART markers, which makes the sums unbiased.
    subroutine compare_losses(norb, file, cause, chosen, large)
        use params, only: ORBIT_EXIT_NUMERICAL_DOMAIN
        type(tracer_t), intent(inout) :: norb
        character(*), intent(in) :: file, cause
        !> Markers that were traced again.
        logical, allocatable, intent(out) :: chosen(:)
        logical, intent(out) :: large
        real(dp), parameter :: CONFINED_PART = 0.2_dp
        real(dp) :: total, spread, weight
        logical, allocatable :: lost(:), traced(:), wrong(:)
        real(dp), allocatable :: draw(:), before(:), time(:)
        !> Markers lost and unresolved before and now.
        real(dp), dimension(ntimstep) :: lost_old, wrong_old, lost_new, wrong_new
        real(dp), dimension(ntimstep) :: fraction, change, variance, unresolved
        integer :: i, new, never

        ! The counts of all ranks, which only root has.
        wrong_old = unresolved_orbits
        lost_old = ntestpart - wrong_old - confpart_pass - confpart_trap
        traced = [(modulo(i - 1, mpi_ranks) == mpi_rank, i=1, ntestpart)] .and. &
                 orbit_exit_code /= ORBIT_EXIT_SKIPPED
        lost = traced .and. orbit_exit_code == ORBIT_EXIT_LCFS
        wrong = traced .and. orbit_exit_code >= ORBIT_EXIT_NUMERICAL_DOMAIN
        before = merge(times_lost, huge(1.0_dp), lost)
        time = kt_macro*dtaumin/v0
        allocate (draw(ntestpart))
        call random_number(draw)
        chosen = traced .and. (lost .or. wrong .or. draw < CONFINED_PART)
        particle_done = .not. chosen
        call forget_unfinished_markers
        call trace_parallel(norb)

        lost_new = 0.0_dp
        wrong_new = 0.0_dp
        variance = 0.0_dp
        never = ntimstep + 1
        do i = 1, ntestpart
            if (.not. chosen(i)) cycle
            weight = 1.0_dp
            if (.not. (lost(i) .or. wrong(i))) weight = 1.0_dp/CONFINED_PART
            new = never
            if (orbit_exit_code(i) == ORBIT_EXIT_LCFS) then
                new = first_not_before(times_lost(i))
                call add(lost_new, new, never, weight)
            else if (orbit_exit_code(i) >= ORBIT_EXIT_NUMERICAL_DOMAIN) then
                ! Unresolved markers have no time, see below.
                new = 1
                call add(wrong_new, new, never, weight)
            end if
            ! The part of the run in which the state of the marker differs.
            if (lost(i)) then
                call add(lost_new, first_not_before(before(i)), never, -1.0_dp)
                call add(variance, first_not_before(before(i)), new, 1.0_dp)
            else if (.not. wrong(i)) then
                call add(variance, new, never, weight**2)
            else if (orbit_exit_code(i) < ORBIT_EXIT_NUMERICAL_DOMAIN) then
                call add(variance, 1, never, 1.0_dp)
            end if
        end do
        call mpi_reduce_sum_r64(lost_new, ntimstep)
        call mpi_reduce_sum_r64(wrong_new, ntimstep)
        ! The time dependence without the weights.
        unresolved = unresolved_orbits
        call mpi_reduce_sum_r64(unresolved, ntimstep)
        wrong_new = wrong_new*unresolved/max(unresolved(ntimstep), 1.0_dp)
        call mpi_reduce_sum_r64(variance, ntimstep)
        lost_new = lost_old + lost_new
        fraction = lost_old/max(ntestpart - wrong_old, 1.0_dp)
        change = lost_new/max(ntestpart - wrong_new, 1.0_dp) - fraction
        ! Counts of rare changes are Poisson distributed. At least one stands for none.
        variance = max(variance, 1.0_dp/CONFINED_PART**2) &
                   /max(ntestpart - max(wrong_old, wrong_new), 1.0_dp)**2
        if (mpi_is_root()) &
            call write_loss_error(file, cause, time, fraction, change, sqrt(variance))
        ! Only root has the sums over all ranks.
        total = mpi_sum_r64(merge(change(ntimstep), 0.0_dp, mpi_is_root()))
        spread = sqrt(mpi_sum_r64(merge(variance(ntimstep), 0.0_dp, mpi_is_root())))
        large = abs(total) > max(accepted_error(), 2.0_dp*spread)

    contains

        !> First macrostep at or after the time t, which lies within the run.
        pure integer function first_not_before(t) result(high)
            real(dp), intent(in) :: t
            integer :: low, middle

            low = 0
            high = ntimstep
            do while (high - low > 1)
                middle = (low + high)/2
                if (time(middle) >= t) then
                    high = middle
                else
                    low = middle
                end if
            end do
        end function first_not_before

        !> Adds a number between two macrosteps, whichever comes first.
        pure subroutine add(count, one, other, number)
            real(dp), intent(inout) :: count(:)
            integer, intent(in) :: one, other
            real(dp), intent(in) :: number
            integer :: first, last

            first = min(one, other)
            last = max(one, other) - 1
            count(first:last) = count(first:last) + number
        end subroutine add
    end subroutine compare_losses

    !> Statistical error of the lost fraction over time, its change by the given cause and
    !> the standard error of this change.
    subroutine write_loss_error(file, cause, time, lost, change, spread)
        use netcdf_results_output, only: keep_loss_error
        character(*), intent(in) :: file, cause
        real(dp), intent(in) :: time(:), lost(:), change(:), spread(:)
        !> Two-sided 95 % of the normal distribution.
        real(dp), parameter :: Z = 1.959963984540054_dp
        real(dp) :: n, middle, width
        integer :: i, unit

        n = real(ntestpart, dp)
        open (newunit=unit, file=file, status='replace', action='write')
        write (unit, '(a)') '# time (s), lost fraction, its lower and upper 95 % '// &
            'limit, change by '//cause//', standard error of the change'
        do i = 1, size(time)
            ! Wilson interval, which holds for few losses as well. It contains the lost
            ! fraction, also after rounding.
            middle = (lost(i) + 0.5_dp*Z**2/n)/(1.0_dp + Z**2/n)
            width = Z*sqrt(lost(i)*(1.0_dp - lost(i))/n + (0.5_dp*Z/n)**2)/ &
                    (1.0_dp + Z**2/n)
            write (unit, '(6es15.6)') time(i), lost(i), &
                min(max(middle - width, 0.0_dp), lost(i)), &
                max(min(middle + width, 1.0_dp), lost(i)), change(i), spread(i)
        end do
        close (unit)
        call keep_loss_error(file(:index(file, '.') - 1), cause, time, change, spread)
        i = size(time)
        print '(3(a,f0.4))', ' Lost fraction ', lost(i), &
            ', change by '//cause//' ', change(i), ' +- ', spread(i)
    end subroutine write_loss_error

    !> Counters as they are when only the markers of particle_done have been traced.
    subroutine forget_unfinished_markers
        confpart_trap = 0.0_dp
        confpart_pass = 0.0_dp
        unresolved_orbits = 0
        call restore_confined_counts
        where (.not. particle_done)
            times_lost = -1.0_dp
            orbit_exit_code = ORBIT_EXIT_COMPLETED
            boundary_event_radial_residual = -1.0_dp
            boundary_event_time_width = -1.0_dp
        end where
        weighted_loss = sum(exp(-times_lost/loss_tau), &
                          mask=particle_done .and. (orbit_exit_code == ORBIT_EXIT_LCFS &
                                     .or. orbit_exit_code == ORBIT_EXIT_WALL))/ntestpart
        call progress_init(mpi_owned_count(mpi_rank, ntestpart))
    end subroutine forget_unfinished_markers

    !> Integrator of a run that traces guiding centres with a fixed step, else RK45.
    integer function fixed_step_method() result(method)
        use orbit_symplectic_base, only: RK45, EXPL_IMPL_EULER, MIDPOINT

        method = integmode
        if (gc_rk4_general) method = RK4
        if (trim(gpu_mode) == 'production') then
            select case (trim(gpu_method))
            case ('midpoint')
                method = MIDPOINT
            case ('rk4')
                method = RK4
            end select
        end if
    end function fixed_step_method

    !> The cheapest method for the accuracy that exists for the field on the GPU.
    function automatic_gpu_method() result(method)
        use magfie_sub, only: REFCOORDS
        character(16) :: method

        method = 'midpoint'
        if (isw_field_type == REFCOORDS) method = 'rk4'
    end function automatic_gpu_method

    subroutine check_guiding_centre_step
        use gc_step_check, only: MAX_STEP_RATE, MAX_STEP_SEPARATION, &
                                 MAX_TOLERANCE_PHASE, EULER_STEP_RATE, &
                                 max_step_rate_rk4, max_bounce_rate, &
                                 max_separation_rate
        use orbit_symplectic_base, only: EXPL_IMPL_EULER, IMPL_EXPL_EULER, MIDPOINT
        use new_vmec_stuff_mod, only: nper, rmajor
        use params, only: dtaumin, npoiper2, set_steps
        real(dp) :: rate, limit, turn, least
        integer :: min_steps, steps
        logical :: euler
        character(200) :: message

        turn = twopi*1d2*rmajor
        euler = any(fixed_step_method() == [EXPL_IMPL_EULER, IMPL_EXPL_EULER])
        if (fixed_step_method() == MIDPOINT) then
            least = midpoint_steps()
        else
            rate = max_bounce_rate(nper, 1d2*rmajor)
            if (fixed_step_method() <= 0) then
                limit = MAX_TOLERANCE_PHASE/max(rate*trace_time*v0, MAX_TOLERANCE_PHASE)
                print '(a,es8.1)', ' Guiding centre: the field needs relerr <= ', limit
                if (relerr > limit*(1d0 + 1d-9)) then
                    write (message, '(a,es8.1,a)') &
                        'guiding-centre losses are wrong at '// &
      'this tolerance, set relerr <= ', limit, ' (docs/reference/numerical-settings.md)'
                    error stop trim(message)
                end if
                return
            end if
            limit = MAX_STEP_RATE
            if (fixed_step_method() == RK4) &
                limit = max_step_rate_rk4(rate*trace_time*v0)
            if (euler .and. npoiper2 == 0) limit = EULER_STEP_RATE
            least = turn*rate/limit
            if (fixed_step_method() /= RK4) &
                least = max(least, turn*max_separation_rate(nper)/MAX_STEP_SEPARATION)
        end if
        min_steps = ceiling(least)
        print '(a,i0)', ' Guiding centre: the field needs npoiper2 >= ', min_steps
        if (npoiper2 == 0) then
            steps = automatic_steps(min_steps)
            call set_steps(steps)
            print '(a,i0)', ' Automatic step: npoiper2 = ', steps
            return
        end if
        if (turn/dtaumin < least*(1d0 - 1d-9)) then
            write (message, '(a,i0,a)') 'guiding-centre losses are wrong at this step, &
                &set npoiper2 >= ', min_steps, ' (docs/reference/numerical-settings.md)'
            error stop trim(message)
        end if
        if (euler .and. dtaumin*rate > EULER_STEP_RATE) print '(a,i0,a)', &
            ' WARNING: symplectic Euler is of first order and can report spurious '// &
            'losses at this step, use integmode = 3 or npoiper2 >= ', &
           ceiling(turn*rate/EULER_STEP_RATE), ' (docs/reference/numerical-settings.md)'
    end subroutine check_guiding_centre_step

    !> Choose the step of full orbits and Pauli particles, or stop if npoiper2 is too small
    !> for one of the markers.
    subroutine check_full_orbit_markers
        use gc_step_check, only: MAX_STEP_RATE, max_bounce_rate
        use new_vmec_stuff_mod, only: nper, rmajor
        use params, only: npoiper2, set_steps
        use simple, only: full_orbit_limit, stable_pauli_steps, stop_full_orbit_step
        real(dp) :: z(5, ntestpart), rate
        integer :: i, min_steps, steps, given

        do i = 1, ntestpart
            call ref_to_integ(zstart(1:3, i), z(1:3, i))
            z(4:5, i) = zstart(4:5, i)
        end do
        min_steps = full_orbit_limit(z)
        ! Short macrosteps hold more steps than npoiper2 asks for.
        steps = nint(twopi*1d2*rmajor/dtaumin)
        given = steps
        if (npoiper2 == 0) then
            ! Pauli particles bounce like guiding centres.
            if (orbit_model == ORBIT_CPP_BORIS) then
                rate = max_bounce_rate(nper, 1d2*rmajor)
                min_steps = max(min_steps, ceiling(twopi*1d2*rmajor*rate/MAX_STEP_RATE))
            end if
            steps = automatic_steps(min_steps)
        end if
        if (steps < min_steps) call stop_full_orbit_step(min_steps)
        if (orbit_model == ORBIT_CPP_BORIS) steps = stable_pauli_steps(z, steps)
        if (npoiper2 == 0) then
            call set_steps(steps)
            print '(a,i0)', ' Automatic step: npoiper2 = ', steps
        else if (steps > given) then
            call stop_full_orbit_step(steps)
        end if
        if (swcoll) call set_collision_interval
    end subroutine check_full_orbit_markers

    ! Reject orbit_model values this build does not implement, with a clear message,
    ! before any tracing starts. Only guiding-center (the default symplectic path)
    ! and full orbit (the gyro-resolved Boris pusher) are available here.
    subroutine validate_orbit_model_config
        use params, only: tcut, coord_input, field_input, ORBIT_COORD_BOOZER, &
                          ORBIT_COORD_COILS
        use field_boozer_chartmap, only: is_boozer_chartmap
        use field_file_kind, only: field_file_kind_of, FIELD_FILE_COILS
        use magfie_sub, only: REFCOORDS

        select case (orbit_model)
        case (ORBIT_GC)
            continue
        case (ORBIT_FULL_ORBIT, ORBIT_CPP_BORIS)
            if (class_plot .or. fast_class .or. tcut > 0.0_dp) error stop &
                'orbit_model=ORBIT_FULL_ORBIT does not support orbit classification'
            select case (orbit_coord)
            case (ORBIT_COORD_BOOZER)
                ! The pusher builds B = curl A from the Boozer potential A(s) on the
                ! coord_input geometry, which is consistent only in Boozer angles.
                if (.not. is_boozer_chartmap(coord_input)) error stop &
                    'orbit_coord=1 needs coord_input = a Boozer chartmap'
            case (ORBIT_COORD_COILS)
                if (field_file_kind_of(field_input) /= FIELD_FILE_COILS) error stop &
                    'orbit_coord=2 needs field_input = a coils file'
                if (isw_field_type /= REFCOORDS .or. integmode > 0) error stop &
                    'orbit_coord=2 needs integ_coords=5 and integmode<=0'
            case default
                error stop 'orbit_model=7 and 8 need orbit_coord=1 (Boozer '// &
                    'chartmap) or 2 (coil field in Cartesian position)'
            end select
        case default
            error stop 'unsupported orbit_model (use 0 = guiding-center, '// &
                '7 = full orbit or 8 = classical Pauli particle)'
        end select
    end subroutine validate_orbit_model_config

    !> Reject combinations in which the selected tracing path would silently
    !> skip part of the requested physics.
    subroutine validate_skipped_physics
        use params, only: tcut, wall_input
        use orbit_symplectic_base, only: symplectic_newton_warning_mode

        if (swcoll .and. run_input_kind() == INPUT_SPECTRE) error stop &
            'swcoll is not supported for SPECTRE fields (no collisions are applied)'
        if (len_trim(wall_input) > 0 .and. &
            (tcut > 0.0_dp .or. class_plot .or. fast_class)) error stop &
            'wall_input is not supported with orbit classification (wall is ignored)'
        if (radial_electric_potential_slope /= 0.0_dp .and. integmode > 0 .and. &
            symplectic_newton_warning_mode) error stop &
            'radial_electric_potential_slope needs '// &
            'symplectic_newton_warning_mode=.false. (RK recovery has no potential)'
    end subroutine validate_skipped_physics

    !> Restart pairs old per-marker results with the current start points by
    !> row, so those must be the starts of the first run.
    subroutine validate_restart_starts
        use params, only: restart, deterministic

        if (.not. restart .or. deterministic) return
   if (startmode == 1 .or. startmode == 5 .or. startmode == 7 .or. startmode == 8 .or. &
            run_input_kind() == INPUT_TEST) error stop &
            'restart with random start points needs deterministic=.true.'
    end subroutine validate_restart_starts

    !> trace_orbit counts the weighted losses.
    subroutine validate_loss_limit
        if (max_weighted_loss < 1.0_dp .and. (classification_enabled() .or. &
                                              run_input_kind() == INPUT_SPECTRE)) &
        error stop 'max_weighted_loss needs a run without classifiers and SPECTRE field'
    end subroutine validate_loss_limit

    !> Reject unsupported gpu_mode='production' runs before any field setup.
    subroutine validate_gpu_production_config
        use magfie_sub, only: BOOZER, CANFLUX, MEISS, ALBERT, REFCOORDS
        use orbit_symplectic_base, only: MIDPOINT
        use params, only: field_input, select_rk4_equations

        if (trim(gpu_mode) /= 'production') return
        call resolve_gpu_backend
        if (any(orbit_model == [ORBIT_FULL_ORBIT, ORBIT_CPP_BORIS])) then
            if (.not. whole_traces_suffice() .or. len_trim(wall_input) > 0 .or. &
                run_input_kind() /= INPUT_CHARTMAP) error stop &
                'gpu_mode=production traces full orbits in a Boozer chartmap '// &
                'without wall, orbit output, or classifiers'
            call require_gpu_build
            return
        end if
        if (gpu_method == 'auto') gpu_method = automatic_gpu_method()
        if (all(isw_field_type /= [BOOZER, CANFLUX, MEISS, ALBERT, REFCOORDS]) .or. &
            len_trim(wall_input) > 0 .or. class_plot .or. fast_class .or. &
            ntcut > 0 .or. output_orbits_macrostep .or. orbit_model /= ORBIT_GC) &
            error stop 'gpu_mode=production requires GC loss tracing in Boozer, '// &
            'canonical flux, Meiss, Albert or reference coordinates without '// &
            'wall, orbit output or classifiers'
        if (gpu_method == 'midpoint' .and. isw_field_type == REFCOORDS) error stop &
            "gpu_mode=production needs gpu_method='rk4' in reference coordinates"
        call require_gpu_build
        ! The double-precision path takes over single steps with the same method.
        if (gpu_method == 'midpoint') integmode = MIDPOINT
        if (gpu_method == 'rk4') integmode = RK4
        call select_rk4_equations
        if (any(run_input_kind() == [INPUT_VMEC, INPUT_CHARTMAP])) return
        print *, 'gpu_mode=production: field_input = ', trim(field_input)
        error stop 'gpu_mode=production needs a VMEC file or a Boozer chartmap; '// &
            'coil, SPECTRE and chartmap-coordinate fields are unsupported'
    end subroutine validate_gpu_production_config

    subroutine resolve_gpu_backend
        character(*), parameter :: built = &
#ifdef SIMPLE_ENABLE_METAL
                                   'metal'
#else
        'cuda-native'
#endif

        if (gpu_backend == 'auto') gpu_backend = built
#ifdef SIMPLE_ENABLE_GPU
        if (gpu_backend /= built) error stop &
            'gpu_backend differs from the device of this build'
#endif
    end subroutine resolve_gpu_backend

    subroutine require_gpu_build
#ifndef SIMPLE_ENABLE_GPU
     error stop 'gpu_mode=production requires SIMPLE_ENABLE_CUDA or SIMPLE_ENABLE_METAL'
#endif
    end subroutine require_gpu_build

    subroutine init_field(self, vmec_file, ans_s, ans_tp, amultharm, aintegmode)
        use spectre_fo_field, only: spectre_fo_field_clear
        use field_base, only: magnetic_field_t
        use field, only: field_from_file, is_spectre_file
        use field_gc_tables, only: clear_gc_tables
        use field_gc_tables_input, only: build_gc_tables_from_file
        use field_boozer_chartmap, only: boozer_chartmap_field_t, is_boozer_chartmap
        use boozer_chartmap, only: set_boozer_chartmap_spline_orders, &
                                   load_boozer_from_chartmap
        use timing, only: print_phase_time
        use magfie_sub, only: TEST, CANFLUX, VMEC, BOOZER, MEISS, ALBERT, &
                              REFCOORDS, SPECTRE, set_magfie_refcoords_field, &
                              move_magfie_refcoords_field, gc_tables
#ifdef SIMPLE_ENABLE_VMECPP
        use magfie_sub, only: VMECPP
#endif
        use field_splined, only: splined_field_t, create_splined_field
        use field_vmec, only: vmec_field_t
        use reference_coordinates, only: init_reference_coordinates, ref_coords
        use params, only: coord_input, field_input, wall_input, wall_units, &
                          ORBIT_COORD_COILS
        use orbit_fo_coils, only: fo_coils_init
        use field_can_mod, only: set_refcoords_transform
        use libneo_coordinates, only: vmec_coordinate_system_t
        use new_vmec_stuff_mod, only: nper
        use orbit_symplectic_base, only: sympl_rmax
        use field_can_meiss, only: set_meiss_line_cut

        character(*), intent(in) :: vmec_file
        type(tracer_t), intent(inout) :: self
        integer, intent(in) :: ans_s, ans_tp, amultharm, aintegmode
        class(magnetic_field_t), allocatable :: field_temp
        class(magnetic_field_t), allocatable :: field_splined_vmec
        character(:), allocatable :: vmec_equilibrium_file
        logical :: use_boozer_chartmap, use_spectre, use_vmecpp
        real(dp) :: coil_field_error

        ! Release the previous FO and guiding-centre tables when a library run
        ! changes fields.
        call spectre_fo_field_clear
        call clear_gc_tables(gc_tables)
        self%integmode = aintegmode
        ! Reset the default domain when a library run changes field backend.
        sympl_rmax = 1.0_dp
        map_boundary_exit_code = ORBIT_EXIT_LCFS
        chart_boundary_kind_effective = 'lcfs'
        invariant_edge_radius = 1.0_dp
        ! Drop a chart left by a previous library run; canonical fields set their own.
        if (allocated(ref_coords)) deallocate (ref_coords)
        call set_refcoords_transform(.false.)

        ! Check if field_input is a Boozer chartmap or SPECTRE file (no VMEC needed)
        use_boozer_chartmap = .false.
        use_spectre = .false.
        use_vmecpp = is_vmecpp_input(vmec_file)
        if (len_trim(field_input) > 0 .and. .not. use_vmecpp) then
            use_spectre = is_spectre_file(field_input)
            if (.not. use_spectre) use_boozer_chartmap = is_boozer_chartmap(field_input)
        end if

        ! TEST field is analytic - no VMEC or field files needed
        if (isw_field_type == TEST) then
            invariant_edge_radius = 0.5_dp
            self%fper = twopi ! Full torus for analytic tokamak
            call print_phase_time('TEST field mode - no input files required')
        else if (use_vmecpp) then
#ifdef SIMPLE_ENABLE_VMECPP
            block
                use field_vmecpp, only: get_vmecpp_metadata, open_vmecpp_geometry
                use new_vmec_stuff_mod, only: rmajor
                integer :: nper_vmecpp
                call open_vmecpp_geometry(vmec_file)
                call get_vmecpp_metadata(nper_vmecpp, rmajor)
                nper = nper_vmecpp
                self%fper = twopi/real(nper, dp)
                isw_field_type = VMECPP
            end block
            call print_phase_time('VMEC++ direct geometry initialization completed')
#else
            error stop 'SIMPLE was built without SIMPLE_ENABLE_VMECPP'
#endif
        else if (use_spectre) then
            call init_spectre_field(self)
            call print_phase_time('SPECTRE field loading completed')
        else if (use_boozer_chartmap) then
            call set_boozer_chartmap_spline_orders(ans_s, ans_tp)
            ! Boozer chartmap: file-based, no VMEC initialization needed
            call init_reference_coordinates(coord_input)
            call print_phase_time('Reference coordinate system '// &
                                  'initialization completed')

            block
                use libneo_coordinates, only: chartmap_coordinate_system_t
                select type (cs => ref_coords)
                class is (chartmap_coordinate_system_t)
                    self%fper = twopi/real(cs%num_field_periods, dp)
                class default
                    self%fper = twopi
                end select
            end block

            call init_stl_wall_if_enabled(coord_input)
            call print_phase_time('STL wall initialization completed')

            if (self%integmode >= 0) then
                call field_from_file(field_input, field_temp)
                call print_phase_time('Boozer chartmap field loading completed')
            end if
        else
            vmec_equilibrium_file = select_vmec_equilibrium_file(vmec_file, &
                                                                 field_input, &
                                                                 coord_input)
            call init_vmec(vmec_equilibrium_file, ans_s, ans_tp, amultharm, &
                           self%fper)
            call print_phase_time('VMEC initialization completed')

            call init_reference_coordinates(coord_input)
            call print_phase_time('Reference coordinate system '// &
                                  'initialization completed')

            call init_stl_wall_if_enabled(coord_input)
            call print_phase_time('STL wall initialization completed')

            if (self%integmode >= 0) then
                if (trim(field_input) == '') then
                    print *, 'simple_main.init_field: field_input must be set (see ', &
                        'params.apply_config_aliases)'
                    error stop
                end if

                if (use_gc_tables(trim(field_input), self%integmode)) then
                    call build_gc_tables_from_file(trim(field_input), ref_coords, &
                                                   gc_tables)
                    call print_phase_time('Guiding-centre field tables completed')
                    return
                end if
                if (self%integmode > 0 .and. &
                    (isw_field_type == MEISS .or. isw_field_type == ALBERT)) then
                    call field_from_file(field_input, field_temp, &
                                         [canonical_grid_nr, canonical_grid_ntheta, &
                                          canonical_grid_nphi])
                else
                    call field_from_file(field_input, field_temp)
                end if
                call print_phase_time('Field from file loading completed')

                if (isw_field_type == REFCOORDS) then
                    ! Both branches spline on rho = sqrt(s), while start.dat and
                    ! all output hold VMEC s.
                    select type (ref_coords)
                    class is (vmec_coordinate_system_t)
                        call set_refcoords_transform(.true.)
                    end select
                    select type (field_temp)
                    type is (splined_field_t)
                        continue
                    type is (vmec_field_t)
                        block
                            type(splined_field_t), allocatable :: splined_vmec
                            allocate (splined_vmec)
                            call create_splined_field(field_temp, ref_coords, &
                                                      splined_vmec)
                            call move_alloc(splined_vmec, field_splined_vmec)
                        end block
                    class default
                        print *, &
                            'simple_main.init_field: REFCOORDS requires '// &
                            'a splined field'
                        print *, &
                            'Supported inputs: coils, a field on the coord_input', &
                            ' chartmap, or VMEC wout (splined onto coord_input)'
                        error stop
                    end select
                    if (allocated(field_splined_vmec)) then
                        call move_magfie_refcoords_field(field_splined_vmec)
                    else
                        call move_magfie_refcoords_field(field_temp)
                    end if
                    if (orbit_model /= ORBIT_GC .and. &
                        orbit_coord == ORBIT_COORD_COILS) then
                        select type (ref_coords)
                        class is (vmec_coordinate_system_t)
                            call fo_coils_init(field_input, nper, coil_field_error)
                        class default
                            error stop 'orbit_coord=2 needs coord_input = a VMEC file'
                        end select
                        call print_phase_time('Cartesian coil field completed')
                    end if
                end if
            end if
        end if

        if (self%integmode > 0) then
            select case (isw_field_type)
            case (VMEC)
                error stop &
                    'Symplectic guiding-center integrators require '// &
                    'canonical field representation (set integ_coords to TEST, '// &
                    'CANFLUX, BOOZER, MEISS, ALBERT, or SPECTRE)'
            case (TEST, CANFLUX, BOOZER, MEISS, ALBERT, SPECTRE)
                continue
            case default
                error stop &
                    'Unknown canonical field type for symplectic guiding-center '// &
                    'integrator'
            end select
        end if

        if (isw_field_type == TEST) then
            ! TEST field is fully analytic - no field file needed
            call init_field_can(isw_field_type, n_r=canonical_grid_nr, &
                                n_th=canonical_grid_ntheta, n_phi=canonical_grid_nphi, &
                                transformation_relerr=canonical_ode_relerr)
            call print_phase_time('Canonical field initialization completed')
        else if (isw_field_type == CANFLUX .or. isw_field_type == BOOZER .or. &
                 isw_field_type == MEISS .or. isw_field_type == ALBERT) then
            call set_meiss_line_cut(wall_enabled .and. (isw_field_type == MEISS .or. &
                                                        isw_field_type == ALBERT))
            call init_field_can(isw_field_type, field_temp, canonical_grid_nr, &
                                canonical_grid_ntheta, canonical_grid_nphi, &
                                canonical_ode_relerr)
            if (wall_enabled .and. (isw_field_type == MEISS .or. &
                                    isw_field_type == ALBERT)) &
                call check_meiss_cuts_behind_wall
            if (isw_field_type == BOOZER .or. &
                isw_field_type == CANFLUX) then
                call set_magfie_refcoords_field(field_temp)
            end if
            call print_phase_time('Canonical field initialization completed')
        end if
    end subroutine init_field

    !> Meiss lines may end where h_phi nearly vanishes (field_can_meiss r_cut).
    !> Count the lines that do not cross the wall before their last valid node:
    !> markers reach their ends only through openings of the wall.
    subroutine check_meiss_cuts_behind_wall
        use field_can_meiss, only: meiss_cut_lines, integ_to_ref_meiss
        use reference_coordinates, only: ref_coords
        use stl_wall_intersection, only: stl_wall_first_hit_segment

        integer :: n_lines, k, i, n_open
        integer, allocatable :: n_nodes(:)
        real(dp), allocatable :: nodes(:, :, :)
        real(dp) :: xref(3), x0(3), x1(3), hit_m(3)
        logical :: hit
        logical, allocatable :: crossed(:)

        call meiss_cut_lines(n_lines, n_nodes, nodes)
        allocate (crossed(n_lines), source=.false.)
        !$omp parallel do private(k, i, xref, x0, x1, hit, hit_m) schedule(dynamic)
        do k = 1, n_lines
            call integ_to_ref_meiss(nodes(:, 1, k), xref)
            call ref_coords%evaluate_cart(xref, x0)
            do i = 2, n_nodes(k)
                call integ_to_ref_meiss(nodes(:, i, k), xref)
                call ref_coords%evaluate_cart(xref, x1)
                call stl_wall_first_hit_segment(wall, x0*chartmap_cart_scale_to_m, &
                                                x1*chartmap_cart_scale_to_m, hit, hit_m)
                if (hit) then
                    crossed(k) = .true.
                    exit
                end if
                x0 = x1
            end do
        end do
        !$omp end parallel do
        n_open = count(.not. crossed)
        print '(a,i0,a,i0,a)', ' Meiss coordinates: ', n_lines - n_open, &
            ' radial lines end behind the wall, ', n_open, &
            ' before it (markers beyond stop as numerical domain exits)'
    end subroutine check_meiss_cuts_behind_wall

    !> A marker beyond the end of a Meiss radial line (field_can_meiss r_cut)
    !> has left the domain of the canonical coordinates.
    logical function outside_meiss_domain(z) result(outside)
        use field_can_meiss, only: beyond_meiss_cut
        use field_can_albert, only: albert_to_meiss
        use magfie_sub, only: MEISS
        real(dp), intent(in) :: z(:)
        real(dp) :: xmeiss(3)

        outside = .false.
        if (isw_field_type == MEISS) then
            outside = beyond_meiss_cut(z(1:3))
        else if (isw_field_type == ALBERT) then
            call albert_to_meiss(z(1:3), xmeiss)
            outside = beyond_meiss_cut(xmeiss)
        end if
    end function outside_meiss_domain

    !> The guiding-centre tables replace the splined field for RK
    !> guiding-centre orbits in reference coordinates when field_input is a coil
    !> file or a frozen-current field (libneo frozen_current.x field_file);
    !> symplectic schemes and full orbits need the vector potential.
    logical function use_gc_tables(path, integ_mode)
        use field_gc_tables_input, only: gc_tables_apply
        use magfie_sub, only: REFCOORDS
        use reference_coordinates, only: ref_coords
        character(*), intent(in) :: path
        integer, intent(in) :: integ_mode

        use_gc_tables = .false.
        if (isw_field_type /= REFCOORDS .or. integ_mode > 0) return
        if (orbit_model /= ORBIT_GC) return
        use_gc_tables = gc_tables_apply(path, ref_coords)
    end function use_gc_tables

    logical function is_vmecpp_input(path)
        character(*), intent(in) :: path
        integer :: length

        length = len_trim(path)
        is_vmecpp_input = length >= 5
        if (is_vmecpp_input) is_vmecpp_input = path(length - 4:length) == '.json'
    end function is_vmecpp_input

    subroutine init_spectre_field(self)
        !> VMEC-free SPECTRE setup. Mirrors the Boozer-chartmap precedent: no
        !> init_vmec; the equilibrium globals nper and rmajor are taken from the
        !> SPECTRE file so stevvo and params_init produce a consistent
        !> dphi/dtaumin/fper. rmajor is the m=0,n=0 R harmonic of the outermost
        !> interface (SI meters); stevvo scales it to cm. For integmode > 0 the
        !> per-volume Meiss canonical coordinates are built here (#439).
        use field_spectre, only: spectre_field_t, create_spectre_field
        use field_can_spectre, only: set_spectre_construction_grid
        use magfie_sub, only: set_magfie_spectre_field, SPECTRE
        use new_vmec_stuff_mod, only: nper, rmajor
        use util, only: twopi
        use params, only: field_input, spectre_ncon_r, spectre_ncon_th, &
                          spectre_ncon_phi, spectre_ncon_order, &
                          spectre_ncon_ode_max_steps
        use params, only: spectre_ncon_ode_relerr
        use timing, only: print_phase_time
        use orbit_symplectic_base, only: sympl_rmax
        use spectre_fo_hybrid, only: spectre_fo_configure
        use params, only: spectre_fo_tolerance, spectre_fo_grid, spectre_outer_loss, &
                          spectre_fo_jump_tol

        type(tracer_t), intent(inout) :: self

        type(spectre_field_t) :: sf
        integer :: ierr, ii
        real(dp) :: r00

        call create_spectre_field(sf, field_input, ierr)
        if (ierr /= 0) then
            print *, 'init_spectre_field: create_spectre_field failed for ', &
                trim(field_input), ' (ierr = ', ierr, ')'
            error stop
        end if
        if (sf%data%Mvol > 1 .and. integmode <= 0 .and. &
            .not. generate_start_only) error stop &
      'multi-volume SPECTRE tracing requires integmode > 0 and crossing_level = 3; '// &
            'see docs/development/design/spectre-rejected-interface-models.md'
        call set_magfie_spectre_field(sf)

        ! Shared by simple.x and simple_api, before any parallel tracing.
        call spectre_fo_configure(spectre_fo_tolerance, spectre_fo_grid, &
                                  trim(spectre_outer_loss) == 'particle', &
                                  spectre_fo_jump_tol)

        r00 = 0.0d0
        do ii = 1, sf%data%mn
            if (sf%data%im(ii) == 0) then
                if (sf%data%in(ii) == 0) then
                    r00 = sf%data%Rbc(ii, sf%data%Mvol)
                end if
            end if
        end do
        if (r00 <= 0.0d0) error stop &
            'init_spectre_field: no positive m=0,n=0 R harmonic on outer interface'

        nper = sf%data%Nfp
        rmajor = r00
        self%fper = twopi/real(sf%data%Nfp, dp)

        print *, 'SPECTRE field: Nfp = ', sf%data%Nfp, ' Mvol = ', sf%data%Mvol, &
            ' rmajor = ', rmajor, ' m'

        if (self%integmode > 0) then
            ! Allow Newton trials beyond every volume, including the outer edge.
            ! Physical loss is localized at rho_g = Mvol by the event handler.
            sympl_rmax = real(sf%data%Mvol + 1, dp)
            call set_spectre_construction_grid(spectre_ncon_r, spectre_ncon_th, &
                                               spectre_ncon_phi, spectre_ncon_order, &
                                               spectre_ncon_ode_max_steps, &
                                               spectre_ncon_ode_relerr)
            call init_field_can(SPECTRE, sf)
            call print_phase_time('SPECTRE per-volume canonical construction completed')
        end if
    end subroutine init_spectre_field

    subroutine init_stl_wall_if_enabled(coord_file)
        character(len=*), intent(in) :: coord_file

        type(chartmap_metadata_t) :: meta
        character(len=16) :: units

        wall_enabled = .false.
        map_boundary_exit_code = ORBIT_EXIT_LCFS
        chart_boundary_kind_effective = 'lcfs'
        chartmap_cart_scale_to_m = -1.0d0
        wall_query_rho_lcfs = -1.0d0
        reference_rho_lcfs = 1.0_dp

        if (.not. allocated(ref_coords)) then
            if (len_trim(wall_input) == 0) return
            error stop "wall_input set but reference coordinates not initialized"
        end if

        select type (ref_coords)
        class is (chartmap_coordinate_system_t)
            call read_chartmap_metadata(coord_file, meta)
            chartmap_cart_scale_to_m = meta%cart_scale_to_m
            select case (trim(chart_boundary_kind))
            case ('auto')
                if (abs(meta%rho_lcfs - 1d0) <= 1d-12) then
                    map_boundary_exit_code = ORBIT_EXIT_LCFS
                    chart_boundary_kind_effective = 'lcfs'
                else
                    map_boundary_exit_code = ORBIT_EXIT_NUMERICAL_DOMAIN
                    chart_boundary_kind_effective = 'domain'
                end if
            case ('lcfs')
                map_boundary_exit_code = ORBIT_EXIT_LCFS
                chart_boundary_kind_effective = 'lcfs'
            case ('wall')
                map_boundary_exit_code = ORBIT_EXIT_WALL
                chart_boundary_kind_effective = 'wall'
            case ('domain')
                map_boundary_exit_code = ORBIT_EXIT_NUMERICAL_DOMAIN
                chart_boundary_kind_effective = 'domain'
            end select
            if (meta%rho_lcfs > 0.0_dp .and. meta%rho_lcfs <= 1.0_dp) then
                invariant_edge_radius = meta%rho_lcfs**2
                reference_rho_lcfs = meta%rho_lcfs
            end if
        class default
            if (len_trim(wall_input) == 0) return
            error stop "wall_input requires chartmap reference coordinates"
        end select

        if (len_trim(wall_input) == 0) return

        ! A straight chord can falsely cross an exterior wall before the orbit
        ! leaves the plasma. Facets inside the flux surface need earlier queries.
        wall_query_rho_lcfs = meta%rho_lcfs
        if (wall_query_min_rho >= 0.0_dp) wall_query_rho_lcfs = wall_query_min_rho

        units = adjustl(wall_units)
        select case (trim(units))
        case ("m", "M")
            call stl_wall_init(wall, trim(wall_input), 1.0d0)
        case ("mm", "MM")
            call stl_wall_init(wall, trim(wall_input), 1.0d-3)
        case default
            print *, "init_stl_wall_if_enabled: invalid wall_units=", trim(wall_units)
            error stop "wall_units must be m or mm"
        end select

        wall_enabled = .true.
    end subroutine init_stl_wall_if_enabled

    !> The first of field_file and coord_file that holds an equilibrium (VMEC wout,
    !> DESC or GVEC), else the default.
    function select_vmec_equilibrium_file(vmec_file_default, field_file, coord_file) &
        result(vmec_file)
        character(*), intent(in) :: vmec_file_default
        character(*), intent(in) :: field_file
        character(*), intent(in) :: coord_file
        character(:), allocatable :: vmec_file

        if (is_equilibrium(field_file)) then
            vmec_file = trim(field_file)
        else if (is_equilibrium(coord_file)) then
            vmec_file = trim(coord_file)
        else
            vmec_file = trim(vmec_file_default)
        end if
    end function select_vmec_equilibrium_file

    logical function is_equilibrium(filename)
        use libneo_coordinates, only: detect_refcoords_file_type, &
                                      refcoords_file_vmec_wout
        character(*), intent(in) :: filename
        integer :: file_type, ierr
        character(len=2048) :: message

        is_equilibrium = .false.
        if (len_trim(filename) == 0) return
        call detect_refcoords_file_type(trim(filename), file_type, ierr, message)
        is_equilibrium = ierr == 0 .and. file_type == refcoords_file_vmec_wout
    end function is_equilibrium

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

        trace_steps = sum(int(ntau_macro(2:ntimstep), 8))
        if (simd_tracing_applies() .or. fo_simd_tracing_applies()) then
            call trace_parallel_simd(norb, traced)
            if (traced) return
        end if
        if (trim(gpu_mode) == 'production') error stop 'gpu_mode=production needs '// &
            'quintic splines for guiding centres, orbit_coord=1 for full orbits, '// &
            "cpu_method='midpoint', no radial electric field and with collisions "// &
            "collision_scheme='adaptive' and profiles over the radius"

        !$omp parallel firstprivate(norb) private(traj, times, i)
        allocate (traj(5, ntimstep), times(ntimstep))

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

            call trace_orbit(norb, i, traj, times)

            if (output_orbits_macrostep) then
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

    !> Runs that trace losses only with the midpoint rule or RK4 can take the vectorised
    !> steps.
    logical function simd_tracing_applies() result(applies)
        use params, only: cpu_method
        use magfie_sub, only: BOOZER, CANFLUX, MEISS, REFCOORDS
        use orbit_symplectic_base, only: MIDPOINT
        use params, only: ORBIT_COORD_CARTESIAN
        use field_can_meiss, only: any_line_cut
        use spline_field, only: field_is_quintic

        applies = cpu_method == 'midpoint' .and. orbit_model == ORBIT_GC .and. &
               (fixed_step_method() == MIDPOINT .or. fixed_step_method() == RK4) .and. &
                  any(isw_field_type == [CANFLUX, BOOZER, MEISS, ALBERT, REFCOORDS])
        if (gc_rk4_general) applies = applies .and. orbit_coord /= ORBIT_COORD_CARTESIAN
        if (.not. applies) return
        applies = whole_traces_suffice() .and. radial_electric_potential_slope == 0.0_dp
        if (any(isw_field_type == [MEISS, ALBERT])) &
            applies = applies .and. .not. any_line_cut
        if (applies) applies = field_is_quintic()
    end function simd_tracing_applies

    !> Full orbits and Pauli particles in the Boozer field.
    logical function fo_simd_tracing_applies() result(applies)
        use orbit_fo_tracer, only: fo_simd_supported
        use params, only: cpu_method, orbit_coord, ORBIT_COORD_BOOZER

        applies = cpu_method == 'midpoint' .and. &
                  any(orbit_model == [ORBIT_FULL_ORBIT, ORBIT_CPP_BORIS]) .and. &
                  orbit_coord == ORBIT_COORD_BOOZER
        if (applies) applies = whole_traces_suffice()
        if (applies) applies = fo_simd_supported()
    end function fo_simd_tracing_applies

    !> True if nothing acts on or records the markers between the start and the end.
    logical function whole_traces_suffice()
        whole_traces_suffice = .not. (wall_enabled .or. &
                                      output_orbits_macrostep .or. &
                                      classification_enabled() .or. &
                                      nbi_tally_enabled .or. ntv_tally_enabled)
       if (swcoll) whole_traces_suffice = whole_traces_suffice .and. vector_collisions()
    end function whole_traces_suffice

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

        nsteps = sum(ntau_macro(2:ntimstep))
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

    integer(8) function next_pilot(self, lane) result(nsteps)
        use new_vmec_stuff_mod, only: nper
        use orbit_fo_tracer, only: marker_of_state
        class(pilot_t), intent(inout) :: self
        integer, intent(in) :: lane
        real(dp) :: z(5)
        integer :: k

        do
            !$omp atomic capture
            last_started = last_started + 1
            k = last_started
            !$omp end atomic
            nsteps = 0
            if (k > size(pilot_marker)) return
            if (pilot_on(k)) exit
        end do
        nsteps = pilot_steps
        self%marker(lane) = k
        self%recoveries(lane) = 0
        associate (orbit => self%orbit(lane), pilot => pilot_marker(k))
            orbit%fper = twopi/nper
            call ref_to_integ(zstart(1:3, pilot%index), z(1:3))
            z(4:5) = zstart(4:5, pilot%index)
            if (orbit_model /= ORBIT_GC) then
                call init_fo(orbit%fo, z, dtaumin)
                if (pilot_from_start) pilot%fo = marker_of_state(orbit%fo, 0_8)
                self%fo(lane) = pilot%fo
            else if (gc_rk4_general) then
                if (pilot_from_start) pilot%gc = general_marker(z, 0_8)
                self%gc(lane) = pilot%gc
            else
              call init_sympl(orbit%si, orbit%f, z, dtaumin, dtaumin, relerr, integmode)
                if (pilot_from_start) pilot%gc = gc_marker_t(z=orbit%si%z, &
                  pth=orbit%f%pth, mu=orbit%f%mu, ro0=orbit%f%ro0, dt=orbit%si%dt, id=0)
                self%gc(lane) = pilot%gc
            end if
            if (pilot_from_start) then
                pilot%energy_start = pilot_energy(self, lane)
                pilot%energy = pilot%energy_start
            end if
        end associate
    end function next_pilot

    subroutine finish_pilot(self, lane, steps)
        class(pilot_t), intent(inout) :: self
        integer, intent(in) :: lane
        integer(8), intent(in) :: steps

        associate (k => self%marker(lane))
            pilot_marker(k)%energy = pilot_energy(self, lane)
            pilot_on(k) = steps == pilot_steps
            if (orbit_model == ORBIT_GC) then
                pilot_marker(k)%gc = self%gc(lane)
            else
                pilot_marker(k)%fo = self%fo(lane)
            end if
        end associate
    end subroutine finish_pilot

    logical function pilot_ends(self) result(ends)
        class(pilot_t), intent(in) :: self

        ends = .false.
    end function pilot_ends

    !> Energy of the marker on a lane in any unit.
    real(dp) function pilot_energy(self, lane) result(energy)
        use orbit_fo_boris, only: fo_to_gc
        use orbit_fo_tracer, only: state_of_marker
        class(pilot_t), intent(inout) :: self
        integer, intent(in) :: lane
        real(dp) :: z(5), bmod
        integer :: status

        associate (orbit => self%orbit(lane))
            if (orbit_model /= ORBIT_GC) then
                call state_of_marker(self%fo(lane), orbit%fo)
                call fo_to_gc(orbit%fo, z(1), z(2), z(3), z(4), status, bmod)
                energy = 0.5_dp*orbit%fo%mass*sum(orbit%fo%v**2)
                if (orbit_model == ORBIT_CPP_BORIS) energy = energy + orbit%fo%mu*bmod
            else
                if (gc_rk4_general) then
                    z = general_coordinates(self%gc(lane))
                else
                    call take_marker(orbit, self%gc(lane))
                    call to_standard_z_coordinates(orbit, z)
                end if
                energy = z(4)**2
            end if
        end associate
    end function pilot_energy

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

    !> The marker of the explicit step whose momentum is the parallel velocity, in the
    !> normalization of init_sympl.
    function general_marker(z, id) result(marker)
        use orbit_tracer, only: gc_marker_t
        use parmot_mod, only: ro0
        real(dp), intent(in) :: z(5)
        integer(8), intent(in) :: id
        type(gc_marker_t) :: marker

        marker = gc_marker_t(z=[z(1:3), z(4)*z(5)*sqrt2], pth=0.0_dp, &
                             mu=z(4)**2*(1.0_dp - z(5)**2)/compute_bmod(z(1:3)), &
                             ro0=ro0/sqrt2, dt=dtaumin/sqrt2, id=id)
    end function general_marker

    function general_coordinates(marker) result(z)
        type(gc_marker_t), intent(in) :: marker
        real(dp) :: z(5)

        z(1:3) = marker%z(1:3)
        z(4) = sqrt(marker%mu*compute_bmod(z(1:3)) + 0.5_dp*marker%z(4)**2)
        z(5) = marker%z(4)/(z(4)*sqrt2)
    end function general_coordinates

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

    !> The state of a marker of the vectorised steps in the double-precision path.
    subroutine take_marker(orbit, marker)
        use field_can_mod, only: evaluate, get_derivatives
        use orbit_symplectic, only: settle_symplectic_radius
        type(tracer_t), intent(inout) :: orbit
        type(gc_marker_t), intent(in) :: marker

        orbit%si%z = marker%z
        orbit%f%mu = marker%mu
        if (integmode == RK4) then
            call evaluate(orbit%f, marker%z(1), marker%z(2), marker%z(3), 0)
            call get_derivatives(orbit%f, marker%z(4))
            orbit%si%energy = orbit%f%H
        else
            call settle_symplectic_radius(orbit%si, orbit%f, marker%pth)
        end if
    end subroutine take_marker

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

    !> Take the interval of a failed symplectic step from si_start and f_start with the
    !> adaptive Runge-Kutta method and keep the magnetic moment and the momentum. status is
    !> 0 for a step that the symplectic scheme can continue, 1 for a boundary event at z
    !> after `fraction` of the step, and 2 for a failure.
    subroutine recover_step(orbit, si_start, f_start, z, fraction, status, &
                            reference_boundary)
        use alpha_lifetime_sub, only: orbit_timestep_axis
        type(tracer_t), intent(inout) :: orbit
        type(symplectic_integrator_t), intent(in) :: si_start
        type(field_can_t), intent(in) :: f_start
        real(dp), intent(out) :: z(5), fraction
        integer, intent(out) :: status
        logical, intent(out) :: reference_boundary
        real(dp) :: z_start(5), z_end(5)

        call symplectic_recovery_coordinates(si_start, f_start, z_start)
        z = z_start
        call orbit_timestep_axis(z, dtaumin, dtaumin, relerr, status, &
                                 RK_RECOVERY_STEP_LIMIT)
        z_end = z
        call validate_rk_step_or_reference_boundary(z_start, z_end, orbit%fper, &
                                 si_start%pabs, z, fraction, status, reference_boundary)
        if (status == 1 .and. .not. reference_boundary) then
            z_end = z
            call locate_validated_lcfs(z_start, z_end, orbit%fper, z, fraction, status)
        end if
        if (status /= 0) return
        call reseed_recovery_sympl(orbit%si, orbit%f, z, si_start%pabs)
        call count_event(EVT_SYMPLECTIC_RK_RECOVERY)
    end subroutine recover_step

    !> True once the weighted losses end the trace of all markers.
    logical function loss_limit_reached(self) result(reached)
        class(worker_t), intent(in) :: self
        reached = weighted_losses() > max_weighted_loss
    end function loss_limit_reached

    real(dp) function weighted_losses()
        !$omp atomic read
        weighted_losses = weighted_loss
    end function weighted_losses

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
        if (steps < sum(ntau_macro(2:ntimstep)) .and. times_lost(self%marker(lane)) > &
           (real(steps, dp) + 1.5_dp)*dtaumin/v0) call count_event(EVT_LEFT_VECTOR_PATH)
        call progress_tick
    end subroutine finish_marker

    subroutine validate_mpi_config
        ! Several ranks write no per-particle files while tracing; rank 0
        ! writes all results once they are gathered.
        use params, only: restart

        if (mpi_ranks == 1) return
        if (ntestpart < mpi_ranks) &
            error stop 'MPI: ntestpart must be at least the number of ranks'
        if (output_orbits_macrostep .or. class_plot .or. restart) &
            error stop 'MPI with several ranks does not support orbit output, '// &
            'class_plot or restart'
        ! Each rank would stop on the losses of its own particles.
        if (max_weighted_loss < 1.0_dp) &
            error stop 'MPI with several ranks needs max_weighted_loss >= 1'
    end subroutine validate_mpi_config

    subroutine gather_results
        ! Rank 0 receives the per-particle results of every rank and the sums
        ! of the per-time-step counters.
        use params, only: class_passing, class_lost
        use nbi_torque, only: nbi_tally_reduce

        if (mpi_ranks == 1) return
        call mpi_gather_r64(zend, size(zend, 1), ntestpart)
        call mpi_gather_r64(times_lost, 1, ntestpart)
        call mpi_gather_r64(trap_par, 1, ntestpart)
        call mpi_gather_r64(perp_inv, 1, ntestpart)
        call mpi_gather_r64(boundary_event_radial_residual, 1, ntestpart)
        call mpi_gather_r64(boundary_event_time_width, 1, ntestpart)
        call mpi_gather_int(orbit_exit_code, 1, ntestpart)
        if (allocated(orbit_warning_hold_count)) then
            call mpi_gather_int(orbit_warning_hold_count, 1, ntestpart)
            call mpi_gather_int(orbit_first_warning_step, 1, ntestpart)
            call mpi_gather_int(orbit_terminal_exit_code, 1, ntestpart)
            call mpi_gather_r64(orbit_terminal_time, 1, ntestpart)
        end if
        call mpi_gather_int(iclass, 3, ntestpart)
        call mpi_gather_r64(class_scores, size(class_scores, 1), ntestpart)
        call gather_logical(class_passing)
        call gather_logical(class_lost)
        call mpi_gather_int(wall_hit_triangle, 1, ntestpart)
        block
            integer, allocatable :: hit(:)
            hit = int(wall_hit)
            call mpi_gather_int(hit, 1, ntestpart)
            wall_hit = int(hit, kind(wall_hit))
        end block
        call mpi_gather_r64(wall_hit_cart, 3, ntestpart)
        call mpi_gather_r64(wall_hit_normal_cart, 3, ntestpart)
        call mpi_gather_r64(wall_hit_cos_incidence, 1, ntestpart)
        call mpi_gather_r64(wall_hit_angle_rad, 1, ntestpart)
        call mpi_reduce_sum_r64(confpart_pass, ntimstep)
        call mpi_reduce_sum_r64(confpart_trap, ntimstep)
        call mpi_reduce_sum_int(unresolved_orbits, ntimstep)
        if (nbi_tally_enabled) call nbi_tally_reduce()
    contains
        subroutine gather_logical(a)
            logical, intent(inout) :: a(:)
            integer, allocatable :: b(:)

            b = merge(1, 0, a)
            call mpi_gather_int(b, 1, ntestpart)
            a = b /= 0
        end subroutine gather_logical
    end subroutine gather_results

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

    subroutine print_parameters
        print *, 'tau: ', dtau, dtaumin, min(dabs(mod(dtau, dtaumin)), &
                                             dabs(mod(dtau, dtaumin) - &
                                                  dtaumin))/dtaumin, ntau
        print *, 'v0 = ', v0
    end subroutine print_parameters

    subroutine read_profiles_config(config_file)
        use simple_profiles, only: read_profiles

        character(*), intent(in) :: config_file

        call read_profiles(config_file)
    end subroutine read_profiles_config

    subroutine init_collisions
        use profile_radius, only: init_profile_radius, profile_s_of_radius
        use params, only: am1, am2, Z1, Z2, particle_energy_eV_effective, &
                          collision_model, nu_star_standard, lorentz_major_radius_cm, &
                          lorentz_iota, lorentz_nu, dchichi, slowrate, &
                        dchichi_norm, slowrate_norm, v0, m_ion, n_e, collision_scheme, &
                          run_seed
        use simple_profiles, only: get_plasma_params

        real(dp) :: v0_coll, ealpha
        real(dp) :: densi1, densi2, tempi1, tempi2, tempe

        ealpha = particle_energy_eV_effective
        collision_kind = COLLISIONS_FULL
        full_operator_mode = 1
        if (trim(collision_model) == 'full_no_pitch') full_operator_mode = 2
        if (trim(collision_model) == 'pitch_only') full_operator_mode = 4
        if (trim(collision_model) == 'drag_only') full_operator_mode = 3
        collisions_of_s%seed = run_seed()
        if (trim(collision_model) == 'lorentz_nustar') then
            collision_kind = COLLISIONS_LORENTZ_NUSTAR
            call configure_lorentz_nustar(nu_star_standard, &
                                          lorentz_major_radius_cm, lorentz_iota, v0)
            lorentz_nu = nu_star_standard*abs(lorentz_iota)*v0 &
                         /lorentz_major_radius_cm
            dchichi = lorentz_nu
            slowrate = 0.0_dp
            dchichi_norm = lorentz_nu/v0
            slowrate_norm = 0.0_dp
            collisions_of_s%mode = COLLISIONS_LORENTZ
            collisions_of_s%lorentz_rate = lorentz_dhh
            call tabulate_collisions(same_radius, background_of_s, collisions_of_s)
            collisions_of_radius = collisions_of_s
            return
        end if
        call get_plasma_params(0.0_dp, tempe, tempi1, tempi2, densi1, densi2)
        tempe = max(tempe, 1.0_dp)
        tempi1 = max(tempi1, 1.0_dp)
        tempi2 = max(tempi2, 1.0_dp)
        densi1 = densi1*1.0d-6
        densi2 = densi2*1.0d-6

        call loacol_alpha(am1, am2, Z1, Z2, densi1, densi2, tempi1, tempi2, tempe, &
                          ealpha, v0_coll, dchichi, slowrate, dchichi_norm, &
                          slowrate_norm, m_ion, real(n_e, dp))

        if (abs(v0_coll - v0) > 1d-6) then
            error stop 'simple_main.init_collisions: v0_coll != v0'
        end if

        call init_collision_profiles(am1, am2, Z1, Z2, ealpha, v0, &
                                     m_ion, real(n_e, dp))
        call init_profile_radius
        collisions_of_s%mode = full_operator_mode
        collisions_of_s%thermal_stop = thermal_stop_factor
        call tabulate_collisions(same_radius, background_of_s, collisions_of_s)
        if (.not. vector_collisions()) return
        collisions_of_radius = collisions_of_s
        if (orbit_model == ORBIT_GC) then
            call tabulate_collisions(profile_s_of_radius, background_of_radius, &
                                     collisions_of_radius)
        else
            call tabulate_collisions(square, background_of_radius, collisions_of_radius)
        end if
    end subroutine init_collisions

    !> The collisions act after every collision_interval steps, by default 16 times per path
    !> length 2 pi R0 and thus often against the structure of the field.
    subroutine set_collision_interval
        use params, only: collision_interval, collision_scheme, steps_per_turn

        collisions_of_s%interval = collision_interval
        if (collision_interval == 0) &
            collisions_of_s%interval = max(1, steps_per_turn/16)
        if (trim(collision_scheme) == 'euler') then
            collisions_of_s%interval = 1
            print '(a,es24.17,a)', ' collision step h = ', dtaumin/v0, &
                ' s (one euler collision step per microstep)'
        end if
        collisions_of_radius%interval = collisions_of_s%interval
    end subroutine set_collision_interval

    !> True after the step number `steps` of a marker if its collisions follow.
    logical function collisions_due(steps)
        integer(8), intent(in) :: steps

        collisions_due = .false.
        if (.not. swcoll) return
        collisions_due = mod(steps, int(collisions_of_s%interval, 8)) == 0 .or. &
                         steps == trace_steps
    end function collisions_due

    !> True if the vector paths apply the collisions of this run.
    logical function vector_collisions()
        use params, only: collision_scheme
        use profile_radius, only: radius_is_enough

       vector_collisions = trim(collision_scheme) == 'adaptive' .and. radius_is_enough()
    end function vector_collisions

    function same_radius(x) result(s)
        real(dp), intent(in) :: x
        real(dp) :: s
        s = x
    end function same_radius

    !> The chart of the full orbits has the radius sqrt(s).
    function square(x) result(s)
        real(dp), intent(in) :: x
        real(dp) :: s
        s = x**2
    end function square

    subroutine sample_particles(xstart_is_integ_coords)
        use samplers, only: sample, START_FILE, sample_grid, &
                            sample_read_integration, &
                        sample_surface_fieldline, sample_surface_fieldline_from_integ, &
                            sample_fusion_birth, load_marker_weights
        use nbi_birth, only: sample_nbi_birth, nbi_marker_angmom, nbi_marker_rate
        use nbi_torque, only: nbi_tally_init
        use params, only: nbi_torque_bins
        use profile_radius, only: init_profile_radius
        use params, only: ntv_tally, ntv_drive, ntv_temperature_eV, ntv_bin, &
                          ntv_window_start, ntv_flux_drive
        use thermal_ntv, only: ntv_tally_init
        use params, only: marker_weight_file, marker_weights_input

        logical, intent(in), optional :: xstart_is_integ_coords
        logical :: convert_surface_starts

        convert_surface_starts = .false.
        if (present(xstart_is_integ_coords)) then
            convert_surface_starts = xstart_is_integ_coords
        end if

        if (1 == startmode) then
            if ((0d0 < grid_density) .and. (1d0 > grid_density)) then
                call sample_grid(zstart, grid_density, convert_surface_starts)
            else
                if (convert_surface_starts) then
                    call sample_surface_fieldline_from_integ(zstart)
                else
                    call sample_surface_fieldline(zstart)
                end if
            end if

        elseif (2 == startmode) then
            call sample(zstart, START_FILE)

        elseif (3 == startmode) then
            call sample(special_ants_file)

        elseif (4 == startmode) then
            call sample(zstart, reuse_batch)

        elseif (7 == startmode) then
            select case (num_surf)
            case (0)
                call sample_fusion_birth(zstart, 0.0_dp, 1.0_dp, &
                                         convert_surface_starts)
            case (1)
                call sample_fusion_birth(zstart, 0.0_dp, sbeg(1), &
                                         convert_surface_starts)
            case (2)
                call sample_fusion_birth(zstart, sbeg(1), sbeg(2), &
                                         convert_surface_starts)
            case default
                error stop 'fusion births require num_surf=0, 1 or 2'
            end select

        elseif (8 == startmode) then
            ! Births need the flux label of the profiles also without collisions.
            call init_profile_radius
            if (nbi_torque_bins > 0) call require_vmec_reference_coordinates
            call sample_nbi_birth(zstart, convert_surface_starts)
            if (nbi_torque_bins > 0) &
                call nbi_tally_init(nbi_torque_bins, nbi_marker_angmom, nbi_marker_rate)

        elseif (5 == startmode) then
            if (0 == num_surf) then
                call sample(zstart, 0.0d0, 1.0d0)
            elseif (1 == num_surf) then
                call sample(zstart, 0.0d0, sbeg(1))
            elseif (2 == num_surf) then
                call sample(zstart, sbeg(1), sbeg(num_surf))
            else
                print *, 'Invalid surface range for volume sample defined ', &
                    '(2 < num_surf), stopping.'
                stop
            end if

        elseif (6 == startmode) then
            call sample_read_integration(zstart, START_FILE)

        else
            print *, 'Unknown startmode: ', startmode
        end if

        if (ntv_tally) then
            call ntv_tally_init(size(zstart, 2), ntv_drive, ntv_temperature_eV, &
                                ntv_bin, ntv_window_start, ntv_flux_drive)
        end if

        if (allocated(marker_weights_input)) deallocate (marker_weights_input)
        if (len_trim(marker_weight_file) > 0) then
            allocate (marker_weights_input(size(zstart, 2)))
            call load_marker_weights(marker_weights_input, trim(marker_weight_file))
        end if
    end subroutine sample_particles

    !> The beam torque tally evaluates VMEC's A_phi and h_phi at the reference
    !> point, so it needs VMEC reference coordinates.
    subroutine require_vmec_reference_coordinates
        use reference_coordinates, only: ref_coords
        use libneo_coordinates, only: vmec_coordinate_system_t

        select type (cs => ref_coords)
        class is (vmec_coordinate_system_t)
        class default
            error stop 'nbi_torque_bins > 0 needs VMEC reference coordinates; '// &
                'set nbi_torque_bins = 0 on a chartmap'
        end select
    end subroutine require_vmec_reference_coordinates

    subroutine sample_particles_test_field
        !> Sample particles for the analytic circular tokamak TEST field.
        !> TEST field uses (r, theta, phi) coordinates with B0=1, R0=1, a=0.5, iota=1.
        !> bmod = B0 * (1 - r/R0 * cos(theta))
        use params, only: ntestpart, sbeg, bmod00, bmin, bmax, zstart, &
                          reset_seed

        real(dp), parameter :: B0 = 1.0d0, R0 = 1.0d0, a = 0.5d0
        real(dp) :: r_start, tmp_rand
        integer :: ipart

        ! Use sbeg(1) as the starting minor radius (mapped to r for tokamak)
        ! sbeg(1) is input as a flux-like value; for TEST field, interpret as r/a
        r_start = sbeg(1)*a

        ! Set magnetic field bounds for this r value
        ! bmod = B0*(1 - r/R0*cos(theta))
        ! Maximum at theta=pi: bmax = B0*(1 + r/R0)
        ! Minimum at theta=0:  bmin = B0*(1 - r/R0)
        bmod00 = B0
        bmax = B0*(1.0d0 + r_start/R0)
        bmin = B0*(1.0d0 - r_start/R0)

        print *, 'TEST field: bmod00 = ', bmod00, 'bmin = ', bmin, 'bmax = ', bmax

        call reset_seed

        ! Sample particles uniformly in (theta, phi) at fixed r
        do ipart = 1, ntestpart
            zstart(1, ipart) = r_start
            call random_number(tmp_rand)
            zstart(2, ipart) = twopi*tmp_rand
            call random_number(tmp_rand)
            zstart(3, ipart) = twopi*tmp_rand
            zstart(4, ipart) = 1.0d0
            call random_number(tmp_rand)
            zstart(5, ipart) = 2.0d0*(tmp_rand - 0.5d0)
        end do

        call save_starting_points_test(zstart)

    contains
        subroutine save_starting_points_test(zs)
            real(dp), intent(in) :: zs(:, :)
            integer :: i, unit

            if (.not. mpi_is_root()) return
            open (newunit=unit, file='start.dat', recl=1024)
            do i = 1, size(zs, 2)
                write (unit, *) zs(:, i)
            end do
            close (unit)
        end subroutine save_starting_points_test
    end subroutine sample_particles_test_field

    subroutine init_bminmax
        use find_bminmax_sub, only: init_bminmax_arrays

        ! Populate bminmax arrays with the active tracing magfie backend.
        ! Single-surface runs refine their extrema directly in init_tracing_field;
        ! this radial cache is needed when particles span multiple surfaces.
        call init_bminmax_arrays
    end subroutine init_bminmax

    logical function needs_bminmax_cache()
        ! Match the current readers.
        if (classification_enabled()) then
            needs_bminmax_cache = num_surf > 1
        else
            needs_bminmax_cache = num_surf /= 1
        end if
    end function needs_bminmax_cache

    subroutine init_counters
        use run_record, only: tracing_path, devices_in_use

        tracing_path = 'scalar'
        devices_in_use = 0
        icounter = 0 ! evaluation counter
        kpart = 0

        ! initialize array of confined particle percentage
        confpart_trap = 0.d0
        confpart_pass = 0.d0
        unresolved_orbits = 0
        weighted_loss = 0.0_dp

        ! initialize lost times when particles get lost
        times_lost = -1.d0
        orbit_exit_code = 0
        boundary_event_radial_residual = -1d0
        boundary_event_time_width = -1d0
    end subroutine init_counters

    subroutine compute_canonical_frequencies_flat(anorb, initial_state, &
                                                  n_periods, max_steps, &
                                                  values, metadata)
        use orbit_frequencies, only: frequency_options_t, frequency_result_t, &
                                     compute_canonical_frequencies

        type(tracer_t), intent(inout) :: anorb
        real(dp), intent(in) :: initial_state(5)
        integer, intent(in) :: n_periods, max_steps
        real(dp), intent(out) :: values(6)
        integer, intent(out) :: metadata(5)

        type(frequency_options_t) :: options
        type(frequency_result_t) :: result
        real(dp) :: z(5)

        call ref_to_integ(initial_state(1:3), z(1:3))
        z(4:5) = initial_state(4:5)

        anorb%dtaumin = dtaumin
        anorb%dtau = dtaumin
        anorb%v0 = v0
        anorb%relerr = relerr
        anorb%integmode = integmode
        options%n_periods = n_periods
        options%max_steps = max_steps

        call compute_canonical_frequencies(anorb, z, options, result)

        values(1) = result%period
        values(2) = result%period_std
        values(3) = result%delta_phi
        values(4) = result%delta_phi_std
        values(5) = result%omega_b
        values(6) = result%omega_phi
        metadata(1) = result%status
        metadata(2) = result%orbit_class
        metadata(3) = result%parallel_direction
        metadata(4) = result%n_periods
        metadata(5) = result%n_steps
    end subroutine compute_canonical_frequencies_flat

    subroutine invariants_from_state_flat(anorb, initial_state, values, status)
        use orbit_invariants, only: guiding_center_invariants_t, &
                                    invariants_from_state, invariant_flux_convention

        type(tracer_t), intent(in) :: anorb
        real(dp), intent(in) :: initial_state(5)
        real(dp), intent(out) :: values(6)
        integer, intent(out) :: status

        type(guiding_center_invariants_t) :: invariants
        type(tracer_t) :: edge_field
        real(dp) :: state(5)

        call ref_to_integ(initial_state(1:3), state(1:3))
        state(4:5) = initial_state(4:5)
        call invariants_from_state(anorb, state, invariants, status)
        values(1:3) = [invariants%h0, invariants%j_perp, invariants%p_phi]
        call invariant_flux_convention(anorb, values(4), values(5))
        edge_field = anorb
        call evaluate_field(edge_field%f, invariant_edge_radius, 0.0_dp, &
                            0.0_dp, 0)
        values(6) = edge_field%f%Aph
    end subroutine invariants_from_state_flat

    subroutine potato_invariants_to_simple_flat(potato_values, psi_axis, &
                                                psi_edge, v0_ratio, simple_values)
        use orbit_invariants, only: guiding_center_invariants_t, &
                                    potato_to_simple_invariants

        real(dp), intent(in) :: potato_values(3)
        real(dp), intent(in) :: psi_axis, psi_edge, v0_ratio
        real(dp), intent(out) :: simple_values(3)

        type(guiding_center_invariants_t) :: potato, converted

        potato%h0 = potato_values(1)
        potato%j_perp = potato_values(2)
        potato%p_phi = potato_values(3)
        call potato_to_simple_invariants(potato, psi_axis, psi_edge, v0_ratio, &
                                         converted)
        simple_values = [converted%h0, converted%j_perp, converted%p_phi]
    end subroutine potato_invariants_to_simple_flat

    subroutine states_from_invariants_flat(anorb, values, max_solutions, &
                          states, metadata, residuals, cylindrical, n_solutions, status)
        use orbit_invariants, only: guiding_center_invariants_t, &
                                    invariant_start_result_t, states_from_invariants, &
                                    INVARIANT_CAPACITY

        type(tracer_t), intent(in) :: anorb
        real(dp), intent(in) :: values(3)
        integer, intent(in) :: max_solutions
        real(dp), intent(out) :: states(5, max_solutions)
        integer, intent(out) :: metadata(3, max_solutions)
        real(dp), intent(out) :: residuals(max_solutions)
        real(dp), intent(out) :: cylindrical(3, max_solutions)
        integer, intent(out) :: n_solutions, status

        type(guiding_center_invariants_t) :: invariants
        type(invariant_start_result_t) :: result
        integer :: i

        states = 0.0_dp
        metadata = 0
        residuals = 0.0_dp
        cylindrical = 0.0_dp
        n_solutions = 0
        invariants%h0 = values(1)
        invariants%j_perp = values(2)
        invariants%p_phi = values(3)
        call states_from_invariants(anorb, invariants, result)
        status = result%status
        n_solutions = min(size(result%starts), max_solutions)
        do i = 1, n_solutions
            states(:, i) = result%starts(i)%state
            metadata(:, i) = [result%starts(i)%sigma, &
                         result%starts(i)%section_branch, result%starts(i)%section_kind]
            residuals(i) = result%starts(i)%residual
            if (allocated(ref_coords)) then
                call ref_coords%evaluate_cyl(states(1:3, i), cylindrical(:, i))
            end if
        end do
        call sort_invariant_starts(states, metadata, residuals, cylindrical, &
                                   n_solutions)
        if (size(result%starts) > max_solutions) status = INVARIANT_CAPACITY
    end subroutine states_from_invariants_flat

    subroutine sort_invariant_starts(states, metadata, residuals, cylindrical, &
                                     count)
        real(dp), intent(inout) :: states(:, :), residuals(:), cylindrical(:, :)
        integer, intent(inout) :: metadata(:, :)
        integer, intent(in) :: count

        real(dp) :: state_tmp(size(states, 1)), residual_tmp
        real(dp) :: cylindrical_tmp(size(cylindrical, 1))
        integer :: metadata_tmp(size(metadata, 1))
        integer :: i, j

        if (.not. allocated(ref_coords)) return
        do i = 2, count
            state_tmp = states(:, i)
            metadata_tmp = metadata(:, i)
            residual_tmp = residuals(i)
            cylindrical_tmp = cylindrical(:, i)
            j = i - 1
            do while (j >= 1)
                if (cylindrical(1, j) <= cylindrical_tmp(1)) exit
                states(:, j + 1) = states(:, j)
                metadata(:, j + 1) = metadata(:, j)
                residuals(j + 1) = residuals(j)
                cylindrical(:, j + 1) = cylindrical(:, j)
                j = j - 1
            end do
            states(:, j + 1) = state_tmp
            metadata(:, j + 1) = metadata_tmp
            residuals(j + 1) = residual_tmp
            cylindrical(:, j + 1) = cylindrical_tmp
        end do
    end subroutine sort_invariant_starts

    subroutine trace_to_cut_flat(anorb, initial_state, requested_cut_type, &
                                 max_events, cut_state, cut_type, status)
        use cut_detector, only: cut_detector_t, init_cut_detector => init, &
                                trace_to_cut

        type(tracer_t), intent(inout) :: anorb
        real(dp), intent(in) :: initial_state(5)
        integer, intent(in) :: requested_cut_type, max_events
        real(dp), intent(out) :: cut_state(6)
        integer, intent(out) :: cut_type, status

        type(cut_detector_t) :: detector
        real(dp) :: z(5), reference_position(3)
        integer :: event_index, ierr

        cut_state = 0.0_dp
        cut_type = -1
        status = 1
        if (requested_cut_type < -1 .or. requested_cut_type > 1) return
        if (max_events < 1 .or. integmode <= 0) return

        call ref_to_integ(initial_state(1:3), z(1:3))
        z(4:5) = initial_state(4:5)
        anorb%dtaumin = dtaumin
        anorb%dtau = dtaumin
        anorb%v0 = v0
        anorb%relerr = relerr
        anorb%integmode = integmode

        call init_sympl(anorb%si, anorb%f, z, dtaumin, dtaumin, relerr, integmode)
        call init_cut_detector(detector, anorb%fper, z)

        do event_index = 1, max_events
            call trace_to_cut(detector, anorb%si, anorb%f, z, cut_state, &
                              cut_type, ierr)
            if (ierr /= 0) then
                status = ierr
                return
            end if
            if (requested_cut_type == -1) exit
            if (cut_type == requested_cut_type) exit
        end do

        if (requested_cut_type /= -1) then
            if (cut_type /= requested_cut_type) then
                status = 4
                return
            end if
        end if

        call integ_to_ref(cut_state(1:3), reference_position)
        cut_state(1:3) = reference_position
        status = 0
    end subroutine trace_to_cut_flat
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

    pure subroutine locate_linear_lcfs(z_start, z_end, field_period, z_event, &
                                       event_fraction)
        real(dp), intent(in) :: z_start(5), z_end(5), field_period
        real(dp), intent(out) :: z_event(5), event_fraction
        real(dp) :: theta_delta, phi_delta

        event_fraction = 1d0
        if (z_end(1) > z_start(1)) then
            event_fraction = min(1d0, max(0d0, &
                                          (1d0 - z_start(1))/(z_end(1) - z_start(1))))
        end if
        theta_delta = modulo(z_end(2) - z_start(2) + 0.5d0*twopi, twopi) - &
                      0.5d0*twopi
        phi_delta = modulo(z_end(3) - z_start(3) + 0.5d0*field_period, &
                           field_period) - 0.5d0*field_period
        z_event(1) = 1d0
        z_event(2) = z_start(2) + event_fraction*theta_delta
        z_event(3) = z_start(3) + event_fraction*phi_delta
        z_event(4:5) = z_start(4:5) + &
                       event_fraction*(z_end(4:5) - z_start(4:5))
    end subroutine locate_linear_lcfs

    subroutine locate_validated_lcfs(z_start, z_end, field_period, z_event, &
                                     event_fraction, ierr)
        use finite_check, only: is_finite

        real(dp), intent(in) :: z_start(5), z_end(5), field_period
        real(dp), intent(out) :: z_event(5), event_fraction
        integer, intent(inout) :: ierr

        if (.not. all(is_finite(z_start)) .or. &
            .not. all(is_finite(z_end))) then
            z_event = z_start
            event_fraction = 0.0_dp
            ierr = 2
            return
        end if

        call locate_linear_lcfs(z_start, z_end, field_period, z_event, &
                                event_fraction)
        if (all(is_finite(z_event)) .and. &
            event_fraction >= 0.0_dp .and. event_fraction <= 1.0_dp .and. &
            recovery_state_is_physical(z_event, z_start(4))) return

        ! The legacy chamber is the native integration-coordinate surface
        ! z(1)=1, which need not coincide with reference rho=1 for a perturbed
        ! canonical map. Accept only a physical event inside the attempted
        ! microstep; never extrapolate a chamber flag into a loss.
        z_event = z_start
        event_fraction = 0.0_dp
        ierr = 2
    end subroutine locate_validated_lcfs

    logical function crosses_reference_boundary(z_start, z_end)
        use finite_check, only: is_finite
        use field_can_albert, only: integ_to_ref_radius_albert, albert_rho_inside

        real(dp), intent(in) :: z_start(5), z_end(5)
        real(dp) :: s_start, s_end

        crosses_reference_boundary = .false.
        if (.not. all(is_finite(z_start)) .or. &
            .not. all(is_finite(z_end))) return
        ! Most steps end well inside the plasma; no radius map is needed there.
        if (albert_rho_inside(z_end(1))) return
        ! Only the radius decides the crossing; skip the angular splines.
        s_start = integ_to_ref_radius_albert(z_start(1:3))
        s_end = integ_to_ref_radius_albert(z_end(1:3))
        if (.not. is_finite(s_start) .or. .not. is_finite(s_end)) return
        crosses_reference_boundary = s_start < 1.0_dp .and. s_end >= 1.0_dp
    end function crosses_reference_boundary

    subroutine locate_reference_crossing(z_start, z_end, field_period, &
                                         z_event, event_fraction, found)
        use finite_check, only: is_finite
        use field_can_albert, only: integ_to_ref_radius_albert

        real(dp), intent(in) :: z_start(5), z_end(5), field_period
        real(dp), intent(out) :: z_event(5), event_fraction
        logical, intent(out) :: found
        real(dp) :: delta(5), z_trial(5), s_start, s_end, s_trial, u_event(3)
        real(dp) :: fraction_low, fraction_high, fraction_mid
        integer :: iteration

        found = .false.
        z_event = z_start
        event_fraction = 0.0_dp
        if (.not. all(is_finite(z_start)) .or. &
            .not. all(is_finite(z_end))) return
        s_start = integ_to_ref_radius_albert(z_start(1:3))
        s_end = integ_to_ref_radius_albert(z_end(1:3))
        if (.not. is_finite(s_start) .or. .not. is_finite(s_end)) return
        if (s_start >= 1.0_dp .or. s_end < 1.0_dp) return

        delta = z_end - z_start
        delta(2) = modulo(delta(2) + 0.5_dp*twopi, twopi) - 0.5_dp*twopi
        delta(3) = modulo(delta(3) + 0.5_dp*field_period, field_period) - &
                   0.5_dp*field_period
        fraction_low = 0.0_dp
        fraction_high = 1.0_dp
        do iteration = 1, 64
            fraction_mid = 0.5_dp*(fraction_low + fraction_high)
            z_trial = z_start + fraction_mid*delta
            s_trial = integ_to_ref_radius_albert(z_trial(1:3))
            if (.not. is_finite(s_trial)) return
            if (s_trial >= 1.0_dp) then
                fraction_high = fraction_mid
            else
                fraction_low = fraction_mid
            end if
        end do
        event_fraction = fraction_high
        z_event = z_start + event_fraction*delta
        call integ_to_ref(z_event(1:3), u_event)
        if (.not. all(is_finite(u_event))) return
        if (abs(u_event(1) - 1.0_dp) > 0.05_dp) return
        found = .true.
    end subroutine locate_reference_crossing

    subroutine validate_rk_state(z_start, z_end, ierr, expected_momentum, &
                                 momentum_fraction)
        use finite_check, only: is_finite

        real(dp), intent(in) :: z_start(5)
        real(dp), intent(inout) :: z_end(5)
        integer, intent(inout) :: ierr
        real(dp), intent(in), optional :: expected_momentum, momentum_fraction
        real(dp) :: momentum_reference, fraction
        logical :: momentum_valid

        if (ierr /= 0) return
        momentum_reference = z_start(4)
        momentum_valid = .true.
        fraction = MOMENTUM_SANITY_FRACTION
        if (present(momentum_fraction)) fraction = momentum_fraction
        if (present(expected_momentum)) then
            momentum_reference = expected_momentum
            momentum_valid = abs(z_end(4) - momentum_reference) <= &
                fraction*max(abs(momentum_reference), tiny(1.0_dp))
        end if
        if (all(is_finite(z_end)) .and. z_end(4) > 0.0_dp .and. &
            abs(z_end(5)) <= 1.0_dp + 100.0_dp*epsilon(1.0_dp) .and. &
            momentum_valid) return

        z_end = z_start
        ierr = 2
    end subroutine validate_rk_state

    subroutine validate_rk_step_or_reference_boundary(z_start, z_candidate, &
                             field_period, expected_momentum, z, event_fraction, ierr, &
                                                      reference_boundary)
        real(dp), intent(in) :: z_start(5), z_candidate(5), field_period
        real(dp), intent(in), optional :: expected_momentum
        real(dp), intent(inout) :: z(5)
        real(dp), intent(out) :: event_fraction
        integer, intent(inout) :: ierr
        logical, intent(out) :: reference_boundary
        integer :: step_ierr

        reference_boundary = .false.
        event_fraction = 0.0_dp
        step_ierr = ierr
        if (step_ierr /= 0 .and. step_ierr /= 1) return

        if (isw_field_type == ALBERT) then
            if (crosses_reference_boundary(z_start, z_candidate)) then
                call locate_reference_crossing(z_start, z_candidate, &
                                    field_period, z, event_fraction, reference_boundary)
                if (reference_boundary) then
                    ierr = 0
                    call validate_rk_state(z_start, z, ierr, expected_momentum)
                    if (ierr == 0) then
                        ierr = 1
                        return
                    end if
                    reference_boundary = .false.
                end if
            end if
        end if

        if (step_ierr == 1) then
            z = z_candidate
            ierr = step_ierr
            return
        end if

        z = z_candidate
        ierr = 0
        call validate_rk_state(z_start, z, ierr, expected_momentum)
    end subroutine validate_rk_step_or_reference_boundary

    subroutine validate_symplectic_endpoint(si_start, anorb, z_start, &
                               z_candidate, z, event_fraction, ierr, reference_boundary)
        use field_can_mod, only: get_val
        use orbit_symplectic_base, only: MIDPOINT

        type(symplectic_integrator_t), intent(in) :: si_start
        type(tracer_t), intent(in) :: anorb
        real(dp), intent(in) :: z_start(5), z_candidate(5)
        real(dp), intent(inout) :: z(5)
        real(dp), intent(out) :: event_fraction
        integer, intent(out) :: ierr
        logical, intent(out) :: reference_boundary
        type(field_can_t) :: endpoint_field
        real(dp) :: z_physical(5), x_reference(3), pphi, momentum_reference
        integer :: momentum_ierr

        ierr = 0
        call validate_rk_step_or_reference_boundary(z_start, z_candidate, &
                            anorb%fper, z=z, event_fraction=event_fraction, ierr=ierr, &
                                                  reference_boundary=reference_boundary)
        if (ierr /= 0) then
            if (.not. reference_boundary .or. ierr /= 1) return
        end if

        ! The bound only catches non-local jumps, so the carried field is
        ! close enough at an ordinary endpoint; Euler's extrapolation error is
        ! O(dt). A located boundary event needs the field at the event point.
        endpoint_field = anorb%f
        if (reference_boundary) then
            pphi = si_start%z(4) + event_fraction*(anorb%si%z(4) - si_start%z(4))
            call evaluate_field(endpoint_field, z(1), z(2), z(3), 0)
            call get_val(endpoint_field, pphi)
        end if
        z_physical = z
        z_physical(4) = sqrt(endpoint_field%mu*endpoint_field%Bmod + &
                             0.5_dp*endpoint_field%vpar**2)
        z_physical(5) = endpoint_field%vpar/(sqrt2*z_physical(4))
        momentum_reference = si_start%pabs
        ! Kinetic momentum is invariant only without electric work.
        if (abs(radial_electric_potential_slope) > 0.0_dp) &
            momentum_reference = z_physical(4)
        momentum_ierr = 0
        call validate_rk_state(z_start, z_physical, momentum_ierr, &
                               momentum_reference, SYMPLECTIC_JUMP_FRACTION)
        if (momentum_ierr /= 0) then
            z = z_start
            ierr = momentum_ierr
            reference_boundary = .false.
        end if
    end subroutine validate_symplectic_endpoint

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

    subroutine record_rk_boundary_event(si, z, fraction, reference_radius)
        type(symplectic_integrator_t), intent(inout) :: si
        real(dp), intent(in) :: z(5), fraction
        logical, intent(in) :: reference_radius
        real(dp) :: u_event(3)

        si%last_step_fraction = fraction
        if (reference_radius) then
            call integ_to_ref(z(1:3), u_event)
            si%last_event_radial_residual = abs(u_event(1) - 1.d0)
        else
            si%last_event_radial_residual = abs(z(1) - 1.d0)
        end if
        si%last_event_fraction_width = 1.d0
    end subroutine record_rk_boundary_event

    subroutine hold_isolated_warning_failure(z, z_step_start, ierr_orbit, &
                                        hold_streak, numerical_hold, numerical_hold_any)
        real(dp), intent(inout) :: z(5)
        real(dp), intent(in) :: z_step_start(5)
        integer, intent(inout) :: ierr_orbit, hold_streak
        logical, intent(inout) :: numerical_hold, numerical_hold_any

        z = z_step_start
        if (.not. symplectic_newton_warning_mode) return
        if (hold_streak >= max_consecutive_warning_holds) return

        ! Preserve the historical warning-level behavior for one isolated
        ! unresolved microstep. Unlike the former permanent latch, the next
        ! microstep retries both pushers; a successful step resets the streak.
        call count_event(EVT_WARNING_STEP_SKIP)
        hold_streak = hold_streak + 1
        numerical_hold = .true.
        numerical_hold_any = .true.
        ierr_orbit = 0
    end subroutine hold_isolated_warning_failure

    subroutine locate_wall_segment(z, z_start, z_end, ipart, x_start_m, &
                     u_start, x_end_m, u_end, field_period, start_step, segment_steps, &
                                   hit, hit_step)
        real(dp), intent(inout) :: z(5)
        real(dp), intent(in) :: z_start(5), z_end(5)
        integer, intent(in) :: ipart
        real(dp), intent(in) :: x_start_m(3), u_start(3), x_end_m(3), u_end(3)
        real(dp), intent(in) :: field_period
        real(dp), intent(in) :: start_step, segment_steps
        logical, intent(out) :: hit
        real(dp), intent(out) :: hit_step

        real(dp) :: x_hit_m(3), x_hit(3), normal_m(3), vhat(3)
        real(dp) :: segment_length, hit_distance, hit_fraction, cos_inc
        real(dp) :: u_hit(3), theta_delta, phi_delta
        integer :: ierr_from_cart, triangle

        hit = .false.
        hit_step = start_step + segment_steps
        if (wall_query_rho_lcfs > 0.0_dp .and. &
            u_end(1) <= wall_query_rho_lcfs) return
        call stl_wall_first_hit_segment_with_normal( &
            wall, x_start_m, x_end_m, hit, x_hit_m, normal_m, triangle)
        if (.not. hit) return

        x_hit = x_hit_m/chartmap_cart_scale_to_m
        wall_hit_triangle(ipart) = triangle
        wall_hit(ipart) = 1_int8
        wall_hit_cart(:, ipart) = x_hit
        wall_hit_normal_cart(:, ipart) = normal_m

        vhat = x_end_m - x_start_m
        segment_length = sqrt(sum(vhat*vhat))
        hit_fraction = 1d0
        if (segment_length > 0d0) then
            hit_distance = sqrt(sum((x_hit_m - x_start_m)**2))
            hit_fraction = min(1d0, max(0d0, hit_distance/segment_length))
            vhat = vhat/segment_length
            cos_inc = min(1d0, max(0d0, abs(sum(vhat*normal_m))))
            wall_hit_cos_incidence(ipart) = cos_inc
            wall_hit_angle_rad(ipart) = acos(cos_inc)
        end if

        ierr_from_cart = 0
        select type (ccs => ref_coords)
        class is (chartmap_coordinate_system_t)
            call ccs%from_cart(x_hit, u_hit, ierr_from_cart)
        class default
            ierr_from_cart = 1
        end select

        if (ierr_from_cart /= 0) then
            theta_delta = modulo(u_end(2) - u_start(2) + 0.5d0*twopi, &
                                 twopi) - 0.5d0*twopi
            phi_delta = modulo(u_end(3) - u_start(3) + 0.5d0*field_period, &
                               field_period) - 0.5d0*field_period
            u_hit(1) = u_start(1) + hit_fraction*(u_end(1) - u_start(1))
            u_hit(2) = u_start(2) + hit_fraction*theta_delta
            u_hit(3) = u_start(3) + hit_fraction*phi_delta
        end if
        call ref_to_integ(u_hit, z(1:3))
        z(4:5) = z_start(4:5) + hit_fraction*(z_end(4:5) - z_start(4:5))
        hit_step = start_step + hit_fraction*segment_steps
    end subroutine locate_wall_segment

    subroutine query_wall_segment(z, z_start, ipart, x_start_m, u_start, &
                                  field_period, start_step, segment_steps, hit, &
                                  hit_step, x_end_m, u_end)
        real(dp), intent(inout) :: z(5)
        real(dp), intent(in) :: z_start(5)
        integer, intent(in) :: ipart
        real(dp), intent(in) :: x_start_m(3), u_start(3)
        real(dp), intent(in) :: field_period, start_step, segment_steps
        logical, intent(out) :: hit
        real(dp), intent(out) :: hit_step, x_end_m(3), u_end(3)
        real(dp) :: z_end(5), x_end(3)

        z_end = z
        call integ_to_ref(z(1:3), u_end)
        call ref_coords%evaluate_cart(u_end, x_end)
        x_end_m = x_end*chartmap_cart_scale_to_m
        call locate_wall_segment(z, z_start, z_end, ipart, x_start_m, u_start, &
                                 x_end_m, u_end, field_period, start_step, &
                                 segment_steps, hit, hit_step)
    end subroutine query_wall_segment

    subroutine to_standard_z_coordinates(anorb, z)
        type(tracer_t), intent(in) :: anorb
        real(dp), intent(inout) :: z(5)

        z(1:3) = anorb%si%z(1:3)
        z(4) = dsqrt(anorb%f%mu*anorb%f%Bmod + 0.5d0*anorb%f%vpar**2)
        z(5) = anorb%f%vpar/(z(4)*sqrt2)
    end subroutine to_standard_z_coordinates

    !> The state before a collision from the canonical momenta at the carried position.
    subroutine carried_z_coordinates(anorb, z)
        use orbit_symplectic, only: settle_symplectic_radius
        use orbit_symplectic_base, only: EXPL_IMPL_EULER, IMPL_EXPL_EULER

        type(tracer_t), intent(inout) :: anorb
        real(dp), intent(inout) :: z(5)

        ! The radius of the Euler schemes belongs to other angles or to the momentum
        ! before the step. A kick there would replace the p_theta of the step by that of
        ! this radius.
        if (any(integmode == [EXPL_IMPL_EULER, IMPL_EXPL_EULER])) &
            call settle_symplectic_radius(anorb%si, anorb%f, (anorb%f%pth))
        z(1:3) = anorb%si%z(1:3)
        call carried_momentum(anorb, z)
    end subroutine carried_z_coordinates

    !> p and lambda from the canonical momenta at the carried position.
    subroutine carried_momentum(anorb, z)
        use orbit_symplectic, only: get_val
        type(tracer_t), intent(in) :: anorb
        real(dp), intent(inout) :: z(5)
        type(field_can_t) :: f

        ! The field cache of the Euler scheme holds an intermediate point.
        ! update_momentum encodes the collision kick at the carried position,
        ! so read p and lambda there too; otherwise each kick adds the gap.
        if (.not. (carried_field_valid .and. all(carried_x == anorb%si%z(1:3)))) then
            carried_field = anorb%f
            call evaluate_field(carried_field, anorb%si%z(1), anorb%si%z(2), &
                                anorb%si%z(3), 0)
            carried_x = anorb%si%z(1:3)
            carried_field_valid = .true.
        end if
        f = carried_field
        f%mu = anorb%f%mu
        call get_val(f, anorb%si%z(4))
        z(4) = dsqrt(f%mu*f%Bmod + 0.5d0*f%vpar**2)
        z(5) = f%vpar/(z(4)*sqrt2)
    end subroutine carried_momentum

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

    subroutine compute_pitch_angle_params(z, passing, trap_par_, perp_inv_)
        use find_bminmax_sub, only: get_bminmax

        real(dp), intent(in) :: z(5)
        logical, intent(out) :: passing
        real(dp), intent(out) :: trap_par_, perp_inv_

        real(dp) :: bmod, surf_bmin, surf_bmax

        !$omp critical
        bmod = compute_bmod(z(1:3))
        if (num_surf /= 1) then
            call get_bminmax(z(1), surf_bmin, surf_bmax)
        else
            surf_bmin = bmin
            surf_bmax = bmax
        end if
        passing = z(5)**2 .gt. 1.d0 - bmod/surf_bmax
        trap_par_ = ((1.d0 - z(5)**2)*surf_bmax/bmod - 1.d0)*surf_bmin &
                    /(surf_bmax - surf_bmin)
        perp_inv_ = z(4)**2*(1.d0 - z(5)**2)/bmod
        !$omp end critical
    end subroutine compute_pitch_angle_params

    function compute_bmod(z) result(bmod)
        use magfie_sub, only: magfie

        real(dp) :: bmod
        real(dp), intent(in) :: z(3)

        real(dp) :: sqrtg, bder(3), hcovar(3), hctrvr(3), hcurl(3)

        call magfie(z(1:3), bmod, sqrtg, bder, hcovar, hctrvr, hcurl)
    end function compute_bmod

    subroutine update_momentum(anorb, z)
        use orbit_symplectic, only: get_val

        type(tracer_t), intent(inout) :: anorb
        real(dp), intent(in) :: z(5)

        ! Euler's field cache holds the old angles or an extrapolation, not
        ! the carried position; encoding the kick there breaks the next push.
        if (carried_field_valid .and. all(carried_x == anorb%si%z(1:3))) then
            anorb%f = carried_field
        else
            call evaluate_field(anorb%f, anorb%si%z(1), anorb%si%z(2), &
                                anorb%si%z(3), 0)
        end if
        carried_field_valid = .false.
        anorb%si%pabs = z(4)
        anorb%f%vpar = z(4)*z(5)*sqrt2
        ! RK4 holds the energy at this value.
        anorb%si%energy = z(4)**2
        anorb%f%mu = z(4)**2*(1.d0 - z(5)**2)/anorb%f%Bmod
        anorb%si%z(4) = anorb%f%vpar*anorb%f%hph + anorb%f%Aph/anorb%f%ro0
        call get_val(anorb%f, anorb%si%z(4)) ! for pth
        anorb%si%pthold = anorb%f%pth
    end subroutine update_momentum

    !> The collisions of the steps up to the number `steps` since the last ones, on
    !> momentum and pitch. s_profile is profile_s(z(1:3)); the Lorentz model does not use
    !> it.
    subroutine collide(z, s_profile, ierr_coll, ipart, steps)
        use params, only: collision_scheme, collision_noise, collision_noise_seed
        real(dp), intent(inout) :: z(5)
        real(dp), intent(in) :: s_profile
        integer, intent(out) :: ierr_coll
        integer, intent(in) :: ipart
        integer(8), intent(in) :: steps

        real(dp) :: w(2), u(2), dt
        integer(8) :: marker, step

        dt = dtaumin
        step = steps - 1
        if (trim(collision_scheme) == 'euler') then
            select case (trim(collision_noise))
            case ('counter')
                ! Components 3 and 4 are ASCOT5's speed and pitch noise.
                marker = int(particle_stream_id(ipart), 8)
                w(1) = collision_noise_normal(collision_noise_seed, marker, step, 3_8)
                w(2) = collision_noise_normal(collision_noise_seed, marker, step, 4_8)
            case ('zero')
                w = 0.0_dp
            case default
                call random_number(u)
                u(1) = 1.0_dp - u(1)
                w(1) = sqrt(-2.0_dp*log(u(1)))*cos(twopi*u(2))
                w(2) = sqrt(-2.0_dp*log(u(1)))*sin(twopi*u(2))
            end select
            call stost_euler(z, dt, full_operator_mode, w, ierr_coll, &
                             s_profile=s_profile)
        else
            step = step/collisions_of_s%interval
            dt = dtaumin*real(steps - step*collisions_of_s%interval, dp)
            call collide_state(collisions_of_s, s_profile, dt, &
                               int(particle_stream_id(ipart), c_int64_t), step, z, &
                               ierr_coll)
        end if
        if (ierr_coll /= 0) then
            print *, 'Error in stost: ', ierr_coll, 'z = ', z, 'dtaumin = ', dtaumin
        end if
    end subroutine collide

    !> As collide for a full orbit or Pauli particle, whose guiding centre is z.
    subroutine collide_full_orbit(fo, z, steps, ipart, ierr)
        use orbit_fo_boris, only: fo_collide, fo_state_t
        type(fo_state_t), intent(inout) :: fo
        real(dp), intent(inout) :: z(5)
        integer(8), intent(in) :: steps
        integer, intent(in) :: ipart
        integer, intent(out) :: ierr
        integer(8) :: index

        index = (steps - 1)/collisions_of_s%interval
        call fo_collide(fo, collisions_of_s, &
                        dtaumin*real(steps - index*collisions_of_s%interval, dp), &
                        int(particle_stream_id(ipart), c_int64_t), index, ierr)
        z(4) = fo%pabs
    end subroutine collide_full_orbit

    !> True once a collisional marker's kinetic energy is below
    !> thermal_stop_factor times the local main-ion temperature.
    logical function thermalized(z, s_profile)
        use simple_profiles, only: get_plasma_params
        use params, only: particle_energy_eV_effective
        real(dp), intent(in) :: z(5), s_profile
        real(dp) :: te, ti1, ti2, ni1, ni2

        thermalized = .false.
        if (thermal_stop_factor <= 0.0_dp) return
        if (collision_kind == COLLISIONS_LORENTZ_NUSTAR) return
        call get_plasma_params(max(0.0_dp, s_profile), te, ti1, ti2, ni1, ni2)
        thermalized = z(4)**2*particle_energy_eV_effective < thermal_stop_factor*ti1
    end function thermalized

    subroutine write_output
        use field_can_base, only: n_field_evaluations, n_field_evaluations_d1, &
                                  n_field_evaluations_d2
        integer(8) :: total_field_evaluations
        integer(8) :: total_field_evaluations_d1, total_field_evaluations_d2

        ! Sum field evaluations across all threads
        total_field_evaluations = 0
        total_field_evaluations_d1 = 0
        total_field_evaluations_d2 = 0
        !$omp parallel reduction(+:total_field_evaluations, &
        !$omp&                   total_field_evaluations_d1, &
        !$omp&                   total_field_evaluations_d2)
        total_field_evaluations = total_field_evaluations + n_field_evaluations
        total_field_evaluations_d1 = total_field_evaluations_d1 + &
                                     n_field_evaluations_d1
        total_field_evaluations_d2 = total_field_evaluations_d2 + &
                                     n_field_evaluations_d2
        !$omp end parallel

        print *, "Total field evaluations: ", total_field_evaluations
        ! Split by derivative depth: first derivatives only (what explicit
        ! Runge-Kutta paths need) versus second derivatives (what the implicit
        ! symplectic Jacobians need). The two cost different amounts, so a fair
        ! cost-per-accuracy comparison has to weight them separately.
        print *, "  first-derivative  (mode_secders=0): ", total_field_evaluations_d1
        print *, "  second-derivative (mode_secders>0): ", total_field_evaluations_d2

        call write_results

        call write_results_file
        if (nbi_tally_enabled) call nbi_tally_write('nbi_torque.dat')
        if (ntv_tally_enabled) call ntv_tally_write('thermal_ntv.dat')
    end subroutine write_output

    subroutine write_results_file
        use params, only: output_results_netcdf, marker_weights_input
        use netcdf_results_output, only: write_results_netcdf

        if (output_results_netcdf) then
            if (allocated(marker_weights_input)) then
                call write_results_netcdf('results.nc', wall%facet_count, &
                                          marker_weights_input)
            else
                call write_results_netcdf('results.nc', wall%facet_count)
            end if
        end if
    end subroutine write_results_file

    subroutine write_results
        !> Write the per-particle and confined-fraction result files from the
        !> shared result arrays after particle tracing has reached a team-safe
        !> point. Confined fractions are conditional on the numerically resolved
        !> population at each time. Particles not yet finished (for example in an
        !> explicitly requested partial write) keep times_lost = -1.
        use finite_check, only: quiet_nan

        integer :: i, num_lost, resolved_count, unit
        real(dp) :: inverse_times_lost_sum, norm, pass_fraction, trap_fraction

        norm = real(max(ntestpart, 1), dp)

        open (newunit=unit, file='orbit_exit_code.dat', status='replace', &
              action='write')
        close (unit)

        open (newunit=unit, file='times_lost.dat', status='replace', &
              action='write', recl=1024)
        num_lost = 0
        inverse_times_lost_sum = 0.0d0
        do i = 1, ntestpart
            if (orbit_exit_code(i) >= ORBIT_EXIT_NUMERICAL_DOMAIN) then
                times_lost(i) = quiet_nan()
            end if
            write (unit, *) i, times_lost(i), trap_par(i), zstart(1, i), &
                perp_inv(i), zend(:, i)
            if (orbit_exit_code(i) == ORBIT_EXIT_LCFS .or. &
                orbit_exit_code(i) == ORBIT_EXIT_WALL) then
                if (times_lost(i) > 0d0) then
                    num_lost = num_lost + 1
                    inverse_times_lost_sum = inverse_times_lost_sum + &
                                             1.0/times_lost(i)
                end if
            end if
        end do
        close (unit)

        open (newunit=unit, file='orbit_exit_code.dat', status='replace', &
              action='write', recl=1024)
        do i = 1, ntestpart
            write (unit, *) i, orbit_exit_code(i), &
                times_lost(i), boundary_event_radial_residual(i), &
                boundary_event_time_width(i)
        end do
        close (unit)

        if (allocated(orbit_warning_hold_count)) then
            open (newunit=unit, file='orbit_warning_holds.dat', status='replace', &
                  action='write')
            do i = 1, ntestpart
                if (orbit_warning_hold_count(i) == 0) cycle
                write (unit, *) i, orbit_warning_hold_count(i), &
                    orbit_first_warning_step(i), orbit_terminal_exit_code(i), &
                    orbit_terminal_time(i)
            end do
            close (unit)
        end if

        open (newunit=unit, file='avg_inverse_t_lost.dat', status='replace', &
              action='write', recl=1024)
        if (num_lost > 0) then
            write (unit, *) inverse_times_lost_sum/num_lost
        else
            write (unit, *) 0d0
        end if
        close (unit)

        open (newunit=unit, file='confined_fraction.dat', status='replace', &
              action='write', recl=1024)
        do i = 1, ntimstep
            resolved_count = ntestpart - unresolved_orbits(i)
            if (resolved_count > 0) then
                pass_fraction = confpart_pass(i)/real(resolved_count, dp)
                trap_fraction = confpart_trap(i)/real(resolved_count, dp)
            else
                pass_fraction = quiet_nan()
                trap_fraction = quiet_nan()
            end if
            write (unit, *) dble(kt_macro(i))*dtaumin/v0, pass_fraction, &
                trap_fraction, resolved_count
        end do
        close (unit)

        open (newunit=unit, file='unresolved_fraction.dat', status='replace', &
              action='write', recl=1024)
        do i = 1, ntimstep
            write (unit, *) dble(kt_macro(i))*dtaumin/v0, &
                real(unresolved_orbits(i), dp)/norm, ntestpart
        end do
        close (unit)

        if (classification_enabled()) then
            open (newunit=unit, file='class_parts.dat', recl=1024)
            do i = 1, ntestpart
                write (unit, *) i, zstart(1, i), perp_inv(i), iclass(:, i)
            end do
            close (unit)

            ! Continuous fast-classifier scores and validation diagnostics, in
            ! a separate file so class_parts.dat keeps its column contract.
            open (newunit=unit, file='class_scores.dat', status='replace', &
                  action='write', recl=1024)
            do i = 1, ntestpart
                write (unit, *) i, class_scores(:, i), trap_par(i)
            end do
            close (unit)

            if (needs_bminmax_cache()) then
                block
                    use bminmax_mod, only: nsbmnx, hsbmnx, bmin_arr, bmax_arr

                    open (newunit=unit, file='bminmax.dat', recl=1024)
                    do i = 0, nsbmnx
                        write (unit, *) hsbmnx*dble(i), bmin_arr(i), bmax_arr(i)
                    end do
                    close (unit)
                end block
            end if
        end if
    end subroutine write_results

end module simple_main
