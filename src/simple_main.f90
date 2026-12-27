!> Runs SIMPLE from the input file to the results.
module simple_main
    use simple, only: tracer_t
    use diag_mod, only: icounter
    use equilibrium_files, only: radial_current
    use magfie_sub, only: SPECTRE
    use simple_mpi, only: mpi_rank, mpi_ranks, mpi_is_root, mpi_owned_count, &
                          mpi_broadcast_r64
    use field_can_mod, only: ref_to_integ
    use params, only: swcoll, ntestpart, dtau, dtaumin, ntau, v0, kpart, &
                      confpart_pass, confpart_trap, unresolved_orbits, times_lost, &
                      orbit_exit_code, boundary_event_radial_residual, &
                      boundary_event_time_width, integmode, generate_start_only, &
                      bmin, bmax, zstart, isw_field_type, orbit_model, orbit_coord, &
                      gc_rk4_general, gpu_mode, loss_tau, max_weighted_loss, &
                      ORBIT_GC, ORBIT_CPP_BORIS, ORBIT_EXIT_STOPPED
    use diag_counters, only: diag_counters_init
    use progress_monitor, only: progress_init, progress_finalize
    use restart_mod, only: read_restart_data, restore_confined_counts
    use stl_wall_intersection, only: stl_wall_finalize
    use run_wall, only: wall
    use run_field, only: run_input_kind, init_field, INPUT_VMEC, INPUT_SPECTRE, &
                         INPUT_VMECPP
    use run_start, only: init_sampling_field, sample_start
    use run_collisions, only: init_collisions, set_collision_interval
    use run_method, only: validate_orbit_model_config, validate_skipped_physics, &
                          validate_restart_starts, validate_loss_limit, &
                          validate_gpu_production_config, validate_mpi_config
    use scalar_trace, only: weighted_loss
    use vector_trace, only: trace_parallel
    use step_error, only: accepted_error, markers_to_repeat, losses_comparable, &
                          finer_steps_taken, losses_of_run, compare_losses, &
                          check_guiding_centre_step, check_full_orbit_markers, &
                          losses_t
    use run_output, only: gather_results, needs_bminmax_cache, write_output, &
                          write_results_file

    implicit none

    private
    public :: main, load_config, init_run, init_tracing_field, init_counters

    integer, parameter :: dp = kind(1.0d0)

contains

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
        call report_equilibrium_effect(norb)
        call report_radial_current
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
        use params, only: ro0
        real(dp) :: error(2)

        if (.not. field_from_equilibrium()) return
        if (all(isw_field_type /= [CANFLUX, BOOZER, MEISS, ALBERT])) return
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

    !> True if field and coordinates come from the equilibrium file.
    logical function field_from_equilibrium() result(same)
        use params, only: coord_input, field_input, netcdffile

        same = run_input_kind() == INPUT_VMEC .and. &
               (field_input == '' .or. field_input == netcdffile) .and. &
               (coord_input == '' .or. coord_input == netcdffile)
    end function field_from_equilibrium

    !> libneo warns of a radial current when it reads the file. The warning at the end of
    !> the output cannot be missed.
    subroutine report_radial_current
        use equilibrium_consistency, only: LARGE_RADIAL_CURRENT
        use field_file_kind, only: field_file_kind_of, FIELD_FILE_COILS
        use params, only: field_input

        if (run_input_kind() /= INPUT_VMEC .or. .not. mpi_is_root()) return
        ! The field of coils is not that of the file.
        if (field_file_kind_of(field_input) == FIELD_FILE_COILS) return
        print '(a,f0.2,a)', ' Radial current of the equilibrium file: ', &
            100.0_dp*radial_current, ' % of the grad-B drift'
        if (radial_current > LARGE_RADIAL_CURRENT) print '(a)', &
            ' WARNING: an equilibrium has no radial current. The losses of this', &
            '   file can be wrong in all coordinates and codes. Solve the', &
            '   equilibrium with more poloidal and toroidal modes.'
    end subroutine report_radial_current

    !> Writes by how much the losses change in the field without radial current on the same
    !> flux surfaces.
    subroutine report_equilibrium_effect(norb)
        use equilibrium_lambda, only: register_consistent_equilibrium
        use params, only: allow_poor_equilibrium, coord_input, field_input, &
                          netcdffile, ns_s, ns_tp, multharm, set_steps, steps_per_turn
        type(tracer_t), intent(inout) :: norb
        character(*), parameter :: SOLVED = 'equilibrium without radial current'
        !> Two equilibria of 0.3 % lost as many markers of 2048 as with more modes.
        real(dp), parameter :: NEGLIGIBLE = 3.0e-3_dp
        logical, allocatable :: traced(:)
        logical :: large, allow
        integer :: steps
        real(dp) :: field_error
        character(len(netcdffile)) :: file
        type(losses_t) :: kept

        if (.not. losses_comparable() .or. .not. field_from_equilibrium()) return
        if (radial_current < NEGLIGIBLE) return
        steps = steps_per_turn
        kept = losses_of_run()
        file = netcdffile
        call register_consistent_equilibrium(trim(file), SOLVED, field_error)
        if (mpi_is_root()) print '(a,es8.1)', &
            ' Error of the magnetic field by the radial current of the file: ', &
            field_error
        ! The run is complete, and a poor comparison must not stop it.
        allow = allow_poor_equilibrium
        allow_poor_equilibrium = .true.
        call read_field(SOLVED)
        call init_tracing_field
        ! See report_radial_effect.
        call set_steps(2*max(steps, steps_per_turn))
        call compare_losses(norb, 'loss_error_equilibrium.dat', &
                            'the radial current of the file', traced, large)
        if (large .and. mpi_is_root()) print '(a)', &
            ' WARNING: the radial current of the equilibrium file changes the'// &
            ' losses by more than the accepted error'
        call read_field(trim(file))
        allow_poor_equilibrium = allow
        call kept%restore
        call set_steps(steps)

    contains

        subroutine read_field(name)
            character(*), intent(in) :: name

            if (field_input /= '') field_input = name
            if (coord_input /= '') coord_input = name
            call init_field(norb, name, ns_s, ns_tp, multharm, integmode)
        end subroutine read_field
    end subroutine report_equilibrium_effect

    !> Writes by how much canonical flux coordinates change the lost fraction of a run in
    !> Boozer coordinates. They keep the radial covariant field component and, along field
    !> lines, the length element of a file with a radial current. Boozer coordinates do not.
    !> The drifts tell where this can matter, but not how many markers change their fate.
    subroutine report_radial_effect(norb)
        use boozer_radial_bound, only: radial_drift_bound
        use field_can_mod, only: init_field_can
        use magfie_sub, only: BOOZER, CANFLUX
        use params, only: ro0, set_steps, steps_per_turn
        type(tracer_t), intent(inout) :: norb
        !> Relative change of the radial drift that no loss fraction shows.
        real(dp), parameter :: NEGLIGIBLE = 1.0e-3_dp
        logical, allocatable :: traced(:)
        logical :: large
        integer :: steps
        type(losses_t) :: kept

        if (isw_field_type /= BOOZER .or. .not. losses_comparable()) return
        if (.not. field_from_equilibrium()) return
        if (max(radial_drift_bound(ro0), radial_current) < NEGLIGIBLE) return
        steps = steps_per_turn
        kept = losses_of_run()
        isw_field_type = CANFLUX
        call init_field_can(CANFLUX)
        call init_tracing_field
        ! Twice the steps keep the error of the steps out of the comparison, since a few
        ! markers may need more of them in this field.
        call set_steps(2*max(steps, steps_per_turn))
        call compare_losses(norb, 'loss_error_radial.dat', &
                            'canonical flux coordinates', traced, large)
        if (large .and. mpi_is_root()) print '(a)', &
            ' WARNING: Boozer coordinates change the losses by more than the'// &
            ' accepted error, use integ_coords = 0'
        ! The results file describes the run in Boozer coordinates.
        call kept%restore
        isw_field_type = BOOZER
        call set_steps(steps)
    end subroutine report_radial_effect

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

    subroutine init_bminmax
        use find_bminmax_sub, only: init_bminmax_arrays

        ! Populate bminmax arrays with the active tracing magfie backend.
        ! Single-surface runs refine their extrema directly in init_tracing_field;
        ! this radial cache is needed when particles span multiple surfaces.
        call init_bminmax_arrays
    end subroutine init_bminmax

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

end module simple_main
