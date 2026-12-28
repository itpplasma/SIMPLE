!> Methods that apply to a run, and settings that exclude each other.
module run_method
    use magfie_sub, only: ALBERT
    use simple_mpi, only: mpi_ranks
    use callback, only: output_orbits_macrostep
    use params, only: swcoll, ntestpart, startmode, integmode, class_plot, &
                      fast_class, ntcut, classification_enabled, isw_field_type, &
                      wall_input, orbit_model, orbit_coord, gc_rk4_general, &
                      general_equations, gpu_mode, gpu_backend, gpu_method, &
                      max_weighted_loss, &
                      ORBIT_GC, ORBIT_FULL_ORBIT, ORBIT_CPP_BORIS, &
                      radial_electric_potential_slope
    use nbi_torque, only: nbi_tally_enabled
    use thermal_ntv, only: ntv_tally_enabled
    use orbit_symplectic_base, only: RK4
    use run_wall, only: wall_enabled
    use run_field, only: run_input_kind, INPUT_VMEC, INPUT_TEST, INPUT_SPECTRE, &
                         INPUT_CHARTMAP
    use run_collisions, only: vector_collisions

    implicit none

    private
    public :: fixed_step_method, validate_orbit_model_config, &
              validate_skipped_physics, validate_restart_starts, &
              validate_loss_limit, validate_gpu_production_config, &
              require_gpu_build, simd_tracing_applies, fo_simd_tracing_applies, &
              whole_traces_suffice, validate_mpi_config

    integer, parameter :: dp = kind(1.0d0)

contains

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
        use magfie_sub, only: REFCOORDS, BOOZER
        character(16) :: method

        method = 'midpoint'
        if (isw_field_type == REFCOORDS .or. &
            (isw_field_type == BOOZER .and. general_equations())) method = 'rk4'
    end function automatic_gpu_method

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
                "orbit_model = 'full' does not support orbit classification"
            select case (orbit_coord)
            case (ORBIT_COORD_BOOZER)
                ! The pusher builds B = curl A from the Boozer potential A(s) on the
                ! coord_input geometry, which is consistent only in Boozer angles.
                if (.not. is_boozer_chartmap(coord_input)) error stop &
                    "orbit_coord = 'boozer' needs refcoord_input = a Boozer chartmap"
            case (ORBIT_COORD_COILS)
                if (field_file_kind_of(field_input) /= FIELD_FILE_COILS) error stop &
                    "orbit_coord = 'coils' needs field_input = a coils file"
                if (isw_field_type /= REFCOORDS) error stop &
                    "orbit_coord = 'coils' needs integ_coords = 'refcoords'"
            case default
                error stop "orbit_model = 'full' and 'pauli' need orbit_coord = "// &
                    "'boozer' (Boozer chartmap) or 'coils' (Cartesian position)"
            end select
        case default
            error stop "orbit_model must be 'gc', 'full' or 'pauli'"
        end select
    end subroutine validate_orbit_model_config

    !> Reject combinations in which the selected tracing path would silently
    !> skip part of the requested physics.
    subroutine validate_skipped_physics
        use params, only: tcut, wall_input
        use orbit_symplectic_base, only: symplectic_newton_warning_mode

        if (swcoll .and. run_input_kind() == INPUT_SPECTRE) error stop &
            'collisions are not supported for SPECTRE fields (no collisions are applied)'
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
        if (gpu_method == 'none') error stop &
            "the GPU takes integrator = 'midpoint' or an explicit method"
        if (gpu_method == 'auto') then
            gpu_method = automatic_gpu_method()
            if (integmode /= MIDPOINT .and. fixed_step_method() /= RK4) print '(3a)', &
                ' WARNING: the GPU takes ', trim(gpu_method), &
                ' instead of the given integrator. From v3.0 on this stops the run.'
        end if
        if (all(isw_field_type /= [BOOZER, CANFLUX, MEISS, ALBERT, REFCOORDS]) .or. &
            len_trim(wall_input) > 0 .or. class_plot .or. fast_class .or. &
            ntcut > 0 .or. output_orbits_macrostep .or. orbit_model /= ORBIT_GC) &
            error stop 'gpu_mode=production requires GC loss tracing in Boozer, '// &
            'canonical flux, Meiss, Albert or reference coordinates without '// &
            'wall, orbit output or classifiers'
        if (gpu_method == 'midpoint' .and. isw_field_type == REFCOORDS) error stop &
            "the GPU needs an explicit integrator in reference coordinates"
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

end module run_method
