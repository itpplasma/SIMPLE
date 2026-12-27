module simple_api
    !> Library interface to one SIMPLE run.
    !>
    !> The run configuration is the &config namelist held in module `params`;
    !> set it with simple_read_config and/or by assigning `params` variables,
    !> then call simple_init. The remaining calls repeat the steps of simple.x
    !> (sampling, tracing, classification, output) and add single-orbit
    !> diagnostics. All states are (s, theta, phi, v/v0, v_par/v) in reference
    !> coordinates. The Python package pysimple wraps this module and `params`.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use simple, only: tracer_t
    use params, only: ntestpart, startmode, num_surf, sbeg, zstart, zend, &
        times_lost, trap_par, perp_inv, iclass, class_passing, class_lost, &
        ntimstep, bmod00, bmin, bmax, reallocate_arrays, reset_config, &
        finalize_config, isw_field_type, read_config_text
    use params, only: integmode, rk_table, gc_rk4_general, resolve_integrator, &
                      select_rk4_equations
    use explicit_tables, only: set_table
    use params, only: npoiper2, set_steps, steps_per_turn, DEFAULT_STEPS, orbit_model, &
                      ORBIT_GC
    use simple_profiles, only: read_profiles, reset_profiles, set_profile_table
    use magfie_sub, only: TEST
    use field_can_mod, only: integ_to_ref
    use run_record, only: record_config_file
    use util, only: text_of_unit
    use run_method, only: validate_gpu_production_config
    use run_method, only: validate_orbit_model_config
    use simple_main, only: init_run, init_tracing_field, init_counters
    use run_start, only: init_sampling_field, sample_start
    use vector_trace, only: trace_parallel
    use scalar_trace, only: classify_parallel, trace_orbit
    use run_output, only: write_output
    use orbit_queries, only: compute_canonical_frequencies_flat, &
                             invariants_from_state_flat, &
                             potato_invariants_to_simple_flat, &
                             states_from_invariants_flat, trace_to_cut_flat
    use step_error, only: check_full_orbit_markers

    implicit none
    private

    public :: simple_reset_config, simple_read_config, simple_set_config, &
              simple_set_integrator, &
              simple_init, &
              simple_sample, simple_sample_surface, simple_sample_volume, &
              simple_set_start, simple_trace, simple_classify, simple_get_results, &
              simple_get_classification, simple_write_output, simple_trace_orbit, &
              simple_orbit_frequencies, simple_invariants_from_state, &
              simple_states_from_invariants, simple_potato_invariants, &
              simple_trace_to_cut, simple_reference_info, simple_wall_supported, &
              simple_cylindrical_to_reference, simple_reference_to_cylindrical, &
              simple_set_profile_table

    integer, parameter :: FIELD_NONE = 0, FIELD_SAMPLING = 1, FIELD_TRACING = 2

    type(tracer_t), save :: tracer
    integer, save :: active_field = FIELD_NONE
    real(dp), save :: sampling_surface = -1.0_dp
    integer, save :: loss_steps = DEFAULT_STEPS   ! automatic step count of a loss run
    !> reallocate_arrays resets the starting-line arrays (xstart, volstart) that
    !> init_starting_surf fills, so they must be integrated again before sampling.
    logical, save :: starting_line_stale = .true.

contains

    logical function simple_wall_supported()
        use stl_wall_intersection, only: stl_wall_available

        simple_wall_supported = stl_wall_available
    end function simple_wall_supported

    subroutine simple_set_profile_table(n, table, status)
        integer, intent(in) :: n
        real(dp), intent(in) :: table(6, n)
        integer, intent(out) :: status

        call set_profile_table(n, table, status)
    end subroutine simple_set_profile_table

    !> Physical reference-coordinate metadata: lengths to metres, radial kind
    !> 1 = VMEC s, 2 = chart rho. Normalized TEST and SPECTRE are unsupported.
    subroutine simple_reference_info(length_to_m, radial_kind, status)
        use reference_coordinates, only: ref_coords
        use libneo_coordinates, only: chartmap_coordinate_system_t
        use run_wall, only: chartmap_cart_scale_to_m
        use magfie_sub, only: SPECTRE

        real(dp), intent(out) :: length_to_m
        integer, intent(out) :: radial_kind, status

        length_to_m = 0.01_dp
        radial_kind = 1
        status = 1
        if (isw_field_type == TEST .or. isw_field_type == SPECTRE) return
        if (.not. allocated(ref_coords)) return
        select type (cs => ref_coords)
        class is (chartmap_coordinate_system_t)
            length_to_m = chartmap_cart_scale_to_m
            if (length_to_m <= 0.0_dp) return
            radial_kind = 2
        class default
            continue
        end select
        status = 0
    end subroutine simple_reference_info

    !> Convert physical (R [m], phi [rad], Z [m]) to native reference coordinates.
    !> Return one inverse status per point; invalid results are NaN.
    subroutine simple_cylindrical_to_reference(n, cylindrical, reference, status)
        use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, &
                                                                          ieee_quiet_nan
        use reference_coordinates, only: ref_coords

        integer, intent(in) :: n
        real(dp), intent(in) :: cylindrical(3, n)
        real(dp), intent(out) :: reference(3, n)
        integer, intent(out) :: status(n)
        real(dp) :: scale, point(3), result(3)
        integer :: i, radial_kind, info_status

        reference = ieee_value(0.0_dp, ieee_quiet_nan)
        status = -1
        call simple_reference_info(scale, radial_kind, info_status)
        if (info_status /= 0) return
        do i = 1, n
            if (.not. all(ieee_is_finite(cylindrical(:, i)))) cycle
            if (cylindrical(1, i) <= 0.0_dp) cycle
            point = cylindrical(:, i)
            point(1) = point(1)/scale
            point(3) = point(3)/scale
            call ref_coords%from_cyl(point, result, status(i))
            if (status(i) /= 0) cycle
            if (.not. all(ieee_is_finite(result))) then
                status(i) = -1
                cycle
            end if
            reference(:, i) = result
        end do
    end subroutine simple_cylindrical_to_reference

    !> Convert native reference coordinates to physical (R [m], phi [rad], Z [m]).
    subroutine simple_reference_to_cylindrical(n, reference, cylindrical, status)
        use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, &
                                                                          ieee_quiet_nan
        use reference_coordinates, only: ref_coords

        integer, intent(in) :: n
        real(dp), intent(in) :: reference(3, n)
        real(dp), intent(out) :: cylindrical(3, n)
        integer, intent(out) :: status(n)
        real(dp) :: scale, point(3)
        integer :: i, radial_kind, info_status

        cylindrical = ieee_value(0.0_dp, ieee_quiet_nan)
        status = -1
        call simple_reference_info(scale, radial_kind, info_status)
        if (info_status /= 0) return
        do i = 1, n
            if (.not. all(ieee_is_finite(reference(:, i)))) cycle
            call ref_coords%evaluate_cyl(reference(:, i), point)
            if (.not. all(ieee_is_finite(point))) cycle
            point(1) = point(1)*scale
            point(3) = point(3)*scale
            cylindrical(:, i) = point
            status(i) = 0
        end do
    end subroutine simple_reference_to_cylindrical

    !> Restore all &config and &profiles values to their compiled defaults.
    subroutine simple_reset_config()
        call reset_config
        call reset_profiles
    end subroutine simple_reset_config

    !> Read the &config and &profiles groups of a simple.in file. Values not
    !> in the file keep their current setting. status is nonzero on error. With status 0
    !> the message names the old names in the file and what replaces them.
    subroutine simple_read_config(config_file, status, message)
        character(*), intent(in) :: config_file
        integer, intent(out) :: status
        character(*), intent(out) :: message

        integer :: unit
        character(:), allocatable :: text, explained

        message = ''
        open (newunit=unit, file=config_file, status='old', action='read', &
            iostat=status, iomsg=message)
        if (status /= 0) return
        text = text_of_unit(unit)
        close (unit)
        call read_config_text(text, status, explained)
        message = explained
        if (status /= 0) return
        call read_profiles(config_file)
        call record_config_file(config_file)
    end subroutine simple_read_config

    !> Set &config values from namelist text such as "&config ntestpart=8 /".
    !> status is nonzero for unknown names or malformed values. With status 0 the message
    !> names the old names in the text and what replaces them.
    subroutine simple_set_config(namelist_text, status, message)
        character(*), intent(in) :: namelist_text
        integer, intent(out) :: status
        character(*), intent(out) :: message
        character(:), allocatable :: explained

        call read_config_text(namelist_text, status, explained)
        message = explained
    end subroutine simple_set_config

    !> Change the time stepping after simple_init, by the name of the key integrator or,
    !> without a name, by its number. The next trace chooses its steps anew.
    subroutine simple_set_integrator(name, number, status, message)
        character(*), intent(in) :: name
        integer, intent(in) :: number
        integer, intent(out) :: status
        character(*), intent(out) :: message
        character(17) :: old_table
        integer :: old_number
        logical :: old_general

        old_number = integmode
        old_table = rk_table
        old_general = gc_rk4_general
        status = 0
        message = ''
        if (len_trim(name) > 0) then
            call simple_set_config("&config integrator = '"//trim(name)//"' /", &
                                   status, message)
            if (status /= 0) return
        else
            integmode = number
        end if
        gc_rk4_general = .false.
        call resolve_integrator
        call select_rk4_equations
        call set_table(rk_table)
        if (integmode == old_number .and. rk_table == old_table .and. &
            (gc_rk4_general .eqv. old_general)) return
        if (active_field == FIELD_TRACING) active_field = FIELD_SAMPLING
    end subroutine simple_set_integrator

    !> Validate the configuration and load the field, as simple.x does before
    !> sampling.
    subroutine simple_init()
        call finalize_config
        call validate_orbit_model_config
        call validate_gpu_production_config
        call init_run(tracer)
        call init_sampling_field
        starting_line_stale = .false.
        active_field = FIELD_SAMPLING
        sampling_surface = sbeg(1)
    end subroutine simple_init

    !> Sample n start states as configured by startmode, sbeg and num_surf.
    subroutine simple_sample(n, z)
        integer, intent(in) :: n
        real(dp), intent(out) :: z(5, n)

        call allocate_particles(n)
        call use_sampling_field(needs_starting_line=.true.)
        call sample_start
        z = zstart(1:5, 1:n)
    end subroutine simple_sample

    !> Sample n start states on the flux surface s along the starting field line.
    subroutine simple_sample_surface(n, s, z)
        integer, intent(in) :: n
        real(dp), intent(in) :: s
        real(dp), intent(out) :: z(5, n)

        startmode = 1
        num_surf = 1
        sbeg(1) = s
        call simple_sample(n, z)
    end subroutine simple_sample_surface

    !> Sample n start states uniformly in the volume s_inner < s < s_outer.
    subroutine simple_sample_volume(n, s_inner, s_outer, z)
        integer, intent(in) :: n
        real(dp), intent(in) :: s_inner, s_outer
        real(dp), intent(out) :: z(5, n)

        startmode = 5
        num_surf = 2
        sbeg(1:2) = [s_inner, s_outer]
        call simple_sample(n, z)
    end subroutine simple_sample_volume

    !> Use the n states z as start states. When num_surf = 1 and all states
    !> share one radius, that radius becomes the starting surface, so bmin and
    !> bmax refer to it.
    subroutine simple_set_start(n, z)
        integer, intent(in) :: n
        real(dp), intent(in) :: z(5, n)

        call allocate_particles(n)
        zstart(1:5, 1:n) = z
        if (n > 0) then
            if (maxval(z(1, :)) <= minval(z(1, :))) call set_start_surface(z(1, 1))
        end if
    end subroutine simple_set_start

    !> Trace the start states to trace_time or loss, as simple.x does.
    subroutine simple_trace()
        call use_tracing_field(whole_traces=.true.)
        if (orbit_model /= ORBIT_GC) call check_full_orbit_markers
        call init_counters
        call trace_parallel(tracer)
    end subroutine simple_trace

    !> Trace the start states with orbit classification enabled.
    subroutine simple_classify()
        call use_tracing_field
        call init_counters
        call classify_parallel(tracer)
    end subroutine simple_classify

    !> Copy the per-particle results of the last trace or classification.
    !> times_lost is trace_time for confined, -1 for skipped and NaN for
    !> numerically failed particles.
    subroutine simple_get_results(n, z_end, loss_time, trap_parameter, &
            perp_invariant)
        integer, intent(in) :: n
        real(dp), intent(out) :: z_end(5, n), loss_time(n), trap_parameter(n), &
            perp_invariant(n)

        z_end = zend(1:5, 1:n)
        loss_time = times_lost(1:n)
        trap_parameter = trap_par(1:n)
        perp_invariant = perp_inv(1:n)
    end subroutine simple_get_results

    !> Copy the classification of the last simple_classify call. passing and
    !> lost are 0 or 1; classes holds the J_parallel, topological and fractal
    !> class (0 unclassified, 1 regular, 2 chaotic) per particle.
    subroutine simple_get_classification(n, passing, lost, classes)
        integer, intent(in) :: n
        integer, intent(out) :: passing(n), lost(n), classes(3, n)

        passing = merge(1, 0, class_passing(1:n))
        lost = merge(1, 0, class_lost(1:n))
        classes = iclass(1:3, 1:n)
    end subroutine simple_get_classification

    !> Write the simple.x output files for the last trace.
    subroutine simple_write_output()
        call write_output
    end subroutine simple_write_output

    !> Trace one orbit and return its ntimstep samples in reference coordinates.
    subroutine simple_trace_orbit(z0, nt, trajectory, times, z_end, loss_time)
        real(dp), intent(in) :: z0(5)
        integer, intent(in) :: nt
        real(dp), intent(out) :: trajectory(5, nt), times(nt), z_end(5)
        real(dp), intent(out) :: loss_time

        real(dp), allocatable :: integ_trajectory(:, :)
        integer :: it

        if (nt /= ntimstep) error stop 'simple_trace_orbit: nt must equal n_output_times'
        call simple_set_start(1, reshape(z0, [5, 1]))
        call use_tracing_field
        call init_counters
        allocate (integ_trajectory(5, nt))
        call trace_orbit(tracer, 1, integ_trajectory, times)
        do it = 1, nt
            call integ_to_ref(integ_trajectory(1:3, it), trajectory(1:3, it))
            trajectory(4:5, it) = integ_trajectory(4:5, it)
        end do
        z_end = zend(1:5, 1)
        loss_time = times_lost(1)
    end subroutine simple_trace_orbit

    !> Bounce/transit period, toroidal shift and frequencies of one orbit.
    !> values: period, period_std, delta_phi, delta_phi_std, omega_b, omega_phi.
    !> metadata: status, orbit_class, parallel_direction, n_periods, n_steps.
    subroutine simple_orbit_frequencies(z0, n_periods, max_steps, values, metadata)
        real(dp), intent(in) :: z0(5)
        integer, intent(in) :: n_periods, max_steps
        real(dp), intent(out) :: values(6)
        integer, intent(out) :: metadata(5)

        call set_start_surface(z0(1))
        call use_tracing_field
        call compute_canonical_frequencies_flat(tracer, z0, n_periods, max_steps, &
            values, metadata)
    end subroutine simple_orbit_frequencies

    !> Invariants of one state. values: h0, j_perp, p_phi, axis flux, outward
    !> sign, edge flux.
    subroutine simple_invariants_from_state(z0, values, status)
        real(dp), intent(in) :: z0(5)
        real(dp), intent(out) :: values(6)
        integer, intent(out) :: status

        call use_tracing_field
        call invariants_from_state_flat(tracer, z0, values, status)
    end subroutine simple_invariants_from_state

    !> Start states on the axisymmetric cut matching (h0, j_perp, p_phi),
    !> ordered by major radius. metadata: sigma, section branch, section kind.
    subroutine simple_states_from_invariants(invariants, max_solutions, states, &
            metadata, residuals, cylindrical, n_solutions, status)
        real(dp), intent(in) :: invariants(3)
        integer, intent(in) :: max_solutions
        real(dp), intent(out) :: states(5, max_solutions)
        integer, intent(out) :: metadata(3, max_solutions)
        real(dp), intent(out) :: residuals(max_solutions)
        real(dp), intent(out) :: cylindrical(3, max_solutions)
        integer, intent(out) :: n_solutions, status

        call use_tracing_field
        call states_from_invariants_flat(tracer, invariants, max_solutions, &
            states, metadata, residuals, cylindrical, n_solutions, status)
    end subroutine simple_states_from_invariants

    !> Convert POTATO invariants (h0, j_perp, psi_star) to SIMPLE's convention.
    subroutine simple_potato_invariants(potato, psi_axis, psi_edge, v0_ratio, &
            invariants)
        real(dp), intent(in) :: potato(3), psi_axis, psi_edge, v0_ratio
        real(dp), intent(out) :: invariants(3)

        call potato_invariants_to_simple_flat(potato, psi_axis, psi_edge, &
            v0_ratio, invariants)
    end subroutine simple_potato_invariants

    !> Trace one orbit to its next tip (cut 0), toroidal-period cut (1) or
    !> either (-1). cut_state holds the state and the parallel invariant.
    subroutine simple_trace_to_cut(z0, cut, max_events, cut_state, cut_type, &
            status)
        real(dp), intent(in) :: z0(5)
        integer, intent(in) :: cut, max_events
        real(dp), intent(out) :: cut_state(6)
        integer, intent(out) :: cut_type, status

        call set_start_surface(z0(1))
        call use_tracing_field
        call trace_to_cut_flat(tracer, z0, cut, max_events, cut_state, cut_type, &
            status)
    end subroutine simple_trace_to_cut

    subroutine allocate_particles(n)
        integer, intent(in) :: n

        ntestpart = n
        call reallocate_arrays
        starting_line_stale = .true.
    end subroutine allocate_particles

    subroutine set_start_surface(s)
        real(dp), intent(in) :: s

        if (isw_field_type == TEST) then
            ! Analytic tokamak: B = 1 - r cos(theta), so B ranges over 1 -+ r.
            bmod00 = 1.0_dp
            bmin = 1.0_dp - s
            bmax = 1.0_dp + s
        else if (num_surf == 1) then
            sbeg(1) = s
            call use_sampling_field
        end if
    end subroutine set_start_surface

    subroutine use_sampling_field(needs_starting_line)
        ! The starting field line depends on sbeg(1); integrate it only when the
        ! sampling field is not active on that surface, or when the caller
        ! samples and the line arrays were reset by reallocate_arrays.
        logical, intent(in), optional :: needs_starting_line
        logical :: refill

        if (active_field == FIELD_NONE) error stop 'simple_api: call simple_init first'
        refill = .false.
        if (present(needs_starting_line)) refill = needs_starting_line .and. &
                                                   starting_line_stale
        if (active_field == FIELD_SAMPLING .and. .not. refill) then
            if (abs(sbeg(1) - sampling_surface) <= 0.0_dp) return
        end if
        call init_sampling_field
        starting_line_stale = .false.
        active_field = FIELD_SAMPLING
        sampling_surface = sbeg(1)
    end subroutine use_sampling_field

    !> The automatic step for the accuracy of losses suffices only for whole traces.
    subroutine use_tracing_field(whole_traces)
        logical, intent(in), optional :: whole_traces
        logical :: only_losses

        if (active_field == FIELD_NONE) error stop 'simple_api: call simple_init first'
        if (active_field /= FIELD_TRACING) then
            call init_tracing_field
            loss_steps = steps_per_turn
        end if
        active_field = FIELD_TRACING
        only_losses = .false.
        if (present(whole_traces)) only_losses = whole_traces
        if (npoiper2 /= 0) return
        if (only_losses) then
            call set_steps(loss_steps)
        else
            call set_steps(max(loss_steps, DEFAULT_STEPS))
        end if
    end subroutine use_tracing_field

end module simple_api
