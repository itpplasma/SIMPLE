module params
    use, intrinsic :: iso_fortran_env, only: int8, int64, error_unit
    use neo_random, only: random_number, random_seed
    use equilibrium_files, only: remove_radial_current
    use util, only: pi, c, e_charge, p_mass, ev, ion_mass
    use parmot_mod, only: ro0, rmu
    use new_vmec_stuff_mod, only: axis_healing, s_axis_heal, &
                                  axis_healing_polyfit_degree, &
                                  netcdffile, ns_s, ns_tp, multharm, vmec_B_scale, &
                                  vmec_RZ_scale
    use velo_mod, only: isw_field_type
    use magfie_sub, only: TEST, CANFLUX, BOOZER
    use field_boozer_chartmap, only: is_boozer_chartmap
    use field_can_mod, only: eval_field => evaluate, field_can_t, &
                             set_poor_equilibrium_override
    use field_can_base, only: set_radial_electric_potential_slope
    use orbit_symplectic_base, only: symplectic_integrator_t, &
                                     MIDPOINT, &
                                     boundary_event_fraction_tolerance, &
                                     boundary_event_radial_tolerance, &
                                     symplectic_newton_warning_mode
    use vmecin_sub, only: stevvo
    use callback, only: output_orbits_macrostep

    implicit none

    private :: config_value_is_finite

    ! Define real(dp) kind parameter
    integer, parameter :: dp = kind(1.0d0)
    integer          :: nper = 1000, ntestpart = 1024
    integer          :: zstart_dim1 = 5
    real(dp) :: dphi, phibeg = 0d0, bmod00, rlarm, bmax, bmin
    real(dp) :: tau, dtau, dtaumin, xi
    real(dp) :: RT0, R0i, cbfi, bz0i, bf0, rbig
    real(dp), dimension(1024) :: sbeg = 0.5d0
    real(dp) :: thetabeg = 0.0d0
    real(dp), dimension(:), allocatable :: bstart, volstart
    !where npoi is used, add a dimension at the end for sbeg
    real(dp), dimension(:, :), allocatable :: xstart
    real(dp), dimension(:, :), allocatable :: zstart, zend
    real(dp), dimension(:), allocatable :: confpart_trap, confpart_pass
    integer, dimension(:), allocatable :: unresolved_orbits
    real(dp), dimension(:), allocatable :: times_lost
    real(dp), dimension(:), allocatable :: boundary_event_radial_residual
    real(dp), dimension(:), allocatable :: boundary_event_time_width
    integer, dimension(:), allocatable :: orbit_exit_code
    integer, allocatable :: orbit_warning_hold_count(:), orbit_first_warning_step(:)
    integer, allocatable :: orbit_terminal_exit_code(:)
    real(dp), allocatable :: orbit_terminal_time(:)
    integer, parameter :: ORBIT_EXIT_COMPLETED = 0
    integer, parameter :: ORBIT_EXIT_LCFS = 1
    integer, parameter :: ORBIT_EXIT_WALL = 2
    integer, parameter :: ORBIT_EXIT_SKIPPED = 3
    ! A collisionless warning-mode marker whose validated last state is in the
    ! axis-local core after all recovery methods are exhausted. It is not a
    ! physical loss and is conservatively counted confined, with the distinct
    ! code retained for auditability.
    ! A collisional marker whose kinetic energy fell below
    ! thermal_stop_factor times the local main-ion temperature. It has joined
    ! the thermal population and is counted confined, not lost.
    integer, parameter :: ORBIT_EXIT_THERMALIZED = 5
    ! A marker still inside when the weighted losses exceeded max_weighted_loss, which
    ! ended the trace: confined until then, unresolved afterwards.
    integer, parameter :: ORBIT_EXIT_STOPPED = 6
    integer, parameter :: ORBIT_EXIT_NUMERICAL_DOMAIN = 101
    integer, parameter :: ORBIT_EXIT_NUMERICAL_MAXITER = 102
    integer, parameter :: ORBIT_EXIT_NUMERICAL_LINEAR = 103
    integer, parameter :: ORBIT_EXIT_NUMERICAL_EVENT = 104
    integer, parameter :: ORBIT_EXIT_NUMERICAL_FULL_ORBIT = 105
    ! A marker whose failed symplectic steps needed more than max_rk_recoveries
    ! RK recoveries: its trajectory is no longer the symplectic one (#508), so it
    ! is unresolved from that macrostep on.
    integer, parameter :: ORBIT_EXIT_RECOVERY_STORM = 106
    real(dp) :: contr_pp = -1d0
    integer          :: ibins
    logical          :: generate_start_only = .False.
    integer          :: startmode = 1
    integer :: fusion_grid(3) = (/128, 32, 32/)
    !> Neutral beam births (startmode 8): beamlet file, path step and length [m].
    character(1000) :: nbi_file = 'nbi_beamlets.dat'
    real(dp) :: nbi_path_step = 0.005d0, nbi_path_length = 8.0d0
    !> Radial bins of the beam torque tally in VMEC s; 0 switches the tally off,
    !> as needed on chartmap reference coordinates.
    integer :: nbi_torque_bins = 50
    !> Thermal delta-f NTV tally (thermal_ntv.f90), writes thermal_ntv.dat.
    logical :: ntv_tally = .false.
    !> A_1, A_2 of the weight equation dw = -(A_1 + A_2 E/T) dP/(dP/ds).
    real(dp) :: ntv_drive(2) = 0.0d0
    !> Drive the weight with the flux displacement ds.
    logical :: ntv_flux_drive = .false.
    !> Background temperature T of the tally [eV].
    real(dp) :: ntv_temperature_eV = 0.0d0
    !> Range of the birth s of the markers whose torque is tallied.
    real(dp) :: ntv_bin(2) = (/0.0d0, 1.0d0/)
    !> Start of the tally window [s].
    real(dp) :: ntv_window_start = 0.0d0
    real(dp) :: grid_density = 0d0
    logical          :: special_ants_file = .False.

    integer :: ntau ! number of dtaumin in dtau
    integer(8) :: n_microsteps_total = 0_8
    character(16) :: macrostep_time_grid = 'linear'
    integer, allocatable :: ntau_macro(:)
    integer(8), allocatable :: kt_macro(:)

    integer :: integmode = MIDPOINT
    !> 'midpoint' steps many markers at once in single precision wherever the run allows
    !> it, 'midpoint64' traces every marker in double precision.
    character(16) :: cpu_method = 'midpoint'

    ! GPU execution is configured in the same namelist as the CPU run. The default is
    ! the midpoint step on the device of the build, CUDA or Metal.
    character(16) :: gpu_mode = 'off'
    character(16) :: gpu_backend = 'auto'
    character(16) :: gpu_method = 'auto'
    !> Coefficients of the explicit step of integmode = 23, see explicit_tables.
    character(17) :: rk_table = 'rk4'
    !> Trace VMEC files that fail libneo's Boozer equilibrium checks. The
    !> required reason is logged with the override.
    logical :: allow_poor_equilibrium = .false.
    character(256) :: poor_equilibrium_reason = ''
    integer :: gpu_num_devices = 1  ! GPUs per process; 0 = every visible GPU
    !> The trace stops once the sum of exp(-t/loss_tau) over the losses, divided by the
    !> number of markers, exceeds max_weighted_loss (arXiv:2606.19523). It never does for 1.
    real(dp) :: loss_tau = 0.1d0, max_weighted_loss = 1.0d0

    ! Orbit model selector. 0 = guiding-center (GC), the default symplectic
    ! gyro-averaged path. 7 = full orbit (FO), the gyro-resolved Boris pusher in
    ! Cartesian on the Boozer/chartmap chart, the ASCOT-style counterpart to GC.
    ! 8 = classical Pauli particle (CPP) with the same Boris pusher: started on the
    ! guiding centre with v_perp = 0 and the mirror force -mu grad|B| added, so the
    ! step need not resolve the gyration. Values 1-6 are reserved for other models.
    integer, parameter :: ORBIT_GC = 0
    integer, parameter :: ORBIT_FULL_ORBIT = 7
    integer, parameter :: ORBIT_CPP_BORIS = 8
    integer :: orbit_model = ORBIT_GC

    ! Field and geometry of orbit_model = 7 and 8. 1 = Boozer chartmap, which shares
    ! the production GC field. 2 = coil field splined in cylindrical position, pushed
    ! without flux coordinates. The VMEC file only labels surfaces and decides losses.
    integer, parameter :: ORBIT_COORD_BOOZER = 1
    integer, parameter :: ORBIT_COORD_COILS = 2
    integer, parameter :: ORBIT_COORD_CARTESIAN = 3
    integer :: orbit_coord = 0
    logical :: gc_rk4_general = .false.  ! set from integmode, not an input

    integer :: kpart = 0 ! progress counter for particles

    !> Tolerance of the Newton solves and of RK45. 0 = 1e-13 for the Newton solves, and for
    !> RK45 the largest one that the trace time allows (step_error).
    real(dp) :: relerr = 0d0
    real(dp), parameter :: NEWTON_TOLERANCE = 1d-13
    logical :: automatic_relerr = .false.  ! set from relerr, not an input

    integer :: canonical_grid_nr = 62
    integer :: canonical_grid_ntheta = 63
    integer :: canonical_grid_nphi = 64
    real(dp) :: canonical_ode_relerr = 1d-11

    real(dp), allocatable :: trap_par(:), perp_inv(:)
    !> Continuous classifier values, one row per particle:
    !> 1 = normalized J_parallel RMS drift rate per precession turn,
    !> 2 = first-half/second-half rotation-number drift,
    !> 3 = achieved precession turns, 4 = J_parallel samples,
    !> 5 = rotation samples per half, 6 = number of tips.
    !> Columns 7:10 retain the legacy spread, reference, topology margin and
    !> status for published-classifier validation; objectives use columns 1:2.
    real(dp), allocatable :: class_scores(:, :)
    integer, parameter :: n_class_scores = 10
    integer, allocatable :: iclass(:, :)
    logical, allocatable :: class_passing(:), class_lost(:)

    integer, parameter :: n_tip_vars = 6
    ! variables to evaluate at tip: z(1..5), par_inv
    integer :: nplagr, nder, npl_half
    integer :: norbper, nfp
    real(dp) :: fper, zerolam = 0d0

    real(dp) :: tcut = -1d0
    integer(8) :: ntcut
    integer :: nturns = 8
    logical          :: class_plot = .False.    !<=AAA
    real(dp) :: cut_in_per = 0d0        !<=AAA

    logical :: fast_class = .False.
    !if .true. quit immeadiately after fast classification

    ! Background ions of the collisions, by default D and T.
    logical :: swcoll = .False.
    real(dp) :: am1 = 2.0d0, am2 = 3.0d0, Z1 = 1.0d0, Z2 = 1.0d0
    real(dp) :: dchichi, slowrate, dchichi_norm, slowrate_norm
    logical :: deterministic = .False.

    ! Further configuration parameters
    integer          :: notrace_passing = 0
    real(dp) :: facE_al = 1d0
    ! > particle energy in eV; <= 0 selects 3.5 MeV/facE_al
    real(dp) :: particle_energy_eV = -1.0_dp
    real(dp) :: particle_energy_eV_effective = 3.5d6
    real(dp) :: trace_time = 1d-1
    integer :: ntimstep = 10000, npoiper = 100, n_e = 2
    !> Steps per path length 2 pi R0 at full speed, 0 = fewest steps within step_error
    integer :: npoiper2 = 0
    !> Accepted relative error of bounce frequency and energy if npoiper2 = 0. 0 = half the largest
    !> statistical error of a loss fraction, 1/(4 sqrt(ntestpart))
    real(dp) :: step_error = 0d0
    !> Trace some markers again with twice the steps and write loss_error.dat.
    logical :: check_losses = .true.
    integer, parameter :: DEFAULT_STEPS = 256
    integer, protected :: steps_per_turn = DEFAULT_STEPS !< npoiper2 or the chosen number
    real(dp) :: n_d = 4
    real(dp) :: m_ion = 3.97259969009d0 !< test-ion mass in proton masses

    real(dp) :: v0

    ! > 'full' (Coulomb operator), 'lorentz_nustar' (monoenergetic pitch
    ! > scattering), or the full operator restricted to one part for
    ! > diagnostics: 'full_no_pitch' (slowing down and energy diffusion),
    ! > 'pitch_only' (pitch scattering at fixed energy) or 'drag_only'
    ! > (slowing down without energy diffusion or pitch scattering)
    character(24) :: collision_model = 'full'
    ! > Collision step of the full operator: 'adaptive' (substepped, default)
    ! > or 'euler', one Euler-Maruyama step per microstep in (p, lambda), term
    ! > for term ASCOT5's mccc_gc_euler step, for marker-wise comparison.
    character(16) :: collision_scheme = 'adaptive'
    !> Steps between two collisions of a marker, 0 = 1/16 of the steps per 2 pi R0
    integer :: collision_interval = 0
    ! > Noise of the 'euler' scheme: 'random' (the marker's stream),
    ! > 'counter' (shared with ASCOT5: a function of collision_noise_seed,
    ! > marker index and microstep) or 'zero' (drift only)
    character(16) :: collision_noise = 'random'
    integer(8) :: collision_noise_seed = 0
    ! Stop a collisional marker once E < thermal_stop_factor*T_i(s); 0 disables.
    real(dp) :: thermal_stop_factor = 0.0d0
    ! > Lorentz mode: nu* = R0*nu/(abs(iota)*v0), must be >= 0
    real(dp) :: nu_star_standard = -1.0_dp
    ! > Lorentz mode: local major radius R0 in cm, must be > 0
    real(dp) :: lorentz_major_radius_cm = -1.0_dp
    ! > Lorentz mode: local rotational transform, must be nonzero
    real(dp) :: lorentz_iota = 0.0_dp
    real(dp) :: lorentz_nu = 0.0_dp
    ! > slope of Phi(s) = slope*s, added to the Boozer Hamiltonian H (normalized units)
    real(dp) :: radial_electric_potential_slope = 0.0_dp

    logical :: debug = .False.
    logical :: output_results_netcdf = .True.
    logical :: restart = .False.
    integer :: ierr

    integer :: batch_size = 2000000000  ! Initialize large so batch mode is not default
    integer :: particle_index_offset = 0
    integer :: ran_seed = 42
    !> Seed of a run without `deterministic`, new in every run and kept in results.nc.
    integer, protected :: drawn_seed = 42
    integer :: num_surf = 1
    logical :: reuse_batch = .False.
    integer, dimension(:), allocatable :: idx

    !> Warning mode may consume one isolated, fully exhausted numerical
    !> microstep. A second consecutive failure is terminal rather than freezing
    !> the remainder of the orbit at one phase-space point.
    integer, parameter :: max_consecutive_warning_holds = 1
    ! RK recoveries one marker may need before it counts as unresolved.
    integer :: max_rk_recoveries = 1000

    character(1000) :: field_input = ''
    character(1000) :: coord_input = ''
    !> Optional netCDF profile label s(R, phi, Z) for the collision profiles
    !> with integ_coords = REFCOORDS, MEISS or ALBERT (format: src/profile_label.f90).
    character(1000) :: profile_label_file = ''
    character(1000) :: wall_input = ''
    !> Optional file with one relative source weight per start.dat row
    !> (startmode 2 or 6), written to results.nc marker_weight.
    character(1000) :: marker_weight_file = ''
    real(dp), allocatable :: marker_weights_input(:)
    character(16) :: wall_units = 'm'
    real(dp) :: wall_query_min_rho = -1.0_dp  ! -1: LCFS radius, 0: all chords, >0: chart-radius cutoff
    !> Effective radius below which STL wall queries are skipped.
    real(dp) :: wall_query_rho_lcfs = -1.0_dp
    character(16) :: chart_boundary_kind = 'auto'
    character(16) :: chart_boundary_kind_effective = 'lcfs'
    integer :: integ_coords = -1000  ! Sentinel: -1000 means user did not set it
    !> SPECTRE interface treatment: only full orbit (3) is supported.
    integer :: crossing_level = 3
    !> Full orbit near SPECTRE interfaces: entry distance in radial gyroradii
    !> and the relative tolerance of RK45 on the sharp per-volume field.
    !> 1.5 keeps the switch's p_zeta invariant as at 3 (entry 1 breaks it) at
    !> about half the FO time (concept/spectre_loss_study/results/fo-residence).
    real(dp) :: spectre_fo_entry_larmor = 1.5_dp
    real(dp) :: spectre_fo_tolerance = 1.0e-9_dp
    !> Per-volume FO spline points: rho, theta, zeta per field period.
    integer :: spectre_fo_grid(3) = (/32, 64, 32/)
    !> Loss at the outer SPECTRE boundary: 'guiding_centre' when the guiding
    !> centre crosses it, as for VMEC and GVEC fields; 'particle' when the full
    !> orbit touches it, a finite-Larmor-radius loss.
    character(16) :: spectre_outer_loss = 'guiding_centre'
    !> Interfaces whose largest jump of |B|/B or of the field direction is
    !> below this are crossed by the guiding centre directly, with an error
    !> of that size per crossing, instead of in full orbit.
    real(dp) :: spectre_fo_jump_tol = 1.0e-3_dp
    logical :: spectre_sbeg_is_toroidal_flux = .false.

    !> SPECTRE per-volume Meiss construction grid (n_r, n_th, n_phi). Each volume
    !> allocates rank-3 arrays plus batch splines of this size, so the
    !> total peak memory scales as Mvol*n_r*n_th*n_phi. spectre_ncon_phi = -1 means
    !> automatic: 32 for fields with toroidal harmonics and a minimal phi grid
    !> for axisymmetric fields (all n = 0),
    !> the dominant memory saver for tokamak cases. A positive value forces that
    !> phi count verbatim, bypassing the axisymmetric clamp.
    integer :: spectre_ncon_r = 48
    integer :: spectre_ncon_th = 48
    integer :: spectre_ncon_phi = -1
    integer :: spectre_ncon_order = 5
    integer :: spectre_ncon_ode_max_steps = 1000000
    real(dp) :: spectre_ncon_ode_relerr = 1.0e-2_dp

    ! Keys of &config up to v1.7.0. A run that sets one stops with the advice.
    type, private :: removed_key_t
        character(25) :: name
        character(80) :: advice
    end type removed_key_t
    !&<
    type(removed_key_t), parameter, private :: removed_keys(*) = [ &
        removed_key_t('isw_field_type', 'use integ_coords, same values'), &
        removed_key_t('old_axis_healing', &
            'delete it, or set axis_healing = ''legacy'' for .false.'), &
        removed_key_t('old_axis_healing_boundary', &
            'delete it, or set axis_healing = ''legacy_adaptive'' for .false.'), &
        removed_key_t('axis_healing_power_law', &
            'delete it, or set axis_healing = ''powerlaw'' for .true.'), &
        removed_key_t('rho_axis_heal', 'use s_axis_heal = rho_axis_heal**2'), &
        removed_key_t('densi1', 'set the density in &profiles, ni1_scale'), &
        removed_key_t('densi2', 'set the density in &profiles, ni2_scale'), &
        removed_key_t('tempi1', 'set the temperature in &profiles, Ti1_scale'), &
        removed_key_t('tempi2', 'set the temperature in &profiles, Ti2_scale'), &
        removed_key_t('tempe', 'set the temperature in &profiles, Te_scale'), &
        removed_key_t('bmod_ref', 'use vmec_B_scale to scale the field'), &
        removed_key_t('local', 'use num_surf = 0 for starts in the volume'), &
        removed_key_t('loopskip', 'delete it, it had no effect'), &
        removed_key_t('macrostep_log_ratio', 'delete it, it had no effect'), &
        removed_key_t('field_tables_order', 'delete it, it had no effect'), &
        removed_key_t('checkpoint_interval', 'delete it, it had no effect'), &
        removed_key_t('output_error', 'delete it, it had no effect')]
    !&>

    namelist /config/ notrace_passing, nper, npoiper, ntimstep, ntestpart, &
        trace_time, num_surf, sbeg, phibeg, thetabeg, contr_pp, &
        facE_al, particle_energy_eV, npoiper2, step_error, check_losses, &
        remove_radial_current, &
        n_e, n_d, netcdffile, &
        ns_s, ns_tp, multharm, &
        generate_start_only, startmode, fusion_grid, grid_density, &
        nbi_file, nbi_path_step, nbi_path_length, nbi_torque_bins, &
        ntv_tally, ntv_drive, ntv_temperature_eV, ntv_bin, ntv_window_start, &
        ntv_flux_drive, &
        special_ants_file, integmode, orbit_model, orbit_coord, relerr, &
        cpu_method, gpu_mode, gpu_backend, gpu_method, rk_table, gpu_num_devices, &
        loss_tau, max_weighted_loss, &
        symplectic_newton_warning_mode, max_rk_recoveries, &
        boundary_event_fraction_tolerance, boundary_event_radial_tolerance, &
        canonical_grid_nr, canonical_grid_ntheta, canonical_grid_nphi, &
        canonical_ode_relerr, &
        tcut, nturns, debug, &
        class_plot, cut_in_per, fast_class, vmec_B_scale, &
        vmec_RZ_scale, swcoll, collision_model, collision_scheme, collision_noise, &
        collision_interval, &
        collision_noise_seed, thermal_stop_factor, nu_star_standard, &
        lorentz_major_radius_cm, lorentz_iota, radial_electric_potential_slope, &
        deterministic, allow_poor_equilibrium, poor_equilibrium_reason, &
        axis_healing, s_axis_heal, axis_healing_polyfit_degree, &
        am1, am2, Z1, Z2, &
        batch_size, ran_seed, particle_index_offset, reuse_batch, &
        field_input, coord_input, profile_label_file, &
        marker_weight_file, &
        wall_input, wall_units, wall_query_min_rho, chart_boundary_kind, &
        integ_coords, crossing_level, &
        spectre_fo_entry_larmor, spectre_fo_tolerance, spectre_fo_grid, &
        spectre_outer_loss, spectre_fo_jump_tol, &
        spectre_sbeg_is_toroidal_flux, spectre_ncon_r, spectre_ncon_th, &
        spectre_ncon_phi, spectre_ncon_order, spectre_ncon_ode_max_steps, &
        spectre_ncon_ode_relerr, &
        output_results_netcdf, &
        output_orbits_macrostep, macrostep_time_grid, restart

    integer(int8), allocatable :: wall_hit(:)
    integer, allocatable :: wall_hit_triangle(:)
    real(dp), allocatable :: wall_hit_cart(:, :)
    real(dp), allocatable :: wall_hit_normal_cart(:, :)
    real(dp), allocatable :: wall_hit_cos_incidence(:)
    real(dp), allocatable :: wall_hit_angle_rad(:)

contains

    !> Step of a run with the given steps per 2 pi R, a whole fraction of the output interval.
    real(dp) function step_length(steps)
        integer, intent(in) :: steps

        step_length = dtau/ceiling(dtau/(2.d0*pi*rbig/steps))
    end function step_length

    subroutine read_config(config_file)
        character(*), intent(in) :: config_file

        call read_config_namelist(config_file)
        call finalize_config
    end subroutine read_config

    subroutine read_config_namelist(config_file)
        ! Read the &config group without resolving aliases or validating.
        character(*), intent(in) :: config_file
        integer :: unit, status
        character(256) :: message, line
        character(:), allocatable :: removed

        open (newunit=unit, file=config_file, status='old', action='read')
        read (unit, nml=config, iostat=status, iomsg=message)
        if (status /= 0) then
            ! Not every compiler names the rejected key, but the read stops there.
            backspace (unit, iostat=status)
            read (unit, '(a)', iostat=status) line
            if (status /= 0) line = ''
            write (error_unit, '(a)') 'Cannot read &config of '//trim(config_file)// &
                ': '//trim(message), 'near the line: '//trim(line)
            removed = removed_keys_in_file(unit)
            if (len(removed) > 0) write (error_unit, '(a)') 'Change the input:'//removed
            error stop 'invalid &config namelist'
        end if
        close (unit)
    end subroutine read_config_namelist

    !> Advice on every removed key that an open input file sets, empty if there is none.
    function removed_keys_in_file(unit) result(found)
        integer, intent(in) :: unit
        character(:), allocatable :: found
        character(1024) :: line
        integer :: status

        found = ''
        rewind (unit, iostat=status)
        do while (status == 0)
            read (unit, '(a)', iostat=status) line
            if (status == 0) call list_removed_keys(line, found)
        end do
    end function removed_keys_in_file

    subroutine reset_config
        ! Restore every &config value to its compiled default. The first call
        ! records the defaults, so call it before changing any value.
        integer, save :: defaults_unit
        logical, save :: recorded = .false.

        if (.not. recorded) then
            open (newunit=defaults_unit, status='scratch', delim='apostrophe')
            write (defaults_unit, nml=config)
            recorded = .true.
        end if
        rewind (defaults_unit)
        read (defaults_unit, nml=config)
        automatic_relerr = .false.
        isw_field_type = CANFLUX
        gc_rk4_general = .false.
    end subroutine reset_config

    !> RK4 needs no canonical momentum. It steps the equations of RK45 (integmode = 0), except
    !> in Boozer and canonical flux coordinates. In the gauge of Meiss and Albert coordinates
    !> p_phi varies so fast along the orbit that it needs twice the steps.
    subroutine select_rk4_equations
        use magfie_sub, only: VMEC, MEISS, ALBERT, REFCOORDS
        use orbit_symplectic_base, only: RK4, RK45

        if (integmode == RK4 .and. orbit_model == 0 .and. &
            any(isw_field_type == [VMEC, MEISS, ALBERT, REFCOORDS])) then
            integmode = RK45
            gc_rk4_general = .true.
        else if (integmode /= RK45) then
            gc_rk4_general = .false.
        end if
       if (orbit_coord == ORBIT_COORD_CARTESIAN .and. .not. gc_rk4_general) error stop &
            'orbit_coord=3 needs integmode=23, orbit_model=0 and integ_coords=1 or 5'
    end subroutine select_rk4_equations

    subroutine finalize_config
        ! Resolve aliases, normalize and validate the current &config values.
        call apply_config_aliases
        call select_rk4_equations

        gpu_mode = to_lower(trim(gpu_mode))
        gpu_backend = to_lower(trim(gpu_backend))
        cpu_method = to_lower(trim(cpu_method))
        gpu_method = to_lower(trim(gpu_method))
        collision_model = to_lower(trim(collision_model))
        collision_scheme = to_lower(trim(collision_scheme))
        collision_noise = to_lower(trim(collision_noise))

        if (.not. deterministic) call draw_seed
        call reset_seed

        if (integmode > 0 .and. symplectic_newton_warning_mode) then
            print *, 'WARNING: symplectic integrators accept bounded Newton ', &
                'corrections after maxit; failed steps retry from the last ', &
                'valid state; see maxit/step-skip diagnostics'
        end if

        call validate_boundary_event_tolerances
        call validate_chart_boundary_kind
        if (.not. config_value_is_finite(wall_query_min_rho) .or. &
            (wall_query_min_rho /= -1.0_dp .and. &
             (wall_query_min_rho < 0.0_dp .or. wall_query_min_rho >= 1.0_dp))) &
            error stop 'wall_query_min_rho must be -1 or in [0, 1)'
        call validate_marker_weight_file
        if (allow_poor_equilibrium .and. len_trim(poor_equilibrium_reason) == 0) &
            error stop 'allow_poor_equilibrium requires poor_equilibrium_reason'
        call set_poor_equilibrium_override(allow_poor_equilibrium, &
                                           poor_equilibrium_reason)
        if (min(canonical_grid_nr, canonical_grid_ntheta, &
                canonical_grid_nphi) < 6) then
            error stop 'canonical map grid dimensions must be at least 6'
        end if
        if (max(canonical_grid_nr, canonical_grid_ntheta, &
                canonical_grid_nphi) > 512) then
            error stop 'canonical map grid dimensions must not exceed 512'
        end if
        if (int(canonical_grid_nr, int64)*int(canonical_grid_ntheta, int64)* &
            int(canonical_grid_nphi, int64) > 2097152_int64) then
            error stop 'canonical map grid exceeds the 2097152-point limit'
        end if
        if (.not. config_value_is_finite(canonical_ode_relerr) .or. &
            canonical_ode_relerr <= 0d0) then
            error stop 'canonical_ode_relerr must be finite and positive'
        end if

        if (.not. config_value_is_finite(thermal_stop_factor) .or. &
            thermal_stop_factor < 0d0) then
            error stop 'thermal_stop_factor must be finite and non-negative'
        end if
        if (swcoll .and. (tcut > 0.0d0 .or. class_plot .or. fast_class)) then
            error stop 'Collisions are incompatible with classification'
        end if

        if (crossing_level /= 3) then
            error stop 'crossing_level must be 3; fixed-mu GC maps were removed'
        end if
        if (spectre_fo_entry_larmor <= 0.0_dp) &
            error stop 'spectre_fo_entry_larmor must be positive'
        if (spectre_fo_tolerance <= 0.0_dp) &
            error stop 'spectre_fo_tolerance must be positive'
        if (spectre_fo_jump_tol < 0.0_dp) &
            error stop 'spectre_fo_jump_tol must not be negative'
        if (trim(spectre_outer_loss) /= 'guiding_centre' .and. &
            trim(spectre_outer_loss) /= 'particle') &
            error stop "spectre_outer_loss must be 'guiding_centre' or 'particle'"
        call validate_collision_config
        call validate_radial_electric_potential
        call set_radial_electric_potential_slope(radial_electric_potential_slope)

        if (relerr < 0.0_dp) error stop &
            'relerr must be positive, or 0 for the automatic one'
        automatic_relerr = automatic_relerr .or. relerr == 0.0_dp
        if (relerr == 0.0_dp) relerr = NEWTON_TOLERANCE

        if (npoiper2 < 0) &
            error stop 'npoiper2 must be positive, or 0 for the automatic step'
        if (.not. (step_error >= 0d0 .and. step_error < 1d0)) &
            error stop 'step_error must be in [0, 1)'
        call validate_gpu_config
    end subroutine finalize_config

    subroutine validate_marker_weight_file
        ! Rows must align with start.dat; batch subsetting would reorder them.
        if (len_trim(marker_weight_file) == 0) return
        if (startmode /= 2 .and. startmode /= 6) &
            error stop 'marker_weight_file requires startmode 2 or 6'
        if (ntestpart > batch_size) &
            error stop 'marker_weight_file does not support batch subsets'
    end subroutine validate_marker_weight_file

    !> Names the removed &config keys set in a line of input and what replaces them.
    subroutine list_removed_keys(line, found)
        character(*), intent(in) :: line
        character(:), allocatable, intent(inout) :: found
        character(:), allocatable :: code, name
        integer :: k, at

        code = to_lower(line)//' '
        if (index(code, '!') > 0) code = code(:index(code, '!') - 1)//' '
        do k = 1, size(removed_keys)
            name = trim(removed_keys(k)%name)
            at = index(code, name)
            if (at == 0) cycle
            if (at > 1) then
                if (verify(code(at - 1:at - 1), ' ,'//achar(9)) /= 0) cycle
            end if
            if (index(adjustl(code(at + len(name):)), '=') /= 1) cycle
            found = found//new_line('a')//'  '//name//' was removed: '// &
                    trim(removed_keys(k)%advice)
        end do
    end subroutine list_removed_keys

    subroutine validate_radial_electric_potential
        ! Only field_can_boozer sets Phie; every other field, the RK path, full
        ! orbits and the GPU kernels would silently ignore the potential.
        if (.not. config_value_is_finite(radial_electric_potential_slope)) &
            error stop 'radial_electric_potential_slope must be finite'
        if (radial_electric_potential_slope == 0.0_dp) return
        if (isw_field_type /= BOOZER) error stop &
            'radial_electric_potential_slope requires Boozer integ_coords'
        if (integmode <= 0) error stop &
            'radial_electric_potential_slope requires a symplectic integmode'
        if (orbit_model /= ORBIT_GC) error stop &
            'radial_electric_potential_slope requires the guiding-center model'
        if (trim(gpu_mode) /= 'off') error stop &
            'radial_electric_potential_slope is not supported with gpu_mode'
    end subroutine validate_radial_electric_potential

    subroutine validate_collision_config
        real(dp) :: energy
        integer :: energy_status

        call resolve_particle_energy(energy, energy_status)
        if (energy_status /= 0) &
            error stop 'particle_energy_eV and facE_al specify inconsistent energies'

        select case (trim(collision_model))
        case ('full', 'full_no_pitch', 'pitch_only', 'drag_only')
        case ('lorentz_nustar')
            if (nu_star_standard < 0.0_dp) &
                error stop 'nu_star_standard must be nonnegative in Lorentz mode'
            if (lorentz_major_radius_cm <= 0.0_dp) &
                error stop 'lorentz_major_radius_cm must be positive in Lorentz mode'
            if (abs(lorentz_iota) <= tiny(1.0_dp)) &
                error stop 'lorentz_iota must be nonzero in Lorentz mode'
        case default
            error stop 'collision_model must be full, full_no_pitch, pitch_only, '// &
                'drag_only or lorentz_nustar'
        end select
        if (collision_interval < 0) error stop 'collision_interval must be nonnegative'
        select case (trim(collision_scheme))
        case ('adaptive')
            if (trim(collision_noise) /= 'random') &
               error stop 'collision_noise counter or zero needs collision_scheme euler'
        case ('euler')
            if (trim(collision_model) == 'lorentz_nustar') &
                error stop 'collision_scheme euler applies to the full operator only'
        case default
            error stop 'collision_scheme must be adaptive or euler'
        end select
        select case (trim(collision_noise))
        case ('random', 'zero')
        case ('counter')
            if (collision_noise_seed < 0) &
                error stop 'collision_noise_seed must be nonnegative'
        case default
            error stop 'collision_noise must be random, counter or zero'
        end select
    end subroutine validate_collision_config

    subroutine resolve_particle_energy(energy_eV, status)
        real(dp), intent(out) :: energy_eV
        integer, intent(out) :: status

        real(dp) :: legacy_energy

        status = 0
        if (facE_al <= 0.0_dp) then
            status = 1
            energy_eV = 0.0_dp
            return
        end if
        legacy_energy = 3.5d6/facE_al
        if (particle_energy_eV <= 0.0_dp) then
            energy_eV = legacy_energy
            return
        end if

        energy_eV = particle_energy_eV
        ! facE_al=1 is the historical default and is treated as unspecified when
        ! the explicit input is present.  Any nondefault value must agree.
        if (abs(facE_al - 1.0_dp) > epsilon(1.0_dp)) then
            if (abs(legacy_energy - energy_eV) > &
                1.0e-12_dp*max(legacy_energy, energy_eV)) status = 2
        end if
    end subroutine resolve_particle_energy

    subroutine validate_gpu_config
        use explicit_tables, only: METHODS, set_table
        select case (trim(gpu_mode))
        case ('off', 'production')
        case default
            error stop 'gpu_mode must be off or production'
        end select

        select case (trim(gpu_backend))
        case ('cuda-native', 'metal', 'auto')
        case default
            error stop 'gpu_backend must be cuda-native, metal, or auto'
        end select

        if (all(cpu_method /= ['midpoint  ', 'midpoint64'])) &
            error stop 'cpu_method must be midpoint or midpoint64'

        select case (trim(gpu_method))
        case ('auto', 'midpoint', 'rk4')
        case default
            error stop 'gpu_method must be auto, midpoint or rk4'
        end select

        rk_table = to_lower(trim(rk_table))
        if (all(METHODS /= rk_table)) error stop &
            'unknown rk_table, see docs/reference/numerical-settings.md'
        call set_table(rk_table)
        if (rk_table == 'vern6' .and. trace_time > 1.0e-2_dp) print '(a)', &
            ' WARNING: vern6 changes the losses after 10 ms by rounding, use vern7'
        if (gpu_num_devices < 0) error stop 'gpu_num_devices must be nonnegative'
        if (loss_tau <= 0.0d0) error stop 'loss_tau must be positive'
       if (max_weighted_loss < 0.0d0) error stop 'max_weighted_loss must be nonnegative'
    end subroutine validate_gpu_config

    subroutine validate_chart_boundary_kind
        select case (trim(chart_boundary_kind))
        case ('auto', 'lcfs', 'wall', 'domain')
        case default
            error stop "chart_boundary_kind must be auto, lcfs, wall, or domain"
        end select
    end subroutine validate_chart_boundary_kind

    subroutine validate_boundary_event_tolerances
        if (.not. config_value_is_finite(boundary_event_fraction_tolerance) .or. &
            (boundary_event_fraction_tolerance /= -1d0 .and. &
             boundary_event_fraction_tolerance <= 0d0)) then
        error stop 'boundary_event_fraction_tolerance must be finite and positive or -1'
        end if
        if (.not. config_value_is_finite(boundary_event_radial_tolerance) .or. &
            (boundary_event_radial_tolerance /= -1d0 .and. &
             boundary_event_radial_tolerance <= 0d0)) then
          error stop 'boundary_event_radial_tolerance must be finite and positive or -1'
        end if
    end subroutine validate_boundary_event_tolerances

    pure logical function config_value_is_finite(value)
        real(dp), intent(in) :: value
        integer(int64), parameter :: exponent_mask = &
                                     int(z'7ff0000000000000', int64)
        integer(int64) :: bits

        bits = transfer(value, bits)
        config_value_is_finite = iand(bits, exponent_mask) /= exponent_mask
    end function config_value_is_finite

    subroutine params_init
        real(dp) :: E_alpha
        integer :: energy_status
        integer :: L1i
        call resolve_particle_energy(E_alpha, energy_status)
        if (energy_status /= 0) error stop 'Invalid particle energy configuration'
        particle_energy_eV_effective = E_alpha

        if (isw_field_type == TEST) then
            ! TEST field uses normalized units: B0=1, R0=1, a=0.5
            ! Use normalized parameters for orbit integration
            v0 = 1.0d0          ! Normalized velocity
            rlarm = 1.0d0       ! Normalized Larmor radius (will be scaled by ro0)
            ro0 = 1.0d0         ! Normalized ro0 = mc/e * v0
            rmu = 1d8           ! Large inverse relativistic temperature
            tau = trace_time    ! Already in normalized units
            dtau = tau/dble(ntimstep - 1)
            L1i = 1             ! One field period (full torus)
            rbig = 1.0d0        ! Major radius R0=1
            dphi = 2.d0*pi/(L1i*npoiper)
            fper = 2d0*pi       ! Full torus
        else
            ! set alpha energy, velocity, and Larmor radius
            m_ion = ion_mass(n_d, n_e)
            v0 = sqrt(2.d0*E_alpha*ev/(m_ion*p_mass))
            rlarm = v0*m_ion*p_mass*c/(n_e*e_charge)
            ro0 = rlarm
            ! Neglect relativistic effects by large inverse relativistic temperature
            rmu = 1d8
            ! normalized slowing down time:
            tau = trace_time*v0
            ! normalized time step:
            dtau = tau/dble(ntimstep - 1)
            ! parameters for the vacuum chamber:
            call stevvo(RT0, R0i, L1i, cbfi, bz0i, bf0)
            rbig = rt0
            ! field line integration step step over phi (to check chamber wall crossing)
            dphi = 2.d0*pi/(L1i*npoiper)
            fper = 2d0*pi/dble(L1i)
        end if

        call set_steps(merge(npoiper2, DEFAULT_STEPS, npoiper2 > 0))

        zerolam = 0.d0
        nplagr = 4
        nder = 0
        npl_half = nplagr/2

        call init_batch
        call reallocate_arrays
    end subroutine params_init

    !> Step and macrostep schedule for a number of steps per path length 2 pi R0.
    subroutine set_steps(steps)
        integer, intent(in) :: steps
        real(dp) :: weight_sum, cumul_weight, w
        integer :: i, nintv
        integer(8) :: kt_target, kt_prev
        character(16) :: grid_kind

        steps_per_turn = steps
        dtaumin = step_length(steps)
        ntau = nint(dtau/dtaumin)

        ! Macrostep schedule (number of microsteps per macrostep).
        ! - Default is linear: constant ntau per macrostep.
        ! - Log schedule: macrosteps are distributed logarithmically in time
        !   while keeping the microstep resolution dtaumin. The total number
        !   of microsteps is preserved as (ntimstep-1)*ntau.
        nintv = max(1, ntimstep - 1)
        n_microsteps_total = int(nintv, kind=8)*int(ntau, kind=8)
        if (allocated(ntau_macro)) deallocate (ntau_macro)
        if (allocated(kt_macro)) deallocate (kt_macro)
        allocate (ntau_macro(ntimstep))
        allocate (kt_macro(ntimstep))
        ntau_macro = 0
        kt_macro = 0_8

        grid_kind = to_lower(macrostep_time_grid)
        if (trim(grid_kind) == 'log') then
            ! Logarithmic macrostep grid: timesteps appear equally spaced
            ! on a log10 plot of time. Weight for interval i is 10^((i-1)/(N-1)),
            ! giving a 10:1 ratio between last and first intervals.
            ! Uses cumulative rounding to guarantee exact total microsteps.

            ! First pass: compute total weight
            weight_sum = 0.0d0
            do i = 1, nintv
                weight_sum = weight_sum + 10.0d0**(dble(i - 1)/dble(max(1, nintv - 1)))
            end do

            ! Second pass: distribute microsteps via cumulative rounding
            ! Guarantee at least 1 microstep per interval to avoid empty loops
            cumul_weight = 0.0d0
            kt_prev = 0_8
            do i = 1, nintv
                w = 10.0d0**(dble(i - 1)/dble(max(1, nintv - 1)))
                cumul_weight = cumul_weight + w
              kt_target = nint(cumul_weight/weight_sum*dble(n_microsteps_total), kind=8)
                ntau_macro(i + 1) = max(1, int(kt_target - kt_prev))
                kt_macro(i + 1) = kt_prev + int(ntau_macro(i + 1), kind=8)
                kt_prev = kt_macro(i + 1)
            end do
        else
            do i = 2, ntimstep
                ntau_macro(i) = ntau
                kt_macro(i) = kt_macro(i - 1) + int(ntau, kind=8)
            end do
        end if

        ntcut = microstep_cut_index(ntimstep, ntau, tcut, trace_time)
        norbper = ceiling(1d0*ntau*ntimstep/(nint(2d0*pi/fper)*steps))
        nfp = nint(2d0*pi/fper)*norbper
    end subroutine set_steps

    pure function microstep_cut_index(ntimstep_in, ntau_in, tcut_in, &
                                      trace_time_in) result(ntcut_out)
        ! Microstep index of the classification cut time tcut; <=0 disables it.
        ! ntimstep*ntau reaches ~1e10 for second-scale traces and overflows a
        ! 32-bit product, flipping the sign and spuriously enabling classification,
        ! so evaluate in real(dp) and return int64.
        integer, intent(in) :: ntimstep_in, ntau_in
        real(dp), intent(in) :: tcut_in, trace_time_in
        integer(8) :: ntcut_out

        if (tcut_in > 0d0 .and. trace_time_in > 0d0) then
            ntcut_out = ceiling( &
                        real(ntimstep_in, dp)*real(ntau_in, dp)*tcut_in/trace_time_in, &
                        kind=8)
        else
            ntcut_out = -1_8
        end if
    end function microstep_cut_index

    pure function to_lower(s) result(out)
        character(*), intent(in) :: s
        character(len(s)) :: out
        integer :: i, c
        out = s
        do i = 1, len(s)
            c = iachar(out(i:i))
            if (c >= iachar('A') .and. c <= iachar('Z')) then
                out(i:i) = achar(c + 32)
            end if
        end do
    end function to_lower

    subroutine init_batch
        use simple_mpi, only: mpi_is_root
        integer :: unit, status, source_index, selected, source_count, seedsize
        integer, allocatable :: batch_seed(:)
        real(dp) :: draw
        logical :: old_batch

        if (allocated(idx)) deallocate (idx)
        if (particle_index_offset < 0) &
            error stop 'particle_index_offset must be nonnegative'
        if (batch_size < 1) error stop 'batch_size must be positive'
        if (ntestpart <= batch_size) return
        source_count = ntestpart
        allocate (idx(batch_size))
        inquire (file='batch.dat', exist=old_batch)
        if (reuse_batch .and. old_batch) then
            open (newunit=unit, file='batch.dat', status='old', action='read')
            do selected = 1, batch_size
                read (unit, *, iostat=status) idx(selected)
                if (status /= 0) error stop 'Invalid batch.dat index list'
                if (idx(selected) < 1 .or. idx(selected) > source_count) &
                    error stop 'Batch index outside start.dat source range'
                if (selected > 1) then
                    if (idx(selected) <= idx(selected - 1)) &
                        error stop 'Batch indices must be strictly increasing'
                end if
            end do
            close (unit)
        else
            reuse_batch = .false.
            call random_seed(size=seedsize)
            allocate (batch_seed(seedsize))
            batch_seed = ran_seed
            call random_seed(put=batch_seed)
            selected = 0
            ! Sequential sampling without replacement gives sorted, one-based
            ! source rows without allocating the complete source population.
            do source_index = 1, source_count
                call random_number(draw)
                if (draw*real(source_count - source_index + 1, dp) < &
                    real(batch_size - selected, dp)) then
                    selected = selected + 1
                    idx(selected) = source_index
                    if (selected == batch_size) exit
                end if
            end do
            if (mpi_is_root()) then
                open (newunit=unit, file='batch.dat', status='replace', &
                      action='write')
                do selected = 1, batch_size
                    write (unit, *) idx(selected)
                end do
                close (unit)
            end if
        end if
        ntestpart = batch_size
    end subroutine init_batch

    integer function particle_stream_id(local_index) result(global_index)
        integer, intent(in) :: local_index
        integer :: source_index

        source_index = local_index
        if (startmode == 4 .and. allocated(idx)) then
            if (local_index < 1 .or. local_index > size(idx)) &
                error stop 'Particle index outside selected batch'
            source_index = idx(local_index)
        end if
        if (source_index < 1 .or. particle_index_offset < 0) &
            error stop 'Particle stream identity must be positive'
        if (int(particle_index_offset, int64) > &
            2147483646_int64 - int(source_index, int64)) &
            error stop 'Particle stream identity exceeds integer range'
        global_index = particle_index_offset + source_index
    end function particle_stream_id

    subroutine reallocate_arrays
        integer :: npoi
        npoi = nper*npoiper ! total number of starting points

        if (allocated(zstart)) deallocate (zstart)
        if (allocated(xstart)) deallocate (xstart)
        if (allocated(bstart)) deallocate (bstart)
        if (allocated(volstart)) deallocate (volstart)
        if (allocated(confpart_trap)) deallocate (confpart_trap)
        if (allocated(confpart_pass)) deallocate (confpart_pass)
        if (allocated(unresolved_orbits)) deallocate (unresolved_orbits)
        allocate (zstart(zstart_dim1, ntestpart))
        allocate (xstart(3, npoi), bstart(npoi), volstart(npoi))
        allocate (confpart_trap(ntimstep), confpart_pass(ntimstep))
        allocate (unresolved_orbits(ntimstep))
        call reallocate_results
    end subroutine reallocate_arrays

    !> Results of ntestpart markers, set to their values before the trace.
    subroutine reallocate_results
        if (allocated(zend)) deallocate (zend)
        if (allocated(times_lost)) deallocate (times_lost)
        if (allocated(boundary_event_radial_residual)) &
            deallocate (boundary_event_radial_residual)
        if (allocated(boundary_event_time_width)) deallocate (boundary_event_time_width)
        if (allocated(orbit_exit_code)) deallocate (orbit_exit_code)
        if (allocated(orbit_warning_hold_count)) deallocate (orbit_warning_hold_count)
        if (allocated(orbit_first_warning_step)) deallocate (orbit_first_warning_step)
        if (allocated(orbit_terminal_exit_code)) deallocate (orbit_terminal_exit_code)
        if (allocated(orbit_terminal_time)) deallocate (orbit_terminal_time)
        if (allocated(trap_par)) deallocate (trap_par)
        if (allocated(perp_inv)) deallocate (perp_inv)
        if (allocated(iclass)) deallocate (iclass)
        if (allocated(class_scores)) deallocate (class_scores)
        if (allocated(class_passing)) deallocate (class_passing)
        if (allocated(class_lost)) deallocate (class_lost)
        if (allocated(wall_hit_triangle)) deallocate (wall_hit_triangle)
        if (allocated(wall_hit)) deallocate (wall_hit)
        if (allocated(wall_hit_cart)) deallocate (wall_hit_cart)
        if (allocated(wall_hit_normal_cart)) deallocate (wall_hit_normal_cart)
        if (allocated(wall_hit_cos_incidence)) deallocate (wall_hit_cos_incidence)
        if (allocated(wall_hit_angle_rad)) deallocate (wall_hit_angle_rad)

        allocate (zend(zstart_dim1, ntestpart))
        allocate (times_lost(ntestpart), trap_par(ntestpart), perp_inv(ntestpart))
        allocate (boundary_event_radial_residual(ntestpart), &
                  boundary_event_time_width(ntestpart))
        allocate (orbit_exit_code(ntestpart))
        allocate (orbit_warning_hold_count(ntestpart), &
                  orbit_first_warning_step(ntestpart), &
                  orbit_terminal_exit_code(ntestpart), orbit_terminal_time(ntestpart))
        allocate (iclass(3, ntestpart))
        allocate (class_scores(n_class_scores, ntestpart))
        allocate (class_passing(ntestpart), class_lost(ntestpart))
        allocate (wall_hit_triangle(ntestpart))
        allocate (wall_hit(ntestpart))
        allocate (wall_hit_cart(3, ntestpart))
        allocate (wall_hit_normal_cart(3, ntestpart))
        allocate (wall_hit_cos_incidence(ntestpart))
        allocate (wall_hit_angle_rad(ntestpart))

        times_lost = 0.0d0
        boundary_event_radial_residual = -1d0
        boundary_event_time_width = -1d0
        orbit_exit_code = 0
        orbit_warning_hold_count = 0
        orbit_first_warning_step = 0
        orbit_terminal_exit_code = ORBIT_EXIT_SKIPPED
        orbit_terminal_time = -1.0_dp
        trap_par = 0.0d0
        perp_inv = 0.0d0
        iclass = 0
        class_scores = 0d0
        class_passing = .false.
        class_lost = .false.
        wall_hit_triangle = -1
        wall_hit = 0_int8
        wall_hit_cart = 0.0d0
        wall_hit_normal_cart = 0.0d0
        wall_hit_cos_incidence = 0.0d0
        wall_hit_angle_rad = 0.0d0
    end subroutine reallocate_results

    function should_skip(ipart)
        ! notrace_passing: no tracing of passing particles, assume that all are confined
        ! or skip strongly passing particles that are certainly confined
        logical :: should_skip
        integer, intent(in) :: ipart

        should_skip = (notrace_passing .eq. 1) .or. (trap_par(ipart) .le. contr_pp)
    end function should_skip

    subroutine apply_config_aliases
        ! netcdffile names the equilibrium for field_input and coord_input. It is needed
        ! itself where neither of them is the equilibrium, as for the field of coils in
        ! the coordinates of a chartmap.
        if (field_input == '' .and. len_trim(netcdffile) > 0) then
            field_input = netcdffile
        end if

        if (coord_input == '' .and. len_trim(netcdffile) > 0) then
            coord_input = netcdffile
        end if

        ! coord_input falls back to field_input if still not set
        if (coord_input == '') then
            coord_input = field_input
        end if

        ! -1000: not set
        if (integ_coords == -1000) then
            ! A Boozer chartmap carries only the Boozer field, so it is the default.
            if (isw_field_type == CANFLUX .and. len_trim(field_input) > 0) then
                if (is_boozer_chartmap(field_input)) isw_field_type = BOOZER
            end if
            integ_coords = isw_field_type
        else
            isw_field_type = integ_coords
        end if
    end subroutine apply_config_aliases

    pure logical function classification_enabled()
        !> Whether a run collects orbit classifications at all. Three call sites
        !> must agree: the bmin/bmax cache the classifier needs to separate
        !> trapped from passing, the dispatch to trace_orbit_with_classifiers,
        !> and the class_parts.dat writer.
        !>
        !> fast_class belongs here. Without it, fast_class alone (tcut <= 0 and
        !> class_plot = .False.) silently traced ordinary orbits and wrote no
        !> classification output, even though the flag documents the opposite.
        !> That combination is the only one giving fast classification without
        !> the Minkowski fractal cut, since the cut fires at kt == ntcut and the
        !> early exit in classification.f90 requires .not. class_plot.
        classification_enabled = (ntcut > 0) .or. class_plot .or. fast_class
    end function classification_enabled

    subroutine draw_seed
        use simple_mpi, only: mpi_broadcast_r64
        real(dp) :: draw(1)

        call random_number(draw)
        call mpi_broadcast_r64(draw, 1)
        drawn_seed = int(draw(1)*huge(drawn_seed))
    end subroutine draw_seed

    !> Seed of the random streams of this run.
    integer function run_seed()
        run_seed = merge(ran_seed, drawn_seed, deterministic)
    end function run_seed

    !> Start the random stream of the run, or that of a marker, which thus does not
    !> depend on the threads.
    subroutine reset_seed(stream_id)
        integer, intent(in), optional :: stream_id
        integer :: seedsize, i
        integer, allocatable :: seed(:)
        integer(int64) :: state
        integer(int64), parameter :: modulus = 2147483647_int64

        call random_seed(size=seedsize)
        allocate (seed(seedsize))
        if (.not. present(stream_id)) then
            seed = run_seed()
            call random_seed(put=seed)
            return
        end if
        state = modulo(int(run_seed(), int64) + 104729_int64*int(stream_id, int64), &
                       modulus - 1_int64) + 1_int64
        do i = 1, seedsize
            state = modulo(48271_int64*state + 7919_int64*int(i, int64), &
                           modulus - 1_int64) + 1_int64
            seed(i) = int(state)
        end do
        call random_seed(put=seed)
    end subroutine reset_seed

    !> The &config group with the current values, from which the same markers take the
    !> same steps and collisions again.
    function resolved_config() result(text)
        use orbit_symplectic_base, only: RK4
        use util, only: text_of_unit, without_fill
        character(:), allocatable :: text
        integer :: unit, input_integmode, input_seed
        logical :: input_deterministic

        input_integmode = integmode
        input_seed = ran_seed
        input_deterministic = deterministic
        if (gc_rk4_general) integmode = RK4
        ran_seed = run_seed()
        deterministic = .true.
        open (newunit=unit, status='scratch', delim='apostrophe')
        write (unit, nml=config)
        rewind (unit)
        text = without_fill(text_of_unit(unit))
        close (unit)
        integmode = input_integmode
        ran_seed = input_seed
        deterministic = input_deterministic
    end function resolved_config

end module params
