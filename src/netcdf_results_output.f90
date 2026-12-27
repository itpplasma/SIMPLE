module netcdf_results_output
    !> NetCDF output for particle tracing results.
    !>
    !> Provides structured binary output (results.nc) containing:
    !>   - Per-particle loss data (times_lost, trap_par, perp_inv, classification)
    !>   - Phase space positions (zstart, zend) in reference coordinates
    !>   - Cartesian positions (xstart_cart, xend_cart) for visualization/heat loads
    !>   - Simulation config as global attributes
    !>
    !> Usage:
    !>   call write_results_netcdf(filename)
    !>
    !> The Cartesian positions decouple post-processing from coordinate
    !> transformation machinery - Python can directly read (x,y,z) positions.

    use, intrinsic :: iso_fortran_env, only: dp => real64, int8
    use netcdf
    use equilibrium_files, only: radial_current, lambda_solved
    implicit none

    private
    public :: write_results_netcdf, keep_loss_error

    type :: loss_error_t
        character(:), allocatable :: name, cause
        real(dp), allocatable :: time(:), change(:), spread(:)
    end type loss_error_t

    type(loss_error_t), allocatable :: loss_errors(:)

contains

    subroutine check_nc(status, location)
        !> Check NetCDF status and stop on error.
        integer, intent(in) :: status
        character(len=*), intent(in) :: location

        if (status /= nf90_noerr) then
            print *, 'NetCDF error at ', trim(location), ': ', &
                trim(nf90_strerror(status))
            error stop 'NetCDF operation failed'
        end if
    end subroutine check_nc

    subroutine write_results_netcdf(filename, wall_facet_count, marker_weights)
        !> Write all particle results to NetCDF file.
        !>
        !> Computes Cartesian positions from reference coordinates and writes
        !> complete results including config attributes.

        use params, only: ntestpart, trace_time, zstart, zend, times_lost, &
            orbit_exit_code, boundary_event_radial_residual, &
            boundary_event_time_width, trap_par, perp_inv, iclass, &
            class_lost, &
            facE_al, particle_energy_eV, &
            particle_energy_eV_effective, n_d, n_e, v0, &
            collision_model, nu_star_standard, &
            lorentz_major_radius_cm, lorentz_iota, lorentz_nu, &
            radial_electric_potential_slope, &
                          integmode, gc_rk4_general, relerr, npoiper, steps_per_turn, &
            boundary_event_fraction_tolerance, &
            boundary_event_radial_tolerance, &
            canonical_grid_nr, canonical_grid_ntheta, &
            canonical_grid_nphi, canonical_ode_relerr, &
            ntimstep, startmode, num_surf, sbeg, &
                          particle_index_offset, particle_stream_id, &
            contr_pp, notrace_passing, &
            isw_field_type, swcoll, deterministic, ran_seed, &
            max_consecutive_warning_holds, &
            netcdffile, field_input, coord_input, &
            wall_input, wall_units, wall_hit, wall_hit_triangle, &
            wall_hit_cart, &
            wall_query_rho_lcfs, &
            chart_boundary_kind, chart_boundary_kind_effective, &
            wall_hit_normal_cart, wall_hit_cos_incidence, &
            wall_hit_angle_rad
        use generated_event_energy, only: event_energy
        use simple_profiles, only: export_profile_configuration
        use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
        use params, only: am1, am2, Z1, Z2, profile_label_file
        use new_vmec_stuff_mod, only: multharm
        use chartmap_metadata, only: chartmap_metadata_t, read_chartmap_metadata
        use libneo_coordinates, only: chartmap_coordinate_system_t
        use reference_coordinates, only: ref_coords
        use run_record, only: write_run_record
        use diag_counters, only: N_EVENT, diag_counters_total, event_name
        use orbit_symplectic_base, only: symplectic_newton_warning_factor, &
            symplectic_spectre_newton_warning_factor

        character(len=*), intent(in) :: filename
        integer, intent(in), optional :: wall_facet_count
        real(dp), intent(in), optional :: marker_weights(:)

        integer :: event_id, ncid, status
        character(:), allocatable :: diagnostic_name
        integer :: dim_particle, dim_xyz, dim_phase, dim_iclass
        integer :: var_times_lost, var_orbit_exit_code, var_trap_par, var_perp_inv
        integer :: var_boundary_event_radial_residual, var_boundary_event_time_width
        integer :: var_zstart, var_zend, var_xstart_cart, var_xend_cart
        integer :: var_iclass, var_class_lost, var_wall_hit, var_wall_hit_cart
        integer :: var_wall_hit_normal_cart, var_wall_hit_cos_incidence
        integer :: var_wall_hit_angle_rad, var_wall_hit_triangle
        integer :: i, nvars, var_energy, var_weight, var_stream
        integer :: dim_profile, dim_column, var_profile
        real(dp), allocatable :: kinetic_energy(:), weights(:), profile_table(:, :)
        character(:), allocatable :: profile_configuration
        real(dp), allocatable :: xstart_cart(:, :), xend_cart(:, :)
        integer(int8), allocatable :: class_lost_i8(:)
        character(len=32) :: coord_type
        character(len=16) :: cart_units
        type(chartmap_metadata_t) :: meta
        character(len=8) :: date_str
        character(len=10) :: time_str
        character(len=64) :: timestamp

        allocate (kinetic_energy(ntestpart), weights(ntestpart))
        do i = 1, ntestpart
            call event_energy(particle_energy_eV_effective, zend(4, i), &
                kinetic_energy(i))
        end do
        weights = 1.0_dp
        if (present(marker_weights)) then
            if (size(marker_weights) /= ntestpart) &
                error stop 'marker_weights must contain one relative weight per marker'
            if (.not. all(ieee_is_finite(marker_weights))) &
                error stop 'marker_weights must be finite'
            if (any(marker_weights < 0.0_dp)) &
                error stop 'marker_weights must be nonnegative'
            if (maxval(marker_weights) <= 0.0_dp) &
                error stop 'marker_weights must include a positive weight'
            weights = marker_weights
        end if
        call export_profile_configuration(profile_configuration, profile_table)

        ! Allocate working arrays
        allocate (xstart_cart(3, ntestpart))
        allocate (xend_cart(3, ntestpart))
        allocate (class_lost_i8(ntestpart))

        ! Get current timestamp
        call date_and_time(date=date_str, time=time_str)
        write (timestamp, '(A4,"-",A2,"-",A2,"T",A2,":",A2,":",A2)') &
            date_str(1:4), date_str(5:6), date_str(7:8), &
            time_str(1:2), time_str(3:4), time_str(5:6)

        ! Compute Cartesian positions
        call compute_cartesian_positions(xstart_cart, xend_cart)

        ! Convert logical to int8
        do i = 1, ntestpart
            if (class_lost(i)) then
                class_lost_i8(i) = 1_int8
            else
                class_lost_i8(i) = 0_int8
            end if
        end do

        coord_type = 'vmec'
        cart_units = 'cm'
        if (allocated(ref_coords)) then
            select type (ref_coords)
            class is (chartmap_coordinate_system_t)
                coord_type = 'chartmap'
                call read_chartmap_metadata(coord_input, meta)
                cart_units = meta%cart_units
            class default
                continue
            end select
        else
            coord_type = 'none'
        end if

        ! Create file
        status = nf90_create(filename, nf90_netcdf4, ncid)
        call check_nc(status, 'nf90_create')

        ! Define dimensions
        status = nf90_def_dim(ncid, 'particle', ntestpart, dim_particle)
        call check_nc(status, 'def_dim particle')

        status = nf90_def_dim(ncid, 'xyz', 3, dim_xyz)
        call check_nc(status, 'def_dim xyz')

        status = nf90_def_dim(ncid, 'phase', 5, dim_phase)
        call check_nc(status, 'def_dim phase')

        status = nf90_def_dim(ncid, 'iclass_dim', 3, dim_iclass)
        call check_nc(status, 'def_dim iclass_dim')

        ! Define variables with full attribute error checking
        status = nf90_def_var(ncid, 'times_lost', nf90_double, &
            [dim_particle], var_times_lost)
        call check_nc(status, 'def_var times_lost')
        status = nf90_put_att(ncid, var_times_lost, 'units', 's')
        call check_nc(status, 'put_att times_lost units')
        status = nf90_put_att(ncid, var_times_lost, 'description', &
            'Physical loss time (-1 if skipped; trace_time if confined; ' // &
            'NaN after fatal numerical failure)')
        call check_nc(status, 'put_att times_lost description')

        status = nf90_def_var(ncid, 'orbit_exit_code', nf90_int, &
            [dim_particle], var_orbit_exit_code)
        call check_nc(status, 'def_var orbit_exit_code')
        status = nf90_put_att(ncid, var_orbit_exit_code, 'description', &
            '0=completed, 1=LCFS, 2=wall, 3=skipped, ' // &
                              '6=stopped at max_weighted_loss, '// &
                              '101-105=numerical failure')
        call check_nc(status, 'put_att orbit_exit_code description')

        status = nf90_def_var(ncid, 'boundary_event_radial_residual', nf90_double, &
            [dim_particle], var_boundary_event_radial_residual)
        call check_nc(status, 'def_var boundary_event_radial_residual')
        status = nf90_put_att(ncid, var_boundary_event_radial_residual, 'units', &
            'normalized radial coordinate')
        call check_nc(status, 'put_att boundary_event_radial_residual units')

        status = nf90_def_var(ncid, 'boundary_event_time_width', nf90_double, &
            [dim_particle], var_boundary_event_time_width)
        call check_nc(status, 'def_var boundary_event_time_width')
        status = nf90_put_att(ncid, var_boundary_event_time_width, 'units', 's')
        call check_nc(status, 'put_att boundary_event_time_width units')

        status = nf90_def_var(ncid, 'trap_par', nf90_double, &
            [dim_particle], var_trap_par)
        call check_nc(status, 'def_var trap_par')
        status = nf90_put_att(ncid, var_trap_par, 'units', 'dimensionless')
        call check_nc(status, 'put_att trap_par units')
        status = nf90_put_att(ncid, var_trap_par, 'description', &
            'Trapping parameter (mu*B_max/E - 1)*B_min/' // &
            '(B_max - B_min) on the start surface: ' // &
            '<0 passing, 0 trapped-passing boundary, ' // &
            '1 reflecting at B_min')
        call check_nc(status, 'put_att trap_par description')

        status = nf90_def_var(ncid, 'perp_inv', nf90_double, &
            [dim_particle], var_perp_inv)
        call check_nc(status, 'def_var perp_inv')
        status = nf90_put_att(ncid, var_perp_inv, 'units', 'cm^2*G')
        call check_nc(status, 'put_att perp_inv units')
        status = nf90_put_att(ncid, var_perp_inv, 'description', &
            'Perpendicular adiabatic invariant J_perp = mu*B')
        call check_nc(status, 'put_att perp_inv description')

        status = nf90_def_var(ncid, 'zstart', nf90_double, &
            [dim_phase, dim_particle], var_zstart)
        call check_nc(status, 'def_var zstart')
        status = nf90_put_att(ncid, var_zstart, 'description', &
            'Initial phase space in reference coordinates')
        call check_nc(status, 'put_att zstart description')
        status = nf90_put_att(ncid, var_zstart, 'components', &
            's (flux), theta (rad), zeta (rad), p (v/v0), v_par/v')
        call check_nc(status, 'put_att zstart components')
        status = nf90_put_att(ncid, var_zstart, 'coordinate_note', &
            'See coordinate_type attribute for VMEC vs chartmap')
        call check_nc(status, 'put_att zstart coordinate_note')

        status = nf90_def_var(ncid, 'zend', nf90_double, &
            [dim_phase, dim_particle], var_zend)
        call check_nc(status, 'def_var zend')
        status = nf90_put_att(ncid, var_zend, 'description', &
            'Final phase space in ref coords (0 if not traced)')
        call check_nc(status, 'put_att zend description')
        status = nf90_put_att(ncid, var_zend, 'components', &
            's (flux), theta (rad), zeta (rad), p (v/v0), v_par/v')
        call check_nc(status, 'put_att zend components')

        status = nf90_def_var(ncid, 'xstart_cart', nf90_double, &
            [dim_xyz, dim_particle], var_xstart_cart)
        call check_nc(status, 'def_var xstart_cart')
        status = nf90_put_att(ncid, var_xstart_cart, 'units', trim(cart_units))
        call check_nc(status, 'put_att xstart_cart units')
        status = nf90_put_att(ncid, var_xstart_cart, 'description', &
            'Initial Cartesian position (x, y, z)')
        call check_nc(status, 'put_att xstart_cart description')

        status = nf90_def_var(ncid, 'xend_cart', nf90_double, &
            [dim_xyz, dim_particle], var_xend_cart)
        call check_nc(status, 'def_var xend_cart')
        status = nf90_put_att(ncid, var_xend_cart, 'units', trim(cart_units))
        call check_nc(status, 'put_att xend_cart units')
        status = nf90_put_att(ncid, var_xend_cart, 'description', &
            'Final Cartesian position (= xstart if not traced)')
        call check_nc(status, 'put_att xend_cart description')

        status = nf90_def_var(ncid, 'iclass', nf90_int, &
            [dim_iclass, dim_particle], var_iclass)
        call check_nc(status, 'def_var iclass')
        status = nf90_put_att(ncid, var_iclass, 'description', &
            'Classification: [J_par, topology, fractal] '// &
            '(0=unclassified)')
        call check_nc(status, 'put_att iclass description')

        status = nf90_def_var(ncid, 'class_lost', nf90_byte, &
            [dim_particle], var_class_lost)
        call check_nc(status, 'def_var class_lost')
        status = nf90_put_att(ncid, var_class_lost, 'description', &
            'Lost flag (1=lost, 0=confined)')
        call check_nc(status, 'put_att class_lost description')

        status = nf90_def_var(ncid, 'wall_hit', nf90_byte, &
            [dim_particle], var_wall_hit)
        call check_nc(status, 'def_var wall_hit')
        status = nf90_put_att(ncid, var_wall_hit, 'description', &
            'Wall hit flag (1=hit wall_input STL, 0=no hit)')
        call check_nc(status, 'put_att wall_hit description')

        if (len_trim(wall_input) > 0) then
            status = nf90_def_var(ncid, 'wall_hit_triangle', nf90_int, &
                [dim_particle], var_wall_hit_triangle)
            call check_nc(status, 'def_var wall_hit_triangle')
            status = nf90_put_att(ncid, var_wall_hit_triangle, 'description', &
                'STL facet index in file order; -1 means no wall hit')
            call check_nc(status, 'put_att wall_hit_triangle description')
            status = nf90_put_att(ncid, var_wall_hit_triangle, 'start_index', 0)
            call check_nc(status, 'put_att wall_hit_triangle start_index')
            status = nf90_put_att(ncid, var_wall_hit_triangle, 'stl_file', &
                trim(wall_input))
            call check_nc(status, 'put_att wall_hit_triangle stl_file')
            if (.not. present(wall_facet_count)) &
                error stop 'STL output requires the initialized wall facet count'
            status = nf90_put_att(ncid, var_wall_hit_triangle, &
                'stl_facet_count', wall_facet_count)
            call check_nc(status, 'put_att wall_hit_triangle stl_facet_count')
        end if

        status = nf90_def_var(ncid, 'wall_hit_cart', nf90_double, &
            [dim_xyz, dim_particle], var_wall_hit_cart)
        call check_nc(status, 'def_var wall_hit_cart')
        status = nf90_put_att(ncid, var_wall_hit_cart, 'units', trim(cart_units))
        call check_nc(status, 'put_att wall_hit_cart units')
        status = nf90_put_att(ncid, var_wall_hit_cart, 'description', &
            'First-hit Cartesian wall intersection point (x, y, z)')
        call check_nc(status, 'put_att wall_hit_cart description')

        status = nf90_def_var(ncid, 'wall_hit_normal_cart', nf90_double, &
            [dim_xyz, dim_particle], var_wall_hit_normal_cart)
        call check_nc(status, 'def_var wall_hit_normal_cart')
        status = nf90_put_att(ncid, var_wall_hit_normal_cart, 'units', '1')
        call check_nc(status, 'put_att wall_hit_normal_cart units')
        status = nf90_put_att(ncid, var_wall_hit_normal_cart, 'description', &
            'Unit surface normal at wall hit (x, y, z)')
        call check_nc(status, 'put_att wall_hit_normal_cart description')

        status = nf90_def_var(ncid, 'wall_hit_cos_incidence', nf90_double, &
            [dim_particle], var_wall_hit_cos_incidence)
        call check_nc(status, 'def_var wall_hit_cos_incidence')
        status = nf90_put_att(ncid, var_wall_hit_cos_incidence, 'units', '1')
        call check_nc(status, 'put_att wall_hit_cos_incidence units')
        status = nf90_put_att(ncid, var_wall_hit_cos_incidence, 'description', &
            'Absolute cosine between guiding-centre chord and wall facet normal')
        call check_nc(status, 'put_att wall_hit_cos_incidence description')

        status = nf90_def_var(ncid, 'wall_hit_angle_rad', nf90_double, &
            [dim_particle], var_wall_hit_angle_rad)
        call check_nc(status, 'def_var wall_hit_angle_rad')
        status = nf90_put_att(ncid, var_wall_hit_angle_rad, 'units', 'rad')
        call check_nc(status, 'put_att wall_hit_angle_rad units')
        status = nf90_put_att(ncid, var_wall_hit_angle_rad, 'description', &
            'Guiding-centre chord incidence angle (0 = normal incidence)')
        call check_nc(status, 'put_att wall_hit_angle_rad description')

        status = nf90_def_var(ncid, 'kinetic_energy_eV', nf90_double, &
            [dim_particle], var_energy)
        call check_nc(status, 'def_var kinetic_energy_eV')
        status = nf90_put_att(ncid, var_energy, 'units', 'eV')
        call check_nc(status, 'energy units')
        status = nf90_put_att(ncid, var_energy, 'description', &
            'Final kinetic energy = particle_energy_eV*zend(p)^2; '// &
            'select wall_hit=1 and orbit_exit_code=2 for impacts')
        call check_nc(status, 'energy description')
        status = nf90_def_var(ncid, 'particle_stream_id', nf90_int, &
                              [dim_particle], var_stream)
        call check_nc(status, 'def_var particle_stream_id')
        status = nf90_put_att(ncid, var_stream, 'description', &
                          'particle_index_offset + row of the marker in start.dat; '// &
                              'selects its random numbers')
        call check_nc(status, 'put_att particle_stream_id description')
        status = nf90_def_var(ncid, 'marker_weight', nf90_double, &
            [dim_particle], var_weight)
        call check_nc(status, 'def_var marker_weight')
        status = nf90_put_att(ncid, var_weight, 'units', '1')
        call check_nc(status, 'weight units')
        status = nf90_put_att(ncid, var_weight, 'description', &
            'Relative source marker weights; normalize over ALL '// &
            'source markers; no particle rate or power normalization')
        call check_nc(status, 'weight description')
        if (present(marker_weights)) then
            status = nf90_put_att(ncid, var_weight, 'source', &
                'supplied_relative_weights')
        else
            status = nf90_put_att(ncid, var_weight, 'source', &
                'equal_marker_default; source sampling weights unknown; '// &
                'external weights may override')
        end if
        call check_nc(status, 'weight source')
        if (size(profile_table, 2) > 0) then
            status = nf90_def_dim(ncid, 'profile_sample', &
                size(profile_table, 2), dim_profile)
            call check_nc(status, 'profile sample dimension')
            status = nf90_def_dim(ncid, 'profile_column', 6, dim_column)
            call check_nc(status, 'profile column dimension')
            status = nf90_def_var(ncid, 'collision_profile_table', nf90_double, &
                [dim_column, dim_profile], var_profile)
            call check_nc(status, 'profile table')
            status = nf90_put_att(ncid, var_profile, 'columns', &
                's (normalized toroidal flux), Te (eV), Ti1 (eV), Ti2 '// &
                '(eV), ni1 (m^-3), ni2 (m^-3)')
            call check_nc(status, 'profile table columns')
        end if
        status = nf90_put_att(ncid, nf90_global, 'results_schema_version', &
                              '1.2')
        call check_nc(status, 'put_att results_schema_version')
        if (radial_current >= 0.0_dp) then
            status = nf90_put_att(ncid, nf90_global, 'equilibrium_radial_current', &
                                  radial_current)
            call check_nc(status, 'put_att equilibrium_radial_current')
            status = nf90_put_att(ncid, nf90_global, 'equilibrium_lambda_solved', &
                                  merge(1, 0, lambda_solved))
            call check_nc(status, 'put_att equilibrium_lambda_solved')
        end if
        status = nf90_put_att(ncid, nf90_global, 'cartesian_frame', &
            'Right-handed Cartesian frame shared with field/chart and wall mesh')
        call check_nc(status, 'put_att cartesian_frame')
        status = nf90_put_att(ncid, nf90_global, 'particle_index_convention', &
            'All particle arrays preserve the source marker order; '// &
            'array indices are not marker IDs')
        call check_nc(status, 'put_att particle_index_convention')
        status = nf90_put_att(ncid, nf90_global, 'velocity_representation', &
            'Guiding-centre p=v/v0 and pitch=v_parallel/v; '// &
            'gyrophase and physical impact velocity are not recorded')
        call check_nc(status, 'put_att velocity_representation')
        status = nf90_put_att(ncid, nf90_global, 'wall_incidence_representation', &
            'Absolute angle between guiding-centre microstep chord '// &
            'and facet normal; not gyrophase-resolved')
        call check_nc(status, 'put_att wall_incidence_representation')
        status = nf90_put_att(ncid, nf90_global, 'profile_configuration', &
            profile_configuration)
        call check_nc(status, 'put_att profile_configuration')
        status = nf90_put_att(ncid, nf90_global, 'profile_label_file', &
            trim(profile_label_file))
        call check_nc(status, 'put_att profile_label_file')
        status = nf90_put_att(ncid, nf90_global, 'background_ion_mass_number', &
            [am1, am2])
        call check_nc(status, 'put_att background_ion_mass_number')
        status = nf90_put_att(ncid, nf90_global, 'background_ion_charge_number', &
            [Z1, Z2])
        call check_nc(status, 'put_att background_ion_charge_number')

        ! Global attributes - simulation config
        status = nf90_put_att(ncid, nf90_global, 'title', &
            'SIMPLE particle tracing results')
        call check_nc(status, 'put_att title')
        call write_run_record(ncid)
        status = nf90_put_att(ncid, nf90_global, 'cart_units', trim(cart_units))
        call check_nc(status, 'put_att cart_units')
        status = nf90_put_att(ncid, nf90_global, 'created', trim(timestamp))
        call check_nc(status, 'put_att created')
        status = nf90_put_att(ncid, nf90_global, 'ntestpart', ntestpart)
        call check_nc(status, 'put_att ntestpart')
        status = nf90_put_att(ncid, nf90_global, 'trace_time', trace_time)
        call check_nc(status, 'put_att trace_time')
        status = nf90_put_att(ncid, nf90_global, 'facE_al', facE_al)
        call check_nc(status, 'put_att facE_al')
        status = nf90_put_att(ncid, nf90_global, 'particle_energy_eV_input', &
            particle_energy_eV)
        call check_nc(status, 'put_att particle_energy_eV_input')
        status = nf90_put_att(ncid, nf90_global, 'particle_energy_eV', &
            particle_energy_eV_effective)
        call check_nc(status, 'put_att particle_energy_eV')
        status = nf90_put_att(ncid, nf90_global, 'particle_mass_number', n_d)
        call check_nc(status, 'put_att particle_mass_number')
        status = nf90_put_att(ncid, nf90_global, 'particle_charge_number', n_e)
        call check_nc(status, 'put_att particle_charge_number')
        status = nf90_put_att(ncid, nf90_global, 'v0', v0)
        call check_nc(status, 'put_att v0')
        status = nf90_put_att(ncid, nf90_global, 'collision_model', &
            trim(collision_model))
        call check_nc(status, 'put_att collision_model')
        status = nf90_put_att(ncid, nf90_global, 'nu_star_standard', &
            nu_star_standard)
        call check_nc(status, 'put_att nu_star_standard')
        status = nf90_put_att(ncid, nf90_global, 'lorentz_major_radius_cm', &
            lorentz_major_radius_cm)
        call check_nc(status, 'put_att lorentz_major_radius_cm')
        status = nf90_put_att(ncid, nf90_global, 'lorentz_iota', lorentz_iota)
        call check_nc(status, 'put_att lorentz_iota')
        status = nf90_put_att(ncid, nf90_global, 'lorentz_nu_s-1', lorentz_nu)
        call check_nc(status, 'put_att lorentz_nu_s-1')
        status = nf90_put_att(ncid, nf90_global, &
            'radial_electric_potential_slope', radial_electric_potential_slope)
        call check_nc(status, 'put_att radial_electric_potential_slope')
        call write_public_names(ncid)
        status = nf90_put_att(ncid, nf90_global, 'integmode', &
                              merge(23, integmode, gc_rk4_general))
        call check_nc(status, 'put_att integmode')
        status = nf90_put_att(ncid, nf90_global, 'relerr', relerr)
        call check_nc(status, 'put_att relerr')
        status = nf90_put_att(ncid, nf90_global, &
            'symplectic_newton_warning_factor', &
            symplectic_newton_warning_factor)
        call check_nc(status, 'put_att symplectic_newton_warning_factor')
        status = nf90_put_att(ncid, nf90_global, &
            'symplectic_spectre_newton_warning_factor', &
            symplectic_spectre_newton_warning_factor)
        call check_nc(status, 'put_att symplectic_spectre_newton_warning_factor')
        status = nf90_put_att(ncid, nf90_global, &
            'boundary_event_fraction_tolerance', &
            boundary_event_fraction_tolerance)
        call check_nc(status, 'put_att boundary_event_fraction_tolerance')
        status = nf90_put_att(ncid, nf90_global, &
            'boundary_event_radial_tolerance', &
            boundary_event_radial_tolerance)
        call check_nc(status, 'put_att boundary_event_radial_tolerance')
        status = nf90_put_att(ncid, nf90_global, 'canonical_grid_nr', &
            canonical_grid_nr)
        call check_nc(status, 'put_att canonical_grid_nr')
        status = nf90_put_att(ncid, nf90_global, 'canonical_grid_ntheta', &
            canonical_grid_ntheta)
        call check_nc(status, 'put_att canonical_grid_ntheta')
        status = nf90_put_att(ncid, nf90_global, 'canonical_grid_nphi', &
            canonical_grid_nphi)
        call check_nc(status, 'put_att canonical_grid_nphi')
        status = nf90_put_att(ncid, nf90_global, 'canonical_ode_relerr', &
            canonical_ode_relerr)
        call check_nc(status, 'put_att canonical_ode_relerr')
        status = nf90_put_att(ncid, nf90_global, 'multharm', multharm)
        call check_nc(status, 'put_att multharm')
        status = nf90_put_att(ncid, nf90_global, 'npoiper', npoiper)
        call check_nc(status, 'put_att npoiper')
        status = nf90_put_att(ncid, nf90_global, 'npoiper2', steps_per_turn)
        call check_nc(status, 'put_att npoiper2')
        status = nf90_put_att(ncid, nf90_global, 'ntimstep', ntimstep)
        call check_nc(status, 'put_att ntimstep')
        status = nf90_put_att(ncid, nf90_global, 'startmode', startmode)
        call check_nc(status, 'put_att startmode')
        status = nf90_put_att(ncid, nf90_global, 'particle_index_offset', &
                              particle_index_offset)
        call check_nc(status, 'put_att particle_index_offset')
        status = nf90_put_att(ncid, nf90_global, 'num_surf', num_surf)
        call check_nc(status, 'put_att num_surf')
        status = nf90_put_att(ncid, nf90_global, 'sbeg', sbeg)
        call check_nc(status, 'put_att sbeg')
        status = nf90_put_att(ncid, nf90_global, 'contr_pp', contr_pp)
        call check_nc(status, 'put_att contr_pp')
        status = nf90_put_att(ncid, nf90_global, 'notrace_passing', &
            notrace_passing)
        call check_nc(status, 'put_att notrace_passing')
        status = nf90_put_att(ncid, nf90_global, 'isw_field_type', isw_field_type)
        call check_nc(status, 'put_att isw_field_type')
        status = nf90_put_att(ncid, nf90_global, 'swcoll', merge(1, 0, swcoll))
        call check_nc(status, 'put_att swcoll')
        status = nf90_put_att(ncid, nf90_global, 'deterministic', &
            merge(1, 0, deterministic))
        call check_nc(status, 'put_att deterministic')
        status = nf90_put_att(ncid, nf90_global, 'ran_seed', ran_seed)
        call check_nc(status, 'put_att ran_seed')
        status = nf90_put_att(ncid, nf90_global, &
            'max_consecutive_warning_holds', max_consecutive_warning_holds)
        call check_nc(status, 'put_att max_consecutive_warning_holds')
        status = nf90_put_att(ncid, nf90_global, 'netcdffile', trim(netcdffile))
        call check_nc(status, 'put_att netcdffile')
        status = nf90_put_att(ncid, nf90_global, 'field_input', trim(field_input))
        call check_nc(status, 'put_att field_input')
        status = nf90_put_att(ncid, nf90_global, 'coord_input', trim(coord_input))
        call check_nc(status, 'put_att coord_input')
        status = nf90_put_att(ncid, nf90_global, 'wall_input', trim(wall_input))
        call check_nc(status, 'put_att wall_input')
        status = nf90_put_att(ncid, nf90_global, 'wall_units', trim(wall_units))
        call check_nc(status, 'put_att wall_units')
        status = nf90_put_att(ncid, nf90_global, 'wall_query_rho_lcfs', &
            wall_query_rho_lcfs)
        call check_nc(status, 'put_att wall_query_rho_lcfs')
        status = nf90_put_att(ncid, nf90_global, 'chart_boundary_kind', &
            trim(chart_boundary_kind))
        call check_nc(status, 'put_att chart_boundary_kind')
        status = nf90_put_att(ncid, nf90_global, &
            'chart_boundary_kind_effective', &
            trim(chart_boundary_kind_effective))
        call check_nc(status, 'put_att chart_boundary_kind_effective')
        status = nf90_put_att(ncid, nf90_global, 'coordinate_type', trim(coord_type))
        call check_nc(status, 'put_att coordinate_type')
        do event_id = 1, N_EVENT
            diagnostic_name = 'diagnostic_'//event_name(event_id)
            status = nf90_put_att(ncid, nf90_global, diagnostic_name, &
                diag_counters_total(event_id))
            call check_nc(status, 'put_att '//diagnostic_name)
        end do

        ! End define mode
        nvars = var_weight
        if (size(profile_table, 2) > 0) nvars = var_profile
        do i = 1, nvars
            status = nf90_def_var_deflate(ncid, i, shuffle=1, &
                deflate=1, deflate_level=2)
            call check_nc(status, 'lossless variable compression')
        end do
        status = nf90_enddef(ncid)
        call check_nc(status, 'enddef')

        ! Write data
        status = nf90_put_var(ncid, var_times_lost, times_lost)
        call check_nc(status, 'put_var times_lost')

        status = nf90_put_var(ncid, var_orbit_exit_code, orbit_exit_code)
        call check_nc(status, 'put_var orbit_exit_code')

        status = nf90_put_var(ncid, var_boundary_event_radial_residual, &
            boundary_event_radial_residual)
        call check_nc(status, 'put_var boundary_event_radial_residual')

        status = nf90_put_var(ncid, var_boundary_event_time_width, &
            boundary_event_time_width)
        call check_nc(status, 'put_var boundary_event_time_width')

        status = nf90_put_var(ncid, var_trap_par, trap_par)
        call check_nc(status, 'put_var trap_par')

        status = nf90_put_var(ncid, var_perp_inv, perp_inv)
        call check_nc(status, 'put_var perp_inv')

        status = nf90_put_var(ncid, var_zstart, zstart)
        call check_nc(status, 'put_var zstart')

        status = nf90_put_var(ncid, var_energy, kinetic_energy)
        call check_nc(status, 'put energy')
        status = nf90_put_var(ncid, var_stream, &
                              [(particle_stream_id(i), i=1, ntestpart)])
        call check_nc(status, 'put particle_stream_id')
        status = nf90_put_var(ncid, var_weight, weights)
        call check_nc(status, 'put weights')
        if (size(profile_table, 2) > 0) then
            status = nf90_put_var(ncid, var_profile, profile_table)
            call check_nc(status, 'put profile table')
        end if

        status = nf90_put_var(ncid, var_zend, zend)
        call check_nc(status, 'put_var zend')

        status = nf90_put_var(ncid, var_xstart_cart, xstart_cart)
        call check_nc(status, 'put_var xstart_cart')

        status = nf90_put_var(ncid, var_xend_cart, xend_cart)
        call check_nc(status, 'put_var xend_cart')

        status = nf90_put_var(ncid, var_iclass, iclass)
        call check_nc(status, 'put_var iclass')

        status = nf90_put_var(ncid, var_class_lost, class_lost_i8)
        call check_nc(status, 'put_var class_lost')

        status = nf90_put_var(ncid, var_wall_hit, wall_hit)
        call check_nc(status, 'put_var wall_hit')

        if (len_trim(wall_input) > 0) then
            status = nf90_put_var(ncid, var_wall_hit_triangle, wall_hit_triangle)
            call check_nc(status, 'put_var wall_hit_triangle')
        end if

        status = nf90_put_var(ncid, var_wall_hit_cart, wall_hit_cart)
        call check_nc(status, 'put_var wall_hit_cart')

        status = nf90_put_var(ncid, var_wall_hit_normal_cart, wall_hit_normal_cart)
        call check_nc(status, 'put_var wall_hit_normal_cart')

        status = nf90_put_var(ncid, var_wall_hit_cos_incidence, wall_hit_cos_incidence)
        call check_nc(status, 'put_var wall_hit_cos_incidence')

        status = nf90_put_var(ncid, var_wall_hit_angle_rad, wall_hit_angle_rad)
        call check_nc(status, 'put_var wall_hit_angle_rad')

        if (allocated(loss_errors)) call write_loss_errors(ncid)

        ! Close file
        status = nf90_close(ncid)
        call check_nc(status, 'close')

        print *, 'INFO: Results written to ', trim(filename)

    end subroutine write_results_netcdf

    !> The settings under the names of the input. The attributes with the names of the
    !> variables stay until v3.0.
    subroutine write_public_names(ncid)
        use config_names, only: public_name, integrator_of
        use params, only: integmode, gc_rk4_general, rk_table, orbit_model, ORBIT_GC, &
                          orbit_coord, isw_field_type, startmode, steps_per_turn, &
                          ntimstep, npoiper, nper, contr_pp, swcoll, netcdffile, coord_input
        integer, intent(in) :: ncid

        if (orbit_model == ORBIT_GC) then
            call put_text('integrator', &
                          integrator_of(merge(23, integmode, gc_rk4_general), rk_table))
        else
            call put_text('integrator', 'boris')
        end if
        call put_text('orbit_model', public_name('orbit_model', orbit_model))
        call put_text('orbit_coord', public_name('orbit_coord', orbit_coord))
        call put_text('integ_coords', public_name('integ_coords', isw_field_type))
        call put_text('start', public_name('start', startmode))
        call put_text('equil_input', trim(netcdffile))
        call put_text('refcoord_input', trim(coord_input))
        call put_number('steps_per_turn', steps_per_turn)
        call put_number('n_output_times', ntimstep)
        call put_number('start_line_points', npoiper)
        call put_number('start_line_periods', nper)
        call put_number('collisions', merge(1, 0, swcoll))
        call check_nc(nf90_put_att(ncid, nf90_global, 'skip_passing_below', contr_pp), &
                      'put_att skip_passing_below')

    contains

        subroutine put_text(name, value)
            character(*), intent(in) :: name, value

            call check_nc(nf90_put_att(ncid, nf90_global, name, value), &
                          'put_att '//name)
        end subroutine put_text

        subroutine put_number(name, value)
            character(*), intent(in) :: name
            integer, intent(in) :: value

            call check_nc(nf90_put_att(ncid, nf90_global, name, value), &
                          'put_att '//name)
        end subroutine put_number
    end subroutine write_public_names

    !> Keeps the change of the lost fraction by the given cause for the results file. A
    !> later call with the same name replaces it.
    subroutine keep_loss_error(name, cause, time, change, spread)
        character(*), intent(in) :: name, cause
        real(dp), intent(in) :: time(:), change(:), spread(:)
        integer :: i

        if (.not. allocated(loss_errors)) allocate (loss_errors(0))
        do i = 1, size(loss_errors)
            if (loss_errors(i)%name == name) exit
        end do
        if (i > size(loss_errors)) then
            loss_errors = [loss_errors, loss_error_t(name, cause, time, change, spread)]
        else
            loss_errors(i) = loss_error_t(name, cause, time, change, spread)
        end if
    end subroutine keep_loss_error

    subroutine write_loss_errors(ncid)
        integer, intent(in) :: ncid
        integer :: i, dim, var_time, var(2, size(loss_errors))

        call check_nc(nf90_redef(ncid), 'redef for the loss errors')
        call check_nc(nf90_def_dim(ncid, 'loss_time', size(loss_errors(1)%time), dim), &
                      'def_dim loss_time')
        call check_nc(nf90_def_var(ncid, 'loss_time', nf90_double, [dim], var_time), &
                      'def_var loss_time')
        call check_nc(nf90_put_att(ncid, var_time, 'units', 's'), 'units of loss_time')
        do i = 1, size(loss_errors)
            associate (e => loss_errors(i))
              call check_nc(nf90_def_var(ncid, e%name, nf90_double, [dim], var(1, i)), &
                              'def_var '//e%name)
                call check_nc(nf90_put_att(ncid, var(1, i), 'description', &
                                    'change of the lost fraction by '//e%cause), e%name)
                call check_nc(nf90_def_var(ncid, e%name//'_standard_error', &
                                           nf90_double, [dim], var(2, i)), &
                              'def_var '//e%name//'_standard_error')
            end associate
        end do
        call check_nc(nf90_enddef(ncid), 'enddef for the loss errors')
        call check_nc(nf90_put_var(ncid, var_time, loss_errors(1)%time), 'loss_time')
        do i = 1, size(loss_errors)
            call check_nc(nf90_put_var(ncid, var(1, i), loss_errors(i)%change), &
                          loss_errors(i)%name)
            call check_nc(nf90_put_var(ncid, var(2, i), loss_errors(i)%spread), &
                          loss_errors(i)%name//'_standard_error')
        end do
    end subroutine write_loss_errors

    subroutine compute_cartesian_positions(xstart_cart, xend_cart)
        !> Convert reference coordinates to Cartesian for all particles.
        !>
        !> For particles that were not traced (zend = 0), xend_cart is set to zero.
        !>
        !> For STL wall hits (wall_hit == 1), xend_cart is set directly from
        !> wall_hit_cart since that is the authoritative CGAL intersection point.
        !> This avoids round-trip coordinate conversion errors when from_cart
        !> fails in ill-conditioned chartmap regions.

        use finite_check, only: quiet_nan
        use params, only: ntestpart, zstart, zend, wall_hit, wall_hit_cart
        use reference_coordinates, only: ref_coords

        real(dp), intent(out) :: xstart_cart(:, :)
        real(dp), intent(out) :: xend_cart(:, :)
        integer :: i
        logical :: zend_is_zero

        ! The analytic test field and SPECTRE files come without a reference chart.
        if (.not. allocated(ref_coords)) then
            xstart_cart = quiet_nan()
            xend_cart = quiet_nan()
            return
        end if

        do i = 1, ntestpart
            call ref_coords%evaluate_cart(zstart(1:3, i), xstart_cart(:, i))

            ! For STL wall hits, use the authoritative CGAL intersection point
            if (wall_hit(i) == 1) then
                xend_cart(:, i) = wall_hit_cart(:, i)
            else
                ! Check if particle was traced: zend is set to exactly 0 for untraced
                ! particles (see trace_orbit and trace_orbit_with_classifiers)
                zend_is_zero = all(zend(1:3, i) == 0.0_dp)
                if (zend_is_zero) then
                    ! Particle not traced - keep xend_cart as zero
                    xend_cart(:, i) = 0.0_dp
                else
                    call ref_coords%evaluate_cart(zend(1:3, i), xend_cart(:, i))
                end if
            end if
        end do

    end subroutine compute_cartesian_positions

end module netcdf_results_output
