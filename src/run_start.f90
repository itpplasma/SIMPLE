!> Start positions of the particles.
module run_start
    use neo_random, only: random_number
    use util, only: twopi
    use simple_mpi, only: mpi_is_root
    use params, only: startmode, special_ants_file, num_surf, grid_density, zstart, &
                      sbeg, isw_field_type, reuse_batch, notrace_passing, contr_pp
    use run_field, only: run_input_kind, INPUT_VMEC, INPUT_TEST, INPUT_SPECTRE, &
                         INPUT_CHARTMAP, INPUT_VMECPP

    implicit none

    private
    public :: init_sampling_field, sample_start

    integer, parameter :: dp = kind(1.0d0)

contains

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
      error stop 'neutral beam births require notrace_passing = 0 and skip_passing_below <= -1e10'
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
            print *, 'Unknown number of start: ', startmode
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

end module run_start
