!> Magnetic field and coordinates of a run.
module run_field
    use util, only: twopi
    use simple, only: init_vmec, tracer_t
    use magfie_sub, only: ALBERT
    use field_can_mod, only: init_field_can
    use params, only: integmode, generate_start_only, field_input, isw_field_type, &
                      chart_boundary_kind_effective, orbit_model, orbit_coord, &
                      ORBIT_GC, ORBIT_EXIT_LCFS, canonical_grid_nr, &
                      canonical_grid_ntheta, canonical_grid_nphi, &
                      canonical_ode_relerr
    use run_wall, only: init_stl_wall_if_enabled, wall_enabled, &
                        map_boundary_exit_code, chartmap_cart_scale_to_m, &
                        invariant_edge_radius, wall

    implicit none

    private
    public :: run_input_kind, init_field, outside_meiss_domain, INPUT_VMEC, &
              INPUT_TEST, INPUT_SPECTRE, INPUT_CHARTMAP, INPUT_VMECPP

    integer, parameter :: dp = kind(1.0d0)
    integer, parameter :: INPUT_VMEC = 0
    integer, parameter :: INPUT_TEST = 1
    integer, parameter :: INPUT_SPECTRE = 2
    integer, parameter :: INPUT_CHARTMAP = 3
    integer, parameter :: INPUT_VMECPP = 4

contains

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
                          ORBIT_COORD_COILS, general_equations
        use boozer_coordinates_mod, only: use_B_r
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
        use_B_r = isw_field_type == BOOZER .and. general_equations()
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
                call reject_unused_field(field_temp)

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
                            'Supported inputs: coils, a field on the refcoord_input', &
                            ' chartmap, or VMEC wout (splined onto refcoord_input)'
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
                            error stop "orbit_coord = 'coils' needs refcoord_input = a VMEC file"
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
      'multi-volume SPECTRE tracing requires a canonical integrator; '// &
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

    !> The first of field_file and coord_file that holds an equilibrium (VMEC wout,
    !> DESC or GVEC), else the default.
    !> VMEC, flux and Boozer coordinates take the field from the equilibrium alone.
    subroutine reject_unused_field(field)
        use field_base, only: magnetic_field_t
        use field_vmec, only: vmec_field_t
        use magfie_sub, only: VMEC, CANFLUX, BOOZER
        class(magnetic_field_t), intent(in) :: field

        if (all(isw_field_type /= [VMEC, CANFLUX, BOOZER])) return
        select type (field)
        type is (vmec_field_t)
            return
        end select
        error stop 'integ_coords = ''flux'', ''vmec'' and ''boozer'' use the field of the VMEC file and would '// &
            'ignore field_input. Set integ_coords = ''meiss'', ''albert'' or ''refcoords'''
    end subroutine reject_unused_field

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

end module run_field
