module samplers
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use neo_random, only: random_number
    use util

    implicit none

    character(len=*), parameter :: START_FILE = 'start.dat'
    character(len=*), parameter :: START_FILE_ANTS = 'start_ants.dat'
    character(len=*), parameter :: START_FILE_BATCH = 'batch.dat'

    ! Interface ################################
    INTERFACE sample
        MODULE PROCEDURE sample_read
        MODULE PROCEDURE sample_surface_fieldline
        MODULE PROCEDURE sample_grid
        MODULE PROCEDURE sample_volume_single
        MODULE PROCEDURE sample_random_batch
        MODULE PROCEDURE sample_points_ants
    END INTERFACE sample

contains
    ! Functions #################################
    subroutine init_starting_surf
        use alpha_lifetime_sub, only: integrate_mfl_can
        use params, only: dphi, nper, npoiper, phibeg, thetabeg, volstart, &
                          xstart, sbeg, bmin, bmax, bmod00

        integer :: ierr = 0
        real(dp), dimension(npoiper*nper) :: bstart

        xstart = 0.d0
        bstart = 0.d0
        volstart = 0.d0

        ! For VMEC-backed runs the driver calls this while VMEC magfie is active,
        ! so xstart can be copied directly to reference-coordinate zstart. The
        ! volstart integral gives volume-weighted sampling on this one surface.
        call integrate_mfl_can( &
            npoiper*nper, dphi, sbeg(1), phibeg, thetabeg, &
            xstart, bstart, volstart, bmod00, ierr)

        if (ierr .ne. 0) then
            print *, 'starting field line has points outside the chamber'
            stop
        end if

        ! Sample extrema for diagnostics; init_tracing_field refines the
        ! surface extrema in the tracing representation for mirror thresholds.
        bmax = maxval(bstart)
        bmin = minval(bstart)

        print '(3(a,es24.16))', ' bmod00 = ', bmod00, ' bmin = ', bmin, ' bmax = ', bmax
    end subroutine init_starting_surf

    subroutine load_starting_points(zstart, filename)
        real(dp), dimension(:, :), intent(inout) :: zstart
        character(len=*), intent(in) :: filename
        integer :: ipart

        open (1, file=filename, recl=1024)
        do ipart = 1, size(zstart, 2)
            read (1, *) zstart(:, ipart)
        end do
        close (1)
    end subroutine load_starting_points

    subroutine load_marker_weights(weights, filename)
        real(dp), intent(out) :: weights(:)
        character(len=*), intent(in) :: filename
        integer :: ipart, status, unit
        real(dp) :: extra

        open (newunit=unit, file=filename, status='old', action='read', &
              iostat=status)
        if (status /= 0) error stop 'Cannot open marker_weight_file'
        do ipart = 1, size(weights)
            read (unit, *, iostat=status) weights(ipart)
            if (status /= 0) error stop 'marker_weight_file: too few rows'
        end do
        read (unit, *, iostat=status) extra
        close (unit)
        if (status == 0) error stop 'marker_weight_file: too many rows'
    end subroutine load_marker_weights

    subroutine save_starting_points(zstart)
        use simple_mpi, only: mpi_is_root
        real(dp), dimension(:, :), intent(in) :: zstart
        integer :: ipart

        if (.not. mpi_is_root()) return
        open (1, file=START_FILE, recl=1024)
        do ipart = 1, size(zstart, 2)
            write (1, *) zstart(:, ipart)
        end do
        close (1)
    end subroutine save_starting_points

    subroutine sample_read(zstart, filename)
        real(dp), dimension(:, :), intent(inout) :: zstart
        character(len=*), intent(in) :: filename

        call load_starting_points(zstart, filename)
    end subroutine

    subroutine sample_read_integration(zstart, filename)
        ! Read positions in integration coordinates, (s, theta_B, zeta_B) in
        ! Boozer mode but (rho, theta, zeta) in reference mode on a rho chart,
        ! then |v|/v0 and v_parallel/|v|; only the position is converted.
        use field_can_mod, only: integ_to_ref

        real(dp), dimension(:, :), intent(inout) :: zstart
        character(len=*), intent(in) :: filename
        real(dp) :: xinteg(3)
        integer :: ipart

        call load_starting_points(zstart, filename)
        do ipart = 1, size(zstart, 2)
            xinteg = zstart(1:3, ipart)
            call integ_to_ref(xinteg, zstart(1:3, ipart))
        end do
    end subroutine sample_read_integration

    ! Samplers ################################
    subroutine sample_volume_single(zstart, s_inner, s_outer)
        use params, only: isw_field_type, num_surf
        use field_can_mod, only: integ_to_ref

        real(dp), intent(in) :: s_inner
        real(dp), intent(in) :: s_outer
        real(dp), parameter :: s_min = 0.01d0
        real(dp) :: tmp_rand, s_lo, s_hi
        real(dp) :: r, vartheta, varphi
        real(dp), dimension(:, :), intent(inout) :: zstart
        integer :: ipart

        ! If user wants to do volume with 0 or 1 surfaces,
        !   we "add" the constraints, therefore having 2 surfaces.
        if (2 /= num_surf) then
            num_surf = 2
        end if

        ! Clamp lower bound to s_min to avoid axis singularity; a range that
        ! lies below the clamp cannot be honoured.
        if (s_outer < s_min) error stop &
            'startmode 5 needs an upper s bound of at least 0.01'
        s_lo = max(s_inner, s_min)
        s_hi = s_outer

        do ipart = 1, size(zstart, 2)
            call random_number(tmp_rand)
            r = tmp_rand*(s_hi - s_lo) + s_lo

            call random_number(tmp_rand)
            vartheta = twopi*tmp_rand
            call random_number(tmp_rand)
            varphi = twopi*tmp_rand
            ! Meiss and Albert radii are not s; on a VMEC reference s is the
            ! reference radius, so draw the point there.
            if (vmec_flux_reference()) then
                zstart(1:3, ipart) = [r, vartheta, varphi]
            else
                call integ_to_ref([r, vartheta, varphi], zstart(1:3, ipart))
            end if
            ! normalized velocity module z(4) = v / v_0:
            zstart(4, ipart) = 1.d0
            ! starting pitch z(5)=v_\parallel / v:
            call random_number(tmp_rand)
            zstart(5, ipart) = 2.d0*(tmp_rand - 0.5d0)
        end do

        call save_starting_points(zstart)

    end subroutine sample_volume_single

    logical function vmec_flux_reference()
        use params, only: isw_field_type
        use magfie_sub, only: MEISS, ALBERT
        use reference_coordinates, only: ref_coords
        use libneo_coordinates, only: vmec_coordinate_system_t

        vmec_flux_reference = .false.
        if (isw_field_type /= MEISS .and. isw_field_type /= ALBERT) return
        if (.not. allocated(ref_coords)) return
        select type (ref_coords)
        type is (vmec_coordinate_system_t)
            vmec_flux_reference = .true.
        end select
    end function vmec_flux_reference

    subroutine sample_fusion_birth(zstart, s_inner, s_outer, integration_coords)
        use params, only: fusion_grid, num_surf, n_d, n_e, &
                          particle_energy_eV_effective, &
                          am1, am2, Z1, Z2, sbeg
        use fusion_source, only: build_birth_cdf, draw_birth, alpha_energy_joule
        use field_can_mod, only: integ_to_ref
        use simple_mpi, only: mpi_is_root
        real(dp), intent(out) :: zstart(:, :)
        real(dp), value, intent(in) :: s_inner, s_outer
        logical, intent(in) :: integration_coords
        real(dp), allocatable :: cdf(:)
        real(dp) :: power, x(3)
        integer :: ipart, unit, n

        if (abs(particle_energy_eV_effective - 3.5e6_dp) > 3.5e-3_dp .or. &
            n_d /= 4.0_dp .or. n_e /= 2) &
            error stop 'fusion births require 3.5 MeV alphas with n_d=4, n_e=2'
        if (am1 /= 2.0_dp .or. am2 /= 3.0_dp .or. &
            Z1 /= 1.0_dp .or. Z2 /= 1.0_dp) &
            error stop 'fusion births require species 1=D and species 2=T'
        n = size(zstart, 2)
        if (n < 1) error stop 'fusion births require at least one marker'
        call build_birth_cdf(s_inner, s_outer, fusion_grid, cdf, power)
        do ipart = 1, n
            call draw_birth(s_inner, s_outer, fusion_grid, cdf, zstart(:, ipart))
            if (integration_coords) then
                x = zstart(1:3, ipart)
                call integ_to_ref(x, zstart(1:3, ipart))
            end if
        end do
        num_surf = 2
        sbeg(1:2) = [s_inner, s_outer]
        call save_starting_points(zstart)
        if (.not. mpi_is_root()) return
        open (newunit=unit, file='alpha_source.dat', status='replace')
        write (unit, '(a)') '# Equal-weight D-T births; rows of start.dat are markers.'
        write (unit, '(a)') '# Midpoint source cells, uniform positions within cells.'
        write (unit, '(a)') '# alpha_power_W uses 3.5 MeV per alpha, not 3.52 MeV.'
        write (unit, '(a,es24.16)') 'alpha_energy_MeV ', &
            alpha_energy_joule/1.602176634e-13_dp
        write (unit, '(a,es24.16)') 'alpha_power_W ', power
        write (unit, '(a,es24.16)') 'alpha_birth_rate_per_s ', power/alpha_energy_joule
        write (unit, '(a,es24.16)') 'marker_rate_per_s ', power/alpha_energy_joule/n
        write (unit, '(a,es24.16)') 'marker_power_W ', power/n
        write (unit, '(a,i0)') 'marker_count ', n
        write (unit, '(a,2es24.16)') 's_bounds ', s_inner, s_outer
        write (unit, '(a,3i8)') 'fusion_grid ', fusion_grid
        close (unit)
        print *, 'Total alpha power [W] = ', power
        print *, 'Equal marker power [W] = ', power/n, ' (alpha_source.dat)'
    end subroutine sample_fusion_birth

    subroutine sample_spectre_surface(zstart)
        !> Place markers on the SPECTRE control surface rho_g = sbeg(1), drawn
        !> uniformly over the real surface: (theta, zeta) grid nodes are picked
        !> with probability proportional to the surface Jacobian |e_theta x e_zeta|.
        !> The chart is the integration coordinate, so zstart is (rho_g, theta,
        !> zeta) directly. Also sets bmin/bmax/bmod00 for pitch classification.
        use params, only: sbeg, bmin, bmax, bmod00, &
                          spectre_sbeg_is_toroidal_flux
        use magfie_sub, only: magfie, spectre_field
        use binsrc_sub, only: binsrc

        real(dp), dimension(:, :), intent(inout) :: zstart

        integer, parameter :: ntheta = 64, nzeta = 64
        integer :: ngrid, it, iz, k, ipart, ierr
        real(dp) :: rho_g, th, ze, area, wsum, bsum, bmod, xi
        real(dp) :: u(3), e_cov(3, 3), cross(3)
        real(dp) :: sqrtg, bder(3), hcovar(3), hctrvr(3), hcurl(3)
        real(dp), allocatable :: theta_g(:), zeta_g(:), wcum(:)

        if (.not. allocated(spectre_field)) &
            error stop 'sample_spectre_surface: spectre_field not set'

        ngrid = ntheta*nzeta
        if (spectre_sbeg_is_toroidal_flux) then
            call spectre_field%axis_rho_from_toroidal_flux(sbeg(1), rho_g, ierr)
            if (ierr /= 0) &
                error stop 'sample_spectre_surface: target flux outside axis volume'
        else
            rho_g = sbeg(1)
        end if
        allocate (theta_g(ngrid), zeta_g(ngrid), wcum(ngrid))

        wsum = 0.0d0
        bsum = 0.0d0
        bmin = huge(1.0d0)
        bmax = -huge(1.0d0)
        k = 0
        do it = 1, ntheta
            do iz = 1, nzeta
                k = k + 1
                th = twopi*(real(it, dp) - 0.5d0)/real(ntheta, dp)
                ze = twopi*(real(iz, dp) - 0.5d0)/real(nzeta, dp)
                u = [rho_g, th, ze]
                call spectre_field%coords%covariant_basis(u, e_cov)
                cross(1) = e_cov(2, 2)*e_cov(3, 3) - e_cov(3, 2)*e_cov(2, 3)
                cross(2) = e_cov(3, 2)*e_cov(1, 3) - e_cov(1, 2)*e_cov(3, 3)
                cross(3) = e_cov(1, 2)*e_cov(2, 3) - e_cov(2, 2)*e_cov(1, 3)
                area = sqrt(sum(cross**2))
                call magfie(u, bmod, sqrtg, bder, hcovar, hctrvr, hcurl)
                bmin = min(bmin, bmod)
                bmax = max(bmax, bmod)
                bsum = bsum + bmod
                wsum = wsum + area
                theta_g(k) = th
                zeta_g(k) = ze
                wcum(k) = wsum
            end do
        end do
        wcum = wcum/wsum
        bmod00 = bsum/real(ngrid, dp)

        do ipart = 1, size(zstart, 2)
            call random_number(xi)
            call binsrc(wcum, 1, ngrid, xi, k)
            zstart(1, ipart) = rho_g
            zstart(2, ipart) = theta_g(k)
            zstart(3, ipart) = zeta_g(k)
            zstart(4, ipart) = 1.0d0
            call random_number(xi)
            zstart(5, ipart) = 2.0d0*(xi - 0.5d0)
        end do

 print '(*(1x,g0))', 'sample_spectre_surface: rho_g = ', rho_g, ' target = ', sbeg(1), &
            ' flux_label = ', spectre_sbeg_is_toroidal_flux, ' bmod00 = ', bmod00, &
            ' bmin = ', bmin, ' bmax = ', bmax
        call save_starting_points(zstart)
    end subroutine sample_spectre_surface

    subroutine init_spectre_start_bounds(zstart)
        use params, only: bmin, bmax, bmod00
        use magfie_sub, only: magfie

        real(dp), dimension(:, :), intent(in) :: zstart

        integer, parameter :: nrho = 8, ntheta = 64, nzeta = 64
        integer :: ir, it, iz, nr
        real(dp) :: rho_lo, rho_hi, rho, theta, zeta, bmod, bsum
        real(dp) :: sqrtg, bder(3), hcovar(3), hctrvr(3), hcurl(3)

        rho_lo = minval(zstart(1, :))
        rho_hi = maxval(zstart(1, :))
        nr = merge(1, nrho, abs(rho_hi - rho_lo) <= &
                   epsilon(1.0d0)*max(1.0d0, abs(rho_lo), abs(rho_hi)))
        bmin = huge(1.0d0)
        bmax = -huge(1.0d0)
        bsum = 0.0d0
        do ir = 1, nr
            if (nr == 1) then
                rho = rho_lo
            else
                rho = rho_lo + (rho_hi - rho_lo)*real(ir - 1, dp)/real(nr - 1, dp)
            end if
            do it = 1, ntheta
                theta = twopi*(real(it, dp) - 0.5d0)/real(ntheta, dp)
                do iz = 1, nzeta
                    zeta = twopi*(real(iz, dp) - 0.5d0)/real(nzeta, dp)
                    call magfie([rho, theta, zeta], bmod, sqrtg, bder, hcovar, &
                                hctrvr, hcurl)
                    bmin = min(bmin, bmod)
                    bmax = max(bmax, bmod)
                    bsum = bsum + bmod
                end do
            end do
        end do
        bmod00 = bsum/real(nr*ntheta*nzeta, dp)

        print '(*(1x,g0))', 'init_spectre_start_bounds: rho = ', rho_lo, rho_hi, &
            ' bmod00 = ', bmod00, ' bmin = ', bmin, ' bmax = ', bmax
    end subroutine init_spectre_start_bounds

    subroutine sample_surface_fieldline(zstart)
        real(dp), dimension(:, :), intent(inout) :: zstart

        call sample_surface_fieldline_impl(zstart, .false.)
    end subroutine sample_surface_fieldline

    subroutine sample_surface_fieldline_from_integ(zstart)
        real(dp), dimension(:, :), intent(inout) :: zstart

        call sample_surface_fieldline_impl(zstart, .true.)
    end subroutine sample_surface_fieldline_from_integ

    subroutine sample_surface_fieldline_impl(zstart, xstart_is_integ_coords)
        use params, only: volstart, ibins, xstart, npoiper, nper
        use binsrc_sub, only: binsrc
        use field_can_mod, only: integ_to_ref

        real(dp), dimension(:, :), intent(inout) :: zstart
        logical, intent(in) :: xstart_is_integ_coords

        real(dp) :: xi
        integer :: ipart, i

        do ipart = 1, size(zstart, 2)
            call random_number(xi)
            call binsrc(volstart, 1, npoiper*nper, xi, i)
            ibins = i
            if (xstart_is_integ_coords) then
                call integ_to_ref(xstart(:, i), zstart(1:3, ipart))
            else
                zstart(1:3, ipart) = xstart(:, i)
            end if
            zstart(4, ipart) = 1.d0  ! normalized velocity module z(4) = v / v_0
            call random_number(xi)
            zstart(5, ipart) = 2.d0*(xi - 0.5d0)  ! starting pitch z(5)=v_\parallel / v
        end do

        call save_starting_points(zstart)

    end subroutine sample_surface_fieldline_impl

    subroutine sample_grid(zstart, grid_density, xstart_is_integ_coords)
        use params, only: ntestpart, zstart_dim1, zend, times_lost, &
                          orbit_exit_code, boundary_event_radial_residual, &
                          boundary_event_time_width, trap_par, perp_inv, iclass, sbeg
        use util, only: pi
        use field_can_mod, only: integ_to_ref

        real(dp), dimension(:, :), allocatable, intent(inout) :: zstart
        real(dp), intent(in) :: grid_density
        logical, intent(in), optional :: xstart_is_integ_coords
        real(dp) :: xi, xsize_real
        real(dp) :: xinteg(3)
        integer :: ngrid, ipart, jpart, lidx
        logical :: convert_surface_starts

        convert_surface_starts = .false.
        if (present(xstart_is_integ_coords)) then
            convert_surface_starts = xstart_is_integ_coords
        end if

        xsize_real = (2*pi)*grid_density !angle density
        ngrid = int((1/grid_density) - 1)
        ntestpart = ngrid**2 !number of total angle points

        ! Resize particle coord. arrays and result memory.
        if (allocated(zstart)) deallocate (zstart)
        if (allocated(zend)) deallocate (zend)
        allocate (zstart(zstart_dim1, ntestpart), zend(zstart_dim1, ntestpart))
        if (allocated(times_lost)) deallocate (times_lost)
        if (allocated(orbit_exit_code)) deallocate (orbit_exit_code)
        if (allocated(boundary_event_radial_residual)) &
            deallocate (boundary_event_radial_residual)
        if (allocated(boundary_event_time_width)) deallocate (boundary_event_time_width)
        if (allocated(trap_par)) deallocate (trap_par)
        if (allocated(perp_inv)) deallocate (perp_inv)
        if (allocated(iclass)) deallocate (iclass)
        allocate (times_lost(ntestpart), orbit_exit_code(ntestpart), &
                  boundary_event_radial_residual(ntestpart), &
                  boundary_event_time_width(ntestpart), &
                  trap_par(ntestpart), perp_inv(ntestpart), iclass(3, ntestpart))
        orbit_exit_code = 0
        boundary_event_radial_residual = -1d0
        boundary_event_time_width = -1d0

        do ipart = 1, ngrid
            do jpart = 1, ngrid
                lidx = (jpart - 1)*ngrid + ipart
                xinteg = [sbeg(1), xsize_real*ipart, xsize_real*jpart]
                if (convert_surface_starts) then
                    call integ_to_ref(xinteg, zstart(1:3, lidx))
                else
                    zstart(1:3, lidx) = xinteg
                end if
                zstart(4, lidx) = 1.d0  ! normalized velocity module z(4) = v / v_0
                call random_number(xi)
                zstart(5, lidx) = 2.d0*(xi - 0.5d0)  ! starting pitch z(5)=v_\parallel / v
            end do
        end do

        call save_starting_points(zstart)

    end subroutine sample_grid

    subroutine sample_random_batch(zstart, reuse_existing)
        ! init_batch owns the persisted source-row indices; batch.dat contains
        ! indices, never particle coordinates. Read selected rows from start.dat.
        use params, only: idx

        real(dp), intent(inout) :: zstart(:, :)
        logical, intent(in) :: reuse_existing
        real(dp) :: source_row(size(zstart, 1))
        integer :: unit, source_index, selected, status

        if (.not. allocated(idx)) then
            if (reuse_existing) error stop 'No selected indices for reused batch'
            call load_starting_points(zstart, START_FILE)
            return
        end if
        if (size(idx) /= size(zstart, 2)) error stop 'Batch size mismatch'
        open (newunit=unit, file=START_FILE, status='old', action='read')
        selected = 1
        do source_index = 1, idx(size(idx))
            read (unit, *, iostat=status) source_row
            if (status /= 0) error stop 'Cannot read selected start.dat source row'
            if (source_index /= idx(selected)) cycle
            zstart(:, selected) = source_row
            selected = selected + 1
            if (selected > size(idx)) exit
        end do
        close (unit)
    end subroutine sample_random_batch

    subroutine sample_points_ants(use_special_ants_file)
        use parse_ants, only: process_line
        use get_can_sub, only: vmec_to_can
        use params, only: ntestpart, zstart ! ANTS sampler uses global zstart

        logical, intent(in) :: use_special_ants_file

        integer, parameter :: maxlen = 4096
        character(len=maxlen) :: line
        real(8) :: v_par, v_perp, u, v, s
        real(8) :: th, ph
        integer :: ipart, unit

        if (use_special_ants_file) then
            open (newunit=unit, file=START_FILE_ANTS, recl=1024, status='old', &
                  action='read')
        else
            open (newunit=unit, file=START_FILE, recl=1024, status='old', &
                  action='read')
        end if
        do ipart = 1, ntestpart
            read (unit, '(A)') line
            call process_line(line, v_par, v_perp, u, v, s)
            ! In the test case, u runs from 0 to 1 and v from 0 to 4
            th = 2d0*pi*u
            ph = 2d0*pi*v/4d0
            zstart(1, ipart) = s
            zstart(2, ipart) = th
            zstart(3, ipart) = ph
            zstart(4, ipart) = 1.d0
            zstart(5, ipart) = v_par/sqrt(v_par**2 + v_perp**2)
        end do
        close (unit)
    end subroutine sample_points_ants

end module samplers
