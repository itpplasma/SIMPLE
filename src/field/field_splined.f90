module field_splined
    !> Splined field decorator for magnetic fields.
    !>
    !> Wraps any magnetic_field_t and provides fast splined evaluation.
    !> Splines are built in scaled coordinates (default: r = sqrt(s) for better
    !> resolution near axis, matching libneo convention).
    !>
    !> The reference coordinate system (ref_coords) is used for:
    !>   - Mapping from reference coordinates to Cartesian (evaluate_cart)
    !>   - Computing covariant basis vectors (covariant_basis)
    !> This allows proper support for VMEC, chartmap, or any coordinate system.
    !>
    !> Usage:
    !>   type(coils_field_t) :: raw_coils
    !>   type(splined_field_t) :: splined
    !>   call create_coils_field('coils.dat', raw_coils)
    !>   call create_splined_field(raw_coils, ref_coords, splined)
    !>   call splined%evaluate(x, Acov, hcov, Bmod)
    !>
    !> The scaling parameter controls how the first coordinate is transformed:
    !>   - sqrt_s_scaling_t (default): grid in r = sqrt(s), better axis resolution
    !>
    !> Limitations:
    !>   - Source field must evaluate in Cartesian coordinates
    !>   - sqgBctr output not supported (error stop if requested)

    use, intrinsic :: iso_fortran_env, only: dp => real64
    use interpolate, only: BatchSplineData3D, construct_batch_splines_3d, &
                           evaluate_batch_splines_3d, evaluate_batch_splines_3d_der, &
                           destroy_batch_splines_3d
    use field_base, only: magnetic_field_t
    use field_vmec, only: vmec_field_t
    use field_boozer_chartmap, only: boozer_chartmap_field_t
    use libneo_coordinates, only: coordinate_system_t, vmec_coordinate_system_t, &
                                  chartmap_coordinate_system_t, RHO_TOR, RHO_POL, &
                                  PSI_TOR_NORM, PSI_POL_NORM
    use coordinate_scaling, only: coordinate_scaling_t, sqrt_s_scaling_t, &
                                  identity_scaling_t
    use cartesian_coordinates, only: cartesian_coordinate_system_t
    use libneo_coordinate_jets, only: cylindrical_field_direction, &
                                      cylindrical_field_direction_der, &
                               pullback_covector, pullback_covector_der, scale_basis_der

    implicit none

    type, extends(magnetic_field_t) :: splined_field_t
        type(BatchSplineData3D) :: splines
        logical :: initialized = .false.
        logical :: regular_cartesian_direction = .false.
        class(coordinate_scaling_t), allocatable :: direction_scaling
        logical :: flux_surfaces = .false.   ! the first coordinate labels flux surfaces
    contains
        procedure :: evaluate => splined_evaluate
        procedure :: evaluate_with_der => splined_evaluate_with_der
        procedure :: evaluate_with_der_basis => splined_evaluate_with_der_basis
        final :: splined_field_cleanup
    end type splined_field_t

    !> Position X0 and source potential A0 on the coordinate axis (theta = 0) at one
    !> toroidal angle, with their derivatives along that angle.
    type :: axis_potential_t
        real(dp) :: position(3), potential(3), dposition(3), dpotential(3)
    end type axis_potential_t

contains

    subroutine splined_evaluate(self, x, Acov, hcov, Bmod, sqgBctr)
        !> Evaluate splined field at x in scaled coordinates.
        class(splined_field_t), intent(in) :: self
        real(dp), intent(in) :: x(3)
        real(dp), intent(out) :: Acov(3), hcov(3), Bmod
        real(dp), intent(out), optional :: sqgBctr(3)

        real(dp) :: y_batch(7)
        real(dp) :: u(3), basis(3, 3), direction(3), position(3)

        call evaluate_batch_splines_3d(self%splines, x, y_batch)

        Acov(1) = y_batch(1)
        Acov(2) = y_batch(2)
        Acov(3) = y_batch(3)

        hcov(1) = y_batch(4)
        hcov(2) = y_batch(5)
        hcov(3) = y_batch(6)

        Bmod = y_batch(7)
        if (self%regular_cartesian_direction) then
            call position_and_scaled_basis(self%coords, self%direction_scaling, x, u, &
                                           position, basis)
            call cylindrical_field_direction(position, y_batch(4:6), direction)
            call pullback_covector(direction, basis, hcov)
        end if

        if (present(sqgBctr)) then
            error stop "sqgBctr not implemented for splined_field_t"
        end if
    end subroutine splined_evaluate

    subroutine splined_evaluate_with_der(self, x, Acov, hcov, Bmod, dAcov, dhcov, &
                                         dBmod, sqgBctr)
        !> Evaluate splined field at x in scaled coordinates and return
        !> first derivatives with respect to the same coordinates x.
        class(splined_field_t), intent(in) :: self
        real(dp), intent(in) :: x(3)
        real(dp), intent(out) :: Acov(3), hcov(3), Bmod
        real(dp), intent(out) :: dAcov(3, 3), dhcov(3, 3), dBmod(3)
        real(dp), intent(out), optional :: sqgBctr(3)
        real(dp) :: u(3), basis(3, 3)
        logical :: have_basis

        if (present(sqgBctr)) then
            error stop "sqgBctr not implemented for splined_field_t"
        end if
        call splined_evaluate_with_der_basis(self, x, Acov, hcov, Bmod, dAcov, &
                                             dhcov, dBmod, u, basis, have_basis)
    end subroutine splined_evaluate_with_der

    !> splined_evaluate_with_der that also returns the reference point u and
    !> the covariant basis there when the field direction needed it
    !> (have_basis), so callers do not evaluate the chart again.
    subroutine splined_evaluate_with_der_basis(self, x, Acov, hcov, Bmod, dAcov, &
                                               dhcov, dBmod, u, basis, have_basis)
        class(splined_field_t), intent(in) :: self
        real(dp), intent(in) :: x(3)
        real(dp), intent(out) :: Acov(3), hcov(3), Bmod
        real(dp), intent(out) :: dAcov(3, 3), dhcov(3, 3), dBmod(3)
        real(dp), intent(out) :: u(3), basis(3, 3)
        logical, intent(out) :: have_basis

        real(dp) :: y_batch(7)
        real(dp) :: dy_batch(3, 7)
        real(dp) :: jacobian(3), second(3), dbasis(3, 3, 3)
        real(dp) :: scaled(3, 3), dscaled(3, 3, 3), direction(3), ddirection(3, 3)
        real(dp) :: position(3)

        call evaluate_batch_splines_3d_der(self%splines, x, y_batch, dy_batch)

        Acov(1) = y_batch(1)
        Acov(2) = y_batch(2)
        Acov(3) = y_batch(3)

        hcov(1) = y_batch(4)
        hcov(2) = y_batch(5)
        hcov(3) = y_batch(6)

        Bmod = y_batch(7)

        dAcov(:, 1) = dy_batch(:, 1)
        dAcov(:, 2) = dy_batch(:, 2)
        dAcov(:, 3) = dy_batch(:, 3)

        dhcov(:, 1) = dy_batch(:, 4)
        dhcov(:, 2) = dy_batch(:, 5)
        dhcov(:, 3) = dy_batch(:, 6)

        dBmod = dy_batch(:, 7)
        have_basis = self%regular_cartesian_direction
        u = 0.0_dp
        basis = 0.0_dp
        if (self%regular_cartesian_direction) then
            call self%direction_scaling%inverse(x, u, jacobian)
            second = 0.0_dp
            select type (scaling => self%direction_scaling)
            type is (sqrt_s_scaling_t)
                second(1) = 2.0_dp
            type is (identity_scaling_t)
            class default
                error stop 'splined_evaluate_with_der: unsupported direction scaling'
            end select
            call self%coords%cart_and_covariant_basis_with_der(u, position, basis, &
                                                               dbasis)
            call scale_basis_der(jacobian, second, basis, dbasis, scaled, dscaled)
            call cylindrical_field_direction_der(position, scaled, y_batch(4:6), &
                                     transpose(dy_batch(:, 4:6)), direction, ddirection)
         call pullback_covector_der(direction, ddirection, scaled, dscaled, hcov, dhcov)
        end if
    end subroutine splined_evaluate_with_der_basis

    !> The reference point u and the position at x in scaled coordinates with the
    !> derivatives of the position by x. Those of the chart by s are infinite on the axis,
    !> those by sqrt(s) are not.
    subroutine position_and_scaled_basis(coords, scaling, x, u, position, basis)
        class(coordinate_system_t), intent(in) :: coords
        class(coordinate_scaling_t), intent(in) :: scaling
        real(dp), intent(in) :: x(3)
        real(dp), intent(out) :: u(3), position(3), basis(3, 3)
        real(dp) :: jacobian(3)

        call scaling%inverse(x, u, jacobian)
        select type (coords)
        type is (vmec_coordinate_system_t)
            ! The scaling of these coordinates is always sqrt_s_scaling_t.
            call coords%cart_and_rho_basis(x, position, basis)
        class default
            call coords%cart_and_covariant_basis(u, position, basis)
            basis(:, 1) = basis(:, 1)*jacobian(1)
        end select
    end subroutine position_and_scaled_basis

    subroutine create_splined_field(source, ref_coords, field, scaling, &
                                    n_r, n_th, n_phi, xmin, xmax)
        !> Create splined field by sampling source field onto ref_coords grid.
        !> Grid is built in scaled coordinates (default: r = sqrt(s)).
        class(magnetic_field_t), intent(in) :: source
        class(coordinate_system_t), intent(in), target :: ref_coords
        type(splined_field_t), intent(out) :: field
        class(coordinate_scaling_t), intent(in), optional, target :: scaling
        integer, intent(in), optional :: n_r, n_th, n_phi
        real(dp), intent(in), optional :: xmin(3), xmax(3)

        class(coordinate_scaling_t), pointer :: selected_scaling
        type(sqrt_s_scaling_t), target :: sqrt_scaling
        type(identity_scaling_t), target :: identity_scaling

        select type (source)
        type is (vmec_field_t)
            select type (ref_coords)
            class is (vmec_coordinate_system_t)
                field%flux_surfaces = .true.
            end select
        end select

        ! Only these two charts supply the exact basis-derivative capability.
        if (allocated(source%coords)) then
            select type (coords => source%coords)
            type is (cartesian_coordinate_system_t)
                select type (ref_coords)
                class is (vmec_coordinate_system_t)
                    field%regular_cartesian_direction = .true.
                class is (chartmap_coordinate_system_t)
                    field%regular_cartesian_direction = .true.
                end select
            end select
        end if
        if (field%regular_cartesian_direction) then
            if (present(scaling)) then
                allocate (field%direction_scaling, source=scaling)
            else
                selected_scaling => get_default_scaling(ref_coords, sqrt_scaling, &
                                                        identity_scaling)
                allocate (field%direction_scaling, source=selected_scaling)
            end if
        end if
        call build_splines(source, ref_coords, field%splines, scaling, &
                           n_r, n_th, n_phi, xmin, xmax, &
                           field%regular_cartesian_direction)

        allocate (field%coords, source=ref_coords)
        field%initialized = .true.
    end subroutine create_splined_field

    !> Largest error of curl A of the splined potential against the source field, which
    !> evaluates in Cartesian position. Canonical coordinates take B from this curl.
    !> Needs regular_cartesian_direction.
    subroutine splined_potential_error(source, field, error)
        class(magnetic_field_t), intent(in) :: source
        type(splined_field_t), intent(in) :: field
        real(dp), intent(out) :: error

        integer, parameter :: n_check = 4096
        !> Additive recurrence of the plastic number: evenly spread points.
        real(dp), parameter :: step(3) = [0.8191725133961645_dp, &
                                          0.6710436067037893_dp, &
                                          0.5497004779019703_dp]
        real(dp) :: q(3), x(3), u(3), position(3), basis(3, 3)
        real(dp) :: y(7), dy(3, 7), curl(3), b(3), a(3), h(3), bmod, volume
        integer :: i

        error = 0.0_dp
        !$omp parallel do private(q, x, u, position, basis, y, dy, curl, b, &
        !$omp& a, h, bmod, volume) reduction(max: error)
        do i = 1, n_check
            q = modulo(i*step, 1.0_dp)
            ! The coordinate singularity amplifies rounding next to the axis.
            q(1) = 0.05_dp + 0.94_dp*q(1)
            x = field%splines%x_min + q*field%splines%h_step* &
                (field%splines%num_points - 1)
           call position_and_scaled_basis(field%coords, field%direction_scaling, x, u, &
                                           position, basis)
            call evaluate_batch_splines_3d_der(field%splines, x, y, dy)
            curl = [dy(2, 3) - dy(3, 2), dy(3, 1) - dy(1, 3), dy(1, 2) - dy(2, 1)]
            volume = dot_product(basis(:, 1), &
                                 [basis(2, 2)*basis(3, 3) - basis(3, 2)*basis(2, 3), &
                                  basis(3, 2)*basis(1, 3) - basis(1, 2)*basis(3, 3), &
                                  basis(1, 2)*basis(2, 3) - basis(2, 2)*basis(1, 3)])
            b = matmul(basis, curl)/volume
            call source%evaluate(position, a, h, bmod)
            error = max(error, norm2(b - bmod*h)/bmod)
        end do
        !$omp end parallel do
    end subroutine splined_potential_error

    !> Splined field from values at the nodes of a uniform grid in reference
    !> coordinates with identity scaling, laid out as in build_splines: A_i,
    !> then the direction as (B_R, B^phi, B_Z), then |B|; the periodic theta
    !> and phi endpoints are included.
    subroutine create_splined_field_from_nodes(ref_coords, xmin, xmax, values, field)
        class(coordinate_system_t), intent(in) :: ref_coords
        real(dp), intent(in) :: xmin(3), xmax(3)
        real(dp), intent(in) :: values(:, :, :, :)
        type(splined_field_t), intent(out) :: field

        if (size(values, 4) /= 7) error stop 'splined field: 7 nodal components'
        field%regular_cartesian_direction = .true.
        allocate (identity_scaling_t :: field%direction_scaling)
        call construct_batch_splines_3d(xmin, xmax, values, [5, 5, 5], &
                                        [.false., .true., .true.], field%splines)
        allocate (field%coords, source=ref_coords)
        field%initialized = .true.
    end subroutine create_splined_field_from_nodes

    subroutine build_splines(source, ref_coords, spl, scaling, &
                         n_r_in, n_th_in, n_phi_in, xmin_in, xmax_in, regular_direction)
        !> Build splines by sampling source field on uniform grid.
        !> Grid is in scaled coordinates. Default scaling: r = sqrt(s).
        class(magnetic_field_t), intent(in) :: source
        class(coordinate_system_t), intent(in) :: ref_coords
        type(BatchSplineData3D), intent(out) :: spl
        class(coordinate_scaling_t), intent(in), optional, target :: scaling
        integer, intent(in), optional :: n_r_in, n_th_in, n_phi_in
        real(dp), intent(in), optional :: xmin_in(3), xmax_in(3)

        logical, intent(in) :: regular_direction

        class(coordinate_scaling_t), pointer :: scaling_ptr
        type(sqrt_s_scaling_t), target :: sqrt_s_scaling
        type(identity_scaling_t), target :: identity_scaling

        integer :: n_r, n_th, n_phi
        real(dp) :: xmin(3), xmax(3)

        integer, parameter :: order(3) = [5, 5, 5]
        logical, parameter :: periodic(3) = [.False., .True., .True.]

        real(dp) :: h_r, h_th, h_phi

        real(dp), dimension(:, :, :), allocatable :: Ar, Ath, Aphi, hr, hth, hphi
        real(dp), dimension(:, :, :), allocatable :: Bmod_arr
        real(dp), dimension(:, :, :, :), allocatable :: y_batch
        integer :: dims(3)

        call configure_spline_grid(ref_coords, n_r_in, n_th_in, n_phi_in, xmin_in, &
                                   xmax_in, n_r, n_th, n_phi, xmin, xmax)

        if (present(scaling)) then
            scaling_ptr => scaling
        else
            scaling_ptr => get_default_scaling(ref_coords, sqrt_s_scaling, &
                                               identity_scaling)
        end if

        h_r = (xmax(1) - xmin(1))/(n_r - 1)
        h_th = (xmax(2) - xmin(2))/(n_th - 1)
        h_phi = (xmax(3) - xmin(3))/(n_phi - 1)

        call sample_spline_arrays(source, ref_coords, scaling_ptr, n_r, n_th, n_phi, &
                                  xmin, h_r, h_th, h_phi, Ar, Ath, Aphi, hr, hth, &
                                  hphi, Bmod_arr, regular_direction)

        dims = shape(Ar)
        allocate (y_batch(dims(1), dims(2), dims(3), 7))

        y_batch(:, :, :, 1) = Ar
        y_batch(:, :, :, 2) = Ath
        y_batch(:, :, :, 3) = Aphi
        y_batch(:, :, :, 4) = hr
        y_batch(:, :, :, 5) = hth
        y_batch(:, :, :, 6) = hphi
        y_batch(:, :, :, 7) = Bmod_arr

        call construct_batch_splines_3d(xmin, xmax, y_batch, order, periodic, spl)

    end subroutine build_splines

    subroutine configure_spline_grid(ref_coords, n_r_in, n_th_in, n_phi_in, xmin_in, &
                                     xmax_in, n_r, n_th, n_phi, xmin, xmax)
        use new_vmec_stuff_mod, only: nper
        use util, only: twopi
        class(coordinate_system_t), intent(in) :: ref_coords
        integer, intent(in), optional :: n_r_in, n_th_in, n_phi_in
        real(dp), intent(in), optional :: xmin_in(3), xmax_in(3)
        integer, intent(out) :: n_r, n_th, n_phi
        real(dp), intent(out) :: xmin(3), xmax(3)

        n_r = 62
        if (present(n_r_in)) n_r = n_r_in
        n_th = 63
        if (present(n_th_in)) n_th = n_th_in
        n_phi = 64
        if (present(n_phi_in)) n_phi = n_phi_in

        select type (cs => ref_coords)
        class is (chartmap_coordinate_system_t)
            if (.not. present(n_r_in)) n_r = cs%nrho
            if (.not. present(n_th_in)) n_th = cs%ntheta
            if (.not. present(n_phi_in)) n_phi = 2*cs%nzeta - 1
        class default
            continue
        end select

        xmin = 0d0
        xmax = [1d0, twopi, twopi/nper]
        if (present(xmin_in)) xmin = xmin_in
        if (present(xmax_in)) xmax = xmax_in

        select type (cs => ref_coords)
        class is (chartmap_coordinate_system_t)
            block
                real(dp) :: rho_min, rho_max, rho_max_safe, h_rho

                ! Chart sampling must not depend on an initialized VMEC field.
                if (.not. present(xmax_in)) &
                    xmax(3) = twopi/real(cs%num_field_periods, dp)

                if (cs%has_spl_rz) then
                    rho_min = cs%spl_rz%x_min(1)
                    rho_max = cs%spl_rz%x_min(1) + cs%spl_rz%h_step(1) * &
                              real(cs%spl_rz%num_points(1) - 1, dp)
                    h_rho = cs%spl_rz%h_step(1)
                else
                    rho_min = cs%spl_cart%x_min(1)
                    rho_max = cs%spl_cart%x_min(1) + cs%spl_cart%h_step(1) * &
                              real(cs%spl_cart%num_points(1) - 1, dp)
                    h_rho = cs%spl_cart%h_step(1)
                end if

                ! Sampling the VMEC field requires inverting VMEC coordinates. This
                ! inversion can fail exactly at the outermost rho plane, so sample
                ! slightly inside while keeping essentially the full range.
                rho_max_safe = rho_max
                if (h_rho > 0d0) rho_max_safe = rho_max - 0.1d0*h_rho

                if (.not. present(xmin_in)) xmin(1) = max(xmin(1), rho_min)
                if (.not. present(xmax_in)) xmax(1) = min(xmax(1), rho_max_safe)
            end block
        class default
            continue
        end select
    end subroutine configure_spline_grid

    subroutine print_progress(i, n)
        integer, intent(in) :: i, n
#ifndef SIMPLE_ENABLE_DEBUG_OUTPUT
        return
#endif
!$omp critical
        if (mod(i, max(1, n/10)) == 0) then
            write (*, '(a,f6.2,a)', advance='no') char(13), 100.0*i/n, ' %'
            call flush (6)
        end if
!$omp end critical
    end subroutine print_progress

    subroutine sample_spline_arrays(source, ref_coords, scaling_ptr, n_r, &
                                    n_th, n_phi, &
                                    xmin, h_r, h_th, h_phi, Ar, Ath, &
                                    Aphi, hr, hth, &
                                    hphi, Bmod_arr, regular_direction)
        class(magnetic_field_t), intent(in) :: source
        class(coordinate_system_t), intent(in) :: ref_coords
        class(coordinate_scaling_t), pointer, intent(in) :: scaling_ptr
        integer, intent(in) :: n_r, n_th, n_phi
        real(dp), intent(in) :: xmin(3), h_r, h_th, h_phi
        real(dp), allocatable, intent(out) :: Ar(:, :, :), Ath(:, :, :), &
                                              Aphi(:, :, :)
        real(dp), allocatable, intent(out) :: hr(:, :, :), hth(:, :, :), &
                                              hphi(:, :, :)
        real(dp), allocatable, intent(out) :: Bmod_arr(:, :, :)

        logical, intent(in) :: regular_direction
        type(axis_potential_t) :: axis
        real(dp) :: x_scaled(3), Bmod, Acov(3), hcov(3)
        integer :: i_r, i_th, i_phi, i_ctr

        allocate (Ar(n_r, n_th, n_phi), Ath(n_r, n_th, n_phi))
        allocate (Aphi(n_r, n_th, n_phi))
        allocate (hr(n_r, n_th, n_phi), hth(n_r, n_th, n_phi))
        allocate (hphi(n_r, n_th, n_phi))
        allocate (Bmod_arr(n_r, n_th, n_phi))

        i_ctr = 0

!$omp parallel private(i_r, i_th, i_phi, x_scaled, Bmod, Acov, hcov, axis)
!$omp do
        do i_phi = 1, n_phi
#ifdef SIMPLE_ENABLE_DEBUG_OUTPUT
!$omp atomic
            i_ctr = i_ctr + 1
            call print_progress(i_ctr, n_phi)
#endif
            call potential_on_axis(source, ref_coords, scaling_ptr, &
                                   [xmin(1), 0.0_dp, xmin(3) + h_phi*dble(i_phi - 1)], &
                                   axis)
            do i_th = 1, n_th
                do i_r = 1, n_r
                    x_scaled(1) = xmin(1) + h_r*dble(i_r - 1)
                    x_scaled(2) = xmin(2) + h_th*dble(i_th - 1)
                    x_scaled(3) = xmin(3) + h_phi*dble(i_phi - 1)

                    call sample_source(source, ref_coords, scaling_ptr, x_scaled, &
                                       regular_direction, axis, Acov, hcov, Bmod)

                    Ar(i_r, i_th, i_phi) = Acov(1)
                    Ath(i_r, i_th, i_phi) = Acov(2)
                    Aphi(i_r, i_th, i_phi) = Acov(3)

                    hr(i_r, i_th, i_phi) = hcov(1)
                    hth(i_r, i_th, i_phi) = hcov(2)
                    hphi(i_r, i_th, i_phi) = hcov(3)

                    Bmod_arr(i_r, i_th, i_phi) = Bmod
                end do
            end do
        end do
!$omp end do
!$omp end parallel

        Ar = Ar - Ar(1, 1, 1)
        Ath = Ath - Ath(1, 1, 1)
        Aphi = Aphi - Aphi(1, 1, 1)
    end subroutine sample_spline_arrays

    subroutine potential_on_axis(source, ref_coords, scaling, x_scaled, axis)
        class(magnetic_field_t), intent(in) :: source
        class(coordinate_system_t), intent(in) :: ref_coords
        class(coordinate_scaling_t), intent(in) :: scaling
        real(dp), intent(in) :: x_scaled(3)
        type(axis_potential_t), intent(out) :: axis

        !> Fourth-order central difference along the axis tangent, step in radians.
        real(dp), parameter :: step = 2.0e-3_dp
        real(dp), parameter :: weight(4) = [1.0_dp, -8.0_dp, 8.0_dp, -1.0_dp]/12.0_dp
        integer, parameter :: offset(4) = [-2, -1, 1, 2]
        real(dp) :: x_ref(3), basis(3, 3), potential(3), h(3), bmod
        integer :: i

        axis%position = 0.0_dp
        axis%potential = 0.0_dp
        axis%dposition = 0.0_dp
        axis%dpotential = 0.0_dp
        if (.not. allocated(source%coords)) return
        select type (coords => source%coords)
        type is (cartesian_coordinate_system_t)
            call position_and_scaled_basis(ref_coords, scaling, x_scaled, x_ref, &
                                           axis%position, basis)
            axis%dposition = basis(:, 3)
            call source%evaluate(axis%position, axis%potential, h, bmod)
            do i = 1, 4
                call source%evaluate(axis%position + offset(i)*step*axis%dposition, &
                                     potential, h, bmod)
                axis%dpotential = axis%dpotential + weight(i)*potential/step
            end do
        end select
    end subroutine potential_on_axis

    subroutine sample_source(source, ref_coords, scaling, x_scaled, regular_direction, &
                             axis, Acov, hcov, Bmod)
        !> The source field at x_scaled with covariant components in the scaled
        !> coordinates. With regular_direction hcov holds the cylindrical components
        !> (B_R, B^phi, B_Z) instead.
        class(magnetic_field_t), intent(in) :: source
        class(coordinate_system_t), intent(in) :: ref_coords
        class(coordinate_scaling_t), intent(in) :: scaling
        real(dp), intent(in) :: x_scaled(3)
        logical, intent(in) :: regular_direction
        type(axis_potential_t), intent(in) :: axis
        real(dp), intent(out) :: Acov(3), hcov(3), Bmod

        real(dp) :: x_ref(3), x_cart(3), basis(3, 3), jacobian(3)
        real(dp) :: A_cart(3), h_cart(3), x_src(3), radius_squared, radius

        select type (source)
        type is (vmec_field_t)
            select type (ref_coords)
            type is (vmec_coordinate_system_t)
                call source%evaluate_rho(x_scaled, Acov, hcov, Bmod)
            class default
                ! Different reference coordinates: evaluate VMEC field at the same
                ! physical point and transform covariant components into ref_coords.
                call position_and_scaled_basis(ref_coords, scaling, x_scaled, x_ref, &
                                               x_cart, basis)
                call find_vmec_coords_for_cart_point(source%coords, ref_coords, &
                                                     x_ref, x_cart, x_src)
               call source%evaluate_cart([sqrt(x_src(1)), x_src(2:3)], A_cart, h_cart, &
                                          Bmod)
                Acov = matmul(A_cart, basis)
                hcov = matmul(h_cart, basis)
            end select
            return
        type is (boozer_chartmap_field_t)
            ! Boozer chartmap evaluates directly in (rho, theta_B, phi_B),
            ! which matches the chartmap reference coordinate system.
            call scaling%inverse(x_scaled, x_ref, jacobian)
            call source%evaluate(x_ref, Acov, hcov, Bmod)
            Acov(1) = Acov(1)*jacobian(1)
            hcov(1) = hcov(1)*jacobian(1)
            return
        class default
            continue
        end select

        select type (coords => source%coords)
        type is (cartesian_coordinate_system_t)
            call position_and_scaled_basis(ref_coords, scaling, x_scaled, x_ref, &
                                           x_cart, basis)
            call source%evaluate(x_cart, A_cart, h_cart, Bmod)
            ! Subtract the gradient of A0(phi).(X - X0(phi)). A covariant component is
            ! A times a chart derivative, so a large A makes the spline follow every
            ! ripple of the chart and spoils curl A. The remainder vanishes on the axis.
            Acov = matmul(A_cart - axis%potential, basis)
            Acov(3) = Acov(3) + dot_product(axis%potential, axis%dposition) &
                      - dot_product(axis%dpotential, x_cart - axis%position)
            if (regular_direction) then
                ! Interpolate physical cylindrical components (B_R, B^phi, B_z).
                ! Normalize after evaluation, so normalization cannot pollute the
                ! spline derivatives of a constant axial or toroidal component.
                radius_squared = sum(x_cart(1:2)**2)
                if (radius_squared <= 0.0_dp) error stop 'field sampling: R=0'
                radius = sqrt(radius_squared)
                hcov(1) = Bmod*dot_product(x_cart(1:2), h_cart(1:2))/radius
               hcov(2) = Bmod*(x_cart(1)*h_cart(2) - x_cart(2)*h_cart(1))/radius_squared
                hcov(3) = Bmod*h_cart(3)
            else
                hcov = matmul(h_cart, basis)
            end if
        class default
            error stop &
                "sample_source: unsupported source coordinate system"
        end select
    end subroutine sample_source

    subroutine find_vmec_coords_for_cart_point(vmec_coords, ref_coords, u_ref, &
                                               x_target, u_vmec)
        use util, only: twopi
        !> Find VMEC coordinates u_vmec such that
        !> vmec_coords%evaluate_cart(u_vmec) == x_target.
        !> Prefer the native libneo inversion (from_cyl) to avoid fragile
        !> finite-difference Newton iterations on periodic variables.
        class(coordinate_system_t), intent(in) :: vmec_coords
        class(coordinate_system_t), intent(in) :: ref_coords
        real(dp), intent(in) :: u_ref(3)
        real(dp), intent(in) :: x_target(3)
        real(dp), intent(out) :: u_vmec(3)

        real(dp) :: xcyl(3)
        integer :: ierr

        associate (dummy => ref_coords)
        end associate

        xcyl(1) = sqrt(x_target(1)**2 + x_target(2)**2)
        xcyl(2) = modulo(atan2(x_target(2), x_target(1)), twopi)
        xcyl(3) = x_target(3)

        select type (vcs => vmec_coords)
        type is (vmec_coordinate_system_t)
            call vcs%from_cyl(xcyl, u_vmec, ierr)
            if (ierr /= 0) then
                print *, "find_vmec_coords_for_cart_point: vmec from_cyl failed"
                print *, "  ierr     = ", ierr
                print *, "  u_ref    = ", u_ref
                print *, "  xcyl     = ", xcyl
                print *, "  x_target = ", x_target
                error stop
            end if
        class default
            error stop "find_vmec_coords_for_cart_point: expected VMEC coordinates"
        end select
    end subroutine find_vmec_coords_for_cart_point

    subroutine splined_field_cleanup(self)
        type(splined_field_t), intent(inout) :: self

        if (self%initialized) then
            call destroy_batch_splines_3d(self%splines)
            self%initialized = .false.
        end if
    end subroutine splined_field_cleanup

    function get_default_scaling(ref_coords, sqrt_s_scaling, identity_scaling) &
        result(scaling_ptr)
        !> Select default scaling based on coordinate system rho_convention.
        !> RHO_TOR/RHO_POL: identity (coords already in rho = sqrt(s))
        !> PSI_TOR_NORM/PSI_POL_NORM: sqrt_s (coords in s, need to transform)
        !> UNKNOWN/other: identity (rho is a geometric radius-like coordinate)
        class(coordinate_system_t), intent(in) :: ref_coords
        type(sqrt_s_scaling_t), intent(in), target :: sqrt_s_scaling
        type(identity_scaling_t), intent(in), target :: identity_scaling
        class(coordinate_scaling_t), pointer :: scaling_ptr

        select type (cs => ref_coords)
        class is (chartmap_coordinate_system_t)
            if (cs%rho_convention == PSI_TOR_NORM .or. &
                cs%rho_convention == PSI_POL_NORM) then
                scaling_ptr => sqrt_s_scaling
            else
                scaling_ptr => identity_scaling
            end if
        class default
            scaling_ptr => sqrt_s_scaling
        end select
    end function get_default_scaling

end module field_splined
