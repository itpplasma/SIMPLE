module orbit_fo_coils
    !> Coil field in Cartesian position for the Boris pusher (orbit_coord = 2).
    !>
    !> B_R, B_phi and B_Z of the coils are splined on a cylindrical grid over one
    !> field period that encloses the last closed flux surface of the VMEC file. The
    !> push needs no flux coordinates and is regular on the magnetic axis. The VMEC
    !> chart serves only to place starts, to report positions and to decide losses.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use batch_interpolate, only: BatchSplineData3D, construct_batch_splines_3d, &
                                 evaluate_batch_splines_3d_der, &
                                 destroy_batch_splines_3d
    use reference_coordinates, only: ref_coords
    implicit none
    private

    public :: fo_coils_init, fo_coils_field, fo_coils_cart, fo_coils_locate

    integer, parameter, public :: COILS_INSIDE = 0, COILS_OUTSIDE = 1

    real(dp), parameter :: twopi = 8.0_dp*atan(1.0_dp)
    !> Grid points per direction, refined until the field error is below the target.
    integer, parameter :: grid_sizes(3) = [72, 108, 144]
    !> Margin of the grid box beyond the surface, relative to the surface extent.
    real(dp), parameter :: margin = 0.15_dp
    !> Error of the splined field relative to |B|: refinement target and limit.
    real(dp), parameter :: target_field_error = 1.0e-5_dp
    real(dp), parameter :: max_field_error = 1.0e-3_dp

    type(BatchSplineData3D), save :: spl
    logical, save :: initialized = .false.
    real(dp), save :: period = twopi
    real(dp), save :: length_scale = 1.0_dp

contains

    subroutine fo_coils_init(coils_file, num_field_periods, field_error)
        use field_coils, only: coils_field_t, create_coils_field
        character(*), intent(in) :: coils_file
        integer, intent(in) :: num_field_periods
        !> Largest error of the spline against Biot-Savart inside the surface.
        real(dp), intent(out) :: field_error

        type(coils_field_t) :: coils
        integer :: i

        call create_coils_field(coils_file, coils)
        period = twopi/real(num_field_periods, dp)
        do i = 1, size(grid_sizes)
            call build_table(coils, grid_sizes(i))
            call check_field(coils, field_error)
            print '(a,i0,a,es9.2)', ' Coil field spline: ', grid_sizes(i), &
                '^3 points, largest relative error inside the surface', field_error
            if (field_error < target_field_error) return
        end do
        if (field_error > max_field_error) error stop &
            'orbit_coord = ''coils'': the coil field is not resolved, or the coils do not '// &
            'have the field periods of the VMEC file'
    end subroutine fo_coils_init

    subroutine build_table(coils, n)
        use field_coils, only: coils_field_t
        type(coils_field_t), intent(in) :: coils
        integer, intent(in) :: n
        real(dp), allocatable :: y(:, :, :, :)
        real(dp) :: box_min(3), box_max(3), x(3), acart(3), h(3), bmod
        integer :: i, j, k

        call surface_box(box_min, box_max)
        length_scale = box_max(1) - box_min(1)

        allocate (y(n, n, n, 3))
        !$omp parallel do collapse(2) private(i, x, acart, h, bmod) schedule(dynamic)
        do k = 1, n
            do j = 1, n
                do i = 1, n
                    x = box_min + (box_max - box_min)*real([i, j, k] - 1, dp)/(n - 1)
                    call coils%evaluate(cyl_to_cart(x), acart, h, bmod)
                    y(i, j, k, :) = bmod*cart_to_cyl_vector(h, x(2))
                end do
            end do
        end do
        !$omp end parallel do

        if (initialized) call destroy_batch_splines_3d(spl)
        call construct_batch_splines_3d(box_min, box_max, y, [5, 5, 5], &
                                        [.false., .true., .false.], spl)
        initialized = .true.
    end subroutine build_table

    !> Box in (R, phi, Z) around the last closed flux surface.
    subroutine surface_box(box_min, box_max)
        real(dp), intent(out) :: box_min(3), box_max(3)
        integer, parameter :: n_theta = 256, n_phi = 64
        real(dp) :: x(3), width
        integer :: i, j

        box_min = huge(1.0_dp)
        box_max = -huge(1.0_dp)
        do j = 0, n_phi - 1
            do i = 0, n_theta - 1
                call ref_coords%evaluate_cyl([1.0_dp, twopi*i/n_theta, &
                                              period*j/n_phi], x)
                box_min = min(box_min, x)
                box_max = max(box_max, x)
            end do
        end do
        width = margin*(box_max(1) - box_min(1))
        box_min = [box_min(1) - width, 0.0_dp, box_min(3) - width]
        box_max = [box_max(1) + width, period, box_max(3) + width]
        if (box_min(1) <= 0.0_dp) error stop &
            'orbit_coord = ''coils'': the coil field grid would reach the axis R = 0'
    end subroutine surface_box

    !> Compare spline and Biot-Savart at points between the grid nodes on the whole
    !> torus, which also detects coils without the assumed field periods.
    subroutine check_field(coils, field_error)
        use field_coils, only: coils_field_t
        type(coils_field_t), intent(in) :: coils
        real(dp), intent(out) :: field_error
        integer, parameter :: n_check = 512
        !> Additive recurrence of the plastic number: evenly spread points.
        real(dp), parameter :: step(3) = [0.8191725133961645_dp, &
                                          0.6710436067037893_dp, &
                                          0.5497004779019703_dp]
        real(dp) :: q(3), x(3), acart(3), h(3), bmod, b(3), bmod_spline, gradb(3)
        integer :: i

        field_error = 0.0_dp
        !$omp parallel do private(q, x, acart, h, bmod, b, bmod_spline, gradb) &
        !$omp reduction(max: field_error)
        do i = 1, n_check
            q = modulo(i*step, 1.0_dp)
            call fo_coils_cart([sqrt(q(1)), twopi*q(2), twopi*q(3)], x)
            call coils%evaluate(x, acart, h, bmod)
            call fo_coils_field(x, b, bmod_spline, gradb)
            field_error = max(field_error, norm2(b - bmod*h)/bmod)
        end do
        !$omp end parallel do
    end subroutine check_field

    !> B, |B| and grad|B| at Cartesian position x.
    subroutine fo_coils_field(x, bvec, bmod, gradb)
        real(dp), intent(in) :: x(3)
        real(dp), intent(out) :: bvec(3), bmod, gradb(3)
        real(dp) :: r, c, s, b(3), db(3, 3), dbmod(3)

        r = hypot(x(1), x(2))
        c = x(1)/r
        s = x(2)/r
        ! db(k, i) = d B_i / d (R, phi, Z)_k
        call evaluate_batch_splines_3d_der(spl, [r, modulo(atan2(x(2), x(1)), &
                                                           period), x(3)], b, db)
        bmod = norm2(b)
        dbmod = matmul(db, b)/bmod
        bvec = [c*b(1) - s*b(2), s*b(1) + c*b(2), b(3)]
        gradb = [c*dbmod(1) - s*dbmod(2)/r, s*dbmod(1) + c*dbmod(2)/r, dbmod(3)]
    end subroutine fo_coils_field

    !> Cartesian position of u = (rho, theta, phi) with rho = sqrt(s).
    subroutine fo_coils_cart(u, x)
        real(dp), intent(in) :: u(3)
        real(dp), intent(out) :: x(3)

        call ref_coords%evaluate_cart([u(1)**2, u(2), u(3)], x)
    end subroutine fo_coils_cart

    !> u = (rho, theta, phi) of the Cartesian position x, seeded by u_guess. Outside
    !> the last closed flux surface status = COILS_OUTSIDE and rho = 1.
    subroutine fo_coils_locate(x, u_guess, u, status)
        real(dp), intent(in) :: x(3), u_guess(3)
        real(dp), intent(out) :: u(3)
        integer, intent(out) :: status
        real(dp) :: r, z, phi, w(2), u_vmec(3)
        logical :: converged
        integer :: ierr

        r = hypot(x(1), x(2))
        z = x(3)
        ! VMEC's phi is the geometric angle; stay on the sheet of the guess.
        phi = u_guess(3) + modulo(atan2(x(2), x(1)) - u_guess(3) + 0.5_dp*twopi, &
                                  twopi) - 0.5_dp*twopi

        status = COILS_INSIDE
        w = u_guess(1)*[cos(u_guess(2)), sin(u_guess(2))]
        call newton_section(r, z, phi, w, converged)
        if (.not. converged) then
            if (.not. inside_section(r, z, phi)) then
                status = COILS_OUTSIDE
                u = [1.0_dp, u_guess(2), phi]
                return
            end if
            ! A step across the axis can leave the basin of the warm start.
            call ref_coords%from_cyl([r, phi, z], u_vmec, ierr)
            if (ierr /= 0) then
                ! Position known in Cartesian space, only its label is not.
                u = [min(u_guess(1), 1.0_dp - epsilon(1.0_dp)), u_guess(2), phi]
                return
            end if
            w = sqrt(u_vmec(1))*[cos(u_vmec(2)), sin(u_vmec(2))]
        end if
        u = [min(norm2(w), 1.0_dp - epsilon(1.0_dp)), atan2(w(2), w(1)), phi]
    end subroutine fo_coils_locate

    !> Newton iteration for the point (r, z) of the section phi in the chart
    !> w = rho (cos theta, sin theta), which is regular on the axis.
    subroutine newton_section(r, z, phi, w, converged)
        real(dp), intent(in) :: r, z, phi
        real(dp), intent(inout) :: w(2)
        logical, intent(out) :: converged
        integer, parameter :: max_iterations = 20, max_halvings = 12
        real(dp), parameter :: rho_min = 1.0e-8_dp, tolerance = 1.0e-10_dp
        real(dp) :: rho, theta, c, s, basis(3, 3), dr(2), dz(2), jac(2, 2)
        real(dp) :: res(2), res_new(2), dw(2), w_new(2), det, step
        integer :: iteration, halving

        converged = .false.
        rho = norm2(w)
        if (rho >= 1.0_dp) w = w*(1.0_dp - 1.0e-9_dp)/rho
        call residual(w, res)
        do iteration = 1, max_iterations
            if (norm2(res) < tolerance*length_scale) then
                converged = .true.
                return
            end if
            rho = max(norm2(w), rho_min)
            theta = atan2(w(2), w(1))
            c = cos(theta)
            s = sin(theta)
            call ref_coords%covariant_basis([rho**2, theta, phi], basis)
            ! d/drho = 2 rho d/ds; column 1 of the basis is d/ds, column 2 d/dtheta.
            dr = [cos(phi)*basis(1, 1) + sin(phi)*basis(2, 1), &
                  cos(phi)*basis(1, 2) + sin(phi)*basis(2, 2)]
            dz = basis(3, 1:2)
            dr(1) = 2.0_dp*rho*dr(1)
            dz(1) = 2.0_dp*rho*dz(1)
            jac(1, :) = [c*dr(1) - s*dr(2)/rho, s*dr(1) + c*dr(2)/rho]
            jac(2, :) = [c*dz(1) - s*dz(2)/rho, s*dz(1) + c*dz(2)/rho]
            det = jac(1, 1)*jac(2, 2) - jac(1, 2)*jac(2, 1)
            if (abs(det) <= tiny(1.0_dp)) return
            dw = -[jac(2, 2)*res(1) - jac(1, 2)*res(2), &
                   jac(1, 1)*res(2) - jac(2, 1)*res(1)]/det
            step = 1.0_dp
            do halving = 1, max_halvings
                w_new = w + step*dw
                if (norm2(w_new) < 1.0_dp) then
                    call residual(w_new, res_new)
                    if (norm2(res_new) < norm2(res)) exit
                end if
                step = 0.5_dp*step
            end do
            if (halving > max_halvings) return
            w = w_new
            res = res_new
        end do

    contains

        subroutine residual(p, f)
            real(dp), intent(in) :: p(2)
            real(dp), intent(out) :: f(2)
            real(dp) :: xcyl(3)

            call ref_coords%evaluate_cyl([dot_product(p, p), atan2(p(2), p(1)), phi], &
                                         xcyl)
            f = [xcyl(1) - r, xcyl(3) - z]
        end subroutine residual
    end subroutine newton_section

    !> Whether (r, z) lies inside the last closed flux surface at phi (crossing
    !> number of the polygon through n points of the section).
    logical function inside_section(r, z, phi) result(inside)
        real(dp), intent(in) :: r, z, phi
        integer, parameter :: n = 512
        real(dp) :: x(3), a(2), b(2)
        integer :: i

        inside = .false.
        call ref_coords%evaluate_cyl([1.0_dp, 0.0_dp, phi], x)
        a = [x(1), x(3)]
        do i = 1, n
            call ref_coords%evaluate_cyl([1.0_dp, twopi*modulo(i, n)/n, phi], x)
            b = [x(1), x(3)]
            if ((a(2) > z) .neqv. (b(2) > z)) then
                if (r < a(1) + (b(1) - a(1))*(z - a(2))/(b(2) - a(2))) &
                    inside = .not. inside
            end if
            a = b
        end do
    end function inside_section

    pure function cyl_to_cart(xcyl) result(x)
        real(dp), intent(in) :: xcyl(3)
        real(dp) :: x(3)

        x = [xcyl(1)*cos(xcyl(2)), xcyl(1)*sin(xcyl(2)), xcyl(3)]
    end function cyl_to_cart

    pure function cart_to_cyl_vector(v, phi) result(vcyl)
        real(dp), intent(in) :: v(3), phi
        real(dp) :: vcyl(3)

        vcyl = [cos(phi)*v(1) + sin(phi)*v(2), -sin(phi)*v(1) + cos(phi)*v(2), v(3)]
    end function cart_to_cyl_vector

end module orbit_fo_coils
