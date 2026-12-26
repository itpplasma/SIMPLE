module exchange_get_cancoord_mod
    use, intrinsic :: iso_fortran_env, only: dp => real64

    implicit none
    private

    logical, public :: onlytheta
    real(dp), public :: vartheta_c, varphi_c, sqg, aiota, Bcovar_vartheta, &
                        Bcovar_varphi, A_theta, A_phi, theta, Bctrvr_vartheta, &
                        Bctrvr_varphi

!$omp threadprivate(vartheta_c, varphi_c, sqg, aiota)
!$omp threadprivate(Bcovar_vartheta, Bcovar_varphi, A_theta, A_phi)
!$omp threadprivate(theta, Bctrvr_vartheta, Bctrvr_varphi)

end module exchange_get_cancoord_mod

module get_can_sub
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use spl_three_to_five_sub
    use periodic_grid, only: periodic_lines_t, table_intervals
    use field, only: vmec_field_t, create_vmec_field
    use interpolate, only: BatchSplineData1D, BatchSplineData3D, &
                           construct_batch_splines_1d, construct_batch_splines_3d, &
                           evaluate_batch_splines_1d_der2, &
                           evaluate_batch_splines_3d_der, &
                           evaluate_batch_splines_3d_der2, &
                           evaluate_batch_splines_3d_der2_rmix, &
                           destroy_batch_splines_1d, destroy_batch_splines_3d

    implicit none
    private

    public :: get_canonical_coordinates
    public :: splint_can_coord
    public :: can_to_vmec, vmec_to_can, vmec_to_cyl, vmec_theta
    public :: get_canflux_batch_splines

    ! Constants
    real(dp), parameter :: TWOPI = 2.0_dp*3.14159265358979_dp

    ! Batch spline for A_phi (vector potential)
    type(BatchSplineData1D), save, target :: aphi_batch_spline
    logical, save :: aphi_batch_spline_ready = .false.

    ! Batch spline for G_c (generating function)
    type(BatchSplineData3D), save :: G_batch_spline
    logical, save :: G_batch_spline_ready = .false.

    ! One batch spline for sqg_c, B_vartheta_c and B_varphi_c (quantities 1..3),
    ! so a field evaluation locates one cell and reads one coefficient block.
    type(BatchSplineData3D), save, target :: sqg_B_batch_spline
    logical, save :: sqg_B_batch_spline_ready = .false.

    !> |B| along one straight-field-line angle on several surfaces, for the choice of
    !> the grid. The step G along the field to the flux angles is too smooth to matter.
    type, extends(periodic_lines_t) :: flux_lines_t
        type(vmec_field_t) :: source
        logical :: poloidal = .true.
    contains
        procedure :: sample => sample_flux_lines
    end type flux_lines_t

    !> Surfaces and values of the other angle of flux_lines_t.
    integer, parameter :: LINE_SURFACES = 8, LINE_ANGLES = 8

contains

    subroutine get_canonical_coordinates
        use canonical_coordinates_mod, only: ns_c, n_theta_c, n_phi_c, &
                                             hs_c, h_theta_c, h_phi_c, &
                                             ns_s_c, ns_tp_c, &
                                             G_c, sqg_c, &
                                             B_vartheta_c, B_varphi_c
        use vector_potentail_mod, only: ns, hs, torflux
        use exchange_get_cancoord_mod, only: vartheta_c, varphi_c, sqg, aiota, &
                                             Bcovar_vartheta, Bcovar_varphi, &
                                             theta, onlytheta
        use new_vmec_stuff_mod, only: n_theta, n_phi, h_theta, h_phi, ns_s, ns_tp
        use odeint_allroutines_sub, only: odeint_allroutines

        implicit none

        real(dp), parameter :: relerr = 1.0e-10_dp
        !> The errors of the angle G, which is 0 on the axis, and of its derivatives are
        !> relative to these values. The derivatives only enter the field components.
        real(dp), parameter :: SCALES(3) = [1.0_dp, 100.0_dp, 100.0_dp]
        integer :: i_theta, i_phi
        !> G and its derivatives over vartheta_c and varphi_c.
        real(dp) :: y(3), dy(1)
        real(dp), allocatable :: gradient(:, :, :, :)

        type(vmec_field_t) :: source
        type(flux_lines_t) :: lines
        real(dp) :: r, r1, r2, dG_c_dt, dG_c_dp, Acov(3), hcov(3), Bmod
        integer :: is
        integer :: i_ctr

        call create_vmec_field(source)
        lines%source = source
        ns_c = ns
        n_theta_c = 1 + table_intervals(lines, LINE_SURFACES*LINE_ANGLES, n_theta - 1, ns_tp)
        lines%poloidal = .false.
        n_phi_c = 1 + table_intervals(lines, LINE_SURFACES*LINE_ANGLES, n_phi - 1, ns_tp)
        h_theta_c = h_theta*real(n_theta - 1, dp)/real(n_theta_c - 1, dp)
        h_phi_c = h_phi*real(n_phi - 1, dp)/real(n_phi_c - 1, dp)
        if (n_theta_c > n_theta .or. n_phi_c > n_phi) &
            print '(a,i0,a,i0)', ' Finer grid of the flux angles: ', n_theta_c - 1, ' x ', &
            n_phi_c - 1
        hs_c = hs

        allocate (G_c(ns_c, n_theta_c, n_phi_c), gradient(2, ns_c, n_theta_c, n_phi_c))
        allocate (sqg_c(ns_c, n_theta_c, n_phi_c))
        allocate (B_vartheta_c(ns_c, n_theta_c, n_phi_c))
        allocate (B_varphi_c(ns_c, n_theta_c, n_phi_c))

        onlytheta = .false.

        i_ctr = 0
!$omp parallel private(y, dy, i_theta, i_phi, is, r1, r2, r, dG_c_dt, dG_c_dp, Acov, hcov, Bmod)
!$omp do
        do i_theta = 1, n_theta_c - 1
#ifdef SIMPLE_ENABLE_DEBUG_OUTPUT
!$omp critical
            i_ctr = i_ctr + 1
            call print_progress('integrate ODE: ', i_ctr, n_theta_c)
!$omp end critical
#endif
            vartheta_c = h_theta_c*real(i_theta - 1, dp)
            do i_phi = 1, n_phi_c - 1
                varphi_c = h_phi_c*real(i_phi - 1, dp)

                y = 0.0_dp
                theta = vartheta_c
                G_c(1, i_theta, i_phi) = 0.0_dp

                do is = 2, ns_c
                    r1 = hs_c*real(is - 2, dp)
                    r2 = hs_c*real(is - 1, dp)

                    call odeint_allroutines(y, 3, r1, r2, relerr, rhs_generating, &
                                            scale_floor=SCALES)

                    G_c(is, i_theta, i_phi) = y(1)
                    gradient(:, is, i_theta, i_phi) = y(2:3)
                end do
            end do
        end do
!$omp end do

        i_ctr = 0
!$omp barrier
!$omp do
        do i_theta = 1, n_theta_c - 1
#ifdef SIMPLE_ENABLE_DEBUG_OUTPUT
!$omp critical
            i_ctr = i_ctr + 1
            call print_progress('compute components: ', i_ctr, n_theta_c)
!$omp end critical
#endif
            vartheta_c = h_theta_c*real(i_theta - 1, dp)
            do i_phi = 1, n_phi_c - 1
                varphi_c = h_phi_c*real(i_phi - 1, dp)

                do is = 2, ns_c
                    r = hs_c*real(is - 1, dp)
                    y(1) = G_c(is, i_theta, i_phi)

                    call rhs_cancoord(r, y(1:1), dy)

                    dG_c_dt = gradient(1, is, i_theta, i_phi)
                    dG_c_dp = gradient(2, is, i_theta, i_phi)
                    sqg_c(is, i_theta, i_phi) = sqg*(1.0_dp + aiota*dG_c_dt + dG_c_dp)
                    B_vartheta_c(is, i_theta, i_phi) = Bcovar_vartheta + &
                                                       (aiota*Bcovar_vartheta + &
                                                        Bcovar_varphi)*dG_c_dt
                    B_varphi_c(is, i_theta, i_phi) = Bcovar_varphi + &
                                                     (aiota*Bcovar_vartheta + &
                                                      Bcovar_varphi)*dG_c_dp
                end do
                ! On the axis e_vartheta = 0, so that B**2 = B^varphi B_varphi.
                call source%evaluate_rho([0.0_dp, 0.0_dp, varphi_c], Acov, hcov, Bmod)
                B_vartheta_c(1, i_theta, i_phi) = 0.0_dp
                B_varphi_c(1, i_theta, i_phi) = Bmod*hcov(3)
                sqg_c(1, i_theta, i_phi) = torflux*hcov(3)/Bmod
            end do
        end do
!$omp end do

!$omp end parallel

        call close_period(G_c)
        call close_period(sqg_c)
        call close_period(B_vartheta_c)
        call close_period(B_varphi_c)

        ns_s_c = ns_s
        ns_tp_c = ns_tp

        onlytheta = .true.

        ! Build batch splines from computed grids
        call build_canflux_aphi_batch_spline
        call build_canflux_G_batch_spline
        call build_canflux_sqg_Bt_Bp_batch_spline

        deallocate (sqg_c, B_vartheta_c, B_varphi_c, G_c)

    end subroutine get_canonical_coordinates

    subroutine sample_flux_lines(self, values)
        use new_vmec_stuff_mod, only: nper
        class(flux_lines_t), intent(inout) :: self
        real(dp), intent(out) :: values(:, :)
        real(dp) :: s, vartheta, varphi, other, along, Acov(3), hcov(3)
        integer :: i, j, k

        !$omp parallel do collapse(2) &
        !$omp& private(s, vartheta, varphi, other, along, Acov, hcov, i)
        do k = 1, LINE_SURFACES
            do j = 1, LINE_ANGLES
                s = (k - 0.5_dp)/LINE_SURFACES
                other = TWOPI*(j - 1)/LINE_ANGLES
                do i = 1, size(values, 1)
                    along = TWOPI*(i - 1)/size(values, 1)
                    vartheta = merge(along, other, self%poloidal)
                    varphi = merge(other, along, self%poloidal)/nper
                    call self%source%evaluate_rho( &
                        [sqrt(s), vmec_theta(s, vartheta, varphi, start=vartheta), varphi], &
                        Acov, hcov, values(i, j + (k - 1)*LINE_ANGLES))
                end do
            end do
        end do
        !$omp end parallel do
    end subroutine sample_flux_lines

    !> Copies the first points in both angles to the last. Computed on their own they differ
    !> by rounding, and the periodic spline would have a jump there.
    pure subroutine close_period(values)
        real(dp), intent(inout) :: values(:, :, :)

        values(:, size(values, 2), :) = values(:, 1, :)
        values(:, :, size(values, 3)) = values(:, :, 1)
    end subroutine close_period

    subroutine build_canflux_aphi_batch_spline
        use vector_potentail_mod, only: ns, hs, sA_phi
        use new_vmec_stuff_mod, only: ns_A

        integer :: order

        if (aphi_batch_spline_ready) then
            call destroy_batch_splines_1d(aphi_batch_spline)
            aphi_batch_spline_ready = .false.
        end if

        order = ns_A
        if (order < 3 .or. order > 5) then
            error stop "build_canflux_aphi_batch_spline: spline order must be 3..5"
        end if

        aphi_batch_spline%order = order
        aphi_batch_spline%num_points = ns
        aphi_batch_spline%periodic = .false.
        aphi_batch_spline%x_min = 0.0_dp
        aphi_batch_spline%h_step = hs
        aphi_batch_spline%num_quantities = 1

        allocate (aphi_batch_spline%coeff(1, 0:order, ns))
        aphi_batch_spline%coeff(1, 0:order, :) = sA_phi(1:order + 1, :)

        aphi_batch_spline_ready = .true.
    end subroutine build_canflux_aphi_batch_spline

    subroutine build_canflux_G_batch_spline
        use canonical_coordinates_mod, only: ns_c, n_theta_c, n_phi_c, &
                                             hs_c, h_theta_c, h_phi_c, &
                                             ns_s_c, ns_tp_c, G_c

        integer :: order(3)
        real(dp) :: x_min(3), x_max(3)
        logical :: periodic(3)
        real(dp), allocatable :: y_batch(:, :, :, :)

        if (G_batch_spline_ready) then
            call destroy_batch_splines_3d(G_batch_spline)
            G_batch_spline_ready = .false.
        end if

        order = [ns_s_c, ns_tp_c, ns_tp_c]
        if (minval(order) < 3 .or. maxval(order) > 5) then
            error stop "build_canflux_G_batch_spline: spline order must be 3..5"
        end if

        x_min = [0.0_dp, 0.0_dp, 0.0_dp]
        x_max(1) = hs_c*real(ns_c - 1, dp)
        x_max(2) = h_theta_c*real(n_theta_c - 1, dp)
        x_max(3) = h_phi_c*real(n_phi_c - 1, dp)

        periodic = [.false., .true., .true.]

        allocate (y_batch(ns_c, n_theta_c, n_phi_c, 1))
        y_batch(:, :, :, 1) = G_c

        call construct_batch_splines_3d(x_min, x_max, y_batch, order, periodic, &
                                        G_batch_spline)
        G_batch_spline_ready = .true.
        deallocate (y_batch)
    end subroutine build_canflux_G_batch_spline

    subroutine build_canflux_sqg_Bt_Bp_batch_spline
        use canonical_coordinates_mod, only: ns_c, n_theta_c, n_phi_c, &
                                             hs_c, h_theta_c, h_phi_c, &
                                             ns_s_c, ns_tp_c, &
                                             sqg_c, B_vartheta_c, B_varphi_c

        integer :: order(3)
        real(dp) :: x_min(3), x_max(3)
        logical :: periodic(3)
        real(dp), allocatable :: y_batch(:, :, :, :)

        if (sqg_B_batch_spline_ready) then
            call destroy_batch_splines_3d(sqg_B_batch_spline)
            sqg_B_batch_spline_ready = .false.
        end if

        order = [ns_s_c, ns_tp_c, ns_tp_c]
        if (minval(order) < 3 .or. maxval(order) > 5) then
            error stop "build_canflux_sqg_Bt_Bp_batch_spline: spline order must be 3..5"
        end if

        x_min = [0.0_dp, 0.0_dp, 0.0_dp]
        x_max(1) = hs_c*real(ns_c - 1, dp)
        x_max(2) = h_theta_c*real(n_theta_c - 1, dp)
        x_max(3) = h_phi_c*real(n_phi_c - 1, dp)

        periodic = [.false., .true., .true.]

        allocate (y_batch(ns_c, n_theta_c, n_phi_c, 3))
        y_batch(:, :, :, 1) = sqg_c
        y_batch(:, :, :, 2) = B_vartheta_c
        y_batch(:, :, :, 3) = B_varphi_c
        call construct_batch_splines_3d(x_min, x_max, y_batch, order, periodic, &
                                        sqg_B_batch_spline)
        sqg_B_batch_spline_ready = .true.
        deallocate (y_batch)
    end subroutine build_canflux_sqg_Bt_Bp_batch_spline

    !> A_phi(s) and sqrt(g), B_vartheta, B_varphi (rho, vartheta_c, varphi_c) for
    !> the CUDA tracer.
    subroutine get_canflux_batch_splines(aphi, sqg_B, ready)
        type(BatchSplineData1D), pointer, intent(out) :: aphi
        type(BatchSplineData3D), pointer, intent(out) :: sqg_B
        logical, intent(out) :: ready

        aphi => aphi_batch_spline
        sqg_B => sqg_B_batch_spline
        ready = aphi_batch_spline_ready .and. sqg_B_batch_spline_ready
    end subroutine get_canflux_batch_splines

    subroutine rhs_cancoord(r, y, dy)
        use exchange_get_cancoord_mod, only: vartheta_c, varphi_c, sqg, aiota, &
                                             Bcovar_vartheta, Bcovar_varphi, &
                                             theta, onlytheta
        use spline_vmec_sub
        use vmec_field_eval

        implicit none

        real(dp), intent(in) :: r
        real(dp), intent(in) :: y(:)
        real(dp), intent(out) :: dy(:)

        real(dp) :: s, varphi, A_theta, A_phi, dA_theta_ds, dA_phi_ds, &
                    alam, dl_ds, dl_dt, dl_dp, Bctrvr_vartheta, Bctrvr_varphi, Bcovar_r
        type(vmec_field_t) :: source
        real(dp) :: Acov(3), hcov(3), Bmod

        real(dp) :: vartheta, daiota_ds

        s = r**2

        call vmec_iota_interpolate(s, aiota, daiota_ds)

        vartheta = vartheta_c + aiota*y(1)
        varphi = varphi_c + y(1)

        theta = vmec_theta(s, vartheta, varphi, start=vartheta)

        if (onlytheta) return

        if (r > 0.0_dp) then
            call vmec_field_evaluate(s, theta, varphi, A_theta, A_phi, &
                                     dA_theta_ds, dA_phi_ds, aiota, &
                                     sqg, alam, dl_ds, dl_dt, dl_dp, Bctrvr_vartheta, &
                                     Bctrvr_varphi, &
                                     Bcovar_r, Bcovar_vartheta, Bcovar_varphi)
            dy(1) = -2.0_dp*r*(Bcovar_r + daiota_ds*Bcovar_vartheta*y(1))/ &
                    (aiota*Bcovar_vartheta + Bcovar_varphi)
        else
            call source%evaluate_rho([r, theta, varphi], Acov, hcov, Bmod)
            dy(1) = -hcov(1)/hcov(3)
        end if

    end subroutine rhs_cancoord

    !> Derivatives over r of G and of dG/dvartheta_c and dG/dvarphi_c at fixed vartheta_c and
    !> varphi_c. Where 1 + dlambda/dtheta is small, dG/dvartheta_c and B_vartheta have
    !> peaks narrower than the grid that cancel in B_vartheta_c. A difference of G between the
    !> grid points would leave them in.
    subroutine rhs_generating(r, y, dy)
        use exchange_get_cancoord_mod, only: vartheta_c, varphi_c, theta
        use vmec_field_eval, only: vmec_iota_interpolate

        real(dp), intent(in) :: r
        real(dp), intent(in) :: y(:)
        real(dp), intent(out) :: dy(:)

        !> The differences have an error of STEP/2 times the second derivative, a relative
        !> error of 2e-5 for poloidal mode 20.
        real(dp), parameter :: STEP = 1.0e-7_dp
        real(dp) :: iota, diota_ds, varphi, rate(3), over_theta(3), over_phi(3)
        real(dp) :: drate_dt, drate_dp

        call vmec_iota_interpolate(r**2, iota, diota_ds)
        varphi = varphi_c + y(1)
        theta = vmec_theta(r**2, vartheta_c + iota*y(1), varphi, start=theta)

        rate = radial_rates(r, theta, varphi)
        over_theta = (radial_rates(r, theta + STEP, varphi) - rate)/STEP
        over_phi = (radial_rates(r, theta, varphi + STEP) - rate)/STEP
        ! From fixed theta to fixed vartheta = theta + lambda.
        over_theta(1:2) = over_theta(1:2)/(1.0_dp + over_theta(3))
        over_phi(1:2) = over_phi(1:2) - over_phi(3)*over_theta(1:2)

        dy(1) = rate(1) + rate(2)*y(1)
        drate_dt = over_theta(1) + over_theta(2)*y(1)
        drate_dp = over_phi(1) + over_phi(2)*y(1)
        dy(2) = drate_dt*(1.0_dp + iota*y(2)) + drate_dp*y(2) + rate(2)*y(2)
        dy(3) = drate_dt*iota*y(3) + drate_dp*(1.0_dp + y(3)) + rate(2)*y(3)
    end subroutine rhs_generating

    !> a, b and lambda with dG/dr = a + b G at fixed VMEC angles.
    function radial_rates(r, theta, varphi) result(rate)
        use vmec_field_eval, only: vmec_field_evaluate, vmec_iota_interpolate, &
                                   vmec_lambda_interpolate

        real(dp), intent(in) :: r, theta, varphi
        real(dp) :: rate(3)
        real(dp) :: A_theta, A_phi, dA_theta_ds, dA_phi_ds, iota, diota_ds, sqg, &
                    dl_ds, dl_dt, dl_dp, Bctr_t, Bctr_p, B_r, B_t, B_p
        type(vmec_field_t) :: source
        real(dp) :: Acov(3), hcov(3), Bmod

        if (r > 0.0_dp) then
            call vmec_field_evaluate(r**2, theta, varphi, A_theta, A_phi, dA_theta_ds, &
                                     dA_phi_ds, iota, sqg, rate(3), dl_ds, dl_dt, &
                                     dl_dp, Bctr_t, Bctr_p, B_r, B_t, B_p)
            call vmec_iota_interpolate(r**2, iota, diota_ds)
            rate(1:2) = -2.0_dp*r*[B_r, diota_ds*B_t]/(iota*B_t + B_p)
        else
            call source%evaluate_rho([r, theta, varphi], Acov, hcov, Bmod)
            call vmec_lambda_interpolate(0.0_dp, theta, varphi, rate(3), dl_dt)
            rate(1:2) = [-hcov(1)/hcov(3), 0.0_dp]
        end if
    end function radial_rates

    !> Root theta of theta + lambda(s, theta, varphi) = vartheta. The left side increases with
    !> theta, but where lambda is steep the plain Newton iteration can cycle. Halving a step
    !> until it reduces the residual by at least half its length makes it converge.
    function vmec_theta(s, vartheta, varphi, start) result(theta)
        use vmec_field_eval, only: vmec_lambda_interpolate

        real(dp), intent(in) :: s, vartheta, varphi, start
        real(dp) :: theta

        real(dp), parameter :: EPSERR = 1.0e-14_dp
        !> A limit, since the angles of a lost marker are NaN.
        integer, parameter :: HALVINGS = 60
        integer :: iter, halving
        real(dp) :: alam, dl_dt, residual, step, trial, before, part

        theta = start
        call vmec_lambda_interpolate(s, theta, varphi, alam, dl_dt)
        residual = vartheta - theta - alam
        do iter = 1, 100
            step = residual/(1.0_dp + dl_dt)
            before = residual
            part = 1.0_dp
            do halving = 1, HALVINGS
                trial = theta + step
                call vmec_lambda_interpolate(s, trial, varphi, alam, dl_dt)
                residual = vartheta - trial - alam
                if (abs(residual) <= (1.0_dp - 0.5_dp*part)*abs(before) .or. &
                    abs(step) < EPSERR) exit
                step = 0.5_dp*step
                part = 0.5_dp*part
            end do
            theta = trial
            if (abs(step) < EPSERR .or. halving > HALVINGS) exit
        end do
    end function vmec_theta

    subroutine print_progress(message, progress, total)
        character(*), intent(in) :: message
        integer, intent(in) :: progress, total

#ifndef SIMPLE_ENABLE_DEBUG_OUTPUT
        return
#endif

        write (*, '(A, I4, A, I4)', advance='no') message, progress, ' of ', total

        if (progress < total) then
            write (*, '(A)', advance="no") char(13)
        else
            write (*, *)
        end if
    end subroutine print_progress

    subroutine splint_can_coord(fullset, mode_secders, r, vartheta_c, varphi_c, &
                                A_theta, A_phi, dA_theta_dr, dA_phi_dr, &
                                d2A_phi_dr2, d3A_phi_dr3, &
                                sqg_c, dsqg_c_dr, dsqg_c_dt, dsqg_c_dp, &
                                B_vartheta_c, dB_vartheta_c_dr, &
                                dB_vartheta_c_dt, dB_vartheta_c_dp, &
                                B_varphi_c, dB_varphi_c_dr, &
                                dB_varphi_c_dt, dB_varphi_c_dp, &
                                d2sqg_rr, d2sqg_rt, d2sqg_rp, &
                                d2sqg_tt, d2sqg_tp, d2sqg_pp, &
                                d2bth_rr, d2bth_rt, d2bth_rp, &
                                d2bth_tt, d2bth_tp, d2bth_pp, &
                                d2bph_rr, d2bph_rt, d2bph_rp, &
                                d2bph_tt, d2bph_tp, d2bph_pp, G_c)

        use vector_potentail_mod, only: torflux
        use new_vmec_stuff_mod, only: nper
        use chamb_mod, only: rnegflag
        use diag_mod, only: dodiag, icounter

        implicit none

        logical, intent(in) :: fullset
        integer, intent(in) :: mode_secders
        real(dp), intent(in) :: r
        real(dp), intent(in) :: vartheta_c, varphi_c

        real(dp), intent(out) :: A_phi, A_theta, dA_phi_dr, dA_theta_dr
        real(dp), intent(out) :: d2A_phi_dr2, d3A_phi_dr3
        real(dp), intent(out) :: sqg_c, dsqg_c_dr, dsqg_c_dt, dsqg_c_dp
        real(dp), intent(out) :: B_vartheta_c, dB_vartheta_c_dr
        real(dp), intent(out) :: dB_vartheta_c_dt, dB_vartheta_c_dp
        real(dp), intent(out) :: B_varphi_c, dB_varphi_c_dr
        real(dp), intent(out) :: dB_varphi_c_dt, dB_varphi_c_dp
        real(dp), intent(out) :: d2sqg_rr, d2sqg_rt, d2sqg_rp
        real(dp), intent(out) :: d2sqg_tt, d2sqg_tp, d2sqg_pp
        real(dp), intent(out) :: d2bth_rr, d2bth_rt, d2bth_rp
        real(dp), intent(out) :: d2bth_tt, d2bth_tp, d2bth_pp
        real(dp), intent(out) :: d2bph_rr, d2bph_rt, d2bph_rp
        real(dp), intent(out) :: d2bph_tt, d2bph_tp, d2bph_pp
        real(dp), intent(out) :: G_c

        real(dp) :: r_eval
        real(dp) :: rho_tor, drhods, drhods2, d2rhods2m
        real(dp) :: x_eval(3)
        real(dp) :: yq(3), dyq(3, 3), d2yq(6, 3)
        real(dp) :: d2yq_rmix(3, 3)
        real(dp) :: y_G(1), dy_G(3, 1)
        real(dp) :: y1d(1), dy1d(1), d2y1d(1)
        real(dp) :: theta_wrapped, phi_wrapped

        if (dodiag) then
!$omp atomic
            icounter = icounter + 1
        end if
        r_eval = r
        if (r_eval <= 0.0_dp) then
            rnegflag = .true.
            r_eval = abs(r_eval)
        end if

        A_theta = torflux*r_eval
        dA_theta_dr = torflux

        ! Interpolate A_phi using batch spline (1D)
        if (.not. aphi_batch_spline_ready) then
            error stop "splint_can_coord: Aphi batch spline not initialized"
        end if

        call evaluate_batch_splines_1d_der2(aphi_batch_spline, r_eval, &
                                            y1d, dy1d, d2y1d)
        d3A_phi_dr3 = 0.0_dp
        A_phi = y1d(1)
        dA_phi_dr = dy1d(1)
        d2A_phi_dr2 = d2y1d(1)

        ! Prepare coordinates for 3D interpolation
        rho_tor = sqrt(r_eval)
        theta_wrapped = modulo(vartheta_c, TWOPI)
        phi_wrapped = modulo(varphi_c, TWOPI/real(nper, dp))

        x_eval(1) = rho_tor
        x_eval(2) = theta_wrapped
        x_eval(3) = phi_wrapped

        ! Chain rule coefficients for rho -> s conversion
        ! rho = sqrt(s), drho/ds = 0.5/rho, d2rho/ds2 = -0.25/rho^3
        drhods = 0.5_dp/rho_tor
        drhods2 = drhods**2
        d2rhods2m = drhods2/rho_tor  ! -d2rho/ds2 (negated for chain rule)

        ! Interpolate G if needed
        if (fullset) then
            if (.not. G_batch_spline_ready) then
                error stop "splint_can_coord: G batch spline not initialized"
            end if
            call evaluate_batch_splines_3d_der(G_batch_spline, x_eval, y_G, dy_G)
            G_c = y_G(1)
        else
            G_c = 0.0_dp
        end if

        if (.not. sqg_B_batch_spline_ready) then
            error stop "splint_can_coord: sqg/Bt/Bp batch spline not initialized"
        end if

        ! Quantities 1..3 are sqg, B_vartheta and B_varphi. The spline variable
        ! is rho = sqrt(s); the chain rule maps derivatives to s.
        d2yq = 0.0_dp
        select case (mode_secders)
        case (2)
            call evaluate_batch_splines_3d_der2(sqg_B_batch_spline, x_eval, yq, &
                                                dyq, d2yq)
        case (1, 3)
            call evaluate_batch_splines_3d_der2_rmix(sqg_B_batch_spline, x_eval, &
                                                     yq, dyq, d2yq_rmix)
            if (mode_secders == 3) then
                d2yq(1:3, :) = d2yq_rmix
            else
                d2yq(1, :) = d2yq_rmix(1, :)
            end if
        case default
            call evaluate_batch_splines_3d_der(sqg_B_batch_spline, x_eval, yq, dyq)
        end select

        if (mode_secders >= 1 .and. mode_secders <= 3) then
            d2yq(1, :) = d2yq(1, :)*drhods2 - dyq(1, :)*d2rhods2m
            d2yq(2:3, :) = d2yq(2:3, :)*drhods
        end if
        dyq(1, :) = dyq(1, :)*drhods

        sqg_c = yq(1)
        dsqg_c_dr = dyq(1, 1)
        dsqg_c_dt = dyq(2, 1)
        dsqg_c_dp = dyq(3, 1)
        d2sqg_rr = d2yq(1, 1)
        d2sqg_rt = d2yq(2, 1)
        d2sqg_rp = d2yq(3, 1)
        d2sqg_tt = d2yq(4, 1)
        d2sqg_tp = d2yq(5, 1)
        d2sqg_pp = d2yq(6, 1)

        B_vartheta_c = yq(2)
        dB_vartheta_c_dr = dyq(1, 2)
        dB_vartheta_c_dt = dyq(2, 2)
        dB_vartheta_c_dp = dyq(3, 2)
        d2bth_rr = d2yq(1, 2)
        d2bth_rt = d2yq(2, 2)
        d2bth_rp = d2yq(3, 2)
        d2bth_tt = d2yq(4, 2)
        d2bth_tp = d2yq(5, 2)
        d2bth_pp = d2yq(6, 2)

        B_varphi_c = yq(3)
        dB_varphi_c_dr = dyq(1, 3)
        dB_varphi_c_dt = dyq(2, 3)
        dB_varphi_c_dp = dyq(3, 3)
        d2bph_rr = d2yq(1, 3)
        d2bph_rt = d2yq(2, 3)
        d2bph_rp = d2yq(3, 3)
        d2bph_tt = d2yq(4, 3)
        d2bph_tp = d2yq(5, 3)
        d2bph_pp = d2yq(6, 3)

    end subroutine splint_can_coord

    subroutine can_to_vmec(r, vartheta_c_in, varphi_c_in, theta_vmec, varphi_vmec)
        use exchange_get_cancoord_mod, only: vartheta_c, varphi_c, theta

        implicit none

        real(dp), intent(in) :: r, vartheta_c_in, varphi_c_in
        real(dp), intent(out) :: theta_vmec, varphi_vmec

        logical :: fullset
        integer :: mode_secders
        real(dp) :: r_local
        real(dp) :: A_phi, A_theta, dA_phi_dr, dA_theta_dr, d2A_phi_dr2, d3A_phi_dr3
        real(dp) :: sqg_c, dsqg_c_dr, dsqg_c_dt, dsqg_c_dp
        real(dp) :: B_vartheta_c, dB_vartheta_c_dr, dB_vartheta_c_dt, dB_vartheta_c_dp
        real(dp) :: B_varphi_c, dB_varphi_c_dr, dB_varphi_c_dt, dB_varphi_c_dp
        real(dp) :: G_c
        real(dp) :: d2sqg_rr, d2sqg_rt, d2sqg_rp, d2sqg_tt, d2sqg_tp, d2sqg_pp
        real(dp) :: d2bth_rr, d2bth_rt, d2bth_rp, d2bth_tt, d2bth_tp, d2bth_pp
        real(dp) :: d2bph_rr, d2bph_rt, d2bph_rp, d2bph_tt, d2bph_tp, d2bph_pp
        real(dp), dimension(1) :: y, dy

        fullset = .true.
        mode_secders = 0
        r_local = r

        call splint_can_coord(fullset, mode_secders, r_local, vartheta_c_in, &
                              varphi_c_in, A_theta, A_phi, dA_theta_dr, dA_phi_dr, &
                              d2A_phi_dr2, d3A_phi_dr3, &
                              sqg_c, dsqg_c_dr, dsqg_c_dt, dsqg_c_dp, &
                              B_vartheta_c, dB_vartheta_c_dr, dB_vartheta_c_dt, &
                              dB_vartheta_c_dp, &
                              B_varphi_c, dB_varphi_c_dr, dB_varphi_c_dt, &
                              dB_varphi_c_dp, &
                              d2sqg_rr, d2sqg_rt, d2sqg_rp, d2sqg_tt, d2sqg_tp, &
                              d2sqg_pp, &
                              d2bth_rr, d2bth_rt, d2bth_rp, d2bth_tt, d2bth_tp, &
                              d2bth_pp, &
                              d2bph_rr, d2bph_rt, d2bph_rp, d2bph_tt, d2bph_tp, &
                              d2bph_pp, G_c)

        vartheta_c = vartheta_c_in
        varphi_c = varphi_c_in
        y(1) = G_c

        ! Transform from r (toroidal flux) to rho_tor for ODE integration
        call rhs_cancoord(sqrt(r_local), y, dy)

        theta_vmec = theta
        varphi_vmec = varphi_c_in + G_c

    end subroutine can_to_vmec

    subroutine vmec_to_can(r, theta, varphi, vartheta_c, varphi_c)
        ! Input : r,theta,varphi      - VMEC coordinates
        ! Output: vartheta_c,varphi_c - canonical coordinates

        use spline_vmec_sub
        use new_vmec_stuff_mod, only: nper
        use vector_potentail_mod, only: torflux
        use chamb_mod, only: rnegflag
        use vmec_field_eval

        implicit none

        real(dp), parameter :: epserr = 1.0e-14_dp
        integer, parameter :: niter = 100
        integer :: iter
        real(dp), intent(in) :: r, theta, varphi
        real(dp), intent(out) :: vartheta_c, varphi_c
        real(dp) :: delthe, delphi, alam, dl_dt, vartheta
        real(dp) :: rho_tor, x_eval(3), y_G(1), dy_G(3, 1)
        real(dp) :: G_c, dG_c_dt, dG_c_dp, aiota
        real(dp) :: ts, ps, dts_dtc, dts_dpc, dps_dtc, dps_dpc, det
        real(dp) :: y1d(1), dy1d(1), d2y1d(1), dA_phi_dr, dA_theta_dr
        real(dp) :: r_local

        r_local = r
        if (r_local <= 0.0_dp) then
            rnegflag = .true.
            r_local = abs(r_local)
        end if

        call vmec_lambda_interpolate(r_local, theta, varphi, alam, dl_dt)

        vartheta = theta + alam

        vartheta_c = vartheta
        varphi_c = varphi

        ! Get iota from A_phi interpolation
        dA_theta_dr = torflux
        call evaluate_batch_splines_1d_der2(aphi_batch_spline, r_local, y1d, &
                                            dy1d, d2y1d)
        dA_phi_dr = dy1d(1)
        aiota = -dA_phi_dr/dA_theta_dr

        do iter = 1, niter
            rho_tor = sqrt(r_local)
            x_eval(1) = rho_tor
            x_eval(2) = modulo(vartheta_c, TWOPI)
            x_eval(3) = modulo(varphi_c, TWOPI/real(nper, dp))

            call evaluate_batch_splines_3d_der(G_batch_spline, x_eval, y_G, dy_G)
            G_c = y_G(1)
            dG_c_dt = dy_G(2, 1)
            dG_c_dp = dy_G(3, 1)

            ts = vartheta_c + aiota*G_c - vartheta
            ps = varphi_c + G_c - varphi
            dts_dtc = 1.0_dp + aiota*dG_c_dt
            dts_dpc = aiota*dG_c_dp
            dps_dtc = dG_c_dt
            dps_dpc = 1.0_dp + dG_c_dp
            det = 1.0_dp + aiota*dG_c_dt + dG_c_dp

            delthe = (ps*dts_dpc - ts*dps_dpc)/det
            delphi = (ts*dps_dtc - ps*dts_dtc)/det

            vartheta_c = vartheta_c + delthe
            varphi_c = varphi_c + delphi
            if (abs(delthe) + abs(delphi) < epserr) exit
        end do

    end subroutine vmec_to_can

    subroutine vmec_to_cyl(s, theta, varphi, Rcyl, Zcyl)
        use spline_vmec_sub
        use vmec_field_eval

        real(dp), intent(in) :: s, theta, varphi
        real(dp), intent(out) :: Rcyl, Zcyl

        real(dp) :: A_phi, A_theta, dA_phi_ds, dA_theta_ds, aiota, &
                    R, Z, alam, dR_ds, dR_dt, dR_dp, dZ_ds, dZ_dt, dZ_dp, dl_ds, &
                    dl_dt, dl_dp

        call vmec_data_interpolate(s, theta, varphi, A_phi, A_theta, &
                                   dA_phi_ds, dA_theta_ds, aiota, &
                                   R, Z, alam, dR_ds, dR_dt, dR_dp, dZ_ds, &
                                   dZ_dt, dZ_dp, &
                                   dl_ds, dl_dt, dl_dp)

        Rcyl = R
        Zcyl = Z
    end subroutine vmec_to_cyl

end module get_can_sub
