module field_can_albert
    !> Albert canonical coordinates extending Meiss coordinates.
    !>
    !> This module builds on field_can_meiss to provide Albert-type canonical
    !> coordinates (psi, theta_c, phi_c) where psi is proportional to the
    !> poloidal magnetic flux A_theta, giving the simple form A = (0, psi, Aphi).
    !>
    !> The Albert coordinates differ from Meiss in the radial coordinate:
    !>   - Meiss: r = sqrt(s), fixed radial coordinate
    !>   - Albert: psi ~ A_theta, flux-based radial coordinate
    !>
    !> The transformation is built by:
    !>   1. Computing Meiss coordinates via field_can_meiss
    !>   2. Regridding onto a uniform psi grid via psi_transform
    !>
    !> Key subroutines:
    !>   - get_albert_coordinates: Build full transformation (calls Meiss first)
    !>   - evaluate_albert: Fast splined field evaluation in Albert coords
    !>   - integ_to_ref_albert: Convert integrator coords to reference (s,th,ph)
    !>
    !> The Albert form simplifies the symplectic integrator since dA_theta/dr = 0.

    use, intrinsic :: iso_fortran_env, only: dp => real64
    use interpolate, only: &
        BatchSplineData3D, construct_batch_splines_3d, &
        evaluate_batch_splines_3d, evaluate_batch_splines_3d_der, &
        evaluate_batch_splines_3d_der2
    use field_can_base, only: count_field_evaluation, field_can_t
    use field_can_meiss, only: xmin, xmax, n_r, n_th, n_phi, order, periodic, twopi, &
                               get_grid_point, &
                init_albert => init_meiss, init_transformation, spline_transformation, &
                               init_canonical_field_components
    use psi_transform, only: grid_r_to_psi

    implicit none

! For splining psi
    real(dp) :: psi_inner, psi_outer
    real(dp), dimension(:, :, :), allocatable :: psi_of_x
    real(dp), dimension(:), allocatable :: psi_grid
    logical :: dpsi_dr_positive
    ! Every point with psi on the inner side of this value lies inside s = 1.
    real(dp) :: psi_inside_bound

! For splining field components over canonical coordinates
    real(dp), dimension(:, :, :), allocatable :: r_of_xc, &
                                             Aph_of_xc, hth_of_xc, hph_of_xc, Bmod_of_xc

! Batch spline for r_of_xc transformation (1 component: r)
    type(BatchSplineData3D) :: spl_r_batch

! Batch spline for optimized field evaluation (4 components: Aphi, hth, hph, Bmod)
    type(BatchSplineData3D) :: spl_albert_batch

    real(dp) :: Ath_norm

contains

    subroutine evaluate_albert(f, r, th_c, ph_c, mode_secders)
        type(field_can_t), intent(inout) :: f
        real(dp), intent(in) :: r, th_c, ph_c
        integer, intent(in) :: mode_secders

        real(dp) :: x(3)

        call count_field_evaluation(mode_secders)

        x = [r, th_c, ph_c]

        f%Ath = Ath_norm*x(1)
        f%dAth = [Ath_norm, 0d0, 0d0]

        if (mode_secders > 0) then
            f%d2Ath = 0d0
            call evaluate_albert_batch_der2(f, x)
            return
        end if

        call evaluate_albert_batch_der(f, x)
    end subroutine evaluate_albert

    subroutine integ_to_ref_albert(xinteg, xref)
        use field_can_meiss, only: integ_to_ref_meiss

        real(dp), intent(in) :: xinteg(3)
        real(dp), intent(out) :: xref(3)
        real(dp) :: xmeiss(3), y_batch(1)

        call evaluate_batch_splines_3d(spl_r_batch, xinteg, y_batch)
        xmeiss(1) = y_batch(1)  ! r component
        xmeiss(2:3) = xinteg(2:3)
        call integ_to_ref_meiss(xmeiss, xref)
    end subroutine integ_to_ref_albert

    !> Meiss integration coordinates of Albert integration coordinates.
    subroutine albert_to_meiss(xinteg, xmeiss)
        real(dp), intent(in) :: xinteg(3)
        real(dp), intent(out) :: xmeiss(3)
        real(dp) :: y_batch(1)

        call evaluate_batch_splines_3d(spl_r_batch, xinteg, y_batch)
        xmeiss(1) = y_batch(1)
        xmeiss(2:3) = xinteg(2:3)
    end subroutine albert_to_meiss

    !> Reference radius of integ_to_ref_albert without the angular splines.
    function integ_to_ref_radius_albert(xinteg) result(r_ref)
        use field_can_meiss, only: integ_to_ref_radius_meiss

        real(dp), intent(in) :: xinteg(3)
        real(dp) :: r_ref
        real(dp) :: xmeiss(3), y_batch(1)

        call evaluate_batch_splines_3d(spl_r_batch, xinteg, y_batch)
        xmeiss(1) = y_batch(1)
        xmeiss(2:3) = xinteg(2:3)
        r_ref = integ_to_ref_radius_meiss(xmeiss)
    end function integ_to_ref_radius_albert

    subroutine ref_to_integ_albert(xref, xinteg)
        use field_can_meiss, only: ref_to_integ_meiss, spl_field_batch

        real(dp), intent(in) :: xref(3)
        real(dp), intent(out) :: xinteg(3)

        real(dp) :: Ath, xmeiss(3), y_batch_local(5)

        call ref_to_integ_meiss(xref, xmeiss)
        call evaluate_batch_splines_3d(spl_field_batch, xmeiss, y_batch_local)
        Ath = y_batch_local(1)  ! Extract Ath component
        xinteg(1) = Ath/Ath_norm
        xinteg(2:3) = xmeiss(2:3)
    end subroutine ref_to_integ_albert

    subroutine get_albert_coordinates
        call cleanup_albert
#ifdef SIMPLE_ENABLE_DEBUG_OUTPUT
        print *, 'field_can_meiss.init_transformation'
#endif
        call init_transformation

#ifdef SIMPLE_ENABLE_DEBUG_OUTPUT
        print *, 'field_can_meiss.spline_transformation'
#endif
        call spline_transformation

#ifdef SIMPLE_ENABLE_DEBUG_OUTPUT
        print *, 'field_can_meiss.init_canonical_field_components'
#endif
        call init_canonical_field_components

#ifdef SIMPLE_ENABLE_DEBUG_OUTPUT
        print *, 'field_can_albert.init_splines_with_psi'
#endif
        call init_splines_with_psi
    end subroutine get_albert_coordinates

    subroutine cleanup_albert
        use interpolate, only: destroy_batch_splines_3d

        call destroy_batch_splines_3d(spl_r_batch)
        call destroy_batch_splines_3d(spl_albert_batch)
        if (allocated(psi_of_x)) deallocate(psi_of_x)
        if (allocated(psi_grid)) deallocate(psi_grid)
        if (allocated(r_of_xc)) deallocate(r_of_xc)
        if (allocated(Aph_of_xc)) deallocate(Aph_of_xc)
        if (allocated(hth_of_xc)) deallocate(hth_of_xc)
        if (allocated(hph_of_xc)) deallocate(hph_of_xc)
        if (allocated(Bmod_of_xc)) deallocate(Bmod_of_xc)
    end subroutine cleanup_albert

    subroutine init_splines_with_psi
        use psi_transform, only: grid_r_to_psi
        use field_can_meiss, only: spl_field_batch
        real(dp), dimension(:, :, :, :), allocatable :: y_batch
   real(dp), dimension(:, :, :), allocatable :: Aphi_grid, hth_grid, hph_grid, Bmod_grid
        real(dp) :: x_grid(3), y_batch_temp(5)
        integer :: i_r, i_th, i_phi, dims(3), n_psi

        call init_psi_grid
        n_psi = size(psi_grid)

        allocate ( &
            r_of_xc(n_psi, n_th, n_phi), &
            Aph_of_xc(n_psi, n_th, n_phi), &
            hth_of_xc(n_psi, n_th, n_phi), &
            hph_of_xc(n_psi, n_th, n_phi), &
            Bmod_of_xc(n_psi, n_th, n_phi) &
            )

        ! For Albert coordinates, we need to reconstruct the field components from Meiss
        ! This requires grid evaluation - let's compute them explicitly
    allocate(Aphi_grid(n_r,n_th,n_phi), hth_grid(n_r,n_th,n_phi), hph_grid(n_r,n_th,n_phi), Bmod_grid(n_r,n_th,n_phi))

        ! Evaluate Meiss batch spline on grid to get field components
        do i_phi = 1, n_phi
            do i_th = 1, n_th
                do i_r = 1, n_r
                    x_grid = [xmin(1) + (i_r - 1)*(xmax(1) - xmin(1))/(n_r - 1), &
                              xmin(2) + (i_th - 1)*(xmax(2) - xmin(2))/(n_th - 1), &
                              xmin(3) + (i_phi - 1)*(xmax(3) - xmin(3))/(n_phi - 1)]
                   call evaluate_batch_splines_3d(spl_field_batch, x_grid, y_batch_temp)
                    Aphi_grid(i_r, i_th, i_phi) = y_batch_temp(2)  ! Aph component
                    hth_grid(i_r, i_th, i_phi) = y_batch_temp(3)   ! hth component
                    hph_grid(i_r, i_th, i_phi) = y_batch_temp(4)   ! hph component
                    Bmod_grid(i_r, i_th, i_phi) = y_batch_temp(5)  ! Bmod component
                end do
            end do
        end do

        ! Center Aphi around zero
        Aphi_grid = Aphi_grid - 0.5d0*sum(Aphi_grid)/real(n_r*n_th*n_phi, dp)

        call grid_r_to_psi(xmin(1), xmax(1), psi_inner, psi_outer, psi_of_x, &
                         Aphi_grid, hth_grid, hph_grid, Bmod_grid, r_of_xc, Aph_of_xc, &
                           hth_of_xc, hph_of_xc, Bmod_of_xc)

        ! Construct batch spline for r_of_xc (1 component: r)
        block
            real(dp), dimension(:, :, :, :), allocatable :: y_r_batch
            dims = shape(r_of_xc)
            allocate (y_r_batch(dims(1), dims(2), dims(3), 1))
            y_r_batch(:, :, :, 1) = r_of_xc
            call construct_batch_splines_3d([psi_inner, xmin(2), xmin(3)], &
                 [psi_outer, xmax(2), xmax(3)], y_r_batch, order, periodic, spl_r_batch)
        end block

        ! Construct batch spline for 4 Albert field components: [Aphi, hth, hph, Bmod]
        dims = shape(Aph_of_xc)
        allocate (y_batch(dims(1), dims(2), dims(3), 4))

        y_batch(:, :, :, 1) = Aph_of_xc
        y_batch(:, :, :, 2) = hth_of_xc
        y_batch(:, :, :, 3) = hph_of_xc
        y_batch(:, :, :, 4) = Bmod_of_xc

        call construct_batch_splines_3d([psi_inner, xmin(2), xmin(3)], &
              [psi_outer, xmax(2), xmax(3)], y_batch, order, periodic, spl_albert_batch)
    end subroutine init_splines_with_psi

    !> Splines of A_phi, h_theta, h_phi, |B| and the reference radius over the integration
    !> coordinates, for the CUDA tracer.
    subroutine albert_loss_splines(splines)
        type(BatchSplineData3D), intent(out) :: splines

        call construct_batch_splines_3d([psi_inner, xmin(2), xmin(3)], &
                                        [psi_outer, xmax(2), xmax(3)], &
                                        reshape([Aph_of_xc, hth_of_xc, hph_of_xc, &
                                                 Bmod_of_xc, r_of_xc], &
                                                [shape(r_of_xc), 5]), &
                                        order, periodic, splines)
    end subroutine albert_loss_splines

    subroutine init_psi_grid
        use field_can_meiss, only: spl_field_batch
        real(dp) :: x(3), y_batch_local(5), psi_axis, psi_edge_all, psi_edge_any
        integer :: i_r, i_th, i_phi, n_psi

        allocate (psi_of_x(n_r, n_th, n_phi))

        ! Evaluate Meiss batch spline to get Ath (component 1) on grid
        do i_phi = 1, n_phi
            do i_th = 1, n_th
                do i_r = 1, n_r
                    x = [xmin(1) + (i_r - 1)*(xmax(1) - xmin(1))/(n_r - 1), &
                         xmin(2) + (i_th - 1)*(xmax(2) - xmin(2))/(n_th - 1), &
                         xmin(3) + (i_phi - 1)*(xmax(3) - xmin(3))/(n_phi - 1)]
                    call evaluate_batch_splines_3d(spl_field_batch, x, y_batch_local)
                    psi_of_x(i_r, i_th, i_phi) = y_batch_local(1)  ! Ath component
                end do
            end do
        end do

        Ath_norm = sign(maxval(abs(psi_of_x)), psi_of_x(n_r, n_th/2, n_phi/2))
        psi_of_x = psi_of_x/Ath_norm

        ! A_theta varies over the outer Meiss surface. The psi grid must reach
        ! its extreme value there to contain the whole plasma, with the spacing
        ! of the range that every angle covers; psi_transform extrapolates
        ! beyond the outer surface, where markers are already lost.
        dpsi_dr_positive = psi_of_x(n_r, n_th/2, n_phi/2) > psi_of_x(1, n_th/2, n_phi/2)
        if (dpsi_dr_positive) then
            psi_axis = maxval(psi_of_x(1, :, :))
            psi_edge_all = minval(psi_of_x(n_r, :, :))
            psi_edge_any = maxval(psi_of_x(n_r, :, :))
        else
            psi_axis = minval(psi_of_x(1, :, :))
            psi_edge_all = maxval(psi_of_x(n_r, :, :))
            psi_edge_any = minval(psi_of_x(n_r, :, :))
        end if
        n_psi = ceiling((n_r - 1)*(psi_edge_any - psi_axis)/ &
                        (psi_edge_all - psi_axis) - 1.0e-8_dp) + 1
        n_psi = min(max(n_psi, n_r), 4*n_r)
        if (dpsi_dr_positive) then
            psi_inner = psi_axis
            psi_outer = psi_edge_any
        else
            psi_inner = psi_edge_any
            psi_outer = psi_axis
        end if

        call set_psi_inside_bound

        allocate (psi_grid(n_psi))
        do i_r = 1, n_psi
            psi_grid(i_r) = psi_inner + (psi_outer - psi_inner)*(i_r - 1)/(n_psi - 1)
        end do
    end subroutine init_psi_grid

    subroutine set_psi_inside_bound
        ! psi is monotonic along each radial grid line, so the extreme psi of the
        ! outermost grid surface that lies entirely within s <= 1 bounds the
        ! plasma from inside at every angle.
        use field_can_meiss, only: integ_to_ref_radius_meiss
        real(dp) :: x(3)
        integer :: i_r, i_th, i_phi
        logical :: inside

        do i_r = n_r, 1, -1
            inside = .true.
            do i_phi = 1, n_phi
                do i_th = 1, n_th
                    x = [xmin(1) + (i_r - 1)*(xmax(1) - xmin(1))/(n_r - 1), &
                         xmin(2) + (i_th - 1)*(xmax(2) - xmin(2))/(n_th - 1), &
                         xmin(3) + (i_phi - 1)*(xmax(3) - xmin(3))/(n_phi - 1)]
                    if (integ_to_ref_radius_meiss(x) > 1.0_dp) inside = .false.
                end do
            end do
            if (inside) exit
        end do
        ! Between grid nodes that surface may reach slightly beyond s = 1; one
        ! surface further in keeps the bound inside.
        i_r = max(i_r - 1, 1)
        if (dpsi_dr_positive) then
            psi_inside_bound = minval(psi_of_x(i_r, :, :))
        else
            psi_inside_bound = maxval(psi_of_x(i_r, :, :))
        end if
    end subroutine set_psi_inside_bound

    pure logical function albert_psi_inside(psi)
        real(dp), intent(in) :: psi

        if (dpsi_dr_positive) then
            albert_psi_inside = psi < psi_inside_bound
        else
            albert_psi_inside = psi > psi_inside_bound
        end if
    end function albert_psi_inside

    subroutine magfie_albert(x, bmod, sqrtg, bder, hcovar, hctrvr, hcurl)
!  Computes magnetic field and derivatives with bmod in units of the magnetic code
!
!  Input parameters:
!            formal:  x               - array of canonicalized coordinates r, th, ph
!  Output parameters:
!            formal:  bmod            - magnetic field module
!                     sqrtg           - metric determinant
!                     bder            - covariant components of (grad B)/B
!                     hcovar          - covariant components of \bB/B
!                     hctrvr          - contravariant components of \bB/B
!                     hcurl           - contravariant components of curl (\bB/B)
        real(dp), intent(in) :: x(3)
        real(dp), intent(out) :: bmod, sqrtg
        real(dp), dimension(3), intent(out) :: bder, hcovar, hctrvr, hcurl

        type(field_can_t) :: f
        real(dp) :: sqrtg_bmod

        call evaluate_albert(f, x(1), x(2), x(3), 0)

        bmod = f%Bmod

        sqrtg_bmod = f%hph*Ath_norm - f%hth*f%dAph(1)
        sqrtg = sqrtg_bmod/bmod
        bder = f%dBmod/bmod

        hcovar(1) = 0.d0
        hcovar(2) = f%hth
        hcovar(3) = f%hph

        hctrvr(1) = f%dAph(2)/sqrtg_bmod
        hctrvr(2) = -f%dAph(1)/sqrtg_bmod
        hctrvr(3) = Ath_norm/sqrtg_bmod

        hcurl(1) = (f%dhph(2) - f%dhth(3))/sqrtg
        hcurl(2) = -f%dhph(1)/sqrtg
        hcurl(3) = f%dhth(1)/sqrtg
    end subroutine magfie_albert

! Batch evaluation helper for first derivatives
    subroutine evaluate_albert_batch_der(f, x)
        type(field_can_t), intent(inout) :: f
        real(dp), intent(in) :: x(3)

        real(dp) :: y_batch(4), dy_batch(3, 4)

        call evaluate_batch_splines_3d_der(spl_albert_batch, x, y_batch, dy_batch)

        ! Unpack results: order is [Aphi, hth, hph, Bmod]
        f%Aph = y_batch(1)
        f%hth = y_batch(2)
        f%hph = y_batch(3)
        f%Bmod = y_batch(4)

        f%dAph = dy_batch(:, 1)
        f%dhth = dy_batch(:, 2)
        f%dhph = dy_batch(:, 3)
        f%dBmod = dy_batch(:, 4)
    end subroutine evaluate_albert_batch_der

! Batch evaluation helper for second derivatives
    subroutine evaluate_albert_batch_der2(f, x)
        type(field_can_t), intent(inout) :: f
        real(dp), intent(in) :: x(3)

        real(dp) :: y_batch(4), dy_batch(3, 4), d2y_batch(6, 4)

  call evaluate_batch_splines_3d_der2(spl_albert_batch, x, y_batch, dy_batch, d2y_batch)

        ! Unpack results: order is [Aphi, hth, hph, Bmod]
        f%Aph = y_batch(1)
        f%hth = y_batch(2)
        f%hph = y_batch(3)
        f%Bmod = y_batch(4)

        f%dAph = dy_batch(:, 1)
        f%dhth = dy_batch(:, 2)
        f%dhph = dy_batch(:, 3)
        f%dBmod = dy_batch(:, 4)

        f%d2Aph = d2y_batch(:, 1)
        f%d2hth = d2y_batch(:, 2)
        f%d2hph = d2y_batch(:, 3)
        f%d2Bmod = d2y_batch(:, 4)
    end subroutine evaluate_albert_batch_der2

end module field_can_albert
