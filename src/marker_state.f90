!> Position, speed and pitch of a marker in the coordinates of its method.
module marker_state
    use util, only: sqrt2
    use simple, only: tracer_t
    use field_can_mod, only: field_can_t, evaluate_field => evaluate
    use params, only: num_surf, dtaumin, integmode, bmin, bmax
    use orbit_tracer, only: gc_marker_t
    use orbit_symplectic_base, only: RK4
    use magfie_sub, only: BOOZER
    use velo_mod, only: isw_field_type

    implicit none

    private
    public :: general_marker, general_coordinates, take_marker, &
              to_standard_z_coordinates, carried_z_coordinates, carried_momentum, &
              compute_pitch_angle_params, update_momentum, carried_field_valid

    integer, parameter :: dp = kind(1.0d0)
    ! Field at the carried position, evaluated for the collision read and
    ! reused by the following momentum update at the same position.
    type(field_can_t), save :: carried_field
    real(dp), save :: carried_x(3)
    logical, save :: carried_field_valid = .false.
    !$omp threadprivate(carried_field, carried_x, carried_field_valid)

contains

    !> The marker of the explicit step whose momentum is the parallel velocity, in the
    !> normalization of init_sympl.
    !> The kernels step a marker of the general equations in Boozer coordinates in the
    !> radius sqrt(s) (see GENERAL_BOOZER in spline_field).
    function general_marker(z, id) result(marker)
        use orbit_tracer, only: gc_marker_t
        use parmot_mod, only: ro0
        real(dp), intent(in) :: z(5)
        integer(8), intent(in) :: id
        type(gc_marker_t) :: marker

        marker = gc_marker_t(z=[z(1:3), z(4)*z(5)*sqrt2], pth=0.0_dp, &
                             mu=z(4)**2*(1.0_dp - z(5)**2)/compute_bmod(z(1:3)), &
                             ro0=ro0/sqrt2, dt=dtaumin/sqrt2, id=id)
        if (isw_field_type == BOOZER) marker%z(1) = sqrt(z(1))
    end function general_marker

    function general_coordinates(marker) result(z)
        type(gc_marker_t), intent(in) :: marker
        real(dp) :: z(5)

        z(1:3) = marker%z(1:3)
        if (isw_field_type == BOOZER) z(1) = z(1)**2
        z(4) = sqrt(marker%mu*compute_bmod(z(1:3)) + 0.5_dp*marker%z(4)**2)
        z(5) = marker%z(4)/(z(4)*sqrt2)
    end function general_coordinates

    !> The state of a marker of the vectorised steps in the double-precision path.
    subroutine take_marker(orbit, marker)
        use field_can_mod, only: evaluate, get_derivatives
        use orbit_symplectic, only: settle_symplectic_radius
        type(tracer_t), intent(inout) :: orbit
        type(gc_marker_t), intent(in) :: marker

        orbit%si%z = marker%z
        orbit%f%mu = marker%mu
        if (integmode == RK4) then
            call evaluate(orbit%f, marker%z(1), marker%z(2), marker%z(3), 0)
            call get_derivatives(orbit%f, marker%z(4))
            orbit%si%energy = orbit%f%H
        else
            call settle_symplectic_radius(orbit%si, orbit%f, marker%pth)
        end if
    end subroutine take_marker

    subroutine to_standard_z_coordinates(anorb, z)
        type(tracer_t), intent(in) :: anorb
        real(dp), intent(inout) :: z(5)

        z(1:3) = anorb%si%z(1:3)
        z(4) = dsqrt(anorb%f%mu*anorb%f%Bmod + 0.5d0*anorb%f%vpar**2)
        z(5) = anorb%f%vpar/(z(4)*sqrt2)
    end subroutine to_standard_z_coordinates

    !> The state before a collision from the canonical momenta at the carried position.
    subroutine carried_z_coordinates(anorb, z)
        use orbit_symplectic, only: settle_symplectic_radius
        use orbit_symplectic_base, only: EXPL_IMPL_EULER, IMPL_EXPL_EULER

        type(tracer_t), intent(inout) :: anorb
        real(dp), intent(inout) :: z(5)

        ! The radius of the Euler schemes belongs to other angles or to the momentum
        ! before the step. A kick there would replace the p_theta of the step by that of
        ! this radius.
        if (any(integmode == [EXPL_IMPL_EULER, IMPL_EXPL_EULER])) &
            call settle_symplectic_radius(anorb%si, anorb%f, (anorb%f%pth))
        z(1:3) = anorb%si%z(1:3)
        call carried_momentum(anorb, z)
    end subroutine carried_z_coordinates

    !> p and lambda from the canonical momenta at the carried position.
    subroutine carried_momentum(anorb, z)
        use orbit_symplectic, only: get_val
        type(tracer_t), intent(in) :: anorb
        real(dp), intent(inout) :: z(5)
        type(field_can_t) :: f

        ! The field cache of the Euler scheme holds an intermediate point.
        ! update_momentum encodes the collision kick at the carried position,
        ! so read p and lambda there too; otherwise each kick adds the gap.
        if (.not. (carried_field_valid .and. all(carried_x == anorb%si%z(1:3)))) then
            carried_field = anorb%f
            call evaluate_field(carried_field, anorb%si%z(1), anorb%si%z(2), &
                                anorb%si%z(3), 0)
            carried_x = anorb%si%z(1:3)
            carried_field_valid = .true.
        end if
        f = carried_field
        f%mu = anorb%f%mu
        call get_val(f, anorb%si%z(4))
        z(4) = dsqrt(f%mu*f%Bmod + 0.5d0*f%vpar**2)
        z(5) = f%vpar/(z(4)*sqrt2)
    end subroutine carried_momentum

    subroutine compute_pitch_angle_params(z, passing, trap_par_, perp_inv_)
        use find_bminmax_sub, only: get_bminmax

        real(dp), intent(in) :: z(5)
        logical, intent(out) :: passing
        real(dp), intent(out) :: trap_par_, perp_inv_

        real(dp) :: bmod, surf_bmin, surf_bmax

        !$omp critical
        bmod = compute_bmod(z(1:3))
        if (num_surf /= 1) then
            call get_bminmax(z(1), surf_bmin, surf_bmax)
        else
            surf_bmin = bmin
            surf_bmax = bmax
        end if
        passing = z(5)**2 .gt. 1.d0 - bmod/surf_bmax
        trap_par_ = ((1.d0 - z(5)**2)*surf_bmax/bmod - 1.d0)*surf_bmin &
                    /(surf_bmax - surf_bmin)
        perp_inv_ = z(4)**2*(1.d0 - z(5)**2)/bmod
        !$omp end critical
    end subroutine compute_pitch_angle_params

    function compute_bmod(z) result(bmod)
        use magfie_sub, only: magfie

        real(dp) :: bmod
        real(dp), intent(in) :: z(3)

        real(dp) :: sqrtg, bder(3), hcovar(3), hctrvr(3), hcurl(3)

        call magfie(z(1:3), bmod, sqrtg, bder, hcovar, hctrvr, hcurl)
    end function compute_bmod

    subroutine update_momentum(anorb, z)
        use orbit_symplectic, only: get_val

        type(tracer_t), intent(inout) :: anorb
        real(dp), intent(in) :: z(5)

        ! Euler's field cache holds the old angles or an extrapolation, not
        ! the carried position; encoding the kick there breaks the next push.
        if (carried_field_valid .and. all(carried_x == anorb%si%z(1:3))) then
            anorb%f = carried_field
        else
            call evaluate_field(anorb%f, anorb%si%z(1), anorb%si%z(2), &
                                anorb%si%z(3), 0)
        end if
        carried_field_valid = .false.
        anorb%si%pabs = z(4)
        anorb%f%vpar = z(4)*z(5)*sqrt2
        ! RK4 holds the energy at this value.
        anorb%si%energy = z(4)**2
        anorb%f%mu = z(4)**2*(1.d0 - z(5)**2)/anorb%f%Bmod
        anorb%si%z(4) = anorb%f%vpar*anorb%f%hph + anorb%f%Aph/anorb%f%ro0
        call get_val(anorb%f, anorb%si%z(4)) ! for pth
        anorb%si%pthold = anorb%f%pth
    end subroutine update_momentum

end module marker_state
