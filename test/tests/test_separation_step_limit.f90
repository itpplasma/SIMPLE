program test_separation_step_limit
    !> Two markers that start 1e-12 apart stay together at the step limit of Meiss and Albert
    !> coordinates and do not at three times that step, where the midpoint map is chaotic.
    !> Field lines are straight in canonical flux and Boozer coordinates, so the rate is 0.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use field_can_mod, only: field_can_t, ref_to_integ
    use gc_step_check, only: MAX_STEP_SEPARATION, max_bounce_rate, max_separation_rate
    use magfie_sub, only: ALBERT, BOOZER, CANFLUX, init_magfie, MEISS
    use new_vmec_stuff_mod, only: nper, rmajor
    use orbit_symplectic, only: advance_symplectic_with_retry, orbit_timestep_sympl, &
                                symplectic_integrator_t
    use params, only: coord_input, field_input
    use simple, only: init_params, init_sympl, tracer_t
    use simple_main, only: init_field
    use util, only: twopi
    use velo_mod, only: isw_field_type
    implicit none

    integer, parameter :: MIDPOINT = 3, SYSTEMS(4) = [CANFLUX, BOOZER, MEISS, ALBERT]
    type(tracer_t) :: norb
    real(dp) :: rate, bounce, limit, at_limit, above
    integer :: i

    field_input = 'wout.nc'
    coord_input = 'wout.nc'
    do i = 1, size(SYSTEMS)
        isw_field_type = SYSTEMS(i)
        call init_field(norb, 'wout.nc', 5, 5, 5, MIDPOINT)
        call init_params(norb, 2, 4, 3.5e6_dp, 256, 1, 1.0e-13_dp)
        call init_magfie(isw_field_type)
        rate = max_separation_rate(nper)
        bounce = max_bounce_rate(nper, 1.0e2_dp*rmajor)
        if (SYSTEMS(i) == CANFLUX .or. SYSTEMS(i) == BOOZER) then
            print *, 'system', SYSTEMS(i), 'separation/bounce rate', rate/bounce
            if (rate > 1.0e-3_dp*bounce) error stop 'field lines are straight here'
            cycle
        end if
        limit = MAX_STEP_SEPARATION/rate
        at_limit = largest_distance(limit)
        above = largest_distance(3.0_dp*limit)
     print *, 'system', SYSTEMS(i), 'distance at limit', at_limit, 'at 3 x limit', above
        if (at_limit > 1.0e-9_dp) error stop 'the step limit admits chaotic steps'
        if (above < 1.0e-6_dp) error stop 'the step limit is much too strict'
    end do

contains

    !> Largest radial distance of 128 pairs after 12 toroidal turns at the step dtau.
    real(dp) function largest_distance(dtau) result(distance)
        real(dp), intent(in) :: dtau
        type(symplectic_integrator_t) :: a, b
        type(field_can_t) :: fa, fb
        real(dp) :: za(5), zb(5)
        integer :: i, it, status

        distance = 0.0_dp
        do i = 1, 128
            za = [0.3_dp, modulo(2.4_dp*i, twopi), modulo(1.2_dp*i, twopi), 1.0_dp, &
                  -1.0_dp + 2.0_dp*modulo(0.618_dp*i, 1.0_dp)]
            call ref_to_integ(za(1:3), za(1:3))
            zb = za
            zb(2) = zb(2) + 1.0e-12_dp
            call init_sympl(a, fa, za, dtau, dtau, 1.0e-13_dp, MIDPOINT)
            call init_sympl(b, fb, zb, dtau, dtau, 1.0e-13_dp, MIDPOINT)
            do it = 1, nint(12*twopi*1.0e2_dp*rmajor/dtau)
                call advance_symplectic_with_retry(a, fa, orbit_timestep_sympl, status)
                if (status /= 0) exit
                call advance_symplectic_with_retry(b, fb, orbit_timestep_sympl, status)
                if (status /= 0) exit
            end do
            if (status == 0) distance = max(distance, abs(a%z(1) - b%z(1)))
        end do
    end function largest_distance
end program test_separation_step_limit
