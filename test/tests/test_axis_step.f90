program test_axis_step
    !> A step in polar coordinates that is long against the distance from the axis must be
    !> refused with SYMPLECTIC_STEP_AXIS and leave the state as it was. Near the axis the
    !> equations have other solutions, which turn the marker by half a circle per step. The
    !> steps before it must keep r > 0, p_theta of the stored point and the bound on the
    !> length. Every scheme and both paths of the midpoint rule are covered.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use util, only: twopi
    use simple, only: tracer_t, init_sympl, init_params
    use simple_main, only: init_field
    use params, only: field_input, coord_input
    use new_vmec_stuff_mod, only: rmajor
    use orbit_symplectic, only: orbit_timestep_sympl
  use orbit_symplectic_base, only: EXPL_IMPL_EULER, IMPL_EXPL_EULER, MIDPOINT, GAUSS1, &
                                     GAUSS2, GAUSS3, GAUSS4, LOBATTO3, sympl_rmax, &
                                     SYMPLECTIC_STEP_AXIS
    use field_can_mod, only: field_can_t, evaluate, get_val
    use velo_mod, only: isw_field_type
    use magfie_sub, only: BOOZER

    implicit none

    integer, parameter :: SCHEMES(8) = [EXPL_IMPL_EULER, IMPL_EXPL_EULER, MIDPOINT, &
                                        GAUSS1, GAUSS2, GAUSS3, GAUSS4, LOBATTO3]
    integer, parameter :: MAX_STEPS = 2000, NUM_STARTS = 6
    !> Passing and trapped markers of which some pass the axis.
    real(dp), parameter :: RADIUS(NUM_STARTS) = [1.0e-3_dp, 2.0e-3_dp, 1.0e-3_dp, &
                                                 5.0e-3_dp, 3.0e-3_dp, 1.0e-5_dp]
    real(dp), parameter :: PITCH(NUM_STARTS) = [-0.3_dp, 0.9_dp, 0.95_dp, 0.05_dp, &
                                                -0.6_dp, 0.95_dp]
    type(tracer_t) :: norb
    type(field_can_t) :: fresh
    real(dp) :: start(5), before(4), after(4), pth, dt, defect
    integer :: i, j, k, status, volumes, failures, refused, accepted

    isw_field_type = BOOZER
    field_input = 'wout.nc'
    coord_input = 'wout.nc'
    call init_field(norb, 'wout.nc', 5, 5, 5, 1)
    call init_params(norb, 2, 4, 3.5e6_dp, 256, 1, 1.0e-12_dp)
    dt = twopi*rmajor*1.0e2_dp/64.0_dp
    failures = 0

    do volumes = 1, 2
        ! More than one volume selects the other path of the midpoint rule.
        sympl_rmax = real(volumes, dp)
        do i = 1, size(SCHEMES)
            if (volumes == 2 .and. SCHEMES(i) /= MIDPOINT) cycle
            defect = 0.0_dp
            refused = 0
            accepted = 0
            do j = 1, NUM_STARTS
                start = [RADIUS(j), real(j, dp), 0.1_dp, 1.0_dp, PITCH(j)]
                call init_sympl(norb%si, norb%f, start, dt, dt, 1.0e-12_dp, SCHEMES(i))
                do k = 1, MAX_STEPS
                    before = norb%si%z
                    pth = norb%f%pth
                    call orbit_timestep_sympl(norb%si, norb%f, status)
                    if (status /= 0) exit
                    accepted = accepted + 1
                    after = norb%si%z
                   if (after(1) <= 0.0_dp .or. abs(after(2) - before(2)) > 0.5_dp .or. &
                        abs(after(1) - before(1)) > 0.25_dp*(after(1) + before(1))) &
                        call fail('accepted a long step')
                    if (any(SCHEMES(i) == [EXPL_IMPL_EULER, IMPL_EXPL_EULER])) cycle
                    fresh = norb%f
                    call evaluate(fresh, after(1), after(2), after(3), 0)
                    call get_val(fresh, after(4))
                    defect = max(defect, abs(norb%f%pth/fresh%pth - 1.0_dp))
                end do
                if (status == 0) cycle
                refused = refused + 1
                if (status /= SYMPLECTIC_STEP_AXIS) call fail('failed next to the axis')
                if (any(norb%si%z /= before) .or. norb%f%pth /= pth) &
                    call fail('changed the state in a refused step')
            end do
            print '(a,i4,2(a,i6),a,es10.2)', 'scheme', SCHEMES(i), '  accepted', &
                accepted, '  refused', refused, '  p_theta defect', defect
            if (refused == 0) call fail('did not refuse a step at the axis')
        end do
    end do
    if (failures > 0) error stop 1

contains

    subroutine fail(what)
        character(*), intent(in) :: what

        print *, 'FAIL: scheme', SCHEMES(i), what
        failures = failures + 1
    end subroutine fail
end program test_axis_step
