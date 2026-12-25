!> The CUDA midpoint and RK4 tracers against the CPU in Boozer, canonical flux, Meiss and
!> Albert coordinates, and RK4 in reference coordinates. Half of the markers start around
!> the magnetic axis. The Newton tolerance is far tighter than the default, so that some
!> midpoint solves fail and only the step-halving retry, which both sides must do alike,
!> completes the step.
program test_cuda_fixed_step
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use field_can_mod, only: field_can_t, ref_to_integ
    use magfie_sub, only: BOOZER, CANFLUX, MEISS, ALBERT, REFCOORDS, init_magfie
    use new_vmec_stuff_mod, only: rmajor
    use orbit_symplectic, only: symplectic_integrator_t, orbit_timestep_sympl, &
                                advance_symplectic_with_retry
    use orbit_symplectic_base, only: MIDPOINT, RK4
    use orbit_rk4_general, only: set_gc_rk4, orbit_timestep_gc, GC_RK4_FIELD
    use params, only: field_input, coord_input, gpu_method
    use simple, only: tracer_t, init_sympl, init_params
    use simple_cuda_euler, only: trace_orbits_cuda_euler
    use simple_main, only: init_field, init_guiding_centre
    use util, only: twopi
    use vector_potentail_mod, only: torflux
    use velo_mod, only: isw_field_type

    implicit none

    integer, parameter :: NPART = 256, NSTEP = 201
    ! The Newton iteration stops at 1e-13 relative, over 200 steps. Measured: 8e-12 in
    ! Boozer and 3e-10 in canonical flux coordinates.
    real(dp), parameter :: TOL = 1.0e-9_dp
    ! In single precision the rates and the midpoint corrections have a relative error of
    ! about 1e-6 (ten roundings). It acts on up to 80 rad of the angles, on r (cos theta,
    ! sin theta) and on the pitch.
    real(dp), parameter :: TOL_REAL32(4) = [1.0e-4_dp, 1.0e-4_dp, 1.0e-3_dp, 2.0e-5_dp]
    real(dp), parameter :: TOL_PPHI_RK4 = 1.0e-5_dp  ! relative to the largest p_phi
    type(tracer_t) :: norb
    type(symplectic_integrator_t) :: si(NPART), si_gpu(NPART), si_plain
    type(field_can_t) :: f(NPART), f_gpu(NPART), f_plain
    real(dp) :: z(5), zend(4, NPART), loss_time(NPART), dtau, error(4, 2), tolerance(4)
    integer :: i, it, half, status, failures
    integer :: ntau(NSTEP), step(NPART), step_gpu(NPART), nfev(NPART)
    integer :: method, steps_per_turn
    logical :: covariant
    real(dp) :: z_general(5, NPART), twin(5), rounding(4, NPART)
    character(len=16) :: name, method_name

    call get_command_argument(1, name)
    call get_command_argument(2, method_name)
    method = merge(RK4, MIDPOINT, method_name == 'rk4')
    gpu_method = method_name
    select case (name)
    case ('boozer')
        isw_field_type = BOOZER
    case ('flux')
        isw_field_type = CANFLUX
    case ('meiss')
        isw_field_type = MEISS
    case ('albert')
        isw_field_type = ALBERT
    case ('reference')
        isw_field_type = REFCOORDS
    case default
        error stop 'unknown field'
    end select
    covariant = method == RK4 .and. any(isw_field_type == [MEISS, ALBERT, REFCOORDS])
    field_input = 'wout.nc'
    coord_input = 'wout.nc'
    call init_field(norb, 'wout.nc', 5, 5, 5, merge(0, method, name == 'reference'))
    call init_params(norb, 2, 4, 3.5e6_dp, 256, 1, 1.0e-13_dp)
    ! At 16 steps the midpoint map in Meiss and Albert coordinates is chaotic: a shift of
    ! 1e-12 grows to 0.1 in the radius after 12 turns. In the others it does not grow.
    steps_per_turn = 16
if (method == MIDPOINT .and. any(isw_field_type == [MEISS, ALBERT])) steps_per_turn = 32
    dtau = twopi*rmajor*1.0e2_dp/steps_per_turn
    if (covariant) then
        call init_magfie(isw_field_type)
        call set_gc_rk4(GC_RK4_FIELD)
    end if

    do i = 1, NPART
        half = merge(1, 2, i <= NPART/2)
        ! The splined VMEC field is rough next to the axis: rounding moves orbits there by
        ! 1e-4 to 1e-2 after 20 us, as much as the splines.
        z(1) = merge(0.3_dp, 1.0e-6_dp*1.05_dp**i, half == 1 .or. name == 'reference')
        z(2) = modulo(2.399963_dp*i, twopi)
        z(3) = modulo(1.234567_dp*i, twopi)
        z(4) = 1.0_dp
        z(5) = -1.0_dp + 2.0_dp*(modulo(0.618034_dp*i, 1.0_dp))
        call ref_to_integ(z(1:3), z(1:3))
        z_general(:, i) = z
        if (isw_field_type == REFCOORDS) then
            call init_guiding_centre(si(i), f(i), z, dtau)
        else
            call init_sympl(si(i), f(i), z, dtau, dtau, 1.0e-13_dp, method)
        end if
    end do
    si_gpu = si
    f_gpu = f
    ntau = 1

    failures = 0
    step = NSTEP
    rounding = 0.0_dp
    do i = 1, NPART
        do it = 2, NSTEP
            if (covariant) then
                if (it == 2) then
                    ! The step takes the pitch from pitch**2 = 1 - 2 mu B, whose rounding
                    ! moves a marker that lingers at its turning point by up to 1e-4.
                    twin = z_general(:, i)
                    twin(5) = sign(sqrt(twin(5)**2 + epsilon(1.0)/2), twin(5))
                end if
                call orbit_timestep_gc(twin, dtau, 1.0e-13_dp, status)
                call orbit_timestep_gc(z_general(:, i), dtau, 1.0e-13_dp, status)
                if (status == 0) cycle
                step(i) = it
                exit
            end if
            si_plain = si(i)
            f_plain = f(i)
            call orbit_timestep_sympl(si_plain, f_plain, status)
           call advance_symplectic_with_retry(si(i), f(i), orbit_timestep_sympl, status)
            if (si_plain%z(1) /= si(i)%z(1) .and. status == 0) failures = failures + 1
            if (status == 0) cycle
            step(i) = it
            exit
        end do
        if (covariant) rounding(:, i) = abs(regular(twin([1, 2, 3, 5])) - &
                                            regular(z_general([1, 2, 3, 5], i)))
    end do
    call trace_orbits_cuda_euler(si_gpu, f_gpu, NPART, NSTEP, ntau, step_gpu, &
                                 loss_time, zend, nfev)
    if (covariant) then
        do i = 1, NPART
            si(i)%z = z_general([1, 2, 3, 5], i)
            zend(4, i) = f_gpu(i)%vpar/sqrt(2.0_dp)
        end do
    end if

    tolerance = TOL
    if (method_name /= 'midpoint64') tolerance = TOL_REAL32
    if (method_name == 'midpoint') then
        ! p_phi holds A_phi/ro0, so a flux label error moves it by torflux/ro0 as much.
        tolerance(4) = tolerance(1)*abs(torflux)/f(1)%ro0
    else if (method_name == 'rk4' .and. .not. covariant) then
        tolerance(4) = TOL_PPHI_RK4*maxval([(abs(si(i)%z(4)), i=1, NPART)])
    end if
    error = 0.0_dp
    do i = 1, NPART
        half = merge(1, 2, i <= NPART/2)
        error(:, half) = max(error(:, half), &
                           abs(regular(zend(:, i)) - regular(si(i)%z)) - rounding(:, i))
    end do
    print '(a,4es9.2)', 'tolerance ', tolerance
    print '(a,i0,a,i0,a,i0,a,8es9.2)', &
        trim(name)//' '//trim(method_name)//': steps completed by the retry ', &
        failures, ', lost ', count(step < NSTEP), ', different loss step ', &
        count(step /= step_gpu), ', final states differ by (mid radius, axis) ', error
    if (name == 'boozer' .and. method_name == 'midpoint64' .and. failures == 0) &
        error stop 'no step needed the retry'
    if (any(step /= step_gpu)) error stop 'loss steps differ'
    if (.not. all(error < spread(tolerance, 2, 2))) error stop 'final states differ'

contains

    !> theta varies arbitrarily fast next to the axis, r (cos theta, sin theta) does not.
    pure function regular(z) result(w)
        real(dp), intent(in) :: z(4)
        real(dp) :: w(4)

        w = [z(1)*cos(z(2)), z(1)*sin(z(2)), z(3:4)]
    end function regular
end program test_cuda_fixed_step
