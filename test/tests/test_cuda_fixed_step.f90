!> The CUDA midpoint and RK4 tracers against the CPU in Boozer or canonical flux
!> coordinates. Half of the markers start around the magnetic axis. The Newton
!> tolerance is far tighter than the default, so that some midpoint solves fail and only
!> the step-halving retry, which both sides must do alike, completes the step.
program test_cuda_fixed_step
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use field_can_mod, only: field_can_t, ref_to_integ
    use magfie_sub, only: BOOZER, CANFLUX
    use new_vmec_stuff_mod, only: rmajor
    use orbit_symplectic, only: symplectic_integrator_t, orbit_timestep_sympl, &
                                advance_symplectic_with_retry
    use orbit_symplectic_base, only: MIDPOINT, RK4
    use params, only: field_input, coord_input
    use simple, only: tracer_t, init_sympl, init_params
    use simple_cuda_euler, only: trace_orbits_cuda_euler
    use simple_main, only: init_field
    use util, only: twopi
    use velo_mod, only: isw_field_type

    implicit none

    integer, parameter :: NPART = 256, NSTEP = 201, STEPS_PER_FIELD_PERIOD = 16
    ! The Newton iteration stops at 1e-13 relative, over 200 steps. Measured: 8e-12 in
    ! Boozer and 3e-10 in canonical flux coordinates.
    real(dp), parameter :: TOL = 1.0e-9_dp
    ! The RK4 rates of (s, theta, phi, p_phi) are in single precision. Their relative error of
    ! about 1e-6 (ten roundings) acts on up to 80 rad of the angles and on the p_phi scale.
    real(dp), parameter :: TOL_RK4(4) = [1.0e-5_dp, 1.0e-3_dp, 1.0e-3_dp, 1.0e-5_dp]
    type(tracer_t) :: norb
    type(symplectic_integrator_t) :: si(NPART), si_gpu(NPART), si_plain
    type(field_can_t) :: f(NPART), f_gpu(NPART), f_plain
    real(dp) :: z(5), zend(4, NPART), loss_time(NPART), dtau, error(4, 2), tolerance(4)
    integer :: i, it, half, status, failures
    integer :: ntau(NSTEP), step(NPART), step_gpu(NPART), nfev(NPART)
    integer :: method
    character(len=16) :: name, method_name

    call get_command_argument(1, name)
    call get_command_argument(2, method_name)
    method = merge(RK4, MIDPOINT, method_name == 'rk4')
    isw_field_type = merge(BOOZER, CANFLUX, name == 'boozer')
    field_input = 'wout.nc'
    coord_input = 'wout.nc'
    call init_field(norb, 'wout.nc', 5, 5, 5, method)
    call init_params(norb, 2, 4, 3.5e6_dp, 256, 1, 1.0e-13_dp)
    dtau = twopi*rmajor*1.0e2_dp/STEPS_PER_FIELD_PERIOD

    do i = 1, NPART
        half = merge(1, 2, i <= NPART/2)
        z(1) = merge(0.3_dp, 1.0e-6_dp*1.05_dp**i, half == 1)
        z(2) = modulo(2.399963_dp*i, twopi)
        z(3) = modulo(1.234567_dp*i, twopi)
        z(4) = 1.0_dp
        z(5) = -1.0_dp + 2.0_dp*(modulo(0.618034_dp*i, 1.0_dp))
        call ref_to_integ(z(1:3), z(1:3))
        call init_sympl(si(i), f(i), z, dtau, dtau, 1.0e-13_dp, method)
    end do
    si_gpu = si
    f_gpu = f
    ntau = 1

    failures = 0
    step = NSTEP
    do i = 1, NPART
        do it = 2, NSTEP
            si_plain = si(i)
            f_plain = f(i)
            call orbit_timestep_sympl(si_plain, f_plain, status)
           call advance_symplectic_with_retry(si(i), f(i), orbit_timestep_sympl, status)
            if (si_plain%z(1) /= si(i)%z(1) .and. status == 0) failures = failures + 1
            if (status == 0) cycle
            step(i) = it
            exit
        end do
    end do
    call trace_orbits_cuda_euler(si_gpu, f_gpu, NPART, NSTEP, ntau, step_gpu, &
                                 loss_time, zend, nfev)

    tolerance = TOL
    if (method == RK4) then
        tolerance = TOL_RK4
        tolerance(4) = TOL_RK4(4)*maxval([(abs(si(i)%z(4)), i=1, NPART)])
    end if
    error = 0.0_dp
    do i = 1, NPART
        half = merge(1, 2, i <= NPART/2)
        error(:, half) = max(error(:, half), abs(zend(:, i) - si(i)%z))
    end do
    print '(a,i0,a,i0,a,i0,a,8es9.2)', &
        trim(name)//' '//trim(method_name)//': steps completed by the retry ', &
        failures, ', lost ', count(step < NSTEP), ', different loss step ', &
        count(step /= step_gpu), ', final states differ by (mid radius, axis) ', error
    if (name == 'boozer' .and. method == MIDPOINT .and. failures == 0) &
        error stop 'no step needed the retry'
    if (any(step /= step_gpu)) error stop 'loss steps differ'
    if (.not. all(error < spread(tolerance, 2, 2))) error stop 'final states differ'
end program test_cuda_fixed_step
