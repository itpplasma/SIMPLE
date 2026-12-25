module simple_cuda_euler
    ! Bridge to the direct-CUDA Euler, midpoint and Runge-Kutta tracer
    ! (simple_cuda_euler.cu) on the quintic splines of the Boozer, except for
    ! the Euler step the canonical flux and for the Runge-Kutta step also the Meiss, Albert
    ! or reference coordinate field.
    ! The particle state crosses as structure-of-arrays.
    use, intrinsic :: iso_c_binding, only: c_double, c_int, c_int64_t
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use field_can_mod, only: field_can_t, eval_field => evaluate
    use orbit_symplectic_base, only: symplectic_integrator_t, sympl_rmax
    use orbit_symplectic_base, only: sympl_predictor, sympl_stop_rule, MIDPOINT, RK4
    use orbit_symplectic_base, only: SYMPLECTIC_STEP_OK, SYMPLECTIC_STEP_MAXITER, &
                                     SYMPLECTIC_STEP_LINEAR_SOLVE
    use orbit_symplectic_base, only: sympl_stop_kappa, symplectic_newton_warning_mode
    use magfie_sub, only: BOOZER, REFCOORDS
    use spline_field, only: field_c_t, fill_field, covariant_field, &
                            field_is_quintic
    use velo_mod, only: isw_field_type
    use params, only: gpu_method
    use simple_cuda_native, only: cuda_native_device_count, cuda_native_select_device
!$  use omp_lib, only: omp_get_thread_num, omp_get_num_threads

    implicit none
    private

    public :: trace_orbits_cuda_euler, cuda_euler_supported, cuda_euler_system_probe

    integer, parameter :: NSTATE = 27
    type, bind(c) :: controls_c_t
        real(c_double) :: rmax, stop_kappa
        integer(c_int) :: predictor, stop_rule, warning_mode, scheme
    end type controls_c_t

    interface
        function simple_cuda_euler_trace(n, field, controls, state, istate, &
                                         nsteps, status, stopped, nfev, &
                                         profile_ms) &
            bind(c, name='simple_cuda_euler_trace') result(ierr)
            import :: c_int, c_double, c_int64_t, field_c_t, controls_c_t
            integer(c_int), value :: n
            type(field_c_t), intent(in) :: field
            type(controls_c_t), intent(in) :: controls
            real(c_double), intent(inout) :: state(*)
            integer(c_int), intent(inout) :: istate(*)
            integer(c_int64_t), value :: nsteps
            integer(c_int), intent(out) :: status(*)
            integer(c_int64_t), intent(out) :: stopped(*), nfev(*)
            real(c_double), intent(out) :: profile_ms(5)
            integer(c_int) :: ierr
        end function simple_cuda_euler_trace

        function simple_cuda_euler_system_probe(n, field, input, output) &
            bind(c, name='simple_cuda_euler_system_probe') result(ierr)
            import :: c_int, c_double, field_c_t
            integer(c_int), value :: n
            type(field_c_t), intent(in) :: field
            real(c_double), intent(in) :: input(*)
            real(c_double), intent(out) :: output(*)
            integer(c_int) :: ierr
        end function simple_cuda_euler_system_probe
    end interface

contains

    !> True when the active field has the quintic splines that the generated CUDA
    !> kernels of the step `mode` evaluate.
    logical function cuda_euler_supported(mode)
        integer, intent(in) :: mode

        cuda_euler_supported = isw_field_type == BOOZER .or. mode == RK4 .or. &
                               (mode == MIDPOINT .and. isw_field_type /= REFCOORDS)
        if (cuda_euler_supported) cuda_euler_supported = field_is_quintic()
    end function cuda_euler_supported

    !> Trace over the macro steps 2 to ntimstep on every device in use, to which the
    !> markers are dealt cyclically. loss_step is ntimstep for a confined marker, the
    !> macro step of its loss, or the negative one of a failed step.
    subroutine trace_orbits_cuda_euler(si, f, npart, ntimstep, ntau_macro, &
                                       loss_step, loss_time, zend, nfev, profile_ms)
        type(symplectic_integrator_t), intent(inout) :: si(npart)
        type(field_can_t), intent(inout) :: f(npart)
        integer, intent(in) :: npart, ntimstep
        integer, intent(in) :: ntau_macro(ntimstep)
        integer, intent(out) :: loss_step(npart), nfev(npart)
        real(dp), intent(out) :: loss_time(npart), zend(4, npart)
        real(dp), intent(out), optional :: profile_ms(5)

        type(field_c_t) :: field
        type(controls_c_t) :: controls
        real(c_double) :: profile(5), profile_d(5)
        integer(c_int64_t), allocatable :: last(:)
        integer :: i, ndev, dev, first_dev, team_size

        if (.not. cuda_euler_supported(si(1)%mode)) error stop &
            'native CUDA euler, midpoint and rk4 need quintic splines, euler of a '// &
            'Boozer field, midpoint of a Boozer, canonical flux, Meiss or Albert '// &
            'field and rk4 also of a splined VMEC field'
        call fill_field(field)
        controls%rmax = sympl_rmax
        controls%stop_kappa = sympl_stop_kappa
        controls%predictor = sympl_predictor
        controls%stop_rule = sympl_stop_rule
        controls%warning_mode = merge(1, 0, symplectic_newton_warning_mode)
        controls%scheme = 0
        if (si(1)%mode == MIDPOINT) controls%scheme = 1
        if (si(1)%mode == MIDPOINT .and. gpu_method /= 'midpoint64') controls%scheme = 3
        if (si(1)%mode == RK4) controls%scheme = 2

        ! last(it) is the number of steps up to the end of macro step it.
        allocate (last(ntimstep))
        last(1) = 0
        do i = 2, ntimstep
            last(i) = last(i - 1) + ntau_macro(i)
        end do

        ndev = cuda_native_device_count(npart, huge(1.0_dp))
        profile = 0.0_dp
        !$omp parallel num_threads(ndev) default(shared) if(ndev > 1) &
        !$omp&   private(dev, profile_d, first_dev, team_size)
        first_dev = 0
        team_size = 1
!$      first_dev = omp_get_thread_num()
!$      team_size = omp_get_num_threads()
        ! OpenMP may grant fewer threads than devices, so threads share them.
        do dev = first_dev, ndev - 1, team_size
            call cuda_native_select_device(dev, ndev)
            call trace_share(field, controls, dev + 1, ndev, si, f, last, loss_step, &
                             loss_time, zend, nfev, profile_d)
            !$omp critical (cuda_euler_team)
            profile = max(profile, profile_d)
            !$omp end critical (cuda_euler_team)
        end do
        !$omp end parallel
        if (present(profile_ms)) profile_ms = profile
    end subroutine trace_orbits_cuda_euler

    !> Trace the markers first, first + stride, ... on the current device.
    subroutine trace_share(field, controls, first, stride, si, f, last, loss_step, &
                           loss_time, zend, nfev, profile_ms)
        type(field_c_t), intent(in) :: field
        type(controls_c_t), intent(in) :: controls
        integer, intent(in) :: first, stride
        type(symplectic_integrator_t), intent(inout) :: si(:)
        type(field_can_t), intent(inout) :: f(:)
        integer(c_int64_t), intent(in) :: last(:)
        integer, intent(inout) :: loss_step(:), nfev(:)
        real(dp), intent(inout) :: loss_time(:), zend(:, :)
        real(c_double), intent(out) :: profile_ms(5)

        real(c_double), allocatable :: state(:, :)
        integer(c_int), allocatable :: istate(:, :), status(:)
        integer(c_int64_t), allocatable :: nfev64(:), stopped(:)
        integer(c_int64_t) :: nsteps
        integer :: i, k, n, ierr
        logical :: vpar_state

        n = (size(si) - first)/stride + 1
        nsteps = last(size(last))
        vpar_state = covariant_field() .and. si(1)%mode == RK4
        allocate (state(n, NSTATE), istate(n, 2), nfev64(n), stopped(n), status(n))
        do k = 1, n
            i = first + (k - 1)*stride
            state(k, 1:4) = si(i)%z
            if (vpar_state) state(k, 4) = f(i)%vpar
            state(k, 5) = si(i)%pthold
            state(k, 6) = f(i)%pth
            state(k, 7) = si(i)%dt
            state(k, 8) = si(i)%atol
            state(k, 9) = si(i)%rtol
            state(k, 10) = si(i)%warning_factor
            state(k, 11) = f(i)%mu
            state(k, 12) = f(i)%ro0
            state(k, 13) = si(i)%hist_dt
            state(k, 14:17) = si(i)%hist_z
            state(k, 18:21) = si(i)%hist_dz(:, 1)
            state(k, 22:25) = si(i)%hist_dz(:, 2)
            state(k, 26) = f(i)%Aph
            state(k, 27) = si(i)%energy
            istate(k, 1) = si(i)%ntau
            istate(k, 2) = si(i)%nhist
        end do

        ierr = simple_cuda_euler_trace(int(n, c_int), field, controls, state, istate, &
                                       nsteps, status, stopped, nfev64, profile_ms)
        if (ierr /= 0) then
            print *, 'simple_cuda_euler_trace: CUDA error ', ierr
            error stop 'trace_orbits_cuda_euler failed'
        end if

        do k = 1, n
            i = first + (k - 1)*stride
            si(i)%z = state(k, 1:4)
            si(i)%pthold = state(k, 5)
            if (vpar_state) then
                f(i)%vpar = state(k, 4)
                if (isw_field_type /= REFCOORDS) then
                    call eval_field(f(i), si(i)%z(1), si(i)%z(2), si(i)%z(3), 0)
                    si(i)%z(4) = f(i)%vpar*f(i)%hph + f(i)%Aph/f(i)%ro0
                end if
            else
                f(i)%pth = state(k, 6)
                f(i)%Aph = state(k, 26)
            end if
            si(i)%hist_dt = state(k, 13)
            si(i)%hist_z = state(k, 14:17)
            si(i)%hist_dz(:, 1) = state(k, 18:21)
            si(i)%hist_dz(:, 2) = state(k, 22:25)
            si(i)%nhist = istate(k, 2)
            zend(:, i) = si(i)%z
            nfev(i) = int(min(nfev64(k), int(huge(1), c_int64_t)))
            if (status(k) == SYMPLECTIC_STEP_OK) then
                loss_step(i) = size(last)
                loss_time(i) = nsteps*si(i)%dt
            else
                loss_step(i) = findloc(last >= stopped(k), .true., dim=1)
                loss_time(i) = stopped(k)*si(i)%dt
                if (status(k) == SYMPLECTIC_STEP_MAXITER .or. &
                    status(k) == SYMPLECTIC_STEP_LINEAR_SOLVE) &
                    loss_step(i) = -loss_step(i)
            end if
        end do
    end subroutine trace_share

    !> Generated Euler system and its auxiliary field quantities at n points;
    !> input(9, n) and output(21, n) as documented in simple_cuda_euler.h.
    subroutine cuda_euler_system_probe(n, input, output)
        integer, intent(in) :: n
        real(dp), intent(in) :: input(9, n)
        real(dp), intent(out) :: output(21, n)

        type(field_c_t) :: field
        integer :: ierr

        call fill_field(field)
        ierr = simple_cuda_euler_system_probe(int(n, c_int), field, input, output)
        if (ierr /= 0) then
            print *, 'simple_cuda_euler_system_probe: CUDA error ', ierr
            error stop 'cuda_euler_system_probe failed'
        end if
    end subroutine cuda_euler_system_probe

end module simple_cuda_euler
