module simple_cuda_euler
    ! Bridge to the direct-CUDA Euler, midpoint and Runge-Kutta tracer
    ! (simple_cuda_euler.cu) on the quintic splines of the Boozer, except for
    ! the Euler step the canonical flux and for the Runge-Kutta step also the Meiss, Albert
    ! or reference coordinate field.
    ! The particle state crosses as structure-of-arrays.
    use, intrinsic :: iso_c_binding, only: c_double, c_int, c_int64_t
    use, intrinsic :: iso_c_binding, only: c_size_t, c_ptr, c_loc, c_null_ptr
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use field_can_mod, only: field_can_t, eval_field => evaluate
    use field_can_meiss, only: spl_field_batch
    use field_can_albert, only: albert_loss_splines, Ath_norm
    use orbit_symplectic_base, only: symplectic_integrator_t, sympl_rmax
    use orbit_symplectic_base, only: sympl_predictor, sympl_stop_rule, MIDPOINT, RK4
    use orbit_symplectic_base, only: SYMPLECTIC_STEP_OK, SYMPLECTIC_STEP_MAXITER, &
                                     SYMPLECTIC_STEP_LINEAR_SOLVE
    use orbit_symplectic_base, only: sympl_stop_kappa, symplectic_newton_warning_mode
    use boozer_sub, only: boozer_state, get_boozer_batch_splines
    use get_can_sub, only: get_canflux_batch_splines
    use magfie_sub, only: BOOZER, CANFLUX, MEISS, ALBERT, REFCOORDS, refcoords_splines
    use new_vmec_stuff_mod, only: nper
    use interpolate, only: destroy_batch_splines_3d
    use velo_mod, only: isw_field_type
    use params, only: gpu_method
    use simple_cuda_native, only: cuda_native_device_count, cuda_native_select_device
!$  use omp_lib, only: omp_get_thread_num, omp_get_num_threads
    use batch_interpolate_types, only: BatchSplineData1D, BatchSplineData3D

    implicit none
    private

    public :: trace_orbits_cuda_euler, cuda_euler_supported, cuda_euler_system_probe

    integer, parameter :: NSTATE = 27
    type(BatchSplineData3D), target :: albert_splines

    type, bind(c) :: field_c_t
        type(c_ptr) :: aphi_coeff
        integer(c_size_t) :: aphi_count
        integer(c_int) :: aphi_num_points, aphi_periodic
        real(c_double) :: aphi_x_min, aphi_h_step
        type(c_ptr) :: bcov_coeff
        integer(c_size_t) :: bcov_count
        integer(c_int) :: bcov_num_points, bcov_periodic
        real(c_double) :: bcov_x_min, bcov_h_step
        type(c_ptr) :: field_coeff
        integer(c_size_t) :: field_count
        integer(c_int) :: field_num_points(3), field_periodic(3)
        real(c_double) :: field_x_min(3), field_h_step(3), field_inv_h_step(3)
        real(c_double) :: field_period(3)
        real(c_double) :: torflux, potential_slope
        integer(c_int) :: nper, kind
    end type field_c_t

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
        type(BatchSplineData1D), pointer :: aphi, bcov
        type(BatchSplineData3D), pointer :: field3d
        logical :: ready

        cuda_euler_supported = .false.
        if (isw_field_type == CANFLUX) then
            call get_canflux_batch_splines(aphi, field3d, ready)
            if (.not. ready .or. (mode /= MIDPOINT .and. mode /= RK4)) return
            cuda_euler_supported = aphi%order == 5 .and. all(field3d%order == 5)
            return
        end if
        if (covariant_field()) then
            call covariant_splines(field3d)
            if (.not. associated(field3d) .or. mode /= RK4) return
            cuda_euler_supported = all(field3d%order == 5)
            return
        end if
        if (isw_field_type /= BOOZER) return
        call get_boozer_batch_splines(aphi, bcov, field3d, ready)
        cuda_euler_supported = ready
        if (.not. ready) return
        cuda_euler_supported = aphi%order == 5 .and. aphi%num_quantities == 1
        cuda_euler_supported = cuda_euler_supported .and. bcov%order == 5 .and. &
                               bcov%num_quantities == 2
        cuda_euler_supported = cuda_euler_supported .and. all(field3d%order == 5) &
                               .and. field3d%num_quantities == 1
    end function cuda_euler_supported

    !> Fields whose Runge-Kutta state on the device is (x_1, x_2, x_3, v_par).
    logical function covariant_field()
        covariant_field = any(isw_field_type == [MEISS, ALBERT, REFCOORDS])
    end function covariant_field

    subroutine covariant_splines(splines)
        type(BatchSplineData3D), pointer, intent(out) :: splines

        select case (isw_field_type)
        case (MEISS)
            splines => spl_field_batch
        case (ALBERT)
            if (.not. allocated(albert_splines%coeff)) &
                call albert_loss_splines(albert_splines)
            splines => albert_splines
        case default
            splines => refcoords_splines()
        end select
    end subroutine covariant_splines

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
            'native CUDA euler, midpoint and rk4 need quintic splines of a Boozer '// &
            'field with one |B| quantity, midpoint and rk4 also take a canonical '// &
            'flux field and rk4 a Meiss, Albert or splined VMEC field'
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
        if (isw_field_type == ALBERT) call destroy_batch_splines_3d(albert_splines)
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

        n = (size(si) - first)/stride + 1
        nsteps = last(size(last))
        allocate (state(n, NSTATE), istate(n, 2), nfev64(n), stopped(n), status(n))
        do k = 1, n
            i = first + (k - 1)*stride
            state(k, 1:4) = si(i)%z
            if (covariant_field()) state(k, 4) = f(i)%vpar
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
            if (covariant_field()) then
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

    subroutine fill_field(field)
        use vector_potentail_mod, only: canflux_torflux => torflux
        type(field_c_t), intent(out) :: field
        type(BatchSplineData1D), pointer :: aphi, bcov
        type(BatchSplineData3D), pointer :: field3d
        logical :: ready

        field%bcov_coeff = c_null_ptr
        field%bcov_count = 0
        field%potential_slope = 0.0_dp
        field%kind = findloc([BOOZER, CANFLUX, MEISS, ALBERT, REFCOORDS], &
                             isw_field_type, dim=1) - 1
        if (covariant_field()) then
            call covariant_splines(field3d)
            field%aphi_coeff = c_null_ptr
            field%aphi_count = 0
            field%torflux = 0.0_dp
            field%potential_slope = Ath_norm
            field%nper = nper
            call fill_field_3d(field, field3d)
            return
        end if
        if (isw_field_type == CANFLUX) then
            call get_canflux_batch_splines(aphi, field3d, ready)
            field%torflux = canflux_torflux
            field%nper = nper
        else
            call get_boozer_batch_splines(aphi, bcov, field3d, ready)
            field%bcov_coeff = c_loc(bcov%coeff)
            field%bcov_count = size(bcov%coeff, kind=c_size_t)
            field%bcov_num_points = bcov%num_points
            field%bcov_periodic = merge(1, 0, bcov%periodic)
            field%bcov_x_min = bcov%x_min
            field%bcov_h_step = bcov%h_step
            field%torflux = boozer_state%torflux
            field%nper = boozer_state%nper
        end if

        field%aphi_coeff = c_loc(aphi%coeff)
        field%aphi_count = size(aphi%coeff, kind=c_size_t)
        field%aphi_num_points = aphi%num_points
        field%aphi_periodic = merge(1, 0, aphi%periodic)
        field%aphi_x_min = aphi%x_min
        field%aphi_h_step = aphi%h_step
        call fill_field_3d(field, field3d)
    end subroutine fill_field

    subroutine fill_field_3d(field, field3d)
        type(field_c_t), intent(inout) :: field
        type(BatchSplineData3D), pointer, intent(in) :: field3d

        field%field_coeff = c_loc(field3d%coeff)
        field%field_count = size(field3d%coeff, kind=c_size_t)
        field%field_num_points = field3d%num_points
        field%field_periodic = merge(1, 0, field3d%periodic)
        field%field_x_min = field3d%x_min
        field%field_h_step = field3d%h_step
        field%field_inv_h_step = field3d%inv_h_step
        field%field_period = field3d%period
    end subroutine fill_field_3d

end module simple_cuda_euler
