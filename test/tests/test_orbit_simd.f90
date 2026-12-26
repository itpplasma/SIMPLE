!> The vectorised single-precision steps against the steps in double precision
!> (cpu_method='midpoint64') in one of the coordinates, with markers that start next to
!> the axis and that are lost. The second argument is midpoint or rk4. With the third
!> argument gpu, the same steps on the device.
program test_orbit_simd
    use, intrinsic :: iso_fortran_env, only: dp => real64
!$  use omp_lib, only: omp_set_num_threads
    use params, only: orbit_exit_code, confpart_trap, confpart_pass, cpu_method, &
                      gpu_mode, gpu_method, kt_macro, ntimstep
    use simple_api, only: simple_reset_config, simple_set_config, simple_init, &
                          simple_set_start, simple_trace, simple_get_results
    use simple_main, only: simd_tracing_applies
    implicit none

    integer, parameter :: N = 48, NAXIS = 8
    character(9), parameter :: FIELD(5) = &
                       ['flux     ', 'Boozer   ', 'Meiss    ', 'Albert   ', 'reference']
    integer, parameter :: INTEG_COORDS(5) = [0, 2, 3, 4, 5]

    type :: result_t
        real(dp) :: z(5, N), time(N)
        integer :: code(N)
        real(dp), allocatable :: confined(:)
    end type result_t

    type(result_t) :: double, vector, threads
    real(dp) :: start(5, N), distance, rounding
    integer :: k, i, failures
    character(9) :: coordinates
    character(8) :: method
    character(3) :: device

    failures = 0
    do i = 1, N
        start(1, i) = 0.75_dp
        start(2, i) = 2.399963_dp*i
        start(3, i) = 1.1_dp*i
        start(4, i) = 1.0_dp
        start(5, i) = -0.97_dp + 1.94_dp*modulo(0.618034_dp*i, 1.0_dp)
    end do
    start(1, :NAXIS) = 2.0e-3_dp
    start(5, :NAXIS) = sign(0.9_dp, start(5, :NAXIS))

    call get_command_argument(1, coordinates)
    call get_command_argument(2, method)
    call get_command_argument(3, device)
    k = findloc(FIELD, coordinates, dim=1)
    if (k == 0) error stop &
        'usage: test_orbit_simd.x flux|Boozer|Meiss|Albert|reference midpoint|rk4 [gpu]'
    call configure(INTEG_COORDS(k))
    call trace('midpoint64', 3, double)
    if (simd_tracing_applies()) call fail('midpoint64 took the vector path')
    call trace('midpoint', 3, vector)
    if (.not. simd_tracing_applies()) call fail('midpoint took the scalar path')
    call trace('midpoint', 1, threads)

    ! Independent rounding errors of the steps add up like a random walk.
    rounding = epsilon(1.0)*sqrt(real(kt_macro(ntimstep), dp))
    distance = difference(vector, double)
    print '(a,a,i4,a,es9.2,a,es9.2)', FIELD(k), ': lost', &
        count(double%code == 1), ', difference', distance, ', rounding', rounding
    if (count(double%code == 1) < 3) call fail('too few lost markers')
    if (any(vector%code /= double%code)) call fail('another exit code')
     if (any(vector%confined /= double%confined)) call fail('another confined fraction')
    if (distance > 4.0_dp*rounding) call fail('difference above the rounding error')
    if (any(vector%z /= threads%z) .or. any(vector%time /= threads%time)) &
        call fail('the result depends on the number of threads')
    if (failures > 0) error stop 'test_orbit_simd failed'

contains

    subroutine configure(coordinates)
        integer, intent(in) :: coordinates

        character(512) :: text
        character(256) :: message
        integer :: status

        call simple_reset_config
        write (text, '(a,i0,a,i0,a)') "&config netcdffile='wout.nc' integmode=", &
            merge(23, 3, method == 'rk4'), ' integ_coords=', coordinates, &
            ' npoiper2=256 trace_time=1d-3 ntimstep=21 contr_pp=-1d10'// &
            ' sbeg=0.75 deterministic=.true. /'
        call simple_set_config(text, status, message)
        if (status /= 0) error stop 'test_orbit_simd: configuration'
        call simple_init
    end subroutine configure

    subroutine trace(steps, nthreads, res)
        character(*), intent(in) :: steps
        integer, intent(in) :: nthreads
        type(result_t), intent(out) :: res

        real(dp) :: trap(N), perp(N)

!$      call omp_set_num_threads(nthreads)
        cpu_method = steps
        gpu_mode = merge('production', 'off       ', &
                         device == 'gpu' .and. steps == 'midpoint')
        gpu_method = method
        call simple_set_start(N, start)
        call simple_trace
        call simple_get_results(N, res%z, res%time, trap, perp)
        res%code = orbit_exit_code
        res%confined = confpart_trap + confpart_pass
    end subroutine trace

    !> Median over the markers of the difference in loss time or final radius.
    real(dp) function difference(a, b)
        type(result_t), intent(in) :: a, b
        real(dp) :: d(N), x
        integer :: i, j

        d = merge(abs(a%time - b%time)/b%time, abs(a%z(1, :) - b%z(1, :)), b%code == 1)
        do i = 2, N
            x = d(i)
            do j = i - 1, 1, -1
                if (d(j) <= x) exit
                d(j + 1) = d(j)
            end do
            d(j + 1) = x
        end do
        difference = d(N/2)
    end function difference

    subroutine fail(message)
        character(*), intent(in) :: message
        print '(4a)', ' FAIL ', FIELD(k), ': ', message
        failures = failures + 1
    end subroutine fail

end program test_orbit_simd
