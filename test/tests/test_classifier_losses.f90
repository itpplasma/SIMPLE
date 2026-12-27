!> The classifier finds the losses of the normal trace at the same times. Markers that
!> leave the plasma end in the step across s = 1, where the midpoint rule can fail. Most
!> of the 5000 output intervals, among them the first, contain no step.
program test_classifier_losses
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use simple_api, only: simple_read_config, simple_set_config, simple_init, &
                          simple_sample, simple_trace, simple_classify
    use params, only: orbit_exit_code, times_lost, dtaumin, v0, ORBIT_EXIT_LCFS, &
                      ORBIT_EXIT_COMPLETED, ORBIT_EXIT_NUMERICAL_DOMAIN, ntau_macro
    implicit none

    integer, parameter :: MARKERS = 128
    character(1024) :: wout
    character(256) :: message
    integer :: unit, status, i, lost
    integer :: trace_code(MARKERS)
    real(dp) :: starts(5, MARKERS), trace_time(MARKERS)

    call get_command_argument(1, wout)
    open (newunit=unit, file='simple.in', status='replace')
    write (unit, '(a)') '&config', 'trace_time = 5d-5', 'ntestpart = 128', &
        'n_output_times = 5000', 'steps_per_turn = 256', 'sbeg = 0.6d0', &
        "field_input = '"//trim(wout)//"'", "integ_coords = 'flux'", &
        "integrator = 'midpoint'", 'deterministic = .true.', '/'
    close (unit)
    call simple_read_config('simple.in', status, message)
    if (status /= 0) error stop trim(message)
    call simple_init()
    call simple_sample(MARKERS, starts)
    call simple_trace()
    trace_code = orbit_exit_code(1:MARKERS)
    trace_time = times_lost(1:MARKERS)

    call simple_set_config('&config fast_class = .true., nturns = 8, tcut = -1d0 /', &
                           status, message)
    if (status /= 0) error stop trim(message)
    call simple_classify()

    if (ntau_macro(2) /= 0) error stop 'the first output interval has a step'
    lost = count(trace_code == ORBIT_EXIT_LCFS)
    print *, 'lost in the trace and in the classifier:', lost, &
        count(orbit_exit_code(1:MARKERS) == ORBIT_EXIT_LCFS)
    if (lost < 10) error stop 'too few losses for this test'
    if (any(orbit_exit_code(1:MARKERS) >= ORBIT_EXIT_NUMERICAL_DOMAIN)) &
        error stop 'the classifier left losses unresolved'
    do i = 1, MARKERS
        if ((trace_code(i) == ORBIT_EXIT_LCFS) .neqv. &
            (orbit_exit_code(i) == ORBIT_EXIT_LCFS)) error stop 'other markers are lost'
        if (trace_code(i) == ORBIT_EXIT_COMPLETED .and. &
            abs(times_lost(i) - trace_time(i)) > 1.0e-12_dp*trace_time(i)) &
            error stop 'a confined marker was not traced to the end'
        ! The classifier gives the time of the last whole step before the loss.
        if (trace_code(i) == ORBIT_EXIT_LCFS .and. &
            abs(times_lost(i) - trace_time(i)) > 1.01_dp*dtaumin/v0) then
            print *, i, times_lost(i), trace_time(i), dtaumin/v0
            error stop 'other loss time'
        end if
    end do
end program test_classifier_losses
