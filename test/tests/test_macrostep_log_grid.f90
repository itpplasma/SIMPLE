!> The outputs of a run lie at the requested times and do not change its steps.
program test_macrostep_log_grid
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use params, only: set_steps, ntimstep, macrostep_time_grid, tau, trace_time, rbig, &
                      fper, tcut, ntcut, dtaumin, n_microsteps_total, ntau_macro, &
                      kt_macro, output_time, output_fraction, outputs_until
    implicit none

    ! 1000.4 lengths of 1/64 of 2 pi R0, so that 1001 shorter steps are needed.
    integer, parameter :: STEPS = 64, OUTPUTS(4) = [2, 7, 100, 5000]
    integer, parameter :: NEEDED = 1001
    real(dp), parameter :: TWOPI = 2.0_dp*acos(-1.0_dp)
    integer :: i

    rbig = 500.0_dp
    fper = TWOPI
    tau = 1000.4_dp*TWOPI*rbig/STEPS
    trace_time = 1.0e-3_dp
    tcut = 0.5e-3_dp
    do i = 1, size(OUTPUTS)
        ntimstep = OUTPUTS(i)
        macrostep_time_grid = 'linear'
        call set_steps(STEPS)
        call check_schedule
        call check(maxval(abs(output_time - [(trace_time*(i - 1)/(ntimstep - 1), &
                      i=1, ntimstep)])) < 1.0e-13_dp*trace_time, 'linear output times')
        macrostep_time_grid = 'log'
        call set_steps(STEPS)
        call check_schedule
        if (ntimstep > 2) call check(abs((output_time(ntimstep) - &
                                          output_time(ntimstep - 1))/output_time(2) &
                             - 10.0_dp) < 1.0e-9_dp, 'last interval 10 times the first')
    end do
    print *, 'passed'

contains

    subroutine check_schedule
        integer :: k
        real(dp) :: position

        call check(n_microsteps_total == NEEDED, 'steps')
        call check(abs(dtaumin*NEEDED - tau) < 1.0e-12_dp*tau, 'step length')
        call check(ntcut == 501, 'step of the classification cut')
        call check(kt_macro(ntimstep) == NEEDED, 'last output at the last step')
        call check(output_fraction(ntimstep) == 0.0_dp, 'last output on a step')
        call check(sum(int(ntau_macro, 8)) == NEEDED, 'steps between the outputs')
        do k = 1, ntimstep
            position = output_time(k)/trace_time*NEEDED
            call check(output_fraction(k) >= 0.0_dp .and. output_fraction(k) < 1.0_dp, &
                       'part of a step')
            call check(abs(kt_macro(k) + output_fraction(k) - position) < 2.0e-6_dp, &
                       'position of an output')
            call check(outputs_until(position + 1.0e-5_dp) >= k, 'output reached')
            call check(outputs_until(position - 1.0e-5_dp) < k, 'output not reached')
        end do
    end subroutine check_schedule

    subroutine check(passed, name)
        logical, intent(in) :: passed
        character(*), intent(in) :: name

        if (passed) return
        print *, 'ntimstep = ', ntimstep, ' ', trim(macrostep_time_grid), ': ', name
        error stop 1
    end subroutine check

end program test_macrostep_log_grid
