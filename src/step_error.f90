!> Number of steps of a run, and the losses that depend on it.
module step_error
    use neo_random, only: random_number
    use util, only: twopi
    use simple, only: init_sympl, init_fo, tracer_t
    use orbit_kernel_types, only: NO_COLLISIONS
    use simple_mpi, only: mpi_rank, mpi_ranks, mpi_is_root, mpi_owned_count, &
                          mpi_sum_r64, mpi_reduce_sum_r64
    use field_can_mod, only: ref_to_integ
    use params, only: swcoll, ntestpart, startmode, dtaumin, v0, confpart_pass, &
                      confpart_trap, unresolved_orbits, times_lost, orbit_exit_code, &
                      boundary_event_radial_residual, boundary_event_time_width, &
                      integmode, relerr, trace_time, zstart, zend, ntimstep, &
                      output_time, orbit_model, gc_rk4_general, loss_tau, &
                      max_weighted_loss, ORBIT_GC, ORBIT_CPP_BORIS, &
                      ORBIT_EXIT_COMPLETED, ORBIT_EXIT_LCFS, ORBIT_EXIT_WALL, &
                      ORBIT_EXIT_SKIPPED, radial_electric_potential_slope
    use progress_monitor, only: progress_init
    use orbit_tracer, only: gc_marker_t, fo_marker_t
    use restart_mod, only: particle_done, restore_confined_counts
    use orbit_symplectic_base, only: RK4
    use run_collisions, only: set_collision_interval
    use run_method, only: fixed_step_method, simd_tracing_applies, &
                          fo_simd_tracing_applies, whole_traces_suffice
    use marker_state, only: general_marker, general_coordinates, take_marker, &
                            to_standard_z_coordinates
    use scalar_trace, only: weighted_loss
    use vector_trace, only: trace_parallel, worker_t, last_started

    implicit none

    private
    public :: accepted_error, markers_to_repeat, losses_comparable, &
              finer_steps_taken, losses_of_run, compare_losses, &
              check_guiding_centre_step, check_full_orbit_markers, losses_t

    integer, parameter :: dp = kind(1.0d0)

    !> RK45 compares the error of a step, of fifth order in its length, with the tolerance.
    real(dp), parameter :: HALF_STEPS = 2.0_dp**5

    !> The run restores the energy after every explicit step. A relative energy error then
    !> leaves a shift in s of rho R/(iota a**2) times the error, with the gyroradius rho and
    !> the radii R and a: 0.46 in a quasi-axisymmetric reactor with iota = 0.42, less at a
    !> higher iota.
    real(dp), parameter :: SHIFT = 0.5_dp

    !> Fewest steps of the explicit methods per path length 2 pi R0. With fewer, passing
    !> alphas sample the ripple of the field at the same phase in every step, and the radial
    !> drift does not average out, whatever the order of the method
    !> (docs/reference/numerical-settings.md).
    integer, parameter :: FEWEST_EXPLICIT = 16

    !> Fewest intervals of the methods whose tolerance sets the steps.
    integer, parameter :: FEWEST_INTERVALS = 4

    !> The markers of a short trace that measures the energy error of a step.
    type, extends(worker_t) :: pilot_t
    contains
        procedure :: next => next_pilot
        procedure :: finish => finish_pilot
        procedure :: stopped => pilot_ends
    end type pilot_t

    type pilot_marker_t
        integer :: index
        real(dp) :: energy_start, energy
        type(gc_marker_t) :: gc
        type(fo_marker_t) :: fo
    end type pilot_marker_t

    !> Losses of a complete run, kept while a comparison traces markers again.
    type :: losses_t
        real(dp), allocatable :: time(:), end(:, :), passing(:), trapped(:)
        integer, allocatable :: code(:), unresolved(:)
    contains
        procedure :: restore => restore_losses
    end type losses_t
    type(pilot_marker_t), allocatable, save :: pilot_marker(:)

    !> False for the markers that have left the plasma.
    logical, allocatable, save :: pilot_on(:)
    logical, save :: pilot_from_start

    !> Steps of the current stage.
    integer(8), save :: pilot_steps
    ! Error of the bounce frequency of each marker in its last trace.
    real(dp), allocatable, save :: bounce_part(:)

contains

    !> Fewest steps per path length 2 pi R0 of the midpoint rule for guiding centres.
    integer function midpoint_steps() result(steps)
        use gc_step_check, only: bounce_phases, steps_for_bounce, steps_for_separation
        use new_vmec_stuff_mod, only: nper, rmajor
        real(dp) :: error, turn
        real(dp), allocatable :: phase(:)

        error = accepted_error()
        turn = twopi*1d2*rmajor
        phase = bounce_phases(zstart(:, pilot_indices(error)), 1d2*rmajor, turn, &
                              spread=.true.)
        steps = max(steps_for_separation(nper, turn, error), &
                    steps_for_bounce(phase, error))
    end function midpoint_steps

    !> Fewest steps per path length 2 pi R0 of the explicit methods for guiding centres: the
    !> mean error of the bounce frequency and of the shift that the restored energy leaves
    !> over the trace time stay below the accepted error.
    integer function explicit_steps(method) result(steps)
        use explicit_tables, only: frequency_error, energy_rate
        use gc_step_check, only: bounce_phases
        use new_vmec_stuff_mod, only: rmajor
        character(*), intent(in) :: method
        real(dp), parameter :: SHORTEST = 1.0e-4_dp
        real(dp) :: error, turn, turns
        real(dp), allocatable :: phase(:)
        integer :: below, middle

        error = accepted_error()
        turn = twopi*1d2*rmajor
        turns = trace_time*v0/turn
        phase = bounce_phases(zstart(:, pilot_indices(error)), 1d2*rmajor, turn, &
                              spread=.true.)
        steps = 1
        do while (mean_error(steps) > error)
            steps = 2*steps
        end do
        below = steps/2
        do while (steps - below > 1)
            middle = below + (steps - below)/2
            if (mean_error(middle) > error) then
                below = middle
            else
                steps = middle
            end if
        end do

    contains

        real(dp) function mean_error(n)
            integer, intent(in) :: n
            real(dp) :: y(size(phase))

            y = max(phase/n, SHORTEST)
            mean_error = sum(min(1.0_dp, frequency_error(method, y) + &
                                 SHIFT*turns*phase*energy_rate(method, y)))/size(y)
        end function mean_error
    end function explicit_steps

    !> Steps per path length 2 pi R0 of a run with npoiper2 = 0: at least min_steps, and as
    !> many as the energy of the markers needs.
    integer function automatic_steps(min_steps) result(steps)
        use orbit_tracer, only: orbit_tracer_t
        use params, only: allow_poor_equilibrium, DEFAULT_STEPS, ntv_tally, &
                          set_steps
        integer, intent(in) :: min_steps
        ! A passing particle then moves by at most 1/5 of a radian around the torus per step.
        integer, parameter :: FEWEST = 32
        real(dp), parameter :: INCREASE = 1.2_dp
        ! A few markers carry most of the energy change, so the pilot can miss part of it.
        real(dp), parameter :: MARGIN = 0.5_dp
        ! 1.2**20 = 38 times as many steps resolve every field that the grid resolves.
        integer, parameter :: PILOTS = 21
        real(dp) :: error, change(PILOTS)
        type(orbit_tracer_t), target :: tracer
        logical :: vector
        integer :: first, i, given(PILOTS)
        character(300) :: message

        error = accepted_error()
        call create_pilot_tracer(tracer, vector)
        first = max(min_steps, merge(FEWEST_EXPLICIT, FEWEST, &
                                     vector .and. tracer%explicit))
        ! Walls are hit between two steps, and classifiers and tallies count single steps.
        if (.not. whole_traces_suffice() .or. startmode == 8 .or. ntv_tally) &
            first = max(first, DEFAULT_STEPS)
        steps = first
        if (radial_electric_potential_slope /= 0.0_dp) return
        do i = 1, PILOTS
            given(i) = steps
            call set_steps(steps)
            change(i) = pilot_energy_change(error, tracer, vector)
            print '(a,i0,a,es8.1)', &
                ' Pilot: energy change of the markers with steps_per_turn = ', steps, &
                ', mean at the end of the run: ', change(i)
            if (change(i) <= MARGIN*error) return
            steps = ceiling(INCREASE*steps)
        end do

        ! More steps do not help where the grid does not resolve the field.
        steps = given(findloc(change <= 2.0_dp*minval(change), .true., dim=1))
        call set_steps(steps)
        if (minval(change) <= error) return
        write (message, '(a,f0.4,a)') &
            'The grid does not resolve the field for about ', &
            minval(change), ' of the markers at any step. Increase multharm or use '// &
            'integ_coords = ''boozer'' (docs/reference/numerical-settings.md)'
        if (.not. allow_poor_equilibrium) error stop trim(message)
        print '(a)', ' WARNING: '//trim(message)
    end function automatic_steps

    !> Markers of the pilot, spread over all markers. An error that none of n markers shows
    !> affects less than the fraction 3/n of all at a confidence of 95 %, which is at most the
    !> accepted error.
    pure function pilot_indices(error) result(indices)
        real(dp), intent(in) :: error
        integer, allocatable :: indices(:)
        integer :: count, i

        count = min(ntestpart, ceiling(3.0_dp/error))
        indices = [(1 + int((i - 1)*int(ntestpart, 8)/count), i=1, count)]
    end function pilot_indices

    !> Mean relative energy change by the steps at the end of the run, from a short trace of
    !> some of its markers without collisions. A marker counts as at most 1, a wrong one.
    !>
    !> Steps in resonance with harmonics of the field scatter the energy. The mean square
    !> over the pitch grows at most linearly with time, and the bounded oscillation of the
    !> other steps does not grow. RK4 loses energy at a constant rate.
    real(dp) function pilot_energy_change(error, tracer, vector) result(change)
        use orbit_tracer, only: orbit_tracer_t
        use params, only: dtaumin
        use new_vmec_stuff_mod, only: rmajor
        real(dp), intent(in) :: error
        type(orbit_tracer_t), target, intent(in) :: tracer
        logical, intent(in) :: vector
        ! Part of the steps of the run that one pilot takes.
        real(dp), parameter :: SHARE = 0.01_dp
        real(dp), parameter :: FEWEST_TURNS = 10.0_dp
        integer, parameter :: STAGES = 3
        real(dp) :: length, path, mean, before, growth
        integer :: count, stage
        integer(8) :: steps
        integer, allocatable :: indices(:)

        indices = pilot_indices(error)
        count = size(indices)
        path = trace_time*v0
        length = max(SHARE*path*ntestpart/count, FEWEST_TURNS*twopi*1d2*rmajor)
        length = min(length, path)
        if (allocated(pilot_marker)) deallocate (pilot_marker, pilot_on)
        allocate (pilot_marker(count), pilot_on(count))
        pilot_marker%index = indices
        pilot_marker%energy = 0.0_dp
        pilot_on = .true.
        mean = 0.0_dp
        steps = 0
        do stage = 1, STAGES
            ! Stages end at 1/4, 1/2 and all of the pilot.
            pilot_steps = nint(length/dtaumin/2.0_dp**(STAGES - stage), 8)
            pilot_steps = max(1_8, pilot_steps - steps)
            call trace_pilot(stage == 1, tracer, vector)
            before = mean
            mean = sum(wrong_part(pilot_marker%energy/pilot_marker%energy_start))/count
            change = mean
            if (mean > error) then
                ! Compared with the other pilots if none meets the accepted error.
                change = max(mean, at_the_end(mean, steps + pilot_steps))
                return
            end if
            if (stage == 1) then
                steps = pilot_steps
                cycle
            end if
            growth = max(0.0_dp, mean**2 - before**2)/pilot_steps
            steps = steps + pilot_steps
            if (fixed_step_method() == RK4) then
                change = at_the_end(mean, steps)
            else
                change = sqrt(mean**2 + growth*max(0.0_dp, path/dtaumin - steps))
            end if
        end do

    contains

        !> The change of a pilot with the given steps at the end of the run, linear in time
        !> for explicit steps and like a random walk for the others.
        real(dp) function at_the_end(mean, steps)
            real(dp), intent(in) :: mean
            integer(8), intent(in) :: steps

            if (fixed_step_method() == RK4) then
                at_the_end = mean*path/(steps*dtaumin)
                if (vector) at_the_end = SHIFT*at_the_end
            else
                at_the_end = mean*sqrt(path/(steps*dtaumin))
            end if
        end function at_the_end
    end function pilot_energy_change

    !> The vectorised steps for the pilot. exists is false if the field has none.
    subroutine create_pilot_tracer(tracer, exists)
        use orbit_symplectic_base, only: sympl_rmax
        use orbit_tracer, only: orbit_tracer_t, create_gc_tracer
        use orbit_fo_tracer, only: create_fo_tracer
        type(orbit_tracer_t), target, intent(out) :: tracer
        logical, intent(out) :: exists

        exists = simd_tracing_applies() .or. fo_simd_tracing_applies()
        if (.not. exists) return
        if (orbit_model == ORBIT_GC) then
            call create_gc_tracer(tracer, sympl_rmax, fixed_step_method() == RK4, &
                                  NO_COLLISIONS, exists)
            ! Restoring the energy would hide the error of the explicit steps.
            tracer%gc%restores_energy = 0
        else
            call create_fo_tracer(tracer, orbit_model == ORBIT_CPP_BORIS, &
                                  NO_COLLISIONS, exists)
        end if
    end subroutine create_pilot_tracer

    subroutine trace_pilot(from_start, tracer, vector)
        use orbit_tracer, only: orbit_tracer_t, trace_on_lanes, lanes
        logical, intent(in) :: from_start, vector
        type(orbit_tracer_t), target, intent(in) :: tracer
        type(pilot_t) :: worker
        integer(8) :: left

        pilot_from_start = from_start
        last_started = 0
        !$omp parallel private(worker, left)
        allocate (worker%orbit(lanes), worker%marker(lanes), worker%recoveries(lanes))
        allocate (worker%gc(lanes), worker%fo(lanes))
        if (vector) then
            call trace_on_lanes(tracer, worker)
        else
            do
                left = worker%next(1)
                if (left == 0) exit
                do while (left > 0)
                    if (.not. worker%step(1)) exit
                    left = left - 1
                end do
                call worker%finish(1, pilot_steps - left)
            end do
        end if
        !$omp end parallel
    end subroutine trace_pilot

    !> For the cost n N of n markers with N steps the error is smallest if the bias, as
    !> 1/N**2, is half the statistical error sqrt(f (1 - f)/n) <= 1/(2 sqrt(n)).
    real(dp) function accepted_error() result(error)
        use params, only: step_error

        error = step_error
        if (error <= 0.0_dp) error = 0.25_dp/sqrt(real(ntestpart, dp))
    end function accepted_error

    !> Relative energy change of a marker without collisions from the ratio of its energies.
    !> A marker without a finite energy or with a larger change counts as 1, a wrong marker.
    elemental real(dp) function wrong_part(ratio)
        real(dp), intent(in) :: ratio

        wrong_part = 1.0_dp
        if (abs(ratio - 1.0_dp) < 1.0_dp) wrong_part = abs(ratio - 1.0_dp)
    end function wrong_part

    !> Without collisions the energy is constant, so its change measures the error of the
    !> steps in this field, whatever the field is. If the loss probability of a marker changes
    !> by at most C >= 1 times its relative change of energy, the losses change by at most C
    !> times the mean of wrong_part over the markers. The bounce frequencies count at the end
    !> points, a sample of the places where the markers stay, or at the birth of a lost one.
    !>
    !> If a run that chose its steps itself exceeds the accepted error, the markers whose own
    !> error exceeds it are traced again with twice the steps, which this prepares and returns
    !> true. It stops where that does not halve the mean, since the steps are not the cause.
    logical function markers_to_repeat() result(repeat)
        use gc_step_check, only: bounce_error, bounce_phases
        use params, only: dtaumin, npoiper2, ORBIT_EXIT_NUMERICAL_DOMAIN, restart
        use new_vmec_stuff_mod, only: rmajor
        use orbit_symplectic_base, only: MIDPOINT
        real(dp) :: change, bounce, error, traced, turn
        real(dp), allocatable :: energy_part(:), now(:), z(:, :)
        logical, allocatable :: fresh(:)
        integer, allocatable :: indices(:)
        real(dp), save :: last = huge(1.0_dp)
        integer :: i, steps

        repeat = .false.
        if (swcoll .or. radial_electric_potential_slope /= 0.0_dp) return
        indices = [(i, i=mpi_rank + 1, ntestpart, mpi_ranks)]
        indices = pack(indices, orbit_exit_code(indices) /= ORBIT_EXIT_SKIPPED &
                       .and. zstart(4, indices) > 0.0_dp)
        traced = mpi_sum_r64(real(size(indices), dp))
        if (traced == 0.0_dp) return
        error = accepted_error()
        turn = twopi*1d2*rmajor
        steps = nint(turn/dtaumin)

        energy_part = wrong_part((zend(4, indices)/zstart(4, indices))**2)
    where (orbit_exit_code(indices) >= ORBIT_EXIT_NUMERICAL_DOMAIN) energy_part = 1.0_dp
        change = mpi_sum_r64(sum(energy_part))/traced
        if (mpi_is_root()) print '(a,es8.1)', &
            ' Energy change of the markers by the steps, mean: ', change

      if (.not. allocated(bounce_part)) allocate (bounce_part(ntestpart), source=0.0_dp)
        if (npoiper2 == 0 .and. orbit_model == ORBIT_GC .and. &
            fixed_step_method() == MIDPOINT) then
            z = zstart(:, indices)
            do i = 1, size(indices)
                if (orbit_exit_code(indices(i)) == ORBIT_EXIT_COMPLETED) &
                    z(:, i) = zend(:, indices(i))
            end do
            ! Only the markers of the last trace took the present steps.
            fresh = [(.true., i=1, size(indices))]
            if (allocated(particle_done)) fresh = .not. particle_done(indices)
            now = bounce_error(bounce_phases(z, 1d2*rmajor, turn, spread=.false.)/steps)
            bounce_part(indices) = merge(now, bounce_part(indices), fresh)
        end if
        bounce = mpi_sum_r64(sum(bounce_part(indices)))/traced
        if (max(change, bounce) <= error) return

        repeat = steps_are_automatic() .and. orbit_model == ORBIT_GC &
                 .and. .not. restart .and. whole_traces_suffice() &
                 .and. max_weighted_loss >= 1.0_dp &
                 .and. max(change, bounce) <= 0.5_dp*last
        last = max(change, bounce)
        if (.not. repeat) then
            if (mpi_is_root()) print '(a,es8.1,a)', &
                ' WARNING: the error of the steps exceeds the accepted', error, &
                ' (docs/reference/numerical-settings.md)'
            return
        end if
        if (.not. allocated(particle_done)) allocate (particle_done(ntestpart))
        particle_done = .false.
        particle_done(indices) = &
            .not. (change > error .and. energy_part > error) .and. &
            .not. (bounce > error .and. bounce_part(indices) > error)
        call refine_steps
        call forget_unfinished_markers
        if (mpi_is_root()) print '(a,2es8.1,a,es8.1,a)', &
            ' The errors of energy and bounce frequency', change, bounce, &
            ' exceed the accepted ', error, &
            ', tracing the wrong markers again with '//present_accuracy()
    end function markers_to_repeat

    !> Whether compare_losses describes the losses of this run.
    logical function losses_comparable()
        use params, only: check_losses, restart
        !> Fewer markers have a statistical error above 5 %.
        integer, parameter :: FEWEST_MARKERS = 100

        losses_comparable = check_losses .and. ntestpart >= FEWEST_MARKERS .and. &
                            orbit_model == ORBIT_GC .and. .not. swcoll .and. &
                            radial_electric_potential_slope == 0.0_dp .and. &
                            .not. restart .and. whole_traces_suffice() .and. &
                            max_weighted_loss >= 1.0_dp
    end function losses_comparable

    !> Doubles the steps, after the output is written, and writes by how much this changes the
    !> lost fraction. No model of the error enters. Half the steps would be cheaper, but the
    !> losses can grow by 20 % there while the error of the run is 0.1 %.
    !>
    !> A run that chose its steps itself takes the finer ones for all markers if the change
    !> exceeds both the accepted error and twice its own standard error. The result is then
    !> true, and the output has to be written again.
    logical function finer_steps_taken(norb) result(taken)
        type(tracer_t), intent(inout) :: norb
        !> The error falls at least fourfold each time. More doublings do not help.
        integer, parameter :: MOST_DOUBLINGS = 3
        integer, save :: doublings = 0
        logical, allocatable :: traced(:)
        logical :: large
        character(32) :: cause
        type(losses_t) :: kept

        taken = .false.
        if (.not. losses_comparable()) return
        kept = losses_of_run()
        call refine_steps
        cause = 'twice the steps'
        if (tolerance_sets_steps()) cause = 'a smaller tolerance'
        call compare_losses(norb, 'loss_error.dat', trim(cause), traced, large)
        if (large .and. &
            (.not. steps_are_automatic() .or. doublings == MOST_DOUBLINGS)) then
            if (mpi_is_root()) print '(a)', &
                ' WARNING: the steps change the losses by more than the accepted error'
            large = .false.
        end if
        if (.not. large) then
            call kept%restore
            call coarsen_steps
            call print_accuracy
            return
        end if
        doublings = doublings + 1
        taken = .true.
        if (mpi_is_root()) print '(a)', &
            ' This exceeds the accepted error, all markers take '//present_accuracy()
        particle_done = traced
        call forget_unfinished_markers
        call trace_parallel(norb)
    end function finer_steps_taken

    !> RK45 chooses each step from the tolerance.
    logical function tolerance_sets_steps()
        use orbit_symplectic_base, only: RK45

        ! integmode = -1 is RK45 as well.
        tolerance_sets_steps = fixed_step_method() <= RK45 .or. canonical_tolerance()
    end function tolerance_sets_steps

    !> Adaptive methods for the canonical equations.
    logical function canonical_tolerance()
        use orbit_symplectic_base, only: RADAU15, GBS16, CASHKARP45, TDRK24A

        canonical_tolerance = any(fixed_step_method() == &
                                  [RADAU15, GBS16, CASHKARP45, TDRK24A])
    end function canonical_tolerance

    logical function steps_are_automatic()
        use params, only: automatic_relerr, npoiper2

        steps_are_automatic = npoiper2 == 0
        if (tolerance_sets_steps()) steps_are_automatic = automatic_relerr
    end function steps_are_automatic

    function present_accuracy() result(text)
        use params, only: relerr, steps_per_turn
        character(:), allocatable :: text
        character(32) :: buffer

        if (tolerance_sets_steps()) then
            write (buffer, '(a,es7.1)') 'relerr = ', relerr
        else
            write (buffer, '(a,i0)') 'steps_per_turn = ', steps_per_turn
        end if
        allocate (text, source=trim(buffer))
    end function present_accuracy

    !> What a user needs for a more accurate run of the same markers.
    subroutine print_accuracy
        if (.not. mpi_is_root()) return
        print '(a)', ' The losses are those with '//present_accuracy()
        call refine_steps
        print '(3a)', ' To check them, trace the same start.dat with start = ''file''', &
            ' and ', present_accuracy()
        call coarsen_steps
    end subroutine print_accuracy

    !> Half the steps, for RK45 by the tolerance.
    subroutine refine_steps
        use params, only: relerr, set_steps, steps_per_turn

        if (tolerance_sets_steps()) then
            relerr = relerr/HALF_STEPS
        else
            call set_steps(2*steps_per_turn)
        end if
    end subroutine refine_steps

    subroutine coarsen_steps
        use params, only: relerr, set_steps, steps_per_turn

        if (tolerance_sets_steps()) then
            relerr = relerr*HALF_STEPS
        else
            call set_steps(steps_per_turn/2)
        end if
    end subroutine coarsen_steps

    type(losses_t) function losses_of_run() result(kept)
        kept%time = times_lost
        kept%end = zend
        kept%code = orbit_exit_code
        kept%passing = confpart_pass
        kept%trapped = confpart_trap
        kept%unresolved = unresolved_orbits
    end function losses_of_run

    subroutine restore_losses(self)
        class(losses_t), intent(in) :: self

        times_lost = self%time
        zend = self%end
        orbit_exit_code = self%code
        confpart_pass = self%passing
        confpart_trap = self%trapped
        unresolved_orbits = self%unresolved
    end subroutine restore_losses

    !> Traces markers again with other steps or another field, which the caller has set, and
    !> writes the change of the lost fraction. It is large if it exceeds both the accepted
    !> error and twice its own standard error.
    !>
    !> All lost and unresolved markers are traced again, since they take little time and most
    !> changes are among the late losses, but only a random part of the confined ones. Each
    !> of these stands for 1/CONFINED_PART markers, which makes the sums unbiased.
    subroutine compare_losses(norb, file, cause, chosen, large)
        use params, only: ORBIT_EXIT_NUMERICAL_DOMAIN
        type(tracer_t), intent(inout) :: norb
        character(*), intent(in) :: file, cause
        !> Markers that were traced again.
        logical, allocatable, intent(out) :: chosen(:)
        logical, intent(out) :: large
        real(dp), parameter :: CONFINED_PART = 0.2_dp
        real(dp) :: total, spread, weight
        logical, allocatable :: lost(:), traced(:), wrong(:)
        real(dp), allocatable :: draw(:), before(:), time(:)
        !> Markers lost and unresolved before and now.
        real(dp), dimension(ntimstep) :: lost_old, wrong_old, lost_new, wrong_new
        real(dp), dimension(ntimstep) :: fraction, change, variance, unresolved
        integer :: i, new, never

        ! The counts of all ranks, which only root has.
        wrong_old = unresolved_orbits
        lost_old = ntestpart - wrong_old - confpart_pass - confpart_trap
        traced = [(modulo(i - 1, mpi_ranks) == mpi_rank, i=1, ntestpart)] .and. &
                 orbit_exit_code /= ORBIT_EXIT_SKIPPED
        lost = traced .and. orbit_exit_code == ORBIT_EXIT_LCFS
        wrong = traced .and. orbit_exit_code >= ORBIT_EXIT_NUMERICAL_DOMAIN
        before = merge(times_lost, huge(1.0_dp), lost)
        time = output_time
        allocate (draw(ntestpart))
        call random_number(draw)
        chosen = traced .and. (lost .or. wrong .or. draw < CONFINED_PART)
        particle_done = .not. chosen
        call forget_unfinished_markers
        call trace_parallel(norb)

        lost_new = 0.0_dp
        wrong_new = 0.0_dp
        variance = 0.0_dp
        never = ntimstep + 1
        do i = 1, ntestpart
            if (.not. chosen(i)) cycle
            weight = 1.0_dp
            if (.not. (lost(i) .or. wrong(i))) weight = 1.0_dp/CONFINED_PART
            new = never
            if (orbit_exit_code(i) == ORBIT_EXIT_LCFS) then
                new = first_not_before(times_lost(i))
                call add(lost_new, new, never, weight)
            else if (orbit_exit_code(i) >= ORBIT_EXIT_NUMERICAL_DOMAIN) then
                ! Unresolved markers have no time, see below.
                new = 1
                call add(wrong_new, new, never, weight)
            end if
            ! The part of the run in which the state of the marker differs.
            if (lost(i)) then
                call add(lost_new, first_not_before(before(i)), never, -1.0_dp)
                call add(variance, first_not_before(before(i)), new, 1.0_dp)
            else if (.not. wrong(i)) then
                call add(variance, new, never, weight**2)
            else if (orbit_exit_code(i) < ORBIT_EXIT_NUMERICAL_DOMAIN) then
                call add(variance, 1, never, 1.0_dp)
            end if
        end do
        call mpi_reduce_sum_r64(lost_new, ntimstep)
        call mpi_reduce_sum_r64(wrong_new, ntimstep)
        ! The time dependence without the weights.
        unresolved = unresolved_orbits
        call mpi_reduce_sum_r64(unresolved, ntimstep)
        wrong_new = wrong_new*unresolved/max(unresolved(ntimstep), 1.0_dp)
        call mpi_reduce_sum_r64(variance, ntimstep)
        lost_new = lost_old + lost_new
        fraction = lost_old/max(ntestpart - wrong_old, 1.0_dp)
        change = lost_new/max(ntestpart - wrong_new, 1.0_dp) - fraction
        ! Counts of rare changes are Poisson distributed. At least one stands for none.
        variance = max(variance, 1.0_dp/CONFINED_PART**2) &
                   /max(ntestpart - max(wrong_old, wrong_new), 1.0_dp)**2
        if (mpi_is_root()) &
            call write_loss_error(file, cause, time, fraction, change, sqrt(variance))
        ! Only root has the sums over all ranks.
        total = mpi_sum_r64(merge(change(ntimstep), 0.0_dp, mpi_is_root()))
        spread = sqrt(mpi_sum_r64(merge(variance(ntimstep), 0.0_dp, mpi_is_root())))
        large = abs(total) > max(accepted_error(), 2.0_dp*spread)

    contains

        !> First macrostep at or after the time t, which lies within the run.
        pure integer function first_not_before(t) result(high)
            real(dp), intent(in) :: t
            integer :: low, middle

            low = 0
            high = ntimstep
            do while (high - low > 1)
                middle = (low + high)/2
                if (time(middle) >= t) then
                    high = middle
                else
                    low = middle
                end if
            end do
        end function first_not_before

        !> Adds a number between two macrosteps, whichever comes first.
        pure subroutine add(count, one, other, number)
            real(dp), intent(inout) :: count(:)
            integer, intent(in) :: one, other
            real(dp), intent(in) :: number
            integer :: first, last

            first = min(one, other)
            last = max(one, other) - 1
            count(first:last) = count(first:last) + number
        end subroutine add
    end subroutine compare_losses

    !> Statistical error of the lost fraction over time, its change by the given cause and
    !> the standard error of this change.
    subroutine write_loss_error(file, cause, time, lost, change, spread)
        use netcdf_results_output, only: keep_loss_error
        character(*), intent(in) :: file, cause
        real(dp), intent(in) :: time(:), lost(:), change(:), spread(:)
        !> Two-sided 95 % of the normal distribution.
        real(dp), parameter :: Z = 1.959963984540054_dp
        real(dp) :: n, middle, width
        integer :: i, unit

        n = real(ntestpart, dp)
        open (newunit=unit, file=file, status='replace', action='write')
        write (unit, '(a)') '# time (s), lost fraction, its lower and upper 95 % '// &
            'limit, change by '//cause//', standard error of the change'
        do i = 1, size(time)
            ! Wilson interval, which holds for few losses as well. It contains the lost
            ! fraction, also after rounding.
            middle = (lost(i) + 0.5_dp*Z**2/n)/(1.0_dp + Z**2/n)
            width = Z*sqrt(lost(i)*(1.0_dp - lost(i))/n + (0.5_dp*Z/n)**2)/ &
                    (1.0_dp + Z**2/n)
            write (unit, '(6es15.6)') time(i), lost(i), &
                min(max(middle - width, 0.0_dp), lost(i)), &
                max(min(middle + width, 1.0_dp), lost(i)), change(i), spread(i)
        end do
        close (unit)
        call keep_loss_error(file(:index(file, '.') - 1), cause, time, change, spread)
        i = size(time)
        print '(3(a,f0.4))', ' Lost fraction ', lost(i), &
            ', change by '//cause//' ', change(i), ' +- ', spread(i)
    end subroutine write_loss_error

    !> Counters as they are when only the markers of particle_done have been traced.
    subroutine forget_unfinished_markers
        confpart_trap = 0.0_dp
        confpart_pass = 0.0_dp
        unresolved_orbits = 0
        call restore_confined_counts
        where (.not. particle_done)
            times_lost = -1.0_dp
            orbit_exit_code = ORBIT_EXIT_COMPLETED
            boundary_event_radial_residual = -1.0_dp
            boundary_event_time_width = -1.0_dp
        end where
        weighted_loss = sum(exp(-times_lost/loss_tau), &
                          mask=particle_done .and. (orbit_exit_code == ORBIT_EXIT_LCFS &
                                     .or. orbit_exit_code == ORBIT_EXIT_WALL))/ntestpart
        call progress_init(mpi_owned_count(mpi_rank, ntestpart))
    end subroutine forget_unfinished_markers

    !> Largest tolerance of the adaptive methods. The error of a step is at most relerr
    !> times the scales |y| + |h dy/dt| + 1 of the angles and of the pitch. For steps of
    !> h omega <= 1 the oscillation of a marker then changes by at most the accepted part
    !> of its energy, if the bounce of its whole energy takes 1 rad or more.
    real(dp) function largest_tolerance(rate) result(limit)
        use params, only: relerr, integmode
        use new_vmec_stuff_mod, only: rmajor
        real(dp), intent(in) :: rate
        real(dp), parameter :: PI = acos(-1.0_dp), LOOSEST = 1.0e-6_dp
        !> The angles start each interval below pi and move by at most 1 rad in it.
        real(dp), parameter :: CHANGE = &
                               1.75_dp*(2.0_dp + sqrt(1.0_dp + (2.0_dp + PI)**2))
        type(tracer_t) :: norb
        real(dp) :: z(5), ratio, x_ref(3)
        integer, allocatable :: marker(:)
        integer :: i

        limit = log(1.0_dp + accepted_error())/ &
                (CHANGE*max(rate*trace_time*v0, 1.0_dp))
        if (canonical_tolerance()) then
            ! The canonical momentum and the flux cancel in the parallel velocity.
            ratio = 1.0_dp
            marker = pilot_indices(accepted_error())
            do i = 1, size(marker)
                x_ref = zstart(1:3, marker(i))
                x_ref(1) = 0.99_dp
                call ref_to_integ(x_ref, z(1:3))
                z(4:5) = zstart(4:5, marker(i))
                call init_sympl(norb%si, norb%f, z, dtaumin, dtaumin, relerr, integmode)
                ratio = max(ratio, (abs(norb%si%z(4)) + abs(z(1)*norb%f%dAph(1))/ &
                                    norb%f%ro0)/(sqrt(2.0_dp)*abs(norb%f%hph)))
            end do
            limit = limit/ratio
        end if
        limit = min(limit, LOOSEST)
    end function largest_tolerance

    !> Choose the tolerance of an adaptive method, or stop if the given one is too large.
    subroutine check_tolerance
        use gc_step_check, only: max_bounce_rate
        use new_vmec_stuff_mod, only: nper, rmajor
        use params, only: automatic_relerr, npoiper2, set_steps
        real(dp) :: limit
        character(200) :: message

        limit = largest_tolerance(max_bounce_rate(nper, 1d2*rmajor))
        print '(a,es8.1)', ' Guiding centre: the field needs relerr <= ', limit
        if (automatic_relerr) then
            relerr = limit
            print '(a,es8.1)', ' Automatic tolerance: relerr = ', relerr
        else if (relerr > limit*(1d0 + 1d-9)) then
            write (message, '(a,es8.1,a)') 'guiding-centre losses are wrong at '// &
                'this tolerance, set relerr <= ', limit, &
                ' (docs/reference/numerical-settings.md)'
            error stop trim(message)
        end if
        ! The methods start anew in each interval, so that short ones instead of the
        ! tolerance would set their steps. Collisions and records act between them.
        if (npoiper2 == 0 .and. .not. swcoll .and. whole_traces_suffice()) &
            call set_steps(max(FEWEST_INTERVALS, explicit_steps('cash-karp5')))
    end subroutine check_tolerance

    subroutine check_guiding_centre_step
        use gc_step_check, only: MAX_STEP_RATE, MAX_STEP_SEPARATION, &
                                 EULER_STEP_RATE, max_bounce_rate, max_separation_rate
        use orbit_symplectic_base, only: EXPL_IMPL_EULER, IMPL_EXPL_EULER, MIDPOINT
        use new_vmec_stuff_mod, only: nper, rmajor
        use params, only: dtaumin, npoiper2, rk_table, set_steps
        real(dp) :: rate, limit, turn, least
        integer :: min_steps, steps
        logical :: euler
        character(200) :: message

        if (tolerance_sets_steps()) then
            call check_tolerance
            return
        end if
        turn = twopi*1d2*rmajor
        euler = any(fixed_step_method() == [EXPL_IMPL_EULER, IMPL_EXPL_EULER])
        if (fixed_step_method() == MIDPOINT) then
            least = midpoint_steps()
        else if (fixed_step_method() == RK4) then
            least = explicit_steps(rk_table)
        else
            rate = max_bounce_rate(nper, 1d2*rmajor)
            limit = MAX_STEP_RATE
            if (euler .and. npoiper2 == 0) limit = EULER_STEP_RATE
            least = max(turn*rate/limit, &
                        turn*max_separation_rate(nper)/MAX_STEP_SEPARATION)
        end if
        min_steps = ceiling(least)
        print '(a,i0)', ' Guiding centre: the field needs steps_per_turn >= ', min_steps
        if (npoiper2 == 0) then
            steps = automatic_steps(min_steps)
            call set_steps(steps)
            print '(a,i0)', ' Automatic step: steps_per_turn = ', steps
            return
        end if
        if (turn/dtaumin < least*(1d0 - 1d-9)) then
            write (message, '(a,i0,a)') 'guiding-centre losses are wrong at this step, &
                &set steps_per_turn >= ', min_steps, ' (docs/reference/numerical-settings.md)'
            error stop trim(message)
        end if
        if (fixed_step_method() == RK4 .and. &
            turn/dtaumin < FEWEST_EXPLICIT*(1d0 - 1d-9)) print '(a,i0,a)', &
            ' WARNING: passing particles can be lost by the steps alone at steps_per_turn < ', &
            FEWEST_EXPLICIT, ' (docs/reference/numerical-settings.md)'
        if (euler .and. dtaumin*rate > EULER_STEP_RATE) print '(a,i0,a)', &
            ' WARNING: symplectic Euler is of first order and can report spurious '// &
            'losses at this step, use integrator = ''midpoint'' or steps_per_turn >= ', &
           ceiling(turn*rate/EULER_STEP_RATE), ' (docs/reference/numerical-settings.md)'
    end subroutine check_guiding_centre_step

    !> Choose the step of full orbits and Pauli particles, or stop if npoiper2 is too small
    !> for one of the markers.
    subroutine check_full_orbit_markers
        use gc_step_check, only: MAX_STEP_RATE, max_bounce_rate
        use new_vmec_stuff_mod, only: nper, rmajor
        use params, only: npoiper2, set_steps
        use simple, only: full_orbit_limit, stable_pauli_steps, stop_full_orbit_step
        real(dp) :: z(5, ntestpart), rate
        integer :: i, min_steps, steps, given

        do i = 1, ntestpart
            call ref_to_integ(zstart(1:3, i), z(1:3, i))
            z(4:5, i) = zstart(4:5, i)
        end do
        min_steps = full_orbit_limit(z)
        ! Short macrosteps hold more steps than npoiper2 asks for.
        steps = nint(twopi*1d2*rmajor/dtaumin)
        given = steps
        if (npoiper2 == 0) then
            ! Pauli particles bounce like guiding centres.
            if (orbit_model == ORBIT_CPP_BORIS) then
                rate = max_bounce_rate(nper, 1d2*rmajor)
                min_steps = max(min_steps, ceiling(twopi*1d2*rmajor*rate/MAX_STEP_RATE))
            end if
            steps = automatic_steps(min_steps)
        end if
        if (steps < min_steps) call stop_full_orbit_step(min_steps)
        if (orbit_model == ORBIT_CPP_BORIS) steps = stable_pauli_steps(z, steps)
        if (npoiper2 == 0) then
            call set_steps(steps)
            print '(a,i0)', ' Automatic step: steps_per_turn = ', steps
        else if (steps > given) then
            call stop_full_orbit_step(steps)
        end if
        if (swcoll) call set_collision_interval
    end subroutine check_full_orbit_markers

    integer(8) function next_pilot(self, lane) result(nsteps)
        use new_vmec_stuff_mod, only: nper
        use orbit_fo_tracer, only: marker_of_state
        class(pilot_t), intent(inout) :: self
        integer, intent(in) :: lane
        real(dp) :: z(5)
        integer :: k

        do
            !$omp atomic capture
            last_started = last_started + 1
            k = last_started
            !$omp end atomic
            nsteps = 0
            if (k > size(pilot_marker)) return
            if (pilot_on(k)) exit
        end do
        nsteps = pilot_steps
        self%marker(lane) = k
        self%recoveries(lane) = 0
        associate (orbit => self%orbit(lane), pilot => pilot_marker(k))
            orbit%fper = twopi/nper
            call ref_to_integ(zstart(1:3, pilot%index), z(1:3))
            z(4:5) = zstart(4:5, pilot%index)
            if (orbit_model /= ORBIT_GC) then
                call init_fo(orbit%fo, z, dtaumin)
                if (pilot_from_start) pilot%fo = marker_of_state(orbit%fo, 0_8)
                self%fo(lane) = pilot%fo
            else if (gc_rk4_general) then
                if (pilot_from_start) pilot%gc = general_marker(z, 0_8)
                self%gc(lane) = pilot%gc
            else
              call init_sympl(orbit%si, orbit%f, z, dtaumin, dtaumin, relerr, integmode)
                if (pilot_from_start) pilot%gc = gc_marker_t(z=orbit%si%z, &
                  pth=orbit%f%pth, mu=orbit%f%mu, ro0=orbit%f%ro0, dt=orbit%si%dt, id=0)
                self%gc(lane) = pilot%gc
            end if
            if (pilot_from_start) then
                pilot%energy_start = pilot_energy(self, lane)
                pilot%energy = pilot%energy_start
            end if
        end associate
    end function next_pilot

    subroutine finish_pilot(self, lane, steps)
        class(pilot_t), intent(inout) :: self
        integer, intent(in) :: lane
        integer(8), intent(in) :: steps

        associate (k => self%marker(lane))
            pilot_marker(k)%energy = pilot_energy(self, lane)
            pilot_on(k) = steps == pilot_steps
            if (orbit_model == ORBIT_GC) then
                pilot_marker(k)%gc = self%gc(lane)
            else
                pilot_marker(k)%fo = self%fo(lane)
            end if
        end associate
    end subroutine finish_pilot

    logical function pilot_ends(self) result(ends)
        class(pilot_t), intent(in) :: self

        ends = .false.
    end function pilot_ends

    !> Energy of the marker on a lane in any unit.
    real(dp) function pilot_energy(self, lane) result(energy)
        use orbit_fo_boris, only: fo_to_gc
        use orbit_fo_tracer, only: state_of_marker
        class(pilot_t), intent(inout) :: self
        integer, intent(in) :: lane
        real(dp) :: z(5), bmod
        integer :: status

        associate (orbit => self%orbit(lane))
            if (orbit_model /= ORBIT_GC) then
                call state_of_marker(self%fo(lane), orbit%fo)
                call fo_to_gc(orbit%fo, z(1), z(2), z(3), z(4), status, bmod)
                energy = 0.5_dp*orbit%fo%mass*sum(orbit%fo%v**2)
                if (orbit_model == ORBIT_CPP_BORIS) energy = energy + orbit%fo%mu*bmod
            else
                if (gc_rk4_general) then
                    z = general_coordinates(self%gc(lane))
                else
                    call take_marker(orbit, self%gc(lane))
                    call to_standard_z_coordinates(orbit, z)
                end if
                energy = z(4)**2
            end if
        end associate
    end function pilot_energy

end module step_error
