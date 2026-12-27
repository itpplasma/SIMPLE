program test_output_interval
    !> The output times change neither the orbits nor the losses.
    !>
    !> usage: test_output_interval.x CASE WOUT CHARTMAP SPECTRE_FILE
    !>
    !> A method traces the same markers with 2, 10 and 1000 output times, which lie between
    !> its steps, with and without orbit output. All must give the same loss times bit for
    !> bit. The confined fraction at t is the fraction of the markers with a later loss time.
    !> A marker of the orbit output ends on its loss time. In the case 'positions' the
    !> positions between the steps are as accurate as those at the end of a step, measured
    !> against a run with 16 times the steps.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_is_nan
    use netcdf, only: nf90_open, nf90_nowrite, nf90_inq_varid, nf90_get_var, nf90_close, &
                      nf90_noerr
    use simple_api, only: simple_reset_config, simple_set_config, simple_init, &
                          simple_sample, simple_trace, simple_get_results, &
                          simple_write_output
    use timing, only: init_timer

    implicit none

    integer, parameter :: OUTPUTS(*) = [2, 10, 1000]
    character(*), parameter :: NL = new_line('a')
    character(1024) :: name, wout, chartmap, spectre
    character(:), allocatable :: keys
    real(dp) :: trace_time
    integer :: steps, markers
    logical :: with_orbits

    if (command_argument_count() /= 4) error stop &
        'usage: test_output_interval.x CASE WOUT CHARTMAP SPECTRE_FILE'
    call get_command_argument(1, name)
    call get_command_argument(2, wout)
    call get_command_argument(3, chartmap)
    call get_command_argument(4, spectre)
    call init_timer
    call select_case

    if (name == 'positions') then
        call check_positions
    else
        call check_losses(orbits=.false.)
        ! Orbit output needs the double-precision path, which has its own rounding.
        if (with_orbits) call check_losses(orbits=.true.)
    end if

contains

    subroutine select_case
        character(:), allocatable :: vmec, gyrating

        vmec = files(wout)//'sbeg = 0.6d0'//NL
        gyrating = files(chartmap)//'integ_coords = 2, orbit_coord = 1, sbeg = 0.8d0'// &
                   NL//'particle_energy_eV = 35d3, contr_pp = -1d10'//NL
        trace_time = 2.0e-4_dp
        steps = 64
        markers = 64
        with_orbits = .true.

        select case (name)
        case ('midpoint', 'positions')
            keys = vmec//'integ_coords = 2, integmode = 3'
        case ('midpoint_flux')
            keys = vmec//'integ_coords = 0, integmode = 3'
        case ('midpoint_collisions')
            keys = vmec//'integ_coords = 2, integmode = 3, swcoll = .true.'
        case ('euler_collisions')
            keys = vmec//'integ_coords = 2, integmode = 1, swcoll = .true.'
        case ('lobatto')
            keys = vmec//'integ_coords = 2, integmode = 15'
            call shorten(1.0e-4_dp, 64)
        case ('rk4')
            keys = vmec//'integ_coords = 2, integmode = 23'
        case ('rk4_vmec')
            keys = vmec//'integ_coords = 1, integmode = 23'
        case ('rk45')
            keys = vmec//'integ_coords = 2, integmode = 0'
        case ('rk45_canonical')
            keys = vmec//'integ_coords = 2, integmode = 22'
            call shorten(1.0e-4_dp, 64)
        case ('bulirsch_stoer')
            keys = vmec//'integ_coords = 2, integmode = 21'
            call shorten(1.0e-4_dp, 64)
        case ('tdrk')
            keys = vmec//'integ_coords = 2, integmode = 25'
            call shorten(1.0e-4_dp, 64)
        case ('classifiers')
            keys = vmec//'integ_coords = 2, integmode = 3, tcut = 1d-4'
            with_orbits = .false.
        case ('full_orbit')
            keys = gyrating//'orbit_model = 7'
            call shorten(2.0e-5_dp, 2048)
        case ('pauli')
            keys = gyrating//'orbit_model = 8'
            call shorten(2.0e-5_dp, 2048)
        case ('spectre')
            keys = "field_input = '"//trim(spectre)//"'"//NL// &
                   'integ_coords = 6, integmode = 3, sbeg = 0.5d0, relerr = 1d-10'
            call shorten(2.0e-5_dp, 256)
        case default
            error stop 'unknown case'
        end select
    end subroutine select_case

    subroutine shorten(time, steps_per_turn)
        real(dp), intent(in) :: time
        integer, intent(in) :: steps_per_turn

        trace_time = time
        steps = steps_per_turn
        markers = 32
    end subroutine shorten

    function files(path) result(text)
        character(*), intent(in) :: path
        character(:), allocatable :: text

        text = "field_input = '"//trim(path)//"'"//NL// &
               "coord_input = '"//trim(path)//"'"//NL
    end function files

    subroutine trace(n_outputs, steps_per_turn, orbits, lost_at)
        integer, intent(in) :: n_outputs, steps_per_turn
        logical, intent(in) :: orbits
        real(dp), intent(out) :: lost_at(markers)
        real(dp) :: z(5, markers), trapping(markers), invariant(markers)
        character(256) :: numbers, message
        integer :: status

        write (numbers, '(a,es22.15,3(a,i0),a,l1)') 'trace_time = ', trace_time, &
            ', ntimstep = ', n_outputs, ', npoiper2 = ', steps_per_turn, &
            ', ntestpart = ', markers, ', output_orbits_macrostep = ', orbits
        call simple_reset_config
        call simple_set_config('&config'//NL//keys//NL//trim(numbers)//NL// &
                            'deterministic = .true., check_losses = .false.'//NL//'/', &
                               status, message)
        if (status /= 0) error stop 'input: '//trim(message)
        call simple_init
        call simple_sample(markers, z)
        call simple_trace
        call simple_get_results(markers, z, lost_at, trapping, invariant)
        call simple_write_output
    end subroutine trace

    subroutine check_losses(orbits)
        logical, intent(in) :: orbits
        real(dp) :: first(markers), lost_at(markers)
        integer :: i

        do i = 1, size(OUTPUTS)
            call trace(OUTPUTS(i), steps, orbits, lost_at)
            if (i == 1) first = lost_at
            if (any(transfer(lost_at, [0_8]) /= transfer(first, [0_8]))) then
                print *, OUTPUTS(i), ' outputs, orbit output ', orbits, &
                    maxval(abs(lost_at - first))
                error stop 'the output times change the loss times'
            end if
            call check_confined_fraction(OUTPUTS(i), lost_at)
            if (orbits) call check_ends(OUTPUTS(i), lost_at)
        end do
        print *, trim(name), ', orbit output ', orbits, ': ', count(is_lost(first)), ' lost'
        if (name /= 'spectre' .and. count(is_lost(first)) == 0) &
            error stop 'the case has no losses to compare'
    end subroutine check_losses

    !> Skipped markers have the time -1, unresolved ones none.
    elemental logical function is_lost(time)
        real(dp), intent(in) :: time

        is_lost = time >= 0.0_dp .and. time < trace_time*(1.0_dp - 1.0e-9_dp)
    end function is_lost

    real(dp) function output_time(i, n)
        integer, intent(in) :: i, n

        output_time = trace_time*(i - 1)/(n - 1)
    end function output_time

    subroutine check_confined_fraction(n, lost_at)
        integer, intent(in) :: n
        real(dp), intent(in) :: lost_at(markers)
        real(dp) :: time, passing, trapped, expected
        integer :: unit, i

        open (newunit=unit, file='confined_fraction.dat', status='old', action='read')
        do i = 1, n
            read (unit, *) time, passing, trapped
            if (abs(time - output_time(i, n)) > 1.0e-12_dp*trace_time) &
                error stop 'wrong output time'
            if (.not. all(ieee_is_finite(lost_at))) cycle
            expected = 1.0_dp - count(is_lost(lost_at) .and. &
                                  lost_at <= output_time(i, n))/real(markers, dp)
            if (abs(passing + trapped - expected) > 1.0e-6_dp) &
                error stop 'the confined fraction does not follow from the loss times'
        end do
        close (unit)
    end subroutine check_confined_fraction

    subroutine check_ends(n, lost_at)
        integer, intent(in) :: n
        real(dp), intent(in) :: lost_at(markers)
        real(dp) :: time(markers, n), grid(n)
        integer :: i, before

        call read_orbits('time', time)
        grid = [(output_time(i, n), i=1, n)]
        do i = 1, markers
            if (.not. (is_lost(lost_at(i)) .and. lost_at(i) > 0.0_dp)) cycle
            before = count(grid < lost_at(i))
            if (any(abs(time(i, :before) - grid(:before)) > 1.0e-15_dp)) &
                error stop 'wrong time in the orbit output'
            ! The SPECTRE paths do not write the loss point.
            if (name == 'spectre') then
                if (.not. ieee_is_nan(time(i, before + 1))) &
                    error stop 'orbit output after the loss'
            else if (.not. abs(time(i, before + 1) - lost_at(i)) < &
                     1.0e-12_dp*trace_time) then
                error stop 'the orbit output does not end on the loss time'
            end if
            if (.not. all(ieee_is_nan(time(i, before + 2:)))) &
                error stop 'orbit output after the loss'
        end do
    end subroutine check_ends

    !> Midpoint has errors of second order. An output that is off by a part of a step moves
    !> the particle by up to 1/64 of a turn.
    subroutine check_positions
        integer, parameter :: N = 100
        real(dp) :: coarse(markers, N), fine(markers, N), lost_at(markers), error(N)
        logical :: confined(markers)
        integer :: i

        call trace(N, steps, .true., lost_at)
        call read_orbits('phi', coarse)
        call trace(N, 16*steps, .true., lost_at)
        call read_orbits('phi', fine)
        confined = ieee_is_finite(coarse(:, N)) .and. ieee_is_finite(fine(:, N))
        if (count(confined) <= 10) error stop 'too few confined markers'
        do i = 1, N
            error(i) = median(pack(abs(coarse(:, i) - fine(:, i)), confined))
        end do
        print *, 'median error in phi: ', maxval(error), ', at the end ', &
            maxval(error(N - 9:))
        if (maxval(error(2:N - 1)) >= 5.0_dp*maxval(error(N - 9:)) .or. &
            maxval(error) >= 0.1_dp*8.0_dp*atan(1.0_dp)/steps) &
            error stop 'the positions between the steps are not as accurate as the steps'
    end subroutine check_positions

    real(dp) function median(values)
        real(dp), intent(in) :: values(:)
        integer :: i, below

        median = 0.0_dp
        do i = 1, size(values)
            below = count(values < values(i))
            if (below <= size(values)/2 .and. &
                below + count(values == values(i)) > size(values)/2) median = values(i)
        end do
    end function median

    subroutine read_orbits(variable, values)
        character(*), intent(in) :: variable
        real(dp), intent(out) :: values(:, :)
        integer :: file, id

        call check(nf90_open('orbits.nc', nf90_nowrite, file))
        call check(nf90_inq_varid(file, variable, id))
        call check(nf90_get_var(file, id, values))
        call check(nf90_close(file))
    end subroutine read_orbits

    subroutine check(status)
        integer, intent(in) :: status

        if (status /= nf90_noerr) error stop 'cannot read orbits.nc'
    end subroutine check

end program test_output_interval
