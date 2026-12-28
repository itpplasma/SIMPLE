program test_config_names
    !> An input with the names of the versions before v2.1 and one with the present names set
    !> the same variables. An old name causes advice, a present one does not. Settings that
    !> are written with the present names and read again are the same.
    use config_names, only: to_public
    use params, only: config, reset_config, resolve_integrator, select_rk4_equations, &
                      general_equations, integ_coords, integmode, rk_table
    use velo_mod, only: isw_field_type
    use simple_api, only: simple_set_config, simple_set_integrator

    implicit none

    character(1024), allocatable :: before(:), after(:)
    character(1024) :: message
    integer :: failures = 0, status, number

    call same("npoiper2 = 64", "steps_per_turn = 64")
    call same("ntimstep = 7", "n_output_times = 7")
    call same("coord_input = 'a.nc'", "refcoord_input = 'a.nc'")
    call same("netcdffile = 'a=b!c.nc'", "equil_input = 'a=b!c.nc'")
    call same("contr_pp = -1d10", "skip_passing_below = -1d10")
    call same("n_e = 1", "particle_charge = 1")
    call same("n_d = 3", "particle_mass = 3")
    call same("swcoll = .true.", "collisions = .true.")
    call same("nper = 12", "start_line_periods = 12")
    call same("npoiper = 13", "start_line_points = 13")

    call same("startmode = 1", "start = 'surface'")
    call same("startmode = 2", "start = 'file'")
    call same("startmode = 3", "start = 'ants'")
    call same("startmode = 4", "start = 'batch'")
    call same("startmode = 5", "start = 'volume'")
    call same("startmode = 6", "start = 'file_integ'")
    call same("startmode = 7", "start = 'fusion'")
    call same("startmode = 8", "start = 'nbi'")

    call same("integ_coords = -1", "integ_coords = 'test'")
    call same("integ_coords = 0", "integ_coords = 'flux'")
    call same("integ_coords = 1", "integ_coords = 'vmec'")
    call same("integ_coords = 2", "integ_coords = 'boozer'")
    call same("integ_coords = 3", "integ_coords = 'meiss'")
    call same("integ_coords = 4", "integ_coords = 'albert'")
    call same("integ_coords = 5", "integ_coords = 'refcoords'")
    call same("integ_coords = 6", "integ_coords = 'spectre'")
    call same("isw_field_type = 2", "integ_coords = 'boozer'")
    call same("orbit_model = 0", "orbit_model = 'gc'")
    call same("orbit_model = 7", "orbit_model = 'full'")
    call same("orbit_model = 8", "orbit_model = 'pauli'")
    call same("orbit_coord = 1", "orbit_coord = 'boozer'")
    call same("orbit_coord = 2", "orbit_coord = 'coils'")
    call same("orbit_coord = 3", "orbit_coord = 'cartesian'")

    ! The present name also states what the GPU takes, which gpu_method did before.
    call same("integmode = 0, gpu_method = 'none'", "integrator = 'rk45'")
    call same("integmode = 1, gpu_method = 'none'", "integrator = 'expl_impl_euler'")
    call same("integmode = 2, gpu_method = 'none'", "integrator = 'impl_expl_euler'")
    call same("integmode = 3, gpu_method = 'midpoint'", "integrator = 'midpoint'")
    call same("integmode = 4, gpu_method = 'none'", "integrator = 'gauss1'")
    call same("integmode = 5, gpu_method = 'none'", "integrator = 'gauss2'")
    call same("integmode = 6, gpu_method = 'none'", "integrator = 'gauss3'")
    call same("integmode = 7, gpu_method = 'none'", "integrator = 'gauss4'")
    call same("integmode = 15, gpu_method = 'none'", "integrator = 'lobatto3'")
    call same("integmode = 20, gpu_method = 'none'", "integrator = 'radau15'")
    call same("integmode = 21, gpu_method = 'none'", "integrator = 'gbs16'")
    call same("integmode = 24, gpu_method = 'none'", "integrator = 'tdrk24'")
    call same("integmode = 25, gpu_method = 'none'", "integrator = 'tdrk24a'")
    call same("integmode = 23, gpu_method = 'rk4'", "integrator = 'rk4'")

    ! Layout: comments, upper case, tabs, arrays, several assignments on a line.
    call same("NPOIPER2=64, sbeg(2) = 0.3 0.4 swcoll=T ! npoiper2 = 3", &
              "Steps_Per_Turn=64, sbeg(2) = 0.3 0.4 collisions=T ! steps_per_turn = 3")
    call same("debug = T"//achar(9)//"npoiper2 = 64"//new_line('a')//"startmode"// &
              new_line('a')//"= 5", 'start = "Volume" debug = T, steps_per_turn = 64')

    call stops("npoiper2 = 1 steps_per_turn = 1", 'npoiper2')
    call stops("integmode = 3 integrator = 'midpoint'", 'integmode')
    call stops("isw_field_type = 2 integ_coords = 'boozer'", 'isw_field_type')
    call stops("integrator = 'midpiont'", "'midpoint'")
    call stops("integ_coords = 'bozer'", "'boozer'")
    call stops("start = 5", "'volume'")
    call stops("rk_table = 'vern7'", 'integrator')
    call stops("steps_per_tur = 1", 'steps_per_tur')

    call round_trip("integrator = 'vern7', start = 'volume', integ_coords = 'meiss', "// &
                    "steps_per_turn = 48, collisions = T, equil_input = 'x.nc'")
    call round_trip("integrator = 'gauss3', orbit_coord = 'coils', particle_mass = 2.5")
    call round_trip("integ_coords = 'refcoords', wall_input = 'steps = 3.stl'")

    ! The Fortran interface of the integrator.
    call variables("integrator = 'tsit5'", before, .false.)
    call reset_config
    call simple_set_integrator('tsit5', 0, status, message)
    call dump(after)
    if (status /= 0) call fail('simple_set_integrator: '//trim(message))
    call compare('simple_set_integrator')
    number = 0
    call simple_set_integrator('nonsense', number, status, message)
    if (status == 0) call fail('simple_set_integrator accepts nonsense')

    ! Without an integrator, Boozer coordinates take the equations with B_s.
    call resolves("integ_coords = 'boozer'", .true., 'vern7')
    call resolves("integ_coords = 'boozer', integrator = 'rk4'", .true., 'rk4')
    call resolves("integ_coords = 'boozer', integrator = 'rk45'", .true., '')
    call resolves("integ_coords = 'boozer', integrator = 'midpoint'", .false., '')
    call resolves("integ_coords = 'boozer', gc_equations = 'canonical'", .false., '')
    call resolves("integ_coords = 'boozer', ntv_tally = T", .false., '')
    ! The other coordinates are canonical with the whole field or not at all.
    call resolves("integ_coords = 'flux'", .false., '')
    call resolves("integ_coords = 'meiss'", .false., '')
    call resolves("integ_coords = 'albert'", .false., '')
    call resolves("integ_coords = 'vmec'", .true., 'vern7')
    call resolves("integ_coords = 'refcoords'", .true., 'vern7')

    if (failures > 0) error stop 'test_config_names failed'
    print *, 'test_config_names passed'

contains

    subroutine same(old, new)
        character(*), intent(in) :: old, new

        call variables(old, before, .true.)
        call variables(new, after, .false.)
        call compare(old//' and '//new)
    end subroutine same

    !> The equations and, unless it is empty, the explicit method that a run takes.
    subroutine resolves(text, general, method)
        character(*), intent(in) :: text, method
        logical, intent(in) :: general

        call reset_config
        call simple_set_config('&config '//text//' /', status, message)
        if (status /= 0) call fail(text//': '//trim(message))
        isw_field_type = integ_coords
        call resolve_integrator
        call select_rk4_equations
        if (general_equations() .neqv. general) &
            call fail(text//' takes the wrong equations')
        if (method /= '' .and. (integmode > 0 .or. rk_table /= method)) &
            call fail(text//' takes '//trim(rk_table)//' instead of '//method)
    end subroutine resolves

    subroutine stops(text, named)
        character(*), intent(in) :: text, named

        call reset_config
        call simple_set_config('&config '//text//' /', status, message)
        if (status == 0) call fail(text//' is accepted')
        if (index(message, named) == 0) &
            call fail(text//' does not name '//named//': '//trim(message))
    end subroutine stops

    subroutine round_trip(text)
        character(*), intent(in) :: text
        character(:), allocatable :: written
        integer :: i

        call variables(text, before, .false.)
        written = ''
        do i = 1, size(before)
            written = written//trim(before(i))//new_line('a')
        end do
        call variables(to_public(written, gyrating=.false.), after, .false.)
        call compare('written and read again: '//text)
    end subroutine round_trip

    !> The variables that an input sets, and whether it causes advice.
    subroutine variables(text, lines, old)
        character(*), intent(in) :: text
        character(1024), allocatable, intent(out) :: lines(:)
        logical, intent(in) :: old

        call reset_config
        if (index(text, '&') == 0) then
            call simple_set_config('&config '//text//new_line('a')//'/', status, message)
        else
            call simple_set_config(text, status, message)
        end if
        if (status /= 0) call fail(text//': '//trim(message))
        if (old .neqv. len_trim(message) > 0) &
            call fail(text//': wrong advice: '//trim(message))
        call dump(lines)
    end subroutine variables

    subroutine dump(lines)
        character(1024), allocatable, intent(out) :: lines(:)
        character(1024) :: buffer(512)
        integer :: unit, n, ios

        open (newunit=unit, status='scratch', delim='apostrophe')
        write (unit, nml=config)
        rewind (unit)
        n = 0
        do
            read (unit, '(a)', iostat=ios) buffer(n + 1)
            if (ios /= 0) exit
            n = n + 1
        end do
        close (unit)
        lines = buffer(1:n)
    end subroutine dump

    subroutine compare(what)
        character(*), intent(in) :: what
        integer :: i

        do i = 1, min(size(before), size(after))
            if (before(i) /= after(i)) call fail(what//': '//trim(before(i))// &
                                                 ' differs from '//trim(after(i)))
        end do
        if (size(before) /= size(after)) call fail(what//': different variables')
    end subroutine compare

    subroutine fail(text)
        character(*), intent(in) :: text

        print *, 'FAIL: ', text
        failures = failures + 1
    end subroutine fail

end program test_config_names
