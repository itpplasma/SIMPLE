!> Names of the &config keys and of their values.
!>
!> The input uses the public names. They are translated to the variables of params before the
!> namelist read, and back for the settings in results.nc. Names and numbers of the versions
!> before v2.1 are read until v3.0, with advice on what replaces them.
module config_names
    use explicit_tables, only: METHODS

    implicit none
    private
    public :: to_internal, to_public, integrator_settings, public_name, &
              integrator_of, &
              UNSET, BORIS, RENAMED

    !> A key that the input does not set, and the pusher of the orbits with gyration.
    integer, parameter :: UNSET = -1000, BORIS = 90

    character(*), parameter :: QUOTE = "'"

    type :: renamed_t
        character(18) :: name
        character(12) :: variable
    end type renamed_t

    type :: choice_t
        character(18) :: key
        character(15) :: name
        integer :: code
    end type choice_t

    !&<
    !> Keys whose values stay the same.
    type(renamed_t), parameter :: RENAMED(*) = [ &
        renamed_t('steps_per_turn', 'npoiper2'), &
        renamed_t('n_output_times', 'ntimstep'), &
        renamed_t('refcoord_input', 'coord_input'), &
        renamed_t('equil_input', 'netcdffile'), &
        renamed_t('skip_passing_below', 'contr_pp'), &
        renamed_t('particle_charge', 'n_e'), &
        renamed_t('particle_mass', 'n_d'), &
        renamed_t('collisions', 'swcoll'), &
        renamed_t('start_line_periods', 'nper'), &
        renamed_t('start_line_points', 'npoiper')]

    !> Keys whose values have names. The variable is an integer.
    type(renamed_t), parameter :: NAMED(*) = [ &
        renamed_t('start', 'startmode'), &
        renamed_t('integ_coords', 'integ_coords'), &
        renamed_t('orbit_model', 'orbit_model'), &
        renamed_t('orbit_coord', 'orbit_coord'), &
        renamed_t('integrator', 'integmode')]

    !> The first name of a code is the one that is written.
    type(choice_t), parameter :: CHOICES(*) = [ &
        choice_t('start', 'surface', 1), &
        choice_t('start', 'file', 2), &
        choice_t('start', 'ants', 3), &
        choice_t('start', 'batch', 4), &
        choice_t('start', 'volume', 5), &
        choice_t('start', 'file_integ', 6), &
        choice_t('start', 'fusion', 7), &
        choice_t('start', 'nbi', 8), &
        choice_t('integ_coords', '', UNSET), &
        choice_t('integ_coords', 'flux', 0), &
        choice_t('integ_coords', 'vmec', 1), &
        choice_t('integ_coords', 'boozer', 2), &
        choice_t('integ_coords', 'meiss', 3), &
        choice_t('integ_coords', 'albert', 4), &
        choice_t('integ_coords', 'refcoords', 5), &
        choice_t('integ_coords', 'spectre', 6), &
        choice_t('integ_coords', 'test', -1), &
        choice_t('orbit_model', 'gc', 0), &
        choice_t('orbit_model', 'full', 7), &
        choice_t('orbit_model', 'pauli', 8), &
        choice_t('orbit_coord', '', 0), &
        choice_t('orbit_coord', 'boozer', 1), &
        choice_t('orbit_coord', 'coils', 2), &
        choice_t('orbit_coord', 'cartesian', 3), &
        choice_t('integrator', '', UNSET), &
        choice_t('integrator', 'rk45', 0), &
        choice_t('integrator', 'rk45', -1), &
        choice_t('integrator', 'expl_impl_euler', 1), &
        choice_t('integrator', 'impl_expl_euler', 2), &
        choice_t('integrator', 'midpoint', 3), &
        choice_t('integrator', 'gauss1', 4), &
        choice_t('integrator', 'gauss2', 5), &
        choice_t('integrator', 'gauss3', 6), &
        choice_t('integrator', 'gauss4', 7), &
        choice_t('integrator', 'lobatto3', 15), &
        choice_t('integrator', 'radau15', 20), &
        choice_t('integrator', 'gbs16', 21), &
        choice_t('integrator', 'tdrk24', 24), &
        choice_t('integrator', 'tdrk24a', 25), &
        choice_t('integrator', 'boris', BORIS)]
    !&>

    integer, parameter :: EXPLICIT = 23, RK45_CANONICAL = 22

    !> name = value in a text, by the positions of both.
    type :: assignment_t
        character(:), allocatable :: name
        integer :: from = 0, name_end = 0, value_from = 0, to = 0
    end type assignment_t

contains

    !> The &config group of the text with the variables of params. advice has a line for
    !> every old name or number, error is empty if the text can be read. Line breaks stay.
    subroutine to_internal(text, internal, advice, error)
        character(*), intent(in) :: text
        character(:), allocatable, intent(out) :: internal, advice, error
        type(assignment_t), allocatable :: found(:)
        character(:), allocatable :: name, value, variable, new, choice
        integer :: i, k, at, code, status
        logical :: known

        advice = ''
        error = ''
        internal = ''
        call find_assignments(text, found)
        call find_conflicts(found, error)
        at = 1
        do i = 1, size(found)
            name = found(i)%name
            value = text(found(i)%value_from:found(i)%to)
            new = text(found(i)%from:found(i)%to)

            do k = 1, size(RENAMED)
                variable = trim(RENAMED(k)%variable)
                if (name == variable) then
                    call advise(new, trim(RENAMED(k)%name)//' = '//value)
                else if (name == trim(RENAMED(k)%name)) then
                    new = variable//text(found(i)%name_end + 1:found(i)%to)
                end if
            end do

            do k = 1, size(NAMED)
                variable = trim(NAMED(k)%variable)
                if (name == trim(NAMED(k)%name) .and. is_quoted(value)) then
                    choice = lower(unquoted(value))
                    if (name == 'integrator') then
                        call integrator_settings(choice, new, known)
                    else
                        call code_of(name, choice, code, known)
                        new = variable//' = '//text_of(code)
                    end if
                    if (.not. known) call fail(name//' = '//value//' is unknown, use '// &
                                               names_of(name))
                else if (name == trim(NAMED(k)%name) .and. name /= variable) then
                    call fail(name//' takes a name in quotes: '//names_of(name))
                else if (name == variable .and. name /= 'integmode') then
                    read (value, *, iostat=status) code
                    if (status == 0) call advise(new, trim(NAMED(k)%name)//' = '// &
                                       quoted(public_name(trim(NAMED(k)%name), code)))
                end if
            end do

            select case (name)
            case ('isw_field_type')
                read (value, *, iostat=status) code
                if (status /= 0) then
                    call fail('isw_field_type is now integ_coords: '// &
                              names_of('integ_coords'))
                else
                    call advise(new, 'integ_coords = '// &
                                quoted(public_name('integ_coords', code)))
                    new = 'integ_coords = '//value
                end if
            case ('integmode')
                read (value, *, iostat=status) code
                if (status == 0) then
                    choice = 'integrator = '//quoted(integrator_of(code, 'rk4'))
                    if (code == RK45_CANONICAL) &
                        choice = choice//', gc_equations = '//quoted('canonical')
                    call advise(new, choice)
                end if
            case ('gpu_method')
                choice = lower(unquoted(value))
                if (choice == 'auto') then
                    call advise(new, 'delete it')
                else
                    call advise(new, 'integrator = '//quoted(choice))
                end if
            case ('rk_table')
                call fail('rk_table = '//value//' is now integrator = '//value)
            case ('face_al')
                call advise_energy(new, value)
            case ('crossing_level')
                call advise(new, 'delete it, it has a single value')
            end select

            internal = internal//text(at:found(i)%from - 1)//new
            at = found(i)%to + 1
        end do
        internal = internal//text(at:)

    contains

        subroutine advise(old, replacement)
            character(*), intent(in) :: old, replacement

            advice = advice//'  '//one_line(old)//'  ->  '//one_line(replacement)// &
                     new_line('a')
        end subroutine advise

        subroutine advise_energy(old, value)
            character(*), intent(in) :: old, value
            double precision :: divisor
            character(24) :: energy
            integer :: status

            read (value, *, iostat=status) divisor
            if (status /= 0) return
            if (divisor == 1.0d0) then
                call advise(old, 'delete it')
            else if (divisor > 0.0d0) then
                write (energy, '(es22.15)') 3.5d6/divisor
                call advise(old, 'particle_energy_eV = '//trim(adjustl(energy)))
            end if
        end subroutine advise_energy

        subroutine fail(message)
            character(*), intent(in) :: message

            if (len(error) == 0) error = message
        end subroutine fail
    end subroutine to_internal

    !> The &config group written from the variables of params, with the public names.
    function to_public(text, gyrating) result(public)
        character(*), intent(in) :: text
        logical, intent(in) :: gyrating  !< orbit_model is not the guiding centre
        character(:), allocatable :: public
        type(assignment_t), allocatable :: found(:)
        character(:), allocatable :: value, new, rk_table
        double precision :: divisor
        integer :: i, k, at, code, status

        call find_assignments(text, found)
        rk_table = 'rk4'
        do i = 1, size(found)
            if (found(i)%name == 'rk_table') &
                rk_table = trim(unquoted(text(found(i)%value_from:found(i)%to)))
        end do
        public = ''
        at = 1
        do i = 1, size(found)
            value = text(found(i)%value_from:found(i)%to)
            new = text(found(i)%from:found(i)%to)
            do k = 1, size(RENAMED)
                if (found(i)%name == trim(RENAMED(k)%variable)) &
                    new = trim(RENAMED(k)%name)//' = '//value
            end do
            do k = 1, size(NAMED)
                if (found(i)%name /= trim(NAMED(k)%variable)) cycle
                read (value, *, iostat=status) code
                if (status /= 0) cycle
                if (found(i)%name /= 'integmode') then
                    new = trim(NAMED(k)%name)//' = '// &
                          quoted(public_name(trim(NAMED(k)%name), code))
                else if (gyrating) then
                    new = 'integrator = '//quoted('boris')
                else
                    new = 'integrator = '//quoted(integrator_of(code, rk_table))
                end if
            end do
            select case (found(i)%name)
            case ('rk_table', 'gpu_method', 'crossing_level')
                new = ''
            case ('face_al')
                read (value, *, iostat=status) divisor
                if (status == 0 .and. divisor == 1.0d0) new = ''
            end select
            public = public//text(at:found(i)%from - 1)//new
            at = found(i)%to + 1
            if (len(new) == 0) then
                ! The separator of the assignment goes with it.
                do while (at <= len(text))
                    if (verify(text(at:at), ' ,') /= 0) exit
                    at = at + 1
                end do
            end if
        end do
        public = public//text(at:)
    end function to_public

    !> The variables of params for a name of the key integrator.
    subroutine integrator_settings(name, settings, known)
        character(*), intent(in) :: name
        character(:), allocatable, intent(out) :: settings
        logical, intent(out) :: known
        integer :: code

        if (any(METHODS == name) .and. len_trim(name) > 0) then
            known = .true.
            settings = 'integmode = '//text_of(EXPLICIT)//', rk_table = '// &
                       quoted(trim(name))//', gpu_method = '//quoted('rk4')
            return
        end if
        call code_of('integrator', name, code, known)
        settings = 'integmode = '//text_of(code)//', gpu_method = '
        select case (name)
        case ('midpoint')
            settings = settings//quoted('midpoint')
        case ('', 'boris')
            settings = settings//quoted('auto')
        case default
            settings = settings//quoted('none')
        end select
    end subroutine integrator_settings

    !> The name of an integmode. RK45 with canonical equations is set by two keys.
    pure function integrator_of(code, rk_table) result(name)
        integer, intent(in) :: code
        character(*), intent(in) :: rk_table
        character(:), allocatable :: name

        select case (code)
        case (EXPLICIT)
            name = trim(rk_table)
        case (RK45_CANONICAL)
            name = 'rk45'
        case default
            name = public_name('integrator', code)
        end select
    end function integrator_of

    pure function public_name(key, code) result(name)
        character(*), intent(in) :: key
        integer, intent(in) :: code
        character(:), allocatable :: name
        integer :: i

        name = '?'
        do i = 1, size(CHOICES)
            if (CHOICES(i)%key /= key .or. CHOICES(i)%code /= code) cycle
            name = trim(CHOICES(i)%name)
            return
        end do
    end function public_name

    pure subroutine code_of(key, name, code, known)
        character(*), intent(in) :: key, name
        integer, intent(out) :: code
        logical, intent(out) :: known
        integer :: i

        code = UNSET
        known = .false.
        do i = 1, size(CHOICES)
            if (CHOICES(i)%key /= key .or. CHOICES(i)%name /= name) cycle
            code = CHOICES(i)%code
            known = .true.
            return
        end do
    end subroutine code_of

    !> The names of a key for a message.
    pure function names_of(key) result(names)
        character(*), intent(in) :: key
        character(:), allocatable :: names
        integer :: i

        names = ''
        do i = 1, size(CHOICES)
            if (CHOICES(i)%key /= key .or. len_trim(CHOICES(i)%name) == 0) cycle
            if (index(names, quoted(trim(CHOICES(i)%name))) > 0) cycle
            names = names//', '//quoted(trim(CHOICES(i)%name))
        end do
        if (key == 'integrator') then
            do i = 1, size(METHODS)
                names = names//', '//quoted(trim(METHODS(i)))
            end do
        end if
        names = names(3:)
    end function names_of

    !> An old and a new name of the same setting leave open which one counts.
    subroutine find_conflicts(found, error)
        type(assignment_t), intent(in) :: found(:)
        character(:), allocatable, intent(inout) :: error
        integer :: k

        do k = 1, size(RENAMED)
            call exclude(trim(RENAMED(k)%variable), trim(RENAMED(k)%name))
        end do
        call exclude('startmode', 'start')
        call exclude('isw_field_type', 'integ_coords')
        call exclude('integmode', 'integrator')
        call exclude('gpu_method', 'integrator')

    contains

        subroutine exclude(old, new)
            character(*), intent(in) :: old, new

            if (has(old) .and. has(new) .and. len(error) == 0) error = &
                'both '//new//' and its old name '//old//' are set, delete '//old
        end subroutine exclude

        logical function has(name)
            character(*), intent(in) :: name
            integer :: i

            has = .false.
            do i = 1, size(found)
                has = has .or. found(i)%name == name
            end do
        end function has
    end subroutine find_conflicts

    !> All assignments of the &config group, in lower case and in their order.
    subroutine find_assignments(text, found)
        character(*), intent(in) :: text
        type(assignment_t), allocatable, intent(out) :: found(:)
        type(assignment_t) :: next
        character(len(text)) :: code
        integer :: i, first, last

        allocate (found(0))
        code = code_only(text)
        call find_group(code, first, last)
        do i = first, last
            if (code(i:i) /= '=') cycle
            call read_name(code, i, first, next)
            if (len(next%name) == 0) cycle
            if (size(found) > 0) found(size(found))%to = value_end(code, next%from - 1)
            next%value_from = i + 1
            do while (next%value_from < last)
                if (code(next%value_from:next%value_from) /= ' ') exit
                next%value_from = next%value_from + 1
            end do
            found = [found, next]
        end do
        if (size(found) == 0) return
        found(size(found))%to = value_end(code, last)
        ! An assignment without a value is left to the namelist read.
        found = pack(found, found%to >= found%value_from)
    end subroutine find_assignments

    !> The text in lower case, where strings are filled with quotes, and comments and
    !> line breaks with blanks.
    pure function code_only(text) result(code)
        character(*), intent(in) :: text
        character(len(text)) :: code
        character :: open
        logical :: comment
        integer :: i

        code = lower(text)
        open = ' '
        comment = .false.
        do i = 1, len(text)
            if (text(i:i) == new_line('a')) then
                comment = .false.
                code(i:i) = merge(' ', QUOTE, open == ' ')
            else if (comment) then
                code(i:i) = ' '
            else if (open /= ' ') then
                if (text(i:i) == open) open = ' '
                code(i:i) = QUOTE
            else if (text(i:i) == '"' .or. text(i:i) == QUOTE) then
                open = text(i:i)
                code(i:i) = QUOTE
            else if (text(i:i) == '!') then
                comment = .true.
                code(i:i) = ' '
            else if (text(i:i) == achar(9) .or. text(i:i) == achar(13)) then
                code(i:i) = ' '
            end if
        end do
    end function code_only

    !> Positions between &config and its end, an empty range without the group.
    pure subroutine find_group(code, first, last)
        character(*), intent(in) :: code
        integer, intent(out) :: first, last
        integer :: length, start

        last = 0
        first = 1
        start = 1
        do
            length = index(code(start:), '&config')
            if (length == 0) return
            start = start + length - 1 + len('&config')
            if (start > len(code)) return
            if (code(start:start) == ' ') exit
        end do
        first = start
        length = scan(code(first:), '/&')
        last = merge(len(code), first + length - 2, length == 0)
    end subroutine find_group

    !> The name before the equals sign, without an index in parentheses.
    pure subroutine read_name(code, equals, first, next)
        character(*), intent(in) :: code
        integer, intent(in) :: equals, first
        type(assignment_t), intent(out) :: next
        character(*), parameter :: LETTERS = 'abcdefghijklmnopqrstuvwxyz0123456789_%'
        integer :: i

        next%name = ''
        i = skip_blanks(equals - 1)
        if (i < first) return
        if (code(i:i) == ')') then
            i = skip_blanks(first - 2 + index(code(first:i), '(', back=.true.))
            if (i < first) return
        end if
        next%name_end = i
        do while (i >= first)
            if (index(LETTERS, code(i:i)) == 0) exit
            i = i - 1
        end do
        next%from = i + 1
        next%name = code(next%from:next%name_end)

    contains

        pure integer function skip_blanks(from) result(at)
            integer, intent(in) :: from

            at = from
            do while (at >= first)
                if (code(at:at) /= ' ') exit
                at = at - 1
            end do
        end function skip_blanks
    end subroutine read_name

    !> The end of a value before the separators up to the given position.
    pure integer function value_end(code, to)
        character(*), intent(in) :: code
        integer, intent(in) :: to

        value_end = verify(code(:to), ' ,', back=.true.)
    end function value_end

    pure logical function is_quoted(value)
        character(*), intent(in) :: value

        is_quoted = scan(value(:min(1, len(value))), '"'//QUOTE) == 1
    end function is_quoted

    pure function unquoted(value) result(text)
        character(*), intent(in) :: value
        character(:), allocatable :: text

        text = value
        if (is_quoted(value) .and. len(value) > 1) text = trim(value(2:len(value) - 1))
    end function unquoted

    pure function quoted(text) result(value)
        character(*), intent(in) :: text
        character(:), allocatable :: value

        value = QUOTE//text//QUOTE
    end function quoted

    pure function text_of(number) result(text)
        integer, intent(in) :: number
        character(:), allocatable :: text
        character(12) :: buffer

        write (buffer, '(i0)') number
        text = trim(buffer)
    end function text_of

    pure function one_line(text) result(line)
        character(*), intent(in) :: text
        character(len(text)) :: line
        integer :: i

        line = text
        do i = 1, len(text)
            if (text(i:i) == new_line('a')) line(i:i) = ' '
        end do
    end function one_line

    pure function lower(text) result(small)
        character(*), intent(in) :: text
        character(len(text)) :: small
        integer :: i

        small = text
        do i = 1, len(text)
            if (text(i:i) >= 'A' .and. text(i:i) <= 'Z') &
                small(i:i) = achar(iachar(text(i:i)) + 32)
        end do
    end function lower

end module config_names
