module orbit_step_writer
    ! Writes the steps of a kernel program such as orbit_gc_program.f90 with the formulas of
    ! generate_orbit_systems.f90 in Fortran for the vector lanes of the CPU and in one
    ! source for CUDA and Metal.
    use, intrinsic :: iso_fortran_env, only: error_unit
    use fortgen_program_parse, only: program_t, parse_program
    use fortgen_program_ir, only: flat_t
    use fortgen_program_flatten, only: instance_t, flatten_program
    use fortgen_program_emit, only: emit_program_lanes, emit_lanes_support, &
                                    emit_program_device, emit_device_prelude, &
                                    emit_type_fortran, emit_type_lanes, emit_type_device
    use fortgen_string, only: str_t, str, chars

    implicit none
    private

    public :: write_orbit_steps

    type :: writer_t
        type(program_t) :: program
        type(instance_t) :: instance
        integer :: types, lanes, device
        !> Formulas that several steps call, in the files that are open.
        type(str_t), allocatable :: leaves(:)
    end type writer_t

contains

    !> The steps of the program `source`, with the procedures of `formulas`, in the files
    !> orbit_NAME_types.inc, orbit_NAME_lanes.inc, which ends a module, and
    !> orbit_NAME_steps.h of `directory`, where NAME is shared, gc or fo.
    subroutine write_orbit_steps(source, formulas, directory)
        character(*), intent(in) :: source, formulas, directory
        type(writer_t) :: w
        character(:), allocatable :: message
        logical :: ok

        call parse_program(source//'module formulas'//new_line('a')//'contains'// &
                           new_line('a')//formulas, w%program, ok, message)
        call require(ok, message)
        w%instance%uniform = [str('f'), str('c')]
        w%instance%kinds = [str('wp=sp')]
        call write_shared(w, trim(directory)//'/orbit_')
        call write_guiding_centre(w, trim(directory)//'/orbit_')
        call write_full_orbit(w, trim(directory)//'/orbit_')
    end subroutine write_orbit_steps

    subroutine write_shared(w, stem)
        type(writer_t), intent(inout) :: w
        character(*), intent(in) :: stem

        call open_files(w, stem, 'shared')
        call add_type(w, 'collisions_t')
        call add_type(w, 'trace_range_t')
        call add_procedure(w, 'collide', '')
        call add_procedure(w, 'collide_velocity', '')
        call close_files(w)
    end subroutine write_shared

    !> The guiding centre for each kind of field.
    subroutine write_guiding_centre(w, stem)
        type(writer_t), intent(inout) :: w
        character(*), intent(in) :: stem
        character(6), parameter :: KINDS(4) = ['boozer', 'flux  ', 'meiss ', 'albert']
        integer, parameter :: QUANTITIES(4) = [1, 3, 5, 5], POTENTIALS(4) = [0, 0, 2, 1]
        character(:), allocatable :: kind
        type(str_t), allocatable :: bind(:)
        integer :: k

        call open_files(w, stem, 'gc')
        call add_type(w, 'gc_field_t')
        call add_type(w, 'gc_marker_t', lanes=.true.)
        call add_type(w, 'gc_state_t', lanes=.true.)
        call add_procedure(w, 'gc_start', '')
        do k = 1, size(KINDS)
            kind = '_'//trim(KINDS(k))
            w%instance%bind = [bound('kind', k - 1), bound('nq', QUANTITIES(k)), &
                               bound('np', POTENTIALS(k))]
            w%instance%external = [str('gc_start=gc_start'), str('collide=collide'), &
                                   str('double_step=double_step'//kind), &
                                   str('gc_kick=gc_kick'//kind)]
            w%instance%kinds = [str('wp=dp')]
            w%instance%out_of_line = .true.
            call add_procedure(w, 'double_step', kind)
            w%instance%kinds = [str('wp=sp')]
            w%instance%out_of_line = .false.
            call add_procedure(w, 'gc_step', kind, device=.false.)
            call add_procedure(w, 'gc_kick', kind)
            w%instance%external = [w%instance%external, &
                                   str('midpoint_step=midpoint_step'//kind)]
            call add_procedure(w, 'midpoint_step', kind, lanes=.false.)
            ! A device without double precision leaves these steps to the CPU.
            bind = w%instance%bind
            w%instance%bind = [bind, bound('doubles', 1)]
            call add_device_loops(w, 'gc_advance', kind)
            w%instance%bind = [bind, bound('doubles', 0)]
            call add_device_loops(w, 'gc_advance', kind//'_single')
        end do
        call close_files(w)
    end subroutine write_guiding_centre

    !> The full orbit and the Pauli particle.
    subroutine write_full_orbit(w, stem)
        type(writer_t), intent(inout) :: w
        character(*), intent(in) :: stem
        character(5), parameter :: MODELS(0:1) = ['boris', 'pauli']
        character(:), allocatable :: model
        integer :: k

        call open_files(w, stem, 'fo')
        call add_type(w, 'fo_field_t')
        call add_type(w, 'fo_marker_t', lanes=.true.)
        call add_type(w, 'fo_state_t', lanes=.true.)
        call add_procedure(w, 'fo_start', '')
        do k = 0, 1
            model = '_'//MODELS(k)
            w%instance%bind = [bound('pauli', k)]
            w%instance%external = [str('fo_start=fo_start'), str('collide=collide'), &
                                   str('collide_velocity=collide_velocity'), &
                                   str('fo_step=fo_step'//model), &
                                   str('fo_kick=fo_kick'//model)]
            call add_procedure(w, 'fo_step', model)
            call add_procedure(w, 'fo_kick', model)
            call add_device_loops(w, 'fo_advance', model)
        end do
        call close_files(w)
    end subroutine write_full_orbit

    !> The loop over the steps of a kernel, NAME without and NAME_collide with collisions.
    subroutine add_device_loops(w, procedure, suffix)
        type(writer_t), intent(inout) :: w
        character(*), intent(in) :: procedure, suffix
        type(str_t), allocatable :: bind(:)

        bind = w%instance%bind
        w%instance%bind = [bind, bound('collisions', 0)]
        call add_procedure(w, procedure, suffix, lanes=.false.)
        w%instance%bind = [bind, bound('collisions', 1)]
        call add_procedure(w, procedure, suffix//'_collide', lanes=.false.)
        w%instance%bind = bind
    end subroutine add_device_loops

    subroutine open_files(w, stem, name)
        type(writer_t), intent(inout) :: w
        character(*), intent(in) :: stem, name
        character(:), allocatable :: interfaces, procedures

        call open_file(w%types, stem//name//'_types.inc', '!')
        call open_file(w%lanes, stem//name//'_lanes.inc', '!')
        call open_file(w%device, stem//name//'_steps.h', '//')
        call emit_lanes_support(interfaces, procedures)
        call put(w%lanes, interfaces)
        write (w%lanes, '(a)') 'contains'
        call put(w%lanes, procedures)
        write (w%device, '(a)') '#pragma once'
        if (name == 'shared') then
            call put(w%device, emit_device_prelude())
        else
            write (w%device, '(a)') '#include "orbit_shared_steps.h"'
        end if
        if (allocated(w%instance%bind)) deallocate (w%instance%bind)
        if (allocated(w%instance%external)) deallocate (w%instance%external)
        w%instance%out_of_line = .false.
        if (allocated(w%leaves)) deallocate (w%leaves)
        allocate (w%leaves(0))
    end subroutine open_files

    subroutine close_files(w)
        type(writer_t), intent(in) :: w

        close (w%types)
        close (w%lanes)
        close (w%device)
    end subroutine close_files

    subroutine open_file(unit, name, comment)
        integer, intent(out) :: unit
        character(*), intent(in) :: name, comment

        open (newunit=unit, file=name, status='replace', action='write')
       write (unit, '(a)') comment//' Generated by gen/generate_orbit_systems.f90. '// &
            'Do not edit.'
    end subroutine open_file

    !> The type for one marker, and with lanes for a block of them as well.
    subroutine add_type(w, name, lanes)
        type(writer_t), intent(in) :: w
        character(*), intent(in) :: name
        logical, intent(in), optional :: lanes
        character(:), allocatable :: source
        logical :: ok

        call emit_type_fortran(w%program, name, source, ok)
        call require(ok, 'cannot write the type '//name)
        call put(w%types, source)
        if (present(lanes)) then
            call emit_type_lanes(w%program, name, source, ok)
            call put(w%types, source)
        end if
        call emit_type_device(w%program, name, source, ok)
        call put(w%device, source)
    end subroutine add_type

    !> The instance of `procedure` named procedure//suffix, but not for lanes or not for a
    !> device if that is false.
    subroutine add_procedure(w, procedure, suffix, lanes, device)
        type(writer_t), intent(inout) :: w
        character(*), intent(in) :: procedure, suffix
        logical, intent(in), optional :: lanes, device
        type(flat_t), allocatable :: parts(:)
        character(:), allocatable :: source, message
        integer :: k, i
        logical :: ok

        w%instance%procedure = str(procedure)
        w%instance%name = str(procedure//suffix)
        call flatten_program(w%program, w%instance, parts, ok, message)
        call require(ok, message)
        do k = 1, size(parts)
            if (parts(k)%leaf) then
                if (any([(chars(w%leaves(i)) == parts(k)%name, &
                          i=1, size(w%leaves))])) cycle
                w%leaves = [w%leaves, str(parts(k)%name)]
            end if
            if (.not. present(lanes) .or. parts(k)%leaf) then
                call emit_program_lanes(parts(k), source)
                call put(w%lanes, source)
            end if
            if (present(device) .and. .not. parts(k)%leaf) cycle
            call emit_program_device(parts(k), source)
            call put(w%device, source)
        end do
    end subroutine add_procedure

    !> A piece of source after an empty line, with one end of line.
    subroutine put(unit, source)
        integer, intent(in) :: unit
        character(*), intent(in) :: source

        write (unit, '(a)') '', source(:verify(source, new_line('a'), back=.true.))
    end subroutine put

    type(str_t) function bound(name, value)
        character(*), intent(in) :: name
        integer, intent(in) :: value

        bound = str(name//'='//chars(str(value)))
    end function bound

    subroutine require(ok, message)
        logical, intent(in) :: ok
        character(*), intent(in) :: message

        if (ok) return
        write (error_unit, '(a)') message
        error stop 1
    end subroutine require

end module orbit_step_writer
