!> |B| of DESC and GVEC files through SIMPLE's own file dispatch, against the codes'
!> evaluation of the same states (libneo test/equilibrium).
program test_equilibrium_input
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use simple, only: init_vmec
    use field, only: field_from_file
    use field_base, only: magnetic_field_t
    use field_vmec, only: vmec_field_t
    use reference_coordinates, only: init_reference_coordinates

    implicit none

    real(dp), parameter :: GAUSS_PER_T = 1.0e4_dp
    integer, parameter :: MULTHARM = 14
    ! Error of the 201 sampled surfaces: 1.3e-5 (DESC) and 3.7e-6 (GVEC) here, 6.3e-6 and
    ! 8.7e-7 with 401 surfaces, unchanged with twice the angular points.
    real(dp), parameter :: TOL = 2.0e-5_dp
    character(len=512) :: dir
    logical :: failed

    call get_command_argument(1, dir)
    failed = .false.
    call compare('desc_asymmetric', '.h5', 0.0_dp)
    ! The random GVEC state is not regular at the axis, SIMPLE's axis healing makes it so.
    call compare('gvec_state', '.dat', 0.1_dp)
    if (failed) error stop 'test_equilibrium_input FAILED'

contains

    subroutine compare(name, suffix, smin)
        character(len=*), intent(in) :: name, suffix
        real(dp), intent(in) :: smin
        class(magnetic_field_t), allocatable :: field
        character(len=:), allocatable :: path
        real(dp) :: row(10), Acov(3), hcov(3), Bmod, fper, error
        integer :: unit, ios, n

        path = trim(dir)//'/'//name
        call init_vmec(path//suffix, 5, 5, MULTHARM, fper)
        call init_reference_coordinates(path//suffix)
        call field_from_file(path//suffix, field)
        select type (field)
        type is (vmec_field_t)
        class default
            print *, name, ' is not read as an equilibrium'
            failed = .true.
            return
        end select
        error = 0.0_dp
        n = 0
        open (newunit=unit, file=path//'.txt', status='old', action='read')
        read (unit, *)
        do
            read (unit, *, iostat=ios) row
            if (ios /= 0) exit
            if (row(1) < smin) cycle
            call field%evaluate(row(1:3), Acov, hcov, Bmod)
            error = max(error, abs(Bmod/GAUSS_PER_T/row(7) - 1.0_dp))
            n = n + 1
        end do
        close (unit)
       print '(a,i4,a,es9.2)', name, n, ' points, largest relative error of |B| ', error
        if (n == 0 .or. .not. error < TOL) failed = .true.
    end subroutine compare
end program test_equilibrium_input
