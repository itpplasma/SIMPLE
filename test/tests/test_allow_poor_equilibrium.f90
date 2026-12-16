program test_allow_poor_equilibrium
    use params, only: read_config, reset_config
    use field_can_mod, only: boozer_quality

    implicit none

    call reset_config
    call write_config("poor_on.in", .true.)
    call read_config("poor_on.in")
    if (.not. boozer_quality%allow_poor_equilibrium) &
        error stop "allow_poor_equilibrium does not reach the Boozer check"
    if (trim(boozer_quality%override_reason) /= "scan") &
        error stop "poor_equilibrium_reason does not reach the Boozer check"

    call write_config("poor_off.in", .false.)
    call reset_config
    call read_config("poor_off.in")
    if (boozer_quality%allow_poor_equilibrium) &
        error stop "allow_poor_equilibrium stays set after reading a new config"

    call delete_file("poor_on.in")
    call delete_file("poor_off.in")

contains

    subroutine write_config(path, allow)
        character(len=*), intent(in) :: path
        logical, intent(in) :: allow
        integer :: unit

        open (newunit=unit, file=path, status="replace", action="write")
        write (unit, '(A)') "&config"
        if (allow) then
            write (unit, '(A)') "  allow_poor_equilibrium = .true."
            write (unit, '(A)') "  poor_equilibrium_reason = 'scan'"
        end if
        write (unit, '(A)') "/"
        close (unit)
    end subroutine write_config

    subroutine delete_file(path)
        character(len=*), intent(in) :: path
        integer :: unit

        open (newunit=unit, file=path, status="old")
        close (unit, status="delete")
    end subroutine delete_file
end program test_allow_poor_equilibrium
