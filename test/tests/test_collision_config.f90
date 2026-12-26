program test_collision_config
    ! The background plasma comes from the namelist profiles. Values for it in the
    ! namelist config are rejected instead of ignored if the markers collide.
    use params, only: swcoll, densi2, tempe, validate_collision_config
    implicit none

    character(16) :: mode

    call get_command_argument(1, mode)
    swcoll = .true.
    select case (trim(mode))
    case ('defaults')
        continue
    case ('no_collisions')
        swcoll = .false.
        tempe = 2.0d3
    case ('density')
        densi2 = 1.0d12
    case ('temperature')
        tempe = 2.0d3
    case default
        error stop 'unknown mode'
    end select
    call validate_collision_config
end program test_collision_config
