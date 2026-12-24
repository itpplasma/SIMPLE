!> B_s from radial force balance against B_s that libneo projects from the geometry of a
!> solved DESC equilibrium with finite pressure, and the bounds against its values.
program test_boozer_radial_bound
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use boozer_radial_bound, only: boozer_surface_t, radial_component_harmonics, &
                                   radial_component_bounds, MODES
    use boozer_coordinates_mod, only: use_B_r
    use boozer_sub, only: get_boozer_coordinates, splint_boozer_coord
    use simple, only: init_vmec

    implicit none

    integer, parameter :: N = 24
    real(dp), parameter :: TWOPI = 8.0_dp*atan(1.0_dp)
    real(dp), parameter :: RHO = 2.7e5_dp  ! G cm, alpha particle of 3.5 MeV
    ! Force residual of this equilibrium with 8 radial and poloidal modes. DESC's
    ! HELIOTRON example, solved with more modes, gives 4e-3 to 9e-3.
    real(dp), parameter :: TOL = 5.0e-2_dp
    character(len=512) :: file
    real(dp) :: fper
    logical :: failed

    call get_command_argument(1, file)
    call init_vmec(trim(file), 5, 5, 5, fper)
    use_B_r = .true.
    call get_boozer_coordinates
    failed = .false.
    call check_surface(0.25_dp)
    call check_surface(0.5_dp)
    call check_surface(0.75_dp)
    if (failed) error stop 'test_boozer_radial_bound FAILED'

contains

    subroutine check_surface(s)
        real(dp), intent(in) :: s
        type(boozer_surface_t) :: surf
        real(dp), dimension(N, N) :: exact, across, across_B, balance
        real(dp) :: c1, c2, x1, x2, difference, B_max, theta, phi, d
        real(dp) :: B, dB(3), Br, dBr(3), skip, skip6(6)
        integer :: i, j, l, m

        call radial_component_harmonics(s, surf)
        call radial_component_bounds(s, RHO, c1, c2)
        B_max = 0.0_dp
        do j = 1, N
            do i = 1, N
                theta = TWOPI*j/N
                phi = TWOPI*i/(N*surf%nper)
                call splint_boozer_coord(s, theta, phi, 0, skip, skip, surf%dA_theta, &
                                         surf%dA_phi, skip, skip, surf%B_theta, &
                                         surf%dB_theta, skip, surf%B_phi, surf%dB_phi, &
                                         skip, B, dB, skip6, Br, dBr, skip6)
                exact(i, j) = Br
                B_max = max(B_max, B)
                across(i, j) = surf%B_phi*dBr(2) - surf%B_theta*dBr(3)
                across_B(i, j) = surf%B_phi*dB(2) - surf%B_theta*dB(3)
                balance(i, j) = 0.0_dp
                do m = -MODES, MODES
                    do l = -MODES, MODES
                        balance(i, j) = balance(i, j) + real(surf%beta(l, m) &
                                 *exp(cmplx(0.0_dp, m*theta + l*surf%nper*phi, dp)), dp)
                    end do
                end do
            end do
        end do
        exact = exact - sum(exact)/N**2
        d = abs(surf%dA_theta*surf%B_phi - surf%dA_phi*surf%B_theta)
        difference = maxval(abs(balance - exact))/maxval(abs(exact))
        ! Values that occur on the surface, up to B_min against B_max in rho.
        x1 = RHO/B_max*maxval(abs(across))/d
        x2 = 2.0_dp*RHO*maxval(abs(exact))*maxval(abs(across_B))/(B_max**2*d)
        print '(a,f5.2,a,es9.2,a,es9.2,4(a,es9.2))', 's', s, '  max|B_s|', &
        maxval(abs(exact)), '  relative difference', difference, '  C1', c1, ' >', x1, &
            '  C2', c2, ' >', x2
        if (.not. (difference < TOL .and. c1 > x1 .and. c2 > x2 .and. c1 < 2.0_dp*x1)) &
            failed = .true.
    end subroutine check_surface

end program test_boozer_radial_bound
