program test_fo_coils
    ! orbit_coord = 2 on the NCSX coils, thinned to every 16th vertex: splined coil
    ! field against Biot-Savart, position inversion and loss decision against the VMEC chart, and the classical
    ! Pauli particle (orbit_model = 8) through init_fo and orbit_timestep_fo.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use simple, only: init_params, init_fo, orbit_timestep_fo, tracer_t
    use simple_main, only: init_field
    use orbit_fo_boris, only: fo_state_t
    use orbit_fo_coils, only: fo_coils_field, fo_coils_cart, fo_coils_locate, &
                              COILS_INSIDE, COILS_OUTSIDE
    use field_coils, only: coils_field_t, create_coils_field
    use params, only: field_input, coord_input, integmode, orbit_coord, orbit_model, &
                      ORBIT_CPP_BORIS, ORBIT_COORD_COILS
    use velo_mod, only: isw_field_type
    use magfie_sub, only: REFCOORDS
    use coarse_coils, only: write_coarse_coils
    implicit none

    ! Alpha orbit widths of a reactor (a = 1.7 m, 5.9 T) at the size and field of the
    ! NCSX file.
    real(dp), parameter :: energy_ev = 900.0_dp
    integer, parameter :: steps = 256
    character(*), parameter :: coils_file = 'coils_fo.simple'
    type(tracer_t) :: norb
    integer :: nfail

    nfail = 0
    isw_field_type = REFCOORDS
    integmode = 0
    orbit_model = ORBIT_CPP_BORIS
    orbit_coord = ORBIT_COORD_COILS
    call write_coarse_coils('coils.simple', coils_file, 16)
    field_input = coils_file
    coord_input = 'wout_ncsx.nc'
    call init_field(norb, 'wout_ncsx.nc', 5, 5, 5, integmode)
    call init_params(norb, 2, 4, energy_ev, steps, 1, 1.0e-13_dp)

    call check_field_against_coils
    call check_locate
    call check_outside
    call check_trapped_orbit

    if (nfail > 0) error stop 'test_fo_coils failed'
    print *, 'test_fo_coils passed'

contains

    ! Field and gradient at points of the whole torus. The gradient reference is a
    ! central difference of Biot-Savart with step 1 cm: truncation (h/L)^2/6 with
    ! L > 20 cm is below 5e-4.
    subroutine check_field_against_coils
        type(coils_field_t) :: coils
        real(dp) :: u(3), x(3), xs(3), a(3), h(3), b, bvec(3), bmod, gradb(3)
        real(dp) :: b_plus, b_minus, gradb_ref(3), err_b, err_grad
        real(dp), parameter :: dx = 1.0_dp
        integer :: i, k

        call create_coils_field(coils_file, coils)
        err_b = 0.0_dp
        err_grad = 0.0_dp
        do i = 1, 24
            u = [0.04_dp*i, 1.3_dp*i, 0.9_dp*i]
            call fo_coils_cart(u, x)
            call coils%evaluate(x, a, h, b)
            call fo_coils_field(x, bvec, bmod, gradb)
            do k = 1, 3
                xs = x
                xs(k) = x(k) + dx
                call coils%evaluate(xs, a, h, b_plus)
                xs(k) = x(k) - dx
                call coils%evaluate(xs, a, h, b_minus)
                gradb_ref(k) = (b_plus - b_minus)/(2.0_dp*dx)
            end do
            call coils%evaluate(x, a, h, b)
            err_b = max(err_b, norm2(bvec - b*h)/b)
            err_grad = max(err_grad, norm2(gradb - gradb_ref)/norm2(gradb_ref))
        end do
        print '(a,2es10.2)', ' relative error of B and grad|B|: ', err_b, err_grad
        call check('coil field equals Biot-Savart', err_b < 1.0e-6_dp)
        call check('grad|B| equals Biot-Savart difference', err_grad < 2.0e-3_dp)
    end subroutine check_field_against_coils

    ! Inversion from a start on the opposite side of the axis, across which rho and
    ! theta of the warm start are discontinuous.
    subroutine check_locate
        real(dp) :: u(3), x(3), x_back(3), guess(3), u_out(3), err
        integer :: i, status, n_outside

        err = 0.0_dp
        n_outside = 0
        do i = 1, 40
            u = [0.024_dp*i, 1.3_dp*i, 0.9_dp*i]
            call fo_coils_cart(u, x)
            guess = [0.1_dp, u(2) + 2.5_dp, u(3) - 0.01_dp]
            call fo_coils_locate(x, guess, u_out, status)
            if (status /= COILS_INSIDE) then
                n_outside = n_outside + 1
                cycle
            end if
            call fo_coils_cart(u_out, x_back)
            err = max(err, norm2(x_back - x), abs(u_out(1) - u(1))*norm2(x))
        end do
        print '(a,es10.2,a,i0)', ' largest inversion error (cm): ', err, &
            ', wrongly outside: ', n_outside
        call check('interior points are inside', n_outside == 0)
        call check('inversion returns the point', err < 1.0e-5_dp)
    end subroutine check_locate

    ! Points 0.5 % of the distance to the axis beyond the surface are lost.
    subroutine check_outside
        real(dp) :: x_axis(3), x_edge(3), x(3), u_out(3), phi, theta
        integer :: i, status, n_inside

        n_inside = 0
        do i = 1, 40
            theta = 1.3_dp*i
            phi = 0.9_dp*i
            call fo_coils_cart([0.98_dp, theta, phi], x_axis)
            call fo_coils_cart([1.0_dp, theta, phi], x_edge)
            x = x_edge + 0.25_dp*(x_edge - x_axis)
            call fo_coils_locate(x, [0.99_dp, theta, phi], u_out, status)
            if (status /= COILS_OUTSIDE .or. u_out(1) < 1.0_dp) n_inside = n_inside + 1
        end do
        call check('exterior points are lost', n_inside == 0)
    end subroutine check_outside

    ! A trapped marker bounces only through -mu grad|B|. The scheme is of second
    ! order, so a step four times smaller cuts the energy error by about 16.
    subroutine check_trapped_orbit
        real(dp) :: err_coarse, err_fine, s_min, s_max
        integer :: turns, turns_fine

        call trace(1, err_coarse, turns, s_min, s_max)
        call trace(4, err_fine, turns_fine, s_min, s_max)
        print '(a,2es10.2,a,2(i0,1x),a,2f8.4)', ' energy error: ', err_coarse, &
            err_fine, '  turning points: ', turns, turns_fine, ' rho: ', s_min, s_max
        call check('trapped marker bounces', turns >= 4)
        call check('turning points independent of the step', turns == turns_fine)
        call check('energy error is bounded', err_coarse < 1.0e-2_dp)
        call check('energy error is of second order', &
                   err_coarse/err_fine > 10.0_dp .and. err_coarse/err_fine < 25.0_dp)
    end subroutine check_trapped_orbit

    subroutine trace(refine, energy_error, turns, rho_min, rho_max)
        integer, intent(in) :: refine
        real(dp), intent(out) :: energy_error, rho_min, rho_max
        integer, intent(out) :: turns
        real(dp), parameter :: z0(5) = [0.4_dp, 0.5_dp, 0.2_dp, 1.0_dp, 0.1_dp]
        type(fo_state_t) :: fo
        real(dp) :: z(5), bvec(3), bmod, gradb(3), energy, pitch
        integer :: i, ierr

        z = z0
        call init_fo(fo, z, norb%dtaumin/refine)
        energy_error = 0.0_dp
        turns = 0
        rho_min = z(1)
        rho_max = z(1)
        pitch = z(5)
        do i = 1, 8000*refine
            call orbit_timestep_fo(fo, z, ierr)
            if (ierr /= 0) then
                call check('trapped marker stays confined', .false.)
                return
            end if
            ! Synchronised to the position by the symmetric splitting.
            call fo_coils_field(fo%x, bvec, bmod, gradb)
            energy = 0.5_dp*dot_product(fo%v, fo%v) + fo%mu*bmod
            energy_error = max(energy_error, abs(energy - 1.0_dp))
            if (z(5)*pitch < 0.0_dp) turns = turns + 1
            pitch = z(5)
            rho_min = min(rho_min, z(1))
            rho_max = max(rho_max, z(1))
        end do
    end subroutine trace

    subroutine check(name, ok)
        character(*), intent(in) :: name
        logical, intent(in) :: ok

        if (ok) then
            print *, 'PASS ', name
        else
            print *, 'FAIL ', name
            nfail = nfail + 1
        end if
    end subroutine check

end program test_fo_coils
