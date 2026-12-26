program generate_test_boozer_chartmap
    !> Write an analytic circular-tokamak Boozer chartmap for the chartmap tests.
    use, intrinsic :: iso_fortran_env, only: dp => real64
use netcdf, only: nf90_create, nf90_netcdf4, nf90_def_dim, nf90_def_var, nf90_put_att, &
                      nf90_enddef, nf90_put_var, nf90_close, nf90_double, nf90_int, &
                      nf90_global, nf90_noerr, nf90_strerror
    implicit none
    integer, parameter :: nfp = 2, n_rho = 17, n_theta = 33, n_zeta = 33
    real(dp), parameter :: b0 = 2.0e4_dp, r0 = 150.0_dp, a = 50.0_dp, iota = 0.5_dp
    real(dp), parameter :: rho_min = 1.0e-3_dp, epsilon = a/r0
    real(dp), parameter :: torflux = 0.5_dp*b0*a*a
    real(dp) :: twopi, rho(n_rho), s(n_rho), theta(n_theta), zeta(n_zeta)
    real(dp) :: a_phi(n_rho), b_theta(n_rho), b_phi(n_rho)
    real(dp), dimension(n_rho, n_theta, n_zeta) :: x, y, z, bmod
    integer :: nc, d_rho, d_s, d_theta, d_zeta, v(12), ir, it, iz
    character(len=1024) :: filename
    real(dp) :: radius

    filename = 'test_boozer_chartmap.nc'
    if (command_argument_count() > 0) call get_command_argument(1, filename)
    twopi = 2.0_dp*acos(-1.0_dp)
    do ir = 1, n_rho
        rho(ir) = rho_min + (1.0_dp - rho_min)*real(ir - 1, dp)/real(n_rho - 1, dp)
        s(ir) = rho_min**2 + (1.0_dp - rho_min**2)*real(ir - 1, dp)/real(n_rho - 1, dp)
    end do
    a_phi = -torflux*iota*s
    b_theta = b0*epsilon*iota
    b_phi = b0*r0
    theta = twopi*[(real(it, dp), it=0, n_theta - 1)]/n_theta
    zeta = twopi/nfp*[(real(iz, dp), iz=0, n_zeta - 1)]/n_zeta
    ! Geometry and Bmod on the endpoint-excluded angular grid.
    do iz = 1, n_zeta
        do it = 1, n_theta
            do ir = 1, n_rho
                radius = r0 + a*rho(ir)*cos(theta(it))
                x(ir, it, iz) = radius*cos(zeta(iz))
                y(ir, it, iz) = radius*sin(zeta(iz))
                z(ir, it, iz) = a*rho(ir)*sin(theta(it))
                bmod(ir, it, iz) = b0/(1.0_dp + rho(ir)*epsilon*cos(theta(it)))
            end do
        end do
    end do

    call check(nf90_create(trim(filename), nf90_netcdf4, nc), 'create')
    call check(nf90_def_dim(nc, 'rho', n_rho, d_rho), 'dim rho')
    call check(nf90_def_dim(nc, 's', n_rho, d_s), 'dim s')
    call check(nf90_def_dim(nc, 'theta', n_theta, d_theta), 'dim theta')
    call check(nf90_def_dim(nc, 'zeta', n_zeta, d_zeta), 'dim zeta')
    call check(nf90_def_var(nc, 'rho', nf90_double, [d_rho], v(1)), 'rho')
    call check(nf90_def_var(nc, 's', nf90_double, [d_s], v(2)), 's')
    call check(nf90_def_var(nc, 'theta', nf90_double, [d_theta], v(3)), 'theta')
    call check(nf90_def_var(nc, 'zeta', nf90_double, [d_zeta], v(4)), 'zeta')
    call check(nf90_def_var(nc, 'x', nf90_double, [d_rho, d_theta, d_zeta], v(5)), 'x')
    call check(nf90_def_var(nc, 'y', nf90_double, [d_rho, d_theta, d_zeta], v(6)), 'y')
    call check(nf90_def_var(nc, 'z', nf90_double, [d_rho, d_theta, d_zeta], v(7)), 'z')
    call check(nf90_def_var(nc, 'A_phi', nf90_double, [d_s], v(8)), 'A_phi')
    call check(nf90_def_var(nc, 'B_theta', nf90_double, [d_rho], v(9)), 'B_theta')
    call check(nf90_def_var(nc, 'B_phi', nf90_double, [d_rho], v(10)), 'B_phi')
    call check(nf90_def_var(nc, 'Bmod', nf90_double, [d_rho, d_theta, d_zeta], v(11)), 'Bmod')
 call check(nf90_def_var(nc, 'num_field_periods', nf90_int, v(12)), 'num_field_periods')
    do it = 5, 7
        call check(nf90_put_att(nc, v(it), 'units', 'cm'), 'units')
    end do
    call check(nf90_put_att(nc, v(8), 'radial_abscissa', 's'), 'radial_abscissa')
call check(nf90_put_att(nc, nf90_global, 'rho_convention', 'rho_tor'), 'rho_convention')
    call check(nf90_put_att(nc, nf90_global, 'zeta_convention', 'boozer'), 'zeta_convention')
    call check(nf90_put_att(nc, nf90_global, 'rho_lcfs', 1.0_dp), 'rho_lcfs')
    call check(nf90_put_att(nc, nf90_global, 'boozer_field', 1), 'boozer_field')
    call check(nf90_put_att(nc, nf90_global, 'torflux', torflux), 'torflux')
    call check(nf90_enddef(nc), 'enddef')
    call check(nf90_put_var(nc, v(1), rho), 'put rho')
    call check(nf90_put_var(nc, v(2), s), 'put s')
    call check(nf90_put_var(nc, v(3), theta), 'put theta')
    call check(nf90_put_var(nc, v(4), zeta), 'put zeta')
    call check(nf90_put_var(nc, v(5), x), 'put x')
    call check(nf90_put_var(nc, v(6), y), 'put y')
    call check(nf90_put_var(nc, v(7), z), 'put z')
    call check(nf90_put_var(nc, v(8), a_phi), 'put A_phi')
    call check(nf90_put_var(nc, v(9), b_theta), 'put B_theta')
    call check(nf90_put_var(nc, v(10), b_phi), 'put B_phi')
    call check(nf90_put_var(nc, v(11), bmod), 'put Bmod')
    call check(nf90_put_var(nc, v(12), nfp), 'put num_field_periods')
    call check(nf90_close(nc), 'close')
    print '(a,a)', 'Generated ', trim(filename)

contains

    subroutine check(status, context)
        integer, intent(in) :: status
        character(len=*), intent(in) :: context

        if (status == nf90_noerr) return
        print '(4a)', 'Error: ', context, ': ', trim(nf90_strerror(status))
        error stop 'could not write the chartmap'
    end subroutine check

end program generate_test_boozer_chartmap
