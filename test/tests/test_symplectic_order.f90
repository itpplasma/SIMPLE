program test_symplectic_order
    ! Orders of convergence of the symplectic schemes selectable by integmode on a
    ! smooth orbit. The state compared is (p_theta, theta, phi, p_phi): after an
    ! implicit-explicit Euler step the stored radius still belongs to the previous
    ! p_theta.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use orbit_symplectic, only: orbit_sympl_init, orbit_timestep_sympl
    use orbit_symplectic_base, only: symplectic_integrator_t, EXPL_IMPL_EULER, &
                     IMPL_EXPL_EULER, MIDPOINT, GAUSS1, GAUSS2, GAUSS3, GAUSS4, LOBATTO3
    use field_can_mod, only: field_can_t, field_can_init, eval_field => evaluate, &
                             field_can_from_name

    implicit none

    real(dp), parameter :: t_end = 1950.0_dp  ! a quarter bounce period
    integer, parameter :: schemes(7) = [EXPL_IMPL_EULER, IMPL_EXPL_EULER, MIDPOINT, &
                                        GAUSS1, GAUSS2, GAUSS3, LOBATTO3]
    integer, parameter :: expected(7) = [1, 1, 2, 2, 4, 6, 4]
    integer, parameter :: nsteps(7) = [512, 512, 64, 64, 8, 8, 8]
    real(dp), parameter :: order_tol = 0.5_dp

    type(field_can_t) :: f
    real(dp) :: z0(4), zref(4), err_coarse, err_fine, order
    integer :: k, nfail

    call field_can_from_name('test')
    call field_can_init(f, 1.0e-5_dp, 1.0_dp, 0.0_dp)
    z0 = [0.1_dp, 1.5_dp, 0.0_dp, 0.0_dp]
    call eval_field(f, z0(1), z0(2), z0(3), 0)
    z0(4) = f%vpar*f%hph + f%Aph/f%ro0

    zref = final_state(GAUSS4, 256)
    nfail = 0
    do k = 1, size(schemes)
        err_coarse = maxval(abs(final_state(schemes(k), nsteps(k)) - zref))
        err_fine = maxval(abs(final_state(schemes(k), 2*nsteps(k)) - zref))
        order = log(err_coarse/err_fine)/log(2.0_dp)
        write (*, '(a, i3, 2es11.3, a, f6.2)') 'integmode', schemes(k), err_coarse, &
            err_fine, '  order ', order
        if (abs(order - expected(k)) > order_tol) nfail = nfail + 1
    end do
    if (nfail > 0) error stop 'symplectic scheme misses its order'

contains

    function final_state(mode, nt) result(z)
        integer, intent(in) :: mode, nt
        real(dp) :: z(4)
        type(symplectic_integrator_t) :: si
        type(field_can_t) :: field
        integer :: kt, ierr

        field = f
        call orbit_sympl_init(si, field, z0, t_end/nt, 1, 1.0e-13_dp, mode)
        do kt = 1, nt
            call orbit_timestep_sympl(si, field, ierr)
            if (ierr /= 0) error stop 'orbit failed'
        end do
        z = [field%pth, si%z(2:4)]
    end function final_state

end program test_symplectic_order
