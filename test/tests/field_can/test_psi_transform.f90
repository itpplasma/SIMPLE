program test_psi_transform
    ! Tables over psi for psi = sigma r**2 (1 + 0.4 cos(theta))/1.4 on 0 <= r <= 1, whose
    ! range at the outer surface varies by a factor of 7/3 over theta. Inside, r(psi) is
    ! known. Beyond the outer surface the tables continue along the tangent
    !     r = 1 + (psi - psi_e)/(2 psi_e),    psi_e = psi(r = 1).
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use psi_transform, only: grid_r_to_psi

    implicit none

    integer, parameter :: n_r = 62, n_th = 8, n_phi = 2, n_psi = 137
    ! The one-sided slope of the six-point polynomial at the edge, with the step
    ! d = 2/61 of psi/psi_e, has the error d**5/6 times the sixth derivative 945/64 of
    ! the square root, 9e-8. The tables reach 4/3 beyond the edge.
    real(dp), parameter :: TOL = 1.0e-6_dp
    ! Closer to the axis r(psi) is singular.
    real(dp), parameter :: R_MIN = 0.4_dp

    call check(1.0_dp)
    call check(-1.0_dp)
    print *, 'test_psi_transform passed'

contains

    subroutine check(sigma)
        real(dp), intent(in) :: sigma
        real(dp), dimension(n_r, n_th, n_phi) :: psi, aph, hth, hph, bmod
        real(dp), dimension(n_psi, n_th, n_phi) :: r_c, aph_c, hth_c, hph_c, bmod_c
        real(dp) :: r, psi_in, psi_out, psi_i, psi_e, ratio, expected
        integer :: i, j, n_beyond

        do i = 1, n_r
            r = real(i - 1, dp)/(n_r - 1)
            do j = 1, n_th
                psi(i, j, :) = r**2*edge(sigma, j)
            end do
            bmod(i, :, :) = 5.0_dp - r
        end do
        aph = bmod
        hth = bmod
        hph = bmod
        psi_in = min(0.0_dp, sigma)
        psi_out = max(0.0_dp, sigma)
        call grid_r_to_psi(0.0_dp, 1.0_dp, psi_in, psi_out, psi, aph, hth, hph, bmod, &
                           r_c, aph_c, hth_c, hph_c, bmod_c)

        n_beyond = 0
        do j = 1, n_th
            psi_e = edge(sigma, j)
            do i = 1, n_psi
                psi_i = psi_in + (psi_out - psi_in)*(i - 1)/(n_psi - 1)
                ratio = psi_i/psi_e
                if (ratio < R_MIN**2) cycle
                if (ratio > 1.0_dp) then
                    expected = 1.0_dp + 0.5_dp*(ratio - 1.0_dp)
                    n_beyond = n_beyond + 1
                else
                    expected = sqrt(ratio)
                end if
                if (abs(r_c(i, j, 1) - expected) > TOL .or. &
                    abs(bmod_c(i, j, 1) - (5.0_dp - expected)) > TOL) then
                    print *, 'sigma, theta index, psi/psi_e, r, expected ', sigma, j, &
                        ratio, r_c(i, j, 1), expected
                    error stop 'psi tables differ from the known radius'
                end if
            end do
        end do
        if (n_beyond < n_psi) error stop 'the grid must reach beyond the outer surface'
    end subroutine check

    pure real(dp) function edge(sigma, j)
        real(dp), intent(in) :: sigma
        integer, intent(in) :: j
        real(dp), parameter :: TWOPI = 2.0_dp*acos(-1.0_dp)

        edge = sigma*(1.0_dp + 0.4_dp*cos(TWOPI*(j - 1)/n_th))/1.4_dp
    end function edge
end program test_psi_transform
