!> Bounds for the radial covariant component B_s that guiding-centre orbits in Boozer
!> coordinates leave out.
!>
!> On a surface, 1/B**2 = sum eta_ml exp(i(m theta + l phi)), and radial force balance gives
!>
!>     (iota d_theta + d_phi) B_s = B_phi' + iota B_theta' + mu0 p' (B_phi + iota B_theta)/B**2.
!>
!> Its surface average fixes p', so that for (m, l) /= 0
!>
!>     B_s = sum beta_ml exp(i(m theta + l phi)),
!>     |beta_ml| = |B_phi' + iota B_theta'| |eta_ml/eta_00|/|iota m + l|
!>
!> up to a flux function, which a shift of the toroidal angle removes. With
!>
!>     rho_max = m v c/(q B_min)
!>     d = |A_theta' B_phi - A_phi' B_theta| - rho_max |B_theta' B_phi - B_phi' B_theta|
!>     C1 = rho_max/d sum |beta_ml| |m B_phi - l B_theta|
!>     C2 = 2 rho_max B_max/(B_min**2 d) sum |beta_ml| sum |B_ml| |m B_phi - l B_theta|.
!>
!> For d > 0 and C1 < 1 the radial drift without B_s has a relative error of at most
!> C1/(1 - C1), and the orbits with B_s are the ones without it, in angles shifted by a
!> gyroradius, for a Hamiltonian that differs by at most the fraction C2.
module boozer_radial_bound
    use, intrinsic :: iso_fortran_env, only: dp => real64

    implicit none
    private

    public :: radial_component_harmonics, radial_component_bounds
    public :: report_radial_component, radial_drift_bound

    integer, parameter, public :: MODES = 16
    integer, parameter :: POINTS = 4*MODES
    real(dp), parameter :: TWOPI = 8.0_dp*atan(1.0_dp)

    type, public :: boozer_surface_t
        real(dp) :: iota, dA_theta, dA_phi, B_theta, dB_theta, B_phi, dB_phi, B_min
        integer :: nper
        complex(dp) :: B(-MODES:MODES, -MODES:MODES)     ! l/nper, m
        complex(dp) :: beta(-MODES:MODES, -MODES:MODES)  ! B_s, without its average
    end type boozer_surface_t

contains

    subroutine radial_component_harmonics(s, surf)
        use boozer_sub, only: splint_boozer_coord
        use new_vmec_stuff_mod, only: nper

        real(dp), intent(in) :: s
        type(boozer_surface_t), intent(out) :: surf
        real(dp) :: bmod(0:POINTS - 1, 0:POINTS - 1), skip, skip3(3), skip6(6), drive
        complex(dp) :: eta(-MODES:MODES, -MODES:MODES)
        integer :: i, j, l, m

        surf%nper = nper
        do j = 0, POINTS - 1
            do i = 0, POINTS - 1
                call splint_boozer_coord(s, TWOPI*j/POINTS, TWOPI*i/(POINTS*nper), 0, &
                                   skip, skip, surf%dA_theta, surf%dA_phi, skip, skip, &
                                         surf%B_theta, surf%dB_theta, skip, &
                                         surf%B_phi, surf%dB_phi, skip, &
                                         bmod(i, j), skip3, skip6, skip, skip3, skip6)
            end do
        end do
        surf%iota = -surf%dA_phi/surf%dA_theta
        surf%B_min = minval(bmod)
        surf%B = harmonics(bmod)
        eta = harmonics(bmod**(-2))
        drive = surf%dB_phi + surf%iota*surf%dB_theta
        do m = -MODES, MODES
            do l = -MODES, MODES
                surf%beta(l, m) = 0.0_dp
                if (l == 0 .and. m == 0) cycle
                surf%beta(l, m) = -drive*eta(l, m)/eta(0, 0) &
                                  /cmplx(0.0_dp, surf%iota*m + l*nper, dp)
            end do
        end do
    end subroutine radial_component_harmonics

    !> rho = m v c/q in G cm. c1 is huge where the criterion does not apply.
    subroutine radial_component_bounds(s, rho, c1, c2)
        real(dp), intent(in) :: s, rho
        real(dp), intent(out) :: c1, c2
        type(boozer_surface_t) :: surf
        real(dp) :: rho_max, d, across(-MODES:MODES, -MODES:MODES)
        integer :: l, m

        call radial_component_harmonics(s, surf)
        rho_max = rho/surf%B_min
        d = abs(surf%dA_theta*surf%B_phi - surf%dA_phi*surf%B_theta) &
            - rho_max*abs(surf%dB_theta*surf%B_phi - surf%dB_phi*surf%B_theta)
        c1 = huge(1.0_dp)
        c2 = huge(1.0_dp)
        if (d <= 0.0_dp) return
        do m = -MODES, MODES
            do l = -MODES, MODES
                across(l, m) = abs(m*surf%B_phi - l*surf%nper*surf%B_theta)
            end do
        end do
        c1 = rho_max/d*sum(abs(surf%beta)*across)
        c2 = 2.0_dp*rho_max*sum(abs(surf%B))/(surf%B_min**2*d) &
             *sum(abs(surf%beta))*sum(abs(surf%B)*across)
    end subroutine radial_component_bounds

    subroutine report_radial_component(rho)
        real(dp), intent(in) :: rho
        !> A drift changed by 1 % by the radial current of an equilibrium file changes the
        !> losses. The same change by B_s is taken to matter as much.
        real(dp), parameter :: LARGE = 0.01_dp
        real(dp) :: drift, energy

        drift = radial_drift_bound(rho, energy)
        print '(a)', ' Boozer coordinates: orbits leave out the radial covariant field component.'
        if (drift < huge(drift)) print '(2(a,es8.1))', &
            '   bounds on s = 0.05..0.95: relative radial drift ', drift, &
            ', relative energy ', energy
        if (drift > LARGE) print '(a)', &
            '   WARNING: this can change the losses by several percent. '// &
            'integ_coords = ''flux'' keeps it (equilibrium files only).'
    end subroutine report_radial_component

    !> Largest relative change of the radial drift, huge where there is no bound.
    real(dp) function radial_drift_bound(rho, energy) result(drift)
        real(dp), intent(in) :: rho
        real(dp), intent(out), optional :: energy
        integer, parameter :: SURFACES = 19
        real(dp) :: c1(SURFACES), c2(SURFACES)
        integer :: k

        do k = 1, SURFACES
            call radial_component_bounds(k/real(SURFACES + 1, dp), rho, c1(k), c2(k))
        end do
        drift = huge(drift)
        if (all(c1 < 1.0_dp)) drift = maxval(c1/(1.0_dp - c1))
        if (present(energy)) energy = maxval(c2)
    end function radial_drift_bound

    pure function harmonics(f) result(c)
        real(dp), intent(in) :: f(0:, 0:)
        complex(dp) :: c(-MODES:MODES, -MODES:MODES)
        complex(dp) :: wave(-MODES:MODES, 0:POINTS - 1)
        integer :: i, k

        do i = 0, POINTS - 1
            do k = -MODES, MODES
                wave(k, i) = exp(cmplx(0.0_dp, -TWOPI*k*i/POINTS, dp))/POINTS
            end do
        end do
        c = matmul(matmul(wave, f), transpose(wave))
    end function harmonics

end module boozer_radial_bound
