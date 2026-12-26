module magfie_sub
use spline_vmec_sub, only: vmec_field
use field_can_meiss, only: magfie_meiss, field_noncan
use field_can_albert, only: magfie_albert
use magfie_can_boozer_sub, only: magfie_can, magfie_boozer
use field_base, only: magnetic_field_t
use field_splined, only: splined_field_t
use field_gc_tables, only: gc_tables_t, evaluate_gc_tables
use field_spectre, only: spectre_field_t
#ifdef SIMPLE_ENABLE_VMECPP
    use field_vmecpp, only: magfie_vmecpp
#endif
use libneo_coordinates, only: coordinate_system_t, chartmap_coordinate_system_t, UNKNOWN, &
                              RHO_TOR, RHO_POL, PSI_TOR_NORM, PSI_POL_NORM

implicit none

! Define real(dp) kind parameter
integer, parameter :: dp = kind(1.0d0)

! SIMPLE runs in Gaussian-CGS; the SPECTRE field returns SI (Tesla, meter).
real(dp), parameter :: TESLA_TO_GAUSS = 1.0d4
real(dp), parameter :: M_TO_CM = 1.0d2
real(dp), parameter :: M3_TO_CM3 = 1.0d6

abstract interface
  subroutine magfie_base(x,bmod,sqrtg,bder,hcovar,hctrvr,hcurl)
    import :: dp
    !            x(i)   - set of 3 curvilinear space coordinates (input)
    !            bmod   - dimensionless magnetic field module: bmod=B/B_ref
    !            sqrtg  - Jacobian of space coordinates (square root of
    !                     metric tensor
    !            bder   - derivatives of logarithm of bmod over space coords
    !                     (covariant vector)
    !            hcovar - covariant components of the unit vector along
    !                     the magnetic field
    !            hctrvr - contravariant components of the unit vector along
    !                     the magnetic field
    !            hcurl  - contravariant components of the curl of this vector
    real(dp), intent(in) :: x(3)
    real(dp), intent(out) :: bmod,sqrtg
    real(dp), intent(out) :: bder(3),hcovar(3),hctrvr(3),hcurl(3)
  end subroutine magfie_base
end interface

procedure(magfie_base), pointer :: magfie => null()

integer, parameter :: TEST=-1, CANFLUX=0, VMEC=1, BOOZER=2, MEISS=3, ALBERT=4, &
                          REFCOORDS = 5, SPECTRE = 6, VMECPP = 7

    class(magnetic_field_t), allocatable, target :: refcoords_field
type(gc_tables_t) :: gc_tables
type(spectre_field_t), allocatable :: spectre_field

contains

logical function has_magfie_refcoords_field()
  has_magfie_refcoords_field = allocated(refcoords_field) &
                               .or. gc_tables%initialized
  if (has_magfie_refcoords_field) return
  has_magfie_refcoords_field = allocated(field_noncan)
end function has_magfie_refcoords_field

!> Splines of A_i, h_i and |B| over the integration coordinates, null unless the active
!> reference field is splined on flux surfaces.
    function refcoords_splines() result(splines)
        use interpolate, only: BatchSplineData3D
        type(BatchSplineData3D), pointer :: splines

        splines => null()
        if (.not. allocated(refcoords_field)) return
        select type (refcoords_field)
        type is (splined_field_t)
            if (refcoords_field%flux_surfaces) splines => refcoords_field%splines
        end select
    end function refcoords_splines

subroutine set_magfie_refcoords_field(field)
  class(magnetic_field_t), intent(in) :: field

  if (allocated(refcoords_field)) deallocate (refcoords_field)
  allocate (refcoords_field, source=field)
end subroutine set_magfie_refcoords_field

subroutine move_magfie_refcoords_field(field)
    ! A splined chart field can take tens of GB; a copy would double peak memory.
    class(magnetic_field_t), allocatable, intent(inout) :: field

    if (allocated(refcoords_field)) deallocate (refcoords_field)
    call move_alloc(field, refcoords_field)
end subroutine move_magfie_refcoords_field

subroutine set_magfie_spectre_field(field)
  type(spectre_field_t), intent(in) :: field

  if (allocated(spectre_field)) deallocate (spectre_field)
  allocate (spectre_field, source=field)
end subroutine set_magfie_spectre_field

    subroutine axis_radial_coordinate(radial_is_rho, ierr)
        ! The RK axis map must follow the active evaluator's integration chart.
        ! Non-reference evaluators retain their existing flux-coordinate recovery.
        logical, intent(out) :: radial_is_rho
        integer, intent(out) :: ierr

        radial_is_rho = .false.
        ierr = 0
      if (associated(magfie, magfie_meiss) .or. associated(magfie, magfie_albert) .or. &
            associated(magfie, magfie_spectre)) then
            ! choose_default_scaling makes the radius sqrt(s) or that of a rho chart, that
            ! of the Albert coordinates is the root of a flux, and so is that of the
            ! innermost SPECTRE volume.
            radial_is_rho = .true.
            return
        end if
        if (.not. associated(magfie, magfie_refcoords)) return
        if (gc_tables%initialized) then
            ! Tables are built only on rho charts (build_gc_tables_coils).
            radial_is_rho = .true.
            return
        end if
        ierr = 2
        if (allocated(refcoords_field)) then
            call reference_axis_radial_coordinate(refcoords_field, radial_is_rho, ierr)
        else if (allocated(field_noncan)) then
            call reference_axis_radial_coordinate(field_noncan, radial_is_rho, ierr)
        end if
    end subroutine axis_radial_coordinate

    subroutine reference_axis_radial_coordinate(field, radial_is_rho, ierr)
        use libneo_coordinates, only: vmec_coordinate_system_t
        class(magnetic_field_t), intent(in) :: field
        logical, intent(out) :: radial_is_rho
        integer, intent(out) :: ierr

        radial_is_rho = .false.
        ierr = 2
        if (.not. allocated(field%coords)) return
        select type (coords => field%coords)
        class is (chartmap_coordinate_system_t)
            select case (coords%rho_convention)
            case (RHO_TOR, RHO_POL, UNKNOWN)
                ! Map2disc's geometric disk radius has the same polar axis map.
                radial_is_rho = .true.
                ierr = 0
            end select
        class is (vmec_coordinate_system_t)
            ! splined_field_t evaluates on its sqrt(s) grid; a raw VMEC field
            ! evaluates in normalized toroidal flux itself.
            select type (field)
            type is (splined_field_t)
                radial_is_rho = .true.
            end select
            ierr = 0
        end select
    end subroutine reference_axis_radial_coordinate

subroutine init_magfie(id)
  integer, intent(in) :: id

  select case(id)
  case(TEST)
    magfie => magfie_test
  case(CANFLUX)
    magfie => magfie_can
  case(VMEC)
    magfie => magfie_vmec
  case(BOOZER)
    magfie => magfie_boozer
  case(MEISS)
    magfie => magfie_meiss
  case(ALBERT)
    magfie => magfie_albert
  case(REFCOORDS)
    magfie => magfie_refcoords
  case(SPECTRE)
    magfie => magfie_spectre
#ifdef SIMPLE_ENABLE_VMECPP
        case (VMECPP)
            magfie => magfie_vmecpp
#endif
  case default
    print *,'init_magfie: unknown id ', id
    error stop
  end select
end subroutine init_magfie


    subroutine magfie_test(x, bmod, sqrtg, bder, hcovar, hctrvr, hcurl)
        !> Non-canonical form of the analytic TEST field of field_can_test, so that
        !> RK45 and the symplectic integrators trace the same guiding-centre model.
        !> x = (r, theta, phi); h_theta, h_phi, |B| and A come from eval_field_test,
        !> B^theta = -dA_phi/dr/sqrtg and B^phi = dA_theta/dr/sqrtg, and sqrtg follows
        !> from h_i h^i = 1.
        use field_can_test, only: eval_field_test
        use field_can_base, only: field_can_t
        implicit none

        real(dp), intent(in) :: x(3)
        real(dp), intent(out) :: bmod, sqrtg, bder(3), hcovar(3), hctrvr(3), hcurl(3)
        type(field_can_t) :: f

        call eval_field_test(f, x(1), x(2), x(3), 0)
        bmod = f%Bmod
        sqrtg = (f%hph*f%dAth(1) - f%hth*f%dAph(1))/bmod
        bder = f%dBmod/bmod
        hcovar = [0.0_dp, f%hth, f%hph]
        hctrvr = [0.0_dp, -f%dAph(1), f%dAth(1)]/(sqrtg*bmod)
        hcurl(1) = (f%dhph(2) - f%dhth(3))/sqrtg
        hcurl(2) = -f%dhph(1)/sqrtg
        hcurl(3) = f%dhth(1)/sqrtg
    end subroutine magfie_test


subroutine magfie_refcoords(x, bmod, sqrtg, bder, hcovar, hctrvr, hcurl)
  !> magfie in reference coordinates using analytic spline derivatives.
  !>
  !> Input x is in the splined_field_t coordinate system (typically
  !> (rho, theta, phi) where rho = sqrt(s) for VMEC coordinate systems).
  !
  implicit none

  real(dp), intent(in) :: x(3)
  real(dp), intent(out) :: bmod, sqrtg
  real(dp), intent(out) :: bder(3), hcovar(3), hctrvr(3), hcurl(3)

  if (gc_tables%initialized) then
      call evaluate_gc_tables(gc_tables, x, bmod, sqrtg, bder, hcovar, &
                              hctrvr, hcurl)
      return
  end if
  if (allocated(refcoords_field)) then
    select type (refcoords_field)
    type is (splined_field_t)
      call magfie_splined_refcoords(refcoords_field, x, bmod, sqrtg, bder, &
        hcovar, hctrvr, hcurl)
      return
    class default
      call magfie_generic_refcoords(refcoords_field, x, bmod, sqrtg, bder, &
        hcovar, hctrvr, hcurl)
      return
    end select
  end if
  if (allocated(field_noncan)) then
    select type (field_noncan)
    type is (splined_field_t)
      call magfie_splined_refcoords(field_noncan, x, bmod, sqrtg, bder, &
        hcovar, hctrvr, hcurl)
      return
    class default
      call magfie_generic_refcoords(field_noncan, x, bmod, sqrtg, bder, &
        hcovar, hctrvr, hcurl)
      return
    end select
  end if
  print *, 'magfie_refcoords: no splined reference field available'
  error stop
end subroutine magfie_refcoords

    subroutine magfie_splined_refcoords(field, x, bmod, sqrtg, bder, hcovar, &
                                        hctrvr, hcurl)
        type(splined_field_t), intent(in) :: field
        real(dp), intent(in) :: x(3)
        real(dp), intent(out) :: bmod, sqrtg
        real(dp), intent(out) :: bder(3), hcovar(3), hctrvr(3), hcurl(3)
        real(dp) :: Acov(3), Bmod_local
        real(dp) :: dAcov(3, 3), dhcov(3, 3), dBmod(3)
        real(dp) :: g(3, 3), ginv_u(3, 3), ginv_x(3, 3)
        real(dp) :: u_ref(3), J
        real(dp) :: e_cov(3, 3), jac_signed
        real(dp) :: sqrtg_abs, u_dir(3), basis(3, 3)
        logical :: have_basis

        call field%evaluate_with_der_basis(x, Acov, hcovar, Bmod_local, dAcov, dhcov, &
                                           dBmod, u_dir, basis, have_basis)
        bmod = Bmod_local
        bder = dBmod/max(bmod, 1.0d-30)

        if (field%flux_surfaces) then
            ! B^i sqrt(g) = curl A needs no metric. The metric does not match the splines of h
            ! between the nodes. Their product has a radial part as large as the drift, which
            ! carries particles across the surfaces at the parallel velocity.
            hctrvr = [0.0_dp, dAcov(3, 1) - dAcov(1, 3), dAcov(1, 2) - dAcov(2, 1)]
            sqrtg = dot_product(hctrvr, hcovar)/bmod
            hctrvr = hctrvr/(sqrtg*bmod)
            call compute_hcurl(sqrtg, dhcov, hcurl)
            return
        end if

        call scaled_to_ref_coords(field%coords, x, u_ref, J)
        ! The field direction already evaluated the chart basis at this point.
        if (have_basis .and. all(u_dir == u_ref)) then
            e_cov = basis
        else
            call field%coords%covariant_basis(u_ref, e_cov)
        end if
        call metric_from_basis(e_cov, g, ginv_u, sqrtg_abs)

        jac_signed = signed_jacobian(e_cov)
        sqrtg = jac_signed*J

        call inverse_metric_scaled(J, ginv_u, ginv_x)
        hctrvr = matmul(ginv_x, hcovar)

        call compute_hcurl(sqrtg, dhcov, hcurl)
    end subroutine magfie_splined_refcoords

    subroutine magfie_generic_refcoords(field, x, bmod, sqrtg, bder, hcovar, &
                                        hctrvr, hcurl)
        class(magnetic_field_t), intent(in) :: field
        real(dp), intent(in) :: x(3)
        real(dp), intent(out) :: bmod, sqrtg
        real(dp), intent(out) :: bder(3), hcovar(3), hctrvr(3), hcurl(3)
        ! Central differences with step h have truncation error h**2 max|f'''|/6
        ! and rounding error about eps max|f|/h; for fields varying on unit
        ! scales of the reference coordinates both are near 1e-11 relative.
        ! Below h from the axis the one-sided difference errs by h max|f''|/2.
        real(dp), parameter :: derivative_step = 1.0e-5_dp
        real(dp) :: Acov(3), dBmod(3), dhcov(3, 3)
        real(dp) :: ap(3), hp(3), bp, am(3), hm(3), bm
        real(dp) :: xp(3), xm(3), denominator
        real(dp) :: g(3, 3), ginv(3, 3), e_cov(3, 3)
        real(dp) :: sqrtg_abs
        integer :: i

        call field%evaluate(x, Acov, hcovar, bmod)
        do i = 1, 3
            xp = x
            xm = x
            xp(i) = x(i) + derivative_step
            xm(i) = x(i) - derivative_step
            if (i == 1 .and. xm(i) < 0.0_dp) xm(i) = x(i)
            call field%evaluate(xp, ap, hp, bp)
            call field%evaluate(xm, am, hm, bm)
            denominator = xp(i) - xm(i)
            dBmod(i) = (bp - bm)/denominator
            dhcov(i, :) = (hp - hm)/denominator
        end do
        bder = dBmod/max(bmod, 1.0d-30)
        call field%coords%covariant_basis(x, e_cov)
        call metric_from_basis(e_cov, g, ginv, sqrtg_abs)
        sqrtg = sign(sqrtg_abs, signed_jacobian(e_cov))
        hctrvr = matmul(ginv, hcovar)
        call compute_hcurl(sqrtg, dhcov, hcurl)
    end subroutine magfie_generic_refcoords

subroutine evaluate_magfie_refcoords_field(x, Acov, hcov, Bmod, status)
  real(dp), intent(in) :: x(3)
  real(dp), intent(out) :: Acov(3), hcov(3), Bmod
  integer, intent(out) :: status

  status = 0
  if (allocated(refcoords_field)) then
    call refcoords_field%evaluate(x, Acov, hcov, Bmod)
    return
  end if
  if (allocated(field_noncan)) then
    call field_noncan%evaluate(x, Acov, hcov, Bmod)
    return
  end if
  Acov = 0.0_dp
  hcov = 0.0_dp
  Bmod = 0.0_dp
  status = 1
end subroutine evaluate_magfie_refcoords_field


subroutine magfie_spectre(x, bmod, sqrtg, bder, hcovar, hctrvr, hcurl)
  !> magfie in the SPECTRE stacked-rho chart x = (rho_g, theta, zeta).
  !>
  !> The field returns |B|, covariant h = B/|B|, the exact sqrt(g) B^i (the
  !> metric-free 2-form) and the analytic x-derivatives of |B| and h in SI units;
  !> the coordinate system provides the analytic metric and its derivative. grad
  !> log|B| (bder) and curl(h) (hcurl), the small drift corrections, follow
  !> analytically with no finite differences.
  implicit none

  real(dp), intent(in) :: x(3)
  real(dp), intent(out) :: bmod, sqrtg
  real(dp), intent(out) :: bder(3), hcovar(3), hctrvr(3), hcurl(3)

  real(dp) :: hcov(3), Bmod_si, sqgBctr(3), sqrtg_si
  real(dp) :: dhcov_si(3, 3), dBmod_si(3), dhcov(3, 3)

  if (.not. allocated(spectre_field)) then
    print *, 'magfie_spectre: spectre_field not set'
    print *, 'Call set_magfie_spectre_field before init_magfie(SPECTRE)'
    error stop
  end if

  call spectre_field%evaluate_der(x, hcov, Bmod_si, sqgBctr, sqrtg_si, &
                                  dhcov_si, dBmod_si)

  ! Gaussian-CGS boundary conversion (single place). The SPECTRE field is SI
  ! (Tesla, meter); SIMPLE integrates in Gaussian-CGS. |B|: Tesla -> Gauss.
  ! Lengths meter -> cm: the Jacobian sqrt(g) carries L**3, covariant h_i carry
  ! L, contravariant h^i = B^i/|B| carries 1/L. bder = d log|B|/dx is scale-free
  ! because x = (rho_g, theta, zeta) is dimensionless, so it needs no factor.
  bmod = Bmod_si*TESLA_TO_GAUSS
  sqrtg = sqrtg_si*M3_TO_CM3
  hcovar = hcov*M_TO_CM
  hctrvr = sqgBctr/(sqrtg_si*Bmod_si)/M_TO_CM
  bder = dBmod_si/Bmod_si

  ! hcurl^i = eps^ijk d_j h_k / sqrt(g). The covariant derivative d h_i/dx carries
  ! the same M_TO_CM length factor as hcovar; compute_hcurl divides by the cm
  ! sqrt(g), so hcurl comes out contravariant in Gaussian-CGS like hctrvr.
  ! libneo returns dhcov_si(i, j) = d h_i/dx_j; compute_hcurl takes the
  ! derivative index first.
  dhcov = transpose(dhcov_si)*M_TO_CM
  call compute_hcurl(sqrtg, dhcov, hcurl)
end subroutine magfie_spectre


subroutine scaled_to_ref_coords(coords, x_scaled, u_ref, J)
  class(coordinate_system_t), intent(in) :: coords
  real(dp), intent(in) :: x_scaled(3)
  real(dp), intent(out) :: u_ref(3)
  real(dp), intent(out) :: J

  select type (coords)
  class is (chartmap_coordinate_system_t)
    ! Chartmap methods (metric_tensor, covariant_basis) expect native rho coords.
    ! The coordinate splines use rho, while A_phi is a separate s profile.
    u_ref = x_scaled
    J = 1.0d0
  class default
    ! VMEC coordinate system: integration uses sqrt(s), VMEC methods expect s
    u_ref = [x_scaled(1)**2, x_scaled(2), x_scaled(3)]
    J = 2.0d0*x_scaled(1)
  end select
end subroutine scaled_to_ref_coords


subroutine inverse_metric_scaled(J, ginv_u, ginv_x)
  real(dp), intent(in) :: J
  real(dp), intent(in) :: ginv_u(3, 3)
  real(dp), intent(out) :: ginv_x(3, 3)

  ginv_x = ginv_u
  ginv_x(1, 1) = ginv_u(1, 1)/(J*J)
  ginv_x(1, 2) = ginv_u(1, 2)/J
  ginv_x(1, 3) = ginv_u(1, 3)/J
  ginv_x(2, 1) = ginv_u(2, 1)/J
  ginv_x(3, 1) = ginv_u(3, 1)/J
end subroutine inverse_metric_scaled


subroutine compute_hcurl(sqrtg, dh, hcurl)
  !> Contravariant curl h^i = eps^ijk d_j h_k / sqrt(g) with the derivative
  !> index first: dh(j, k) = d h_k / d x_j.
  real(dp), intent(in) :: sqrtg
  real(dp), intent(in) :: dh(3, 3)
  real(dp), intent(out) :: hcurl(3)

  if (abs(sqrtg) <= 0.0d0) error stop 'compute_hcurl: sqrtg must be nonzero'

  hcurl(1) = (dh(2, 3) - dh(3, 2))/sqrtg
  hcurl(2) = (dh(3, 1) - dh(1, 3))/sqrtg
  hcurl(3) = (dh(1, 2) - dh(2, 1))/sqrtg
end subroutine compute_hcurl


!> Metric, inverse metric and |sqrt(g)| from a covariant basis already
!> evaluated, in the arithmetic of libneo's metric_tensor, which would
!> evaluate the same basis again.
    pure subroutine metric_from_basis(e_cov, g, ginv, sqrtg)
        real(dp), intent(in) :: e_cov(3, 3)
        real(dp), intent(out) :: g(3, 3), ginv(3, 3), sqrtg
        real(dp) :: det
        integer :: i, j

        do i = 1, 3
            do j = 1, 3
                g(i, j) = dot_product(e_cov(:, i), e_cov(:, j))
            end do
        end do
        det = g(1, 1)*(g(2, 2)*g(3, 3) - g(2, 3)*g(3, 2)) &
              - g(1, 2)*(g(2, 1)*g(3, 3) - g(2, 3)*g(3, 1)) &
              + g(1, 3)*(g(2, 1)*g(3, 2) - g(2, 2)*g(3, 1))
        sqrtg = sqrt(abs(det))
        ginv(1, 1) = (g(2, 2)*g(3, 3) - g(2, 3)*g(3, 2))/det
        ginv(1, 2) = (g(1, 3)*g(3, 2) - g(1, 2)*g(3, 3))/det
        ginv(1, 3) = (g(1, 2)*g(2, 3) - g(1, 3)*g(2, 2))/det
        ginv(2, 1) = (g(2, 3)*g(3, 1) - g(2, 1)*g(3, 3))/det
        ginv(2, 2) = (g(1, 1)*g(3, 3) - g(1, 3)*g(3, 1))/det
        ginv(2, 3) = (g(1, 3)*g(2, 1) - g(1, 1)*g(2, 3))/det
        ginv(3, 1) = (g(2, 1)*g(3, 2) - g(2, 2)*g(3, 1))/det
        ginv(3, 2) = (g(1, 2)*g(3, 1) - g(1, 1)*g(3, 2))/det
        ginv(3, 3) = (g(1, 1)*g(2, 2) - g(1, 2)*g(2, 1))/det
    end subroutine metric_from_basis

pure function signed_jacobian(e_cov) result(jac)
  real(dp), intent(in) :: e_cov(3, 3)
  real(dp) :: jac
  real(dp) :: c(3)

  c = cross_product(e_cov(:, 2), e_cov(:, 3))
  jac = dot_product(e_cov(:, 1), c)
end function signed_jacobian


pure function cross_product(a, b) result(c)
  real(dp), intent(in) :: a(3), b(3)
  real(dp) :: c(3)

  c(1) = a(2)*b(3) - a(3)*b(2)
  c(2) = a(3)*b(1) - a(1)*b(3)
  c(3) = a(1)*b(2) - a(2)*b(1)
end function cross_product

  !ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
  !
  subroutine magfie_vmec(x,bmod,sqrtg,bder,hcovar,hctrvr,hcurl)
  !
  ! Computes magnetic field module in units of the magnetic code  - bmod,
  ! square root of determinant of the metric tensor               - sqrtg,
  ! derivatives of the logarythm of the magnetic field module
  ! over coordinates                                              - bder,
  ! covariant componets of the unit vector of the magnetic
  ! field direction                                               - hcovar,
  ! contravariant components of this vector                       - hctrvr,
  ! contravariant component of the curl of this vector            - hcurl
  ! Order of coordinates is the following: x(1)=s (normalized toroidal flux),
  ! x(2)=theta (VMEC poloidal angle), x(3)=varphi (geometrical toroidal angle).
  !
  !  Input parameters:
  !            formal:  x(3)             - array of VMEC coordinates
  !  Output parameters:
  !            formal:  bmod
  !                     sqrtg
  !                     bder(3)          - derivatives of $\log(B)$
  !                     hcovar(3)        - covariant components of unit vector $\bh$ along $\bB$
  !                     hctrvr(3)        - contra-variant components of unit vector $\bh$ along $\bB$
  !                     hcurl(3)         - contra-variant components of curl of $\bh$
  !
  !  Called routines: vmec_field
  !
  implicit none
  !
  real(dp), parameter :: twopi=2.d0*3.14159265358979d0, hs=1.d-3, ht=hs*twopi, hp=ht/5.d0
  !
  real(dp), intent(out) :: bmod,sqrtg
  real(dp) :: s,theta,varphi,A_theta,A_phi,dA_theta_ds,dA_phi_ds,aiota,     &
                      sqg,alam,dl_ds,dl_dt,dl_dp,Bctrvr_vartheta,Bctrvr_varphi,     &
                      Bcovar_r,Bcovar_vartheta,Bcovar_varphi
  real(dp) :: cjac,bcov_s_vmec,bcov_t_vmec,bcov_p_vmec
  real(dp) :: dhs_dt,dhs_dp,dht_ds,dht_dp,dhp_ds,dhp_dt
        real(dp) :: b_side(2), ht_side(2), hp_side(2), rho, hrho
  integer :: k
  real(dp), dimension(3), intent(in) :: x
  real(dp), dimension(3), intent(out) :: bder,hcovar,hctrvr,hcurl
  !
  ! Begin derivatives over s
  !
  theta=x(2)
  varphi=x(3)
        ! Fields vary like sqrt(s) near the axis, so a stencil in s is inaccurate
        ! for s of a few hs and samples s < 0 below hs. Difference in rho = sqrt(s)
        ! instead, with a step that stays below rho/2, and use d/ds = d/drho/(2 rho).
        rho = sqrt(max(x(1), 1.d-16))
        hrho = min(hs, 0.5d0*rho)
        do k = 1, 2
            s = (rho + (2*k - 3)*hrho)**2
      call vmec_field(s, theta, varphi, A_theta, A_phi, dA_theta_ds, dA_phi_ds, aiota, &
                       sqg, alam, dl_ds, dl_dt, dl_dp, Bctrvr_vartheta, Bctrvr_varphi, &
                            Bcovar_r, Bcovar_vartheta, Bcovar_varphi)
         b_side(k) = sqrt(Bctrvr_vartheta*Bcovar_vartheta + Bctrvr_varphi*Bcovar_varphi)
            ht_side(k) = (1.d0 + dl_dt)*Bcovar_vartheta/b_side(k)
            hp_side(k) = (Bcovar_varphi + dl_dp*Bcovar_vartheta)/b_side(k)
        end do
        bder(1) = (b_side(2) - b_side(1))/(4.d0*hrho*rho)
        dht_ds = (ht_side(2) - ht_side(1))/(4.d0*hrho*rho)
        dhp_ds = (hp_side(2) - hp_side(1))/(4.d0*hrho*rho)
  !
  ! End derivatives over s
  !
  !-------------------------
  !
  ! Begin derivatives over theta
  !
  s=x(1)
  theta=x(2)+ht
  !
  call vmec_field(s,theta,varphi,A_theta,A_phi,dA_theta_ds,dA_phi_ds,aiota,     &
                  sqg,alam,dl_ds,dl_dt,dl_dp,Bctrvr_vartheta,Bctrvr_varphi,     &
                  Bcovar_r,Bcovar_vartheta,Bcovar_varphi)
  !
  bmod=sqrt(Bctrvr_vartheta*Bcovar_vartheta+Bctrvr_varphi*Bcovar_varphi)
  bcov_s_vmec=Bcovar_r+dl_ds*Bcovar_vartheta
  bcov_t_vmec=(1.d0+dl_dt)*Bcovar_vartheta
  bcov_p_vmec=Bcovar_varphi+dl_dp*Bcovar_vartheta
  bder(2)=bmod
  dhs_dt=bcov_s_vmec/bmod
  dhp_dt=bcov_p_vmec/bmod
  !
  theta=x(2)-ht
  !
  call vmec_field(s,theta,varphi,A_theta,A_phi,dA_theta_ds,dA_phi_ds,aiota,     &
                  sqg,alam,dl_ds,dl_dt,dl_dp,Bctrvr_vartheta,Bctrvr_varphi,     &
                  Bcovar_r,Bcovar_vartheta,Bcovar_varphi)
  !
  bmod=sqrt(Bctrvr_vartheta*Bcovar_vartheta+Bctrvr_varphi*Bcovar_varphi)
  bcov_s_vmec=Bcovar_r+dl_ds*Bcovar_vartheta
  bcov_t_vmec=(1.d0+dl_dt)*Bcovar_vartheta
  bcov_p_vmec=Bcovar_varphi+dl_dp*Bcovar_vartheta
  bder(2)=(bder(2)-bmod)/(2.d0*ht)
  dhs_dt=(dhs_dt-bcov_s_vmec/bmod)/(2.d0*ht)
  dhp_dt=(dhp_dt-bcov_p_vmec/bmod)/(2.d0*ht)
  !
  ! End derivatives over theta
  !
  !-------------------------
  !
  ! Begin derivatives over varphi
  !
  theta=x(2)
  varphi=x(3)+hp
  !
  call vmec_field(s,theta,varphi,A_theta,A_phi,dA_theta_ds,dA_phi_ds,aiota,     &
                  sqg,alam,dl_ds,dl_dt,dl_dp,Bctrvr_vartheta,Bctrvr_varphi,     &
                  Bcovar_r,Bcovar_vartheta,Bcovar_varphi)
  !
  bmod=sqrt(Bctrvr_vartheta*Bcovar_vartheta+Bctrvr_varphi*Bcovar_varphi)
  bcov_s_vmec=Bcovar_r+dl_ds*Bcovar_vartheta
  bcov_t_vmec=(1.d0+dl_dt)*Bcovar_vartheta
  bcov_p_vmec=Bcovar_varphi+dl_dp*Bcovar_vartheta
  bder(3)=bmod
  dhs_dp=bcov_s_vmec/bmod
  dht_dp=bcov_t_vmec/bmod
  !
  varphi=x(3)-hp
  !
  call vmec_field(s,theta,varphi,A_theta,A_phi,dA_theta_ds,dA_phi_ds,aiota,     &
                  sqg,alam,dl_ds,dl_dt,dl_dp,Bctrvr_vartheta,Bctrvr_varphi,     &
                  Bcovar_r,Bcovar_vartheta,Bcovar_varphi)
  !
  bmod=sqrt(Bctrvr_vartheta*Bcovar_vartheta+Bctrvr_varphi*Bcovar_varphi)
  bcov_s_vmec=Bcovar_r+dl_ds*Bcovar_vartheta
  bcov_t_vmec=(1.d0+dl_dt)*Bcovar_vartheta
  bcov_p_vmec=Bcovar_varphi+dl_dp*Bcovar_vartheta
  bder(3)=(bder(3)-bmod)/(2.d0*hp)
  dhs_dp=(dhs_dp-bcov_s_vmec/bmod)/(2.d0*hp)
  dht_dp=(dht_dp-bcov_t_vmec/bmod)/(2.d0*hp)
  !
  ! End derivatives over varphi
  !
  !-------------------------
  !
  varphi=x(3)
  !
  call vmec_field(s,theta,varphi,A_theta,A_phi,dA_theta_ds,dA_phi_ds,aiota,     &
                  sqg,alam,dl_ds,dl_dt,dl_dp,Bctrvr_vartheta,Bctrvr_varphi,     &
                  Bcovar_r,Bcovar_vartheta,Bcovar_varphi)
  !
  bmod=sqrt(Bctrvr_vartheta*Bcovar_vartheta+Bctrvr_varphi*Bcovar_varphi)
  cjac=1.d0+dl_dt
  sqrtg=sqg*cjac
  bder=bder/bmod
  bcov_s_vmec=Bcovar_r+dl_ds*Bcovar_vartheta
  bcov_t_vmec=(1.d0+dl_dt)*Bcovar_vartheta
  bcov_p_vmec=Bcovar_varphi+dl_dp*Bcovar_vartheta
  hcovar(1)=bcov_s_vmec/bmod
  hcovar(2)=bcov_t_vmec/bmod
  hcovar(3)=bcov_p_vmec/bmod
  hctrvr(1)=0.d0
  hctrvr(2)=(Bctrvr_vartheta-dl_dp*Bctrvr_varphi)/(cjac*bmod)
  hctrvr(3)=Bctrvr_varphi/bmod
  hcurl(1)=(dhp_dt-dht_dp)/sqrtg
  hcurl(2)=(dhs_dp-dhp_ds)/sqrtg
  hcurl(3)=(dht_ds-dhs_dt)/sqrtg
  !
  end subroutine magfie_vmec

    !> Field strength and contravariant direction for field-line tracing. The
    !> VMEC derivatives in magfie_vmec take six further spline evaluations that
    !> a field line does not use.
    subroutine magfie_field_line(x, bmod, hctrvr)
        real(dp), intent(in) :: x(3)
        real(dp), intent(out) :: bmod, hctrvr(3)
        real(dp) :: sqrtg, bder(3), hcovar(3), hcurl(3)
        real(dp) :: A_theta, A_phi, dA_theta_ds, dA_phi_ds, aiota, sqg, alam, &
                    dl_ds, dl_dt, dl_dp, Bctrvr_vartheta, Bctrvr_varphi, Bcovar_r, &
                    Bcovar_vartheta, Bcovar_varphi, cjac

        if (.not. associated(magfie, magfie_vmec)) then
            call magfie(x, bmod, sqrtg, bder, hcovar, hctrvr, hcurl)
            return
        end if
        call vmec_field(x(1), x(2), x(3), A_theta, A_phi, dA_theta_ds, dA_phi_ds, &
                        aiota, sqg, alam, dl_ds, dl_dt, dl_dp, Bctrvr_vartheta, &
                        Bctrvr_varphi, Bcovar_r, Bcovar_vartheta, Bcovar_varphi)
        bmod = sqrt(Bctrvr_vartheta*Bcovar_vartheta + Bctrvr_varphi*Bcovar_varphi)
        cjac = 1.d0 + dl_dt
        hctrvr(1) = 0.d0
        hctrvr(2) = (Bctrvr_vartheta - dl_dp*Bctrvr_varphi)/(cjac*bmod)
        hctrvr(3) = Bctrvr_varphi/bmod
    end subroutine magfie_field_line
  !
  !ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
  !

  end module magfie_sub
