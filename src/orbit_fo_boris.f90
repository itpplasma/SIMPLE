module orbit_fo_boris
  ! Full-orbit (FO) Boris pusher: a gyro-resolved classical charged particle in
  ! Cartesian (x, v), the full-orbit counterpart to SIMPLE's guiding-center (GC)
  ! model and the ASCOT-style reference for it. The particle advances by the
  ! explicit Boris drift-rotate-drift: the magnetic rotation is exact for constant
  ! B over a step, the kinetic metric is the identity, the geodesic terms vanish,
  ! and the magnetic axis is an ordinary point.
  !
  ! Field and geometry come from the chartmap (the Cartesian-side representation):
  ! at the Cartesian point we invert to the logical chart u=(rho, theta_B, phi_B)
  ! with the chartmap forward map (rho=sqrt(s)), evaluate the production Boozer
  ! flux potential there (fo_eval_field: A_theta(s), A_phi(s), |B|, d|B|/du), and
  ! build the Cartesian field as B = curl A so B^s = 0 exactly (B tangent to the
  ! flux surface) with grad|B|_cart = Jc^{-T} d|B|/du. The magnetic axis (rho->0)
  ! is healed by a pseudo-Cartesian chart w=(X,Y,phi)=(rho cos th, rho sin th, phi):
  ! the polar basis dx/dtheta ~ rho makes det(Jc)->0, but the (X,Y) chart Jacobian
  ! Jw is regular through rho=0, so the inverse Newton and the field assembly both
  ! stay well-conditioned there. The chartmap also owns the loss boundary: the
  ! particle reaching rho=1 is the ONLY confinement loss, because the chart and its
  ! field end there. A field-locate non-convergence is a numerical fault,
  ! retried/reported, never a loss.
  use, intrinsic :: iso_fortran_env, only: dp => real64
  use reference_coordinates, only: ref_coords
  use orbit_fo_field, only: fo_eval_field, fo_eval_reference_field
    use orbit_fo_coils, only: fo_coils_field, fo_coils_cart, fo_coils_locate
  use libneo_coordinates, only: chartmap_coordinate_system_t, chartmap_from_cyl_ok, &
                                CHARTMAP_NO_ROOT
  implicit none
  private

  real(dp), parameter :: c = 1.0_dp
  real(dp), parameter :: twopi = 8.0_dp*atan(1.0_dp)

  ! Inverse-Newton classification: a converged locate has residual below
  ! NEWTON_ACCEPT_TOL; a loosely converged point counts as the edge only when its
  ! residual is below EDGE_FRAC of a radial cell (a genuine gyro-overshoot loss sits
  ! within a Larmor radius of RHO_EDGE), otherwise it is a stalled interior fault.
  real(dp), parameter :: NEWTON_ACCEPT_TOL = 1.0e-6_dp, RHO_EDGE = 1.0_dp, &
                         EDGE_FRAC = 0.05_dp

  ! A stalled inverse counts as the clamped edge only when its warm guess was within
  ! this gap of the edge (accept_or_fail).
  real(dp), parameter :: GC_PARTICLE_GAP = 0.05_dp

  ! cart_field / locate status: regular interior point, physical edge loss, or a
  ! numerical locate fault (NOT a loss).
    integer, parameter, public :: FO_OK = 0, FO_LOSS = 1, FO_LOCATE_FAIL = 2, &
                                  FO_PARASITIC = 3
    !> Largest amplitude/v of the undamped odd-even mode of the Boris scheme, in which
    !> v_perp of a Pauli particle alternates in sign between steps.
    real(dp), parameter, public :: CPP_MAX_VPERP = 0.1_dp

    public :: fo_state_t, fo_init, fo_init_reference, fo_step, cpp_restart, fo_energy, &
              fo_mu, fo_to_gc, fo_to_reference_gc, accept_or_fail, fo_step_rkng, &
              fo_step_rkng_adaptive, cpp_min_steps, fo_min_steps, &
              fo_is_inside, field_period, fo_collide


    type :: fo_state_t
        real(dp) :: x(3) = 0.0_dp    ! Cartesian position (scaled cm)
        real(dp) :: v(3) = 0.0_dp    ! Cartesian velocity (normalized)
        real(dp) :: u(3) = 0.0_dp    ! last logical (rho, theta_B, phi_B)
        real(dp) :: mu = 0.0_dp    ! guiding-centre magnetic moment (diagnostic)
        real(dp) :: dt = 0.0_dp
        real(dp) :: mass = 1.0_dp
        real(dp) :: charge = 1.0_dp
        real(dp) :: ro0 = 1.0_dp
        real(dp) :: pabs = 0.0_dp    ! normalized speed (carried for z(4) write-back)
        logical :: reference_field = .false.
        logical :: cpp = .false.   ! classical Pauli particle: mirror force -mu grad|B|
        logical :: coil_field = .false.   ! Cartesian coil field (orbit_coord = 2)
        real(dp) :: rho_reach = 1.0_dp   ! largest rho within a step of the last push
        real(dp) :: w_last(3, 2) = 0.0_dp   ! (X, Y, phi) of the last two pushes
        integer :: n_last = 0   ! number of valid columns of w_last
        real(dp) :: dv_last(3) = 0.0_dp   ! change of v in the last step, valid with n_last
    end type fo_state_t

    ! State for the RKNG right-hand side. fortnum's rkng interface passes only
    ! (t, y, yp, ypp) plus an unlimited-polymorphic ctx, while the force needs the
    ! warm-start logical coordinate and the reference-field flag, and it updates
    ! that warm start as it goes. Carrying them here mirrors how the guiding-centre
    ! quasi module holds si and f, and keeps the interface fortnum expects.
    type(fo_state_t) :: rkng_st
    integer :: rkng_status = FO_OK
    !$omp threadprivate(rkng_st, rkng_status)

contains

  ! Cartesian (wedge) -> logical chart (rho, theta_B, phi_B). Warm damped Newton on
  ! the chartmap forward map x(u)=evaluate_cart(u) from the carried guess (a Larmor
  ! step away, 1-2 iters, thread-safe read-only spline eval); on stall -- e.g. the
  ! guess went stale across a field-period seam -- fall back to the chartmap's robust
  ! multi-seed from_cart, which seeds zeta across [0, 2pi/nfp). status: FO_OK (located,
  ! rho reported through u for the caller's guiding-centre loss test) or FO_LOCATE_FAIL
  ! (no converged root -> numerical fault, never itself a loss).
  subroutine invert_cart_warm(x, u_guess, u, status)
    real(dp), intent(in) :: x(3), u_guess(3)
    real(dp), intent(out) :: u(3)
    integer, intent(out) :: status
    real(dp) :: xc(3), Jc(3, 3), rn, ug(3), period
    integer :: ierr, geom_status

    ! On a chartmap, libneo's warm inverse keeps the line search inside rho <= 1
    ! and classifies the root by its residual. The local Newton below could step
    ! past the edge into the clamped map, stall at rho = 1 and, near the edge,
    ! accept that as a located guiding centre: a spurious loss from mid-radius.
    select type (cs => ref_coords)
    class is (chartmap_coordinate_system_t)
        ! x is in the first wedge, but the carried phi can be a field period off
        ! after a seam crossing. Seed from the period nearest the geometric angle.
        period = field_period()
        ug = u_guess
        ug(3) = u_guess(3) - period*nint((u_guess(3) - atan2(x(2), x(1)))/period)
        call cs%invert_cart(x, ug, u, geom_status)
        status = FO_OK
        if (geom_status == CHARTMAP_NO_ROOT) status = FO_LOCATE_FAIL
        return
    end select
    call invert_warm_newton(x, u_guess, u, status)
    if (status /= FO_LOCATE_FAIL) return
    select type (cs => ref_coords)               ! robust multi-seed fallback
    class is (chartmap_coordinate_system_t)
      call cs%from_cart(x, u, ierr)
    class default
      return
    end select
    if (ierr /= chartmap_from_cyl_ok) return     ! genuine no-root: keep LOCATE_FAIL
    ! Re-verify the fallback root with the same residual-vs-radial-cell criterion as
    ! the warm path: from_cart clamps rho to [0,1], so a seam point it cannot solve
    ! comes back pinned at rho=1 with a large residual. Accepting that as the edge
    ! fakes a loss from mid-radius, so classify by the actual residual, not by rho.
    call ref_coords%evaluate_cart(u, xc)
    call ref_coords%covariant_basis(u, Jc)
    rn = sqrt((xc(1) - x(1))**2 + (xc(2) - x(2))**2 + (xc(3) - x(3))**2)
    status = accept_or_fail(u(1), rn, radial_scale(Jc), NEWTON_ACCEPT_TOL, RHO_EDGE, &
                            u_guess(1))
  end subroutine invert_cart_warm

  ! Cartesian (wedge) -> logical Newton. Seed rho and theta from the carried guess
  ! (they do not jump between substeps) and the toroidal coordinate from the in-wedge
  ! geometric angle atan2(y,x). The carried Boozer phi lives on the global
  ! multi-period sheet and goes a full period 2*pi/nfp stale across a field-period
  ! seam; the geometric angle is always in-wedge and differs from logical phi only by
  ! the Boozer shift O(0.1 rad). One robust seed, no seam special case. (A warm phi
  ! seed is faster away from seams but cannot be trusted at them: evaluate_cart wraps
  ! phi mod 2*pi/nfp, so a stale guess can converge to a clamped-edge root and fake a
  ! loss.) On stall the caller (invert_cart_warm) runs the multi-seed from_cart.
  subroutine invert_warm_newton(x, u_guess, u, status)
    real(dp), intent(in) :: x(3), u_guess(3)
    real(dp), intent(out) :: u(3)
    integer, intent(out) :: status

    call newton_from(x, [u_guess(1), u_guess(2), atan2(x(2), x(1))], u, status)
  end subroutine invert_warm_newton

  ! Damped Newton on the chartmap forward map x(u)=evaluate_cart(u) from an explicit
  ! seed. Iterate in the pseudo-Cartesian chart w=(X,Y,phi)=(rho cos th, rho sin th,
  ! phi): the polar (rho,theta) Newton is singular at the axis (dx/dtheta ~ rho,
  ! det(Jc)->0), whereas the (X,Y) step stays regular and crosses the axis without
  ! the reflect hack. w_to_u recovers rho>=0, theta=atan2 automatically.
  subroutine newton_from(x, u_seed, u, status)
    real(dp), intent(in) :: x(3), u_seed(3)
    real(dp), intent(out) :: u(3)
    integer, intent(out) :: status
    integer, parameter :: maxit = 30, maxls = 30
    ! The forward map is a deterministic spline, so a damped Newton converges to
    ! ~machine precision; tol targets that. accept_or_fail classifies a stall.
    real(dp), parameter :: tol = 1.0e-9_dp
    real(dp) :: xc(3), Jc(3,3), Jw(3,3), Jinv(3,3), res(3)
    real(dp) :: w(3), wt(3), ut(3), dw(3), cth, sth, rho, rn, rnew, alpha
    integer :: it, ls, i

    u = u_seed
    w(1) = u(1)*cos(u(2)); w(2) = u(1)*sin(u(2)); w(3) = u(3)
    call ref_coords%evaluate_cart(u, xc)
    res = xc - x
    rn = sqrt(res(1)**2 + res(2)**2 + res(3)**2)
    do it = 1, maxit
      if (rn < tol) then
        status = accept_or_fail(u(1), rn, 0.0_dp, NEWTON_ACCEPT_TOL, RHO_EDGE, u_seed(1))
        return
      end if
      call ref_coords%covariant_basis(u, Jc)
      call pseudocart_basis(u, Jc, Jw, cth, sth, rho)
      if (.not. jacobian_ok(Jw)) then   ! genuinely degenerate (off the chart)
        status = FO_LOCATE_FAIL; return
      end if
      call inv3(Jw, Jinv)
      do i = 1, 3
        dw(i) = -(Jinv(i,1)*res(1) + Jinv(i,2)*res(2) + Jinv(i,3)*res(3))
      end do
      ! Backtracking line search: Newton is not monotonic for a finite offset.
      ! A trial that overshoots past rho=1 must be rejected, not evaluated: the
      ! forward map clamps rho to the grid edge, so a past-edge trial returns a
      ! point ON the edge whose residual can be smaller than the current interior
      ! point -- the line search would accept it and the next step stalls on the
      ! flat clamped region (the failure seen for mid-radius orbits crossing a
      ! field-period seam, where the seam-corrupted step points outward). w_to_u
      ! gives the trial rho before the clamp, so reject rho > 1 and keep backtracking
      ! toward the true interior root. Loss is decided only on the guiding centre.
      alpha = 1.0_dp
      do ls = 1, maxls
        wt = w + alpha*dw
        call w_to_u(wt, ut)
        if (ut(1) > 1.0_dp) then
          alpha = 0.5_dp*alpha
          cycle
        end if
        call ref_coords%evaluate_cart(ut, xc)
        res = xc - x
        rnew = sqrt(res(1)**2 + res(2)**2 + res(3)**2)
        if (rnew < rn) exit
        alpha = 0.5_dp*alpha
      end do
      if (rnew >= rn) then   ! line search could not improve -> stalled at the floor
        status = accept_or_fail(u(1), rn, radial_scale(Jc), NEWTON_ACCEPT_TOL, RHO_EDGE, &
                                u_seed(1))
        return
      end if
      w = wt
      u = ut
      rn = rnew
    end do
    status = accept_or_fail(u(1), rn, radial_scale(Jc), NEWTON_ACCEPT_TOL, RHO_EDGE, &
                            u_seed(1))
  end subroutine newton_from

  ! Length of one unit-rho radial step |dx/drho| = |Jc(:,1)|, the chart scale used to
  ! judge a stalled Newton: a residual that is a small fraction of a radial cell means
  ! the target is essentially at the edge, a large fraction means an interior stall.
  pure real(dp) function radial_scale(Jc) result(s)
    real(dp), intent(in) :: Jc(3,3)
    s = sqrt(Jc(1,1)**2 + Jc(2,1)**2 + Jc(3,1)**2)
  end function radial_scale

  ! Classify a finished Newton by the Cartesian residual rn, judged against the local
  ! radial cell |dx/drho| (scale), not an absolute length. A point is located when rn
  ! is at machine tolerance OR a small fraction (EDGE_FRAC) of a radial cell. The
  ! relative test is what makes this scale-correct: on a reactor-size chartmap
  ! (positions ~1e3 cm) and near the magnetic axis, where the chart is barely resolved
  ! (innermost rho grid point ~1e-3) and |dx/drho| is large, the residual floors well
  ! above any fixed accept_tol while the point still sits a tiny fraction of a cell
  ! from its target. A genuine stall -- a residual that is a sizable fraction of a
  ! radial cell -- is a fault, EXCEPT when it clamps to the edge (rho ~ rho_edge) for a
  ! marker whose warm guess rho_guess was already within GC_PARTICLE_GAP of the edge:
  ! that is a marker leaving the plasma, whose true position is past rho=1 where the
  ! forward map cannot represent it, so the inverse stalls on the clamped edge. Accept
  ! it as located at the edge so the push continues on the clamped-edge field and
  ! fo_to_gc decides the loss on the guiding centre -- never a blanket confined fault
  ! that would silently keep an exiting marker. A mid-radius seam glitch that clamps to
  ! rho=1 has rho_guess well inside, fails the guard, and stays a fault, so it is never
  ! turned into a spurious loss.
  pure integer function accept_or_fail(rho, rn, scale, accept_tol, rho_edge, rho_guess) &
                                       result(status)
    real(dp), intent(in) :: rho, rn, scale, accept_tol, rho_edge, rho_guess
    if (rn < accept_tol .or. (scale > 0.0_dp .and. rn < EDGE_FRAC*scale)) then
      status = FO_OK
    else if (rho >= rho_edge - GC_PARTICLE_GAP .and. &
             rho_guess >= rho_edge - GC_PARTICLE_GAP) then
      status = FO_OK
    else
      status = FO_LOCATE_FAIL
    end if
  end function accept_or_fail

  ! Geometric field period 2*pi/nfp; the device is exactly nfp-fold symmetric about
  ! Z, so a rotation by this angle maps one field period onto the next.
  real(dp) function field_period()
    integer :: nfp
    nfp = 1
    select type (cs => ref_coords)
    class is (chartmap_coordinate_system_t)
      nfp = cs%num_field_periods
    end select
    field_period = twopi/real(max(nfp, 1), dp)
  end function field_period

  pure function rotz(v, ca, sa) result(w)
    real(dp), intent(in) :: v(3), ca, sa
    real(dp) :: w(3)
    w(1) = ca*v(1) - sa*v(2)
    w(2) = sa*v(1) + ca*v(2)
    w(3) = v(3)
  end function rotz

  ! Map a global Cartesian point into the fundamental field-period wedge by an
  ! integer rotation about Z. The chartmap stores geometry only on one period, so
  ! the inversion and field evaluation run in the wedge; (ca, sa) rotate the wedge
  ! field vectors back to the global frame. This is what lets the Cartesian inverse
  ! converge to machine precision on a multi-period (nfp>1) device.
  subroutine to_wedge(x, xw, ca, sa)
    real(dp), intent(in) :: x(3)
    real(dp), intent(out) :: xw(3), ca, sa
    real(dp) :: phi, period, alpha
    period = field_period()
    phi = atan2(x(2), x(1))
    alpha = period*floor(phi/period)
    ca = cos(alpha); sa = sin(alpha)
    xw = rotz(x, ca, -sa)     ! rotate by -alpha into the wedge
  end subroutine to_wedge

  ! Cartesian B, |B|, grad|B| at logical u from the chartmap field (field_can) and
  ! geometry (ref_coords): B^i = |B| g^{ij} h_j, B_cart = Jc B^i; grad|B| covariant
  ! d|B|/du -> Cartesian by Jc^{-T}. Jc returned for downstream Larmor offsets.
  subroutine field_at_logical(u, Bvec, Bmod, gradB, Jc, status, reference_field)
    real(dp), intent(in) :: u(3)
    real(dp), intent(out) :: Bvec(3), Bmod, gradB(3), Jc(3,3)
    integer, intent(out) :: status
    logical, intent(in) :: reference_field
    real(dp) :: ue(3), Acov(3), dA(3,3), dBmod(3), hcov(3)
    real(dp) :: Jw(3,3), Jwinv(3,3), cth, sth, rho, detJw, Bw(3), dBw(3), Bn
    real(dp) :: hw(3)
    integer :: i

    ! A particle may gyro-excurse a Larmor radius past s=1; evaluate the field at
    ! the clamped edge there (field_can is undefined past the last closed surface).
    ue = u
    ue(1) = min(ue(1), 1.0_dp - 1.0e-9_dp)
    if (reference_field) then
      call fo_eval_reference_field(ue, hcov, Bmod, status)
      if (status /= 0) then
        status = FO_LOCATE_FAIL
        return
      end if
      call ref_coords%covariant_basis(ue, Jc)
      ! Assemble the covector in the regular rotating (X,Y,phi) frame.  Directly
      ! inverting the polar Jc becomes ill-conditioned as rho->0 even though the
      ! Cartesian field is smooth.  The same frame is used by the chart inverse;
      ! to_wedge supplies the exact field-period rotation on return to global
      ! Cartesian coordinates.
      call pseudocart_basis(ue, Jc, Jw, cth, sth, rho)
      if (.not. jacobian_ok(Jw)) then
        status = FO_LOCATE_FAIL
        return
      end if
      hw(1) = cth*hcov(1) - (sth/rho)*hcov(2)
      hw(2) = sth*hcov(1) + (cth/rho)*hcov(2)
      hw(3) = hcov(3)
      call inv3(Jw, Jwinv)
      Bvec = matmul(transpose(Jwinv), hw)
      Bn = norm2(Bvec)
      if (Bn <= 0.0_dp) then
        status = FO_LOCATE_FAIL
        return
      end if
      Bvec = Bvec*(Bmod/Bn)
      gradB = 0.0_dp
      status = FO_OK
      return
    end if
    call fo_eval_field(ue, Acov, dA, Bmod, dBmod, hcov)
    call ref_coords%covariant_basis(ue, Jc)
    ! Heal the axis: work in the pseudo-Cartesian chart w=(X,Y,phi). The polar
    ! basis column Jc(:,2)=dx/dtheta ~ rho makes det(Jc)->0 at the axis; the (X,Y)
    ! chart Jacobian Jw is regular there (det(Jw)=det(Jc)/rho, same sign).
    call pseudocart_basis(ue, Jc, Jw, cth, sth, rho)
    if (.not. jacobian_ok(Jw)) then   ! genuinely degenerate (off the chart)
      status = FO_LOCATE_FAIL; return
    end if
    detJw = Jw(1,1)*(Jw(2,2)*Jw(3,3) - Jw(2,3)*Jw(3,2)) &
          - Jw(1,2)*(Jw(2,1)*Jw(3,3) - Jw(2,3)*Jw(3,1)) &
          + Jw(1,3)*(Jw(2,1)*Jw(3,2) - Jw(2,2)*Jw(3,1))
    ! B = curl A with the Boozer flux-function potential A = (0, A_theta(s),
    ! A_phi(s)): B^s = d_theta A_phi - d_phi A_theta = 0 EXACTLY (B tangent to the
    ! flux surface). In the regular (X,Y,phi) chart the contravariant components
    ! stay finite through the axis (det(Jw) is bounded, and dA_theta/drho ~ rho
    ! cancels the surviving 1/rho). The signed det(Jw) keeps the left-handed chart
    ! orientation: the unsigned sqrt(|det|) flips B and sends trapped bananas
    ! outward. B^X = sin th dA_phi/drho /detJw, B^Y = -cos th dA_phi/drho /detJw,
    ! B^phi = (dA_theta/drho)/rho /detJw. Renormalize to |B|.
    Bw(1) =  sth*dA(3,1)/detJw
    Bw(2) = -cth*dA(3,1)/detJw
    Bw(3) = (dA(2,1)/rho)/detJw
    do i = 1, 3
      Bvec(i) = Jw(i,1)*Bw(1) + Jw(i,2)*Bw(2) + Jw(i,3)*Bw(3)
    end do
    Bn = sqrt(Bvec(1)**2 + Bvec(2)**2 + Bvec(3)**2)
    Bvec = Bvec*(Bmod/max(Bn, 1.0e-30_dp))
    ! grad|B| in Cartesian: Jw^{-T} d|B|/dw, with d|B|/dw mapped from d|B|/du by the
    ! pseudo-Cartesian chain rule (d|B|/dtheta ~ rho cancels the 1/rho).
    dBw(1) = cth*dBmod(1) - (sth/rho)*dBmod(2)
    dBw(2) = sth*dBmod(1) + (cth/rho)*dBmod(2)
    dBw(3) = dBmod(3)
    call inv3(Jw, Jwinv)
    do i = 1, 3
      gradB(i) = Jwinv(1,i)*dBw(1) + Jwinv(2,i)*dBw(2) + Jwinv(3,i)*dBw(3)
    end do
    status = FO_OK
  end subroutine field_at_logical

  ! Cartesian B vector, |B|, and grad|B| at Cartesian x, from the chartmap field.
  ! status: FO_OK (located, u_out valid) or FO_LOCATE_FAIL (numerical inversion
  ! fault). On fault Bvec etc. are undefined and the caller must not push. Loss is
  ! not decided here -- the field is defined through the clamped edge, and only the
  ! guiding-centre crossing rho>=1 in fo_to_gc is a confinement loss.
    ! Lorentz acceleration in general Runge-Kutta-Nystrom form.
    !
    ! Full-orbit motion is xdd = (q/mc) xd x B(x), which is genuinely
    ! y'' = f(t, y, y') -- general RKN form. Unlike the guiding-centre case this
    ! needs no reformulation and no second derivatives of the field: it is the one
    ! place a Nystrom-family method applies to SIMPLE directly, and so the most
    ! faithful test of the original suggestion.
    !
    ! The warm-start logical coordinate is advanced on every force evaluation, as
    ! in fo_step, so the inversion stays close to its previous solution. A failed
    ! inversion is recorded in rkng_status and the acceleration is returned as
    ! zero: fortnum has no way to abort a fixed-step integration mid-flight, so the
    ! failure is reported after the step rather than propagated through it.
    subroutine fo_rkng_force(t, y, yp, ypp, ctx)
        real(dp), intent(in)  :: t
        real(dp), intent(in)  :: y(:), yp(:)
        real(dp), intent(out) :: ypp(:)
        class(*), intent(in), optional :: ctx
        real(dp) :: Bvec(3), Bmod, gradB(3), u(3), qcm
        integer :: status

        ypp = 0.0_dp
        if (rkng_status /= FO_OK) return

        call cart_field(y(1:3), rkng_st%u, Bvec, Bmod, gradB, u, status, &
                        rkng_st%reference_field, rkng_st%coil_field)
        if (status /= FO_OK) then
            rkng_status = status
            return
        end if
        rkng_st%u = u

        qcm = rkng_st%charge/(c*rkng_st%ro0*rkng_st%mass)
        ypp(1:3) = qcm*cross(yp(1:3), Bvec)
    end subroutine fo_rkng_force

    ! One full-orbit step with a general Runge-Kutta-Nystrom method, as an
    ! alternative to the Boris pusher over the same dt and the same field path.
    !
    ! Boris is second order and volume preserving, and conserves energy to
    ! round-off in a static magnetic field because its rotation is exact. RKNG is
    ! higher order but not structure preserving, so the comparison to make is
    ! energy drift at matched cost, not energy drift alone.
    subroutine fo_step_rkng(st, status, nsub)
        use fortnum_ode_tdrk, only: rkng_integrate_fixed
        use fortnum_status, only: fortnum_status_t, FORTNUM_OK
        type(fo_state_t), intent(inout) :: st
        integer, intent(out) :: status
        integer, intent(in), optional :: nsub
        real(dp) :: yend(3), ypend(3)
        integer :: nfev, nsteps
        type(fortnum_status_t) :: fstat

        nsteps = 1
        if (present(nsub)) nsteps = max(1, nsub)

        rkng_st = st
        rkng_status = FO_OK

        call rkng_integrate_fixed(fo_rkng_force, 0.0_dp, st%dt, st%x, st%v, &
                                  nsteps, yend, ypend, nfev, fstat)

        if (rkng_status /= FO_OK) then
            status = rkng_status        ! leave st at the last resolved state
            return
        end if
        if (fstat%code /= FORTNUM_OK) then
            status = FO_LOCATE_FAIL
            return
        end if

        st%x = yend
        st%v = ypend
        st%u = rkng_st%u
        status = FO_OK
    end subroutine fo_step_rkng

    ! The same RKNG method under tolerance control rather than a fixed substep
    ! count. rtol/atol replace nsub as the accuracy knob, which is what lets the
    ! full-orbit arena be swept the same way the guiding-centre one is.
    !
    ! h_carry passes the accepted step size from one macro-step to the next: a
    ! gyro-orbit's timescale barely changes between steps, so restarting the
    ! controller from scratch every dt would waste the rejections it already paid
    ! for. Pass 0 on the first call and feed the returned value back afterwards.
    subroutine fo_step_rkng_adaptive(st, rtol, atol, h_carry, status, nfev)
        use fortnum_ode_tdrk, only: rkng_integrate_adaptive
        use fortnum_status, only: fortnum_status_t, FORTNUM_OK
        type(fo_state_t), intent(inout) :: st
        real(dp), intent(in) :: rtol, atol
        real(dp), intent(inout) :: h_carry
        integer, intent(out) :: status
        integer, intent(out), optional :: nfev
        real(dp) :: yend(3), ypend(3), hlast
        integer :: nf, naccept, nreject
        type(fortnum_status_t) :: fstat

        rkng_st = st
        rkng_status = FO_OK

        call rkng_integrate_adaptive(fo_rkng_force, 0.0_dp, st%dt, st%x, st%v, &
                   rtol, atol, h_carry, yend, ypend, hlast, nf, naccept, nreject, fstat)

        if (present(nfev)) nfev = nf

        if (rkng_status /= FO_OK) then
            status = rkng_status        ! leave st at the last resolved state
            return
        end if
        if (fstat%code /= FORTNUM_OK) then
            status = FO_LOCATE_FAIL
            return
        end if

        st%x = yend
        st%v = ypend
        st%u = rkng_st%u
        h_carry = hlast
        status = FO_OK
    end subroutine fo_step_rkng_adaptive

  subroutine cart_field(x, u_guess, Bvec, Bmod, gradB, u_out, status, &
                          reference_field, coil_field, gradrho)
    real(dp), intent(in) :: x(3), u_guess(3)
    real(dp), intent(out) :: Bvec(3), Bmod, gradB(3), u_out(3)
    integer, intent(out) :: status
        logical, intent(in) :: reference_field, coil_field
        real(dp), intent(out), optional :: gradrho(3)
    real(dp) :: xw(3), ca, sa, u(3), Jc(3,3), Bw(3), gw(3)

        if (present(gradrho)) gradrho = 0.0_dp
        if (coil_field) then
            ! The push needs no flux coordinates; fo_to_reference_gc locates the point.
            call fo_coils_field(x, Bvec, Bmod, gradB)
            u_out = u_guess
            status = FO_OK
            return
        end if
    call to_wedge(x, xw, ca, sa)
    call invert_cart_warm(xw, u_guess, u, status)
    if (status /= FO_OK) return
    u_out = u
    call field_at_logical(u, Bw, Bmod, gw, Jc, status, reference_field)
    if (status /= FO_OK) return
    Bvec = rotz(Bw, ca, sa)       ! wedge field vector -> global frame
    gradB = rotz(gw, ca, sa)
        if (present(gradrho)) then
            gw = cross(Jc(:, 2), Jc(:, 3))
            gradrho = rotz(gw/dot_product(Jc(:, 1), gw), ca, sa)
        end if
  end subroutine cart_field

  ! Logical chart of a Cartesian point and the local covariant frame, for seeding
  ! and Larmor offsets. status as in cart_field. u_guess warm-starts the inversion.
    subroutine locate(x, u_guess, u_out, bhat, eperp, Bmod, status, reference_field, &
                      coil_field)
    real(dp), intent(in) :: x(3), u_guess(3)
    real(dp), intent(out) :: u_out(3), bhat(3), eperp(3), Bmod
    integer, intent(out) :: status
        logical, intent(in) :: reference_field, coil_field
    real(dp) :: xw(3), ca, sa, u(3), Jc(3,3), Bw(3), gw(3), bw_hat(3), ew(3)
        integer :: side

        if (coil_field) then
            call fo_coils_locate(x, u_guess, u, side)
            u_out = u      ! rho = 1 outside the last closed surface
            call fo_coils_field(x, Bw, Bmod, gw)
            bhat = Bw/Bmod
            call perp_ref(bhat, eperp)
            status = FO_OK
            return
        end if
    call to_wedge(x, xw, ca, sa)
    call invert_cart_warm(xw, u_guess, u, status)
    if (status /= FO_OK) return
    u_out = u
    ! Same axis-healed field assembly as the push (field_at_logical), so the seed
    ! frame and the orbit-step field are identical.
    call field_at_logical(u, Bw, Bmod, gw, Jc, status, reference_field)
    if (status /= FO_OK) return
    bw_hat = Bw/max(sqrt(Bw(1)**2 + Bw(2)**2 + Bw(3)**2), 1.0e-30_dp)
    call perp_ref(bw_hat, ew)     ! arbitrary unit vector perpendicular to b
    bhat = rotz(bw_hat, ca, sa)   ! wedge -> global frame
    eperp = rotz(ew, ca, sa)
    status = FO_OK
  end subroutine locate

    pure function cpp_min_steps(nfp, rmajor_cm, rlarmor_cm) result(n)
        !> Fewest steps per path length 2 pi R0 at which the Pauli particle is stable.
        !>
        !> One Boris step with gyro-angle x = h omega_c >> 1 turns v_perp by pi - 4/x. The
        !> variation of the field along the orbit, at most v nfp/R0, couples to twice the
        !> deviation from pi, 8/x per step, and v_perp then grows until the particle is lost.
        !> This needs h**2 omega_c v nfp/R0 of about 8. The limit used is 4, because
        !> harmonics of the field period reach the resonance at smaller steps.
        integer, intent(in) :: nfp
        real(dp), intent(in) :: rmajor_cm, rlarmor_cm
        integer :: n
        real(dp), parameter :: PI = acos(-1.0_dp)

        n = ceiling(PI*sqrt(nfp*rmajor_cm/rlarmor_cm))
    end function cpp_min_steps

    pure function fo_min_steps(rmajor_cm, rlarmor_cm) result(n)
        !> Fewest steps per path length 2 pi R0 at which a full orbit resolves its gyration.
        !>
        !> In a uniform field the positions stay on the gyration circle at every step, but
        !> fo_step takes the field on a circle larger by sqrt(1 + (h omega_c/2)**2). The
        !> excess is limited to MAX_EXCESS.
        real(dp), intent(in) :: rmajor_cm, rlarmor_cm
        integer :: n
        real(dp), parameter :: PI = acos(-1.0_dp), MAX_EXCESS = 0.1_dp

        n = ceiling(PI*rmajor_cm/rlarmor_cm/sqrt((1.0_dp + MAX_EXCESS)**2 - 1.0_dp))
    end function fo_min_steps

  ! Seed from a guiding-centre start record u0=(s, theta_B, phi_B) with parallel
  ! speed vpar0 and perpendicular speed vperp0. Place the particle a Larmor vector
  ! off the guiding centre in Cartesian (regular through the axis) and seed
  ! v = vpar0 bhat + vperp0 e_perp with e_perp the same gyrophase reference the
  ! position offset uses.
  subroutine fo_init(st, x0_boozer, vpar0, vperp0, mu_in, mass, &
                       charge, dt, ro0_in, pabs, cpp, coil_field)
    type(fo_state_t), intent(out) :: st
    real(dp), intent(in) :: x0_boozer(3), vpar0, vperp0, mu_in, mass, charge, &
                            dt, ro0_in, pabs
        logical, intent(in), optional :: cpp, coil_field
    real(dp) :: u_gc(3)

    u_gc = [sqrt(max(x0_boozer(1), 0.0_dp)), x0_boozer(2), x0_boozer(3)]
        if (present(cpp)) then
            if (cpp) then
                ! Classical Pauli particle: the particle sits on its guiding centre with
                ! v_perp filtered out, and mu enters as the mirror force in fo_step.
                call fo_init_logical(st, u_gc, vpar0, 0.0_dp, mu_in, mass, charge, dt, &
                                     ro0_in, pabs, .false., coil_field)
                st%cpp = .true.
                return
            end if
        end if
    call fo_init_logical(st, u_gc, vpar0, vperp0, mu_in, mass, charge, dt, &
                             ro0_in, pabs, .false., coil_field)
  end subroutine fo_init

  subroutine fo_init_reference(st, u_gc, vpar0, vperp0, mu_in, mass, &
      charge, dt, ro0_in, pabs)
    type(fo_state_t), intent(out) :: st
    real(dp), intent(in) :: u_gc(3), vpar0, vperp0, mu_in, mass, charge, dt, &
      ro0_in, pabs

    call fo_init_logical(st, u_gc, vpar0, vperp0, mu_in, mass, charge, dt, &
      ro0_in, pabs, .true.)
  end subroutine fo_init_reference

  subroutine fo_init_logical(st, u_gc, vpar0, vperp0, mu_in, mass, charge, &
                               dt, ro0_in, pabs, reference_field, coil_field)
    type(fo_state_t), intent(out) :: st
    real(dp), intent(in) :: u_gc(3), vpar0, vperp0, mu_in, mass, charge, dt, &
      ro0_in, pabs
    logical, intent(in) :: reference_field
        logical, intent(in), optional :: coil_field
    real(dp) :: xyz_gc(3), u_p(3), x_p(3), qc
    real(dp) :: bhat(3), eperp(3), Bmod
    integer :: status

    st%mass = mass; st%charge = charge; st%dt = dt; st%ro0 = ro0_in
    st%mu = mu_in; st%pabs = pabs
    st%reference_field = reference_field
        if (present(coil_field)) st%coil_field = coil_field

        if (st%coil_field) then
            call fo_coils_cart(u_gc, xyz_gc)
        else
            call ref_coords%evaluate_cart(u_gc, xyz_gc)
        end if
    qc = charge/ro0_in

    x_p = xyz_gc
    u_p = u_gc
    if (vperp0 > 0.0_dp) then
      ! Larmor offset off the guiding centre. If the offset point falls outside the
      ! chart (a near-edge marker whose gyro-circle pokes past s=1) or fails to
      ! locate, fall back to seeding at the guiding centre: the offset is O(rho_L),
      ! and a genuine edge orbit is then lost during integration, not at init. Never
      ! abort -- this runs per particle inside the OpenMP loop.
            call gc_to_particle(xyz_gc, u_gc, vperp0, mass, qc, x_p, u_p, status, &
                                reference_field, st%coil_field)
      if (status /= FO_OK) then
        x_p = xyz_gc
        u_p = u_gc
      end if
    end if

    st%x = x_p
    st%u = u_p
        call locate(x_p, u_p, u_p, bhat, eperp, Bmod, status, reference_field, &
                    st%coil_field)
    if (status /= FO_OK) then
      ! Cannot even seed the frame at the guiding centre: leave v=0 so the first
      ! orbit step reports a locate fault (counted confined), never a crash.
      st%v = 0.0_dp
      return
    end if
    st%u = u_p
    st%v = vpar0*bhat
    if (vperp0 > 0.0_dp) st%v = st%v + vperp0*eperp
  end subroutine fo_init_logical

  ! Cartesian guiding centre x_gc -> particle position a Larmor vector off it,
  ! solved by the fixed point x_p with cart(x_p) - rho(x_p) = x_gc, rho the Larmor
  ! vector built from the perpendicular speed at x_p (same gyrophase reference as
  ! the velocity seed), so the seed offset and the GC reconstruction are inverses.
  subroutine gc_to_particle(xyz_gc, u_gc, vperp0, mass, qc, x_p, u_p, status, &
                              reference_field, coil_field)
    real(dp), intent(in) :: xyz_gc(3), u_gc(3), vperp0, mass, qc
    real(dp), intent(out) :: x_p(3), u_p(3)
    integer, intent(out) :: status
        logical, intent(in) :: reference_field, coil_field
    integer, parameter :: maxfp = 50
    real(dp), parameter :: tol = 1.0e-10_dp
    real(dp) :: bhat(3), eperp(3), Bmod
    real(dp) :: rho_l(3), xnew(3)
    integer :: it

    x_p = xyz_gc
    do it = 1, maxfp
            call locate(x_p, u_gc, u_p, bhat, eperp, Bmod, status, reference_field, &
                        coil_field)
      if (status /= FO_OK) return
      ! rho = (m/(qc|B|)) bhat x v_perp, v_perp = vperp0 eperp (Cartesian).
      rho_l = (mass/(qc*Bmod))*cross(bhat, vperp0*eperp)
      xnew = xyz_gc + rho_l
      if (maxval(abs(xnew - x_p)) < tol) then
        x_p = xnew
               call locate(x_p, u_gc, u_p, bhat, eperp, Bmod, status, reference_field, &
                            coil_field)
        return
      end if
      x_p = xnew
    end do
    status = FO_OK
  end subroutine gc_to_particle

  subroutine fo_step(st, status)
    type(fo_state_t), intent(inout) :: st
    integer, intent(out) :: status
    real(dp) :: x(3), v(3), Bvec(3), Bmod, gradB(3), u(3)
        real(dp) :: tvec(3), svec(3), vp(3), tmag2, qcm, gradrho(3)
        real(dp) :: dv(3), alternating

    x = st%x
    v = st%v
    qcm = st%charge/(c*st%ro0*st%mass)   ! rotation: dv/dt = qcm v x B

    x = x + 0.5_dp*st%dt*v
        call cart_field(x, extrapolated_position(st), Bvec, Bmod, gradB, u, status, &
                        st%reference_field, st%coil_field, gradrho)
    if (status /= FO_OK) return    ! unresolved: leave st at the last resolved state
    st%u = u
        st%w_last(:, 2) = st%w_last(:, 1)
        st%w_last(:, 1) = [u(1)*cos(u(2)), u(1)*sin(u(2)), u(3)]
        st%n_last = min(st%n_last + 1, 2)

        ! Classical Pauli particle: half kicks of the mirror force -mu grad|B| around
        ! the rotation, the Boris form of a static force (Xiao and Qin 2021, BAP2).
        if (st%cpp) v = v - 0.5_dp*st%dt*(st%mu/st%mass)*gradB

    ! exact magnetic rotation (constant B over the step).
    tvec = qcm*Bvec*0.5_dp*st%dt
    tmag2 = tvec(1)**2 + tvec(2)**2 + tvec(3)**2
    svec = 2.0_dp*tvec/(1.0_dp + tmag2)
    vp = v + cross(v, tvec)
    v = v + cross(vp, svec)

        if (st%cpp) then
            v = v - 0.5_dp*st%dt*(st%mu/st%mass)*gradB
            ! v_perp also contains the drift and, against b half a step away, the
            ! curvature of the field line. Neither alternates between steps.
            dv = v - st%v
            alternating = norm2(cross(dv - st%dv_last, Bvec))/(4.0_dp*Bmod)
            st%dv_last = dv
            ! pabs is the speed in units of sqrt(2) times those of v.
            if (st%n_last == 2 .and. &
                alternating > CPP_MAX_VPERP*sqrt(2.0_dp)*st%pabs) then
                status = FO_PARASITIC
                return
            end if
        end if

    x = x + 0.5_dp*st%dt*v

    st%x = x
    st%v = v
        st%rho_reach = u(1) + st%dt*abs(dot_product(gradrho, v)) + &
                       norm2(gradrho)*norm2(v)/abs(qcm*Bmod)
    status = FO_OK
  end subroutine fo_step

    ! The particle and its guiding centre stay inside the last closed surface up to
    ! the next push. rho_reach has the radial motion of a full step from the last
    ! push and a gyroradius. The rest covers the curvature of the surfaces along a
    ! step, at most (1/2)(2 pi nfp/n)**2 of the shaping for the n steps per turn
    ! that cpp_min_steps allows.
    pure logical function fo_is_inside(st)
        type(fo_state_t), intent(in) :: st
        real(dp), parameter :: RHO_INSIDE = 0.8_dp

        fo_is_inside = .not. st%coil_field .and. st%rho_reach < RHO_INSIDE
    end function fo_is_inside

    ! Linear extrapolation of the last two push positions, a first guess for the
    ! inversion. Next to the edge the inversion treats a guess inside and one
    ! outside differently, so the last position itself is the guess there.
    function extrapolated_position(st) result(u)
        type(fo_state_t), intent(in) :: st
        real(dp) :: u(3)
        real(dp), parameter :: RHO_INSIDE = 0.9_dp
        real(dp) :: dw(3), period

        u = st%u
        if (st%coil_field .or. st%n_last < 2) return
        period = field_period()
        dw = st%w_last(:, 1) - st%w_last(:, 2)
        dw(3) = dw(3) - period*nint(dw(3)/period)
        call w_to_u(st%w_last(:, 1) + dw, u)
        if (u(1) > RHO_INSIDE) u = st%u
    end function extrapolated_position

    !> Collisions over the path length tau: number `index` of the marker `id` with the
    !> background tabulated over s. A full orbit has the whole velocity, a Pauli particle
    !> that along the field and the magnetic moment. st is unchanged unless ierr is 0.
    subroutine fo_collide(st, table, tau, id, index, ierr)
        use, intrinsic :: iso_fortran_env, only: int64
        use orbit_kernel_types, only: collisions_t
        use orbit_kernels, only: collide_marker, collide_vector
        type(fo_state_t), intent(inout) :: st
        type(collisions_t), intent(in) :: table
        real(dp), intent(in) :: tau
        integer(int64), intent(in) :: id, index
        integer, intent(out) :: ierr
        real(dp), parameter :: SQRT2 = sqrt(2.0_dp)
        real(dp) :: u(3), b(3), eperp(3), bmod, v(3), p, par, par_start

        if (.not. st%cpp) then
            v = st%v
            call collide_vector(table, st%u(1)**2, tau, id, index, v, ierr)
            if (ierr /= 0) return
            st%v = v
            st%pabs = norm2(v)/SQRT2
            return
        end if
        call locate(st%x, st%u, u, b, eperp, bmod, ierr, st%reference_field, &
                    st%coil_field)
        if (ierr /= FO_OK) return
        par_start = dot_product(st%v, b)/SQRT2
        p = sqrt(st%mu/st%mass*bmod + par_start**2)
        par = par_start
        call collide_marker(table, u(1)**2, tau, id, index, p, par, ierr)
        if (ierr /= 0) return
        st%v = st%v + SQRT2*(par - par_start)*b
        st%mu = st%mass*max(p**2 - par**2, 0.0_dp)/bmod
        st%pabs = p
    end subroutine fo_collide

    ! Restart a Pauli particle on its guiding centre. A Boris step of any size
    ! rotates x about x - (m/qB) b x v_perp, so the parasitic gyration ends without
    ! displacing the guiding centre. mu stays, and the parallel velocity takes up
    ! the energy m v**2/2 + mu B of the gyration.
    subroutine cpp_restart(st, status)
        type(fo_state_t), intent(inout) :: st
        integer, intent(out) :: status
        real(dp) :: u_p(3), u_gc(3), x_gc(3), b_p(3), b_gc(3), eperp(3)
        real(dp) :: Bmod_p, Bmod_gc, vpar, vpar2

        call locate(st%x, st%u, u_p, b_p, eperp, Bmod_p, status, &
                    st%reference_field, st%coil_field)
        if (status /= FO_OK) return
        vpar = dot_product(st%v, b_p)
        x_gc = st%x - st%mass*st%ro0/(st%charge*Bmod_p)*cross(b_p, st%v - vpar*b_p)
        call locate(x_gc, u_p, u_gc, b_gc, eperp, Bmod_gc, status, &
                    st%reference_field, st%coil_field)
        if (status /= FO_OK) return
        vpar2 = dot_product(st%v, st%v) + 2.0_dp*st%mu/st%mass*(Bmod_p - Bmod_gc)
        if (vpar2 < 0.0_dp) then
            status = FO_PARASITIC
            return
        end if
        st%x = x_gc
        st%u = u_gc
        st%n_last = 0
        st%v = sign(sqrt(vpar2), vpar)*b_gc
    end subroutine cpp_restart

  function fo_energy(st) result(energy)
    type(fo_state_t), intent(in) :: st
    real(dp) :: energy
    energy = 0.5_dp*st%mass*(st%v(1)**2 + st%v(2)**2 + st%v(3)**2)
  end function fo_energy

  ! Guiding-centre magnetic moment mu = m v_perp^2/(2|B_gc|): evaluate at the
  ! Larmor-corrected guiding centre, not the raw particle point, so the gyro
  ! ripple O(rho/L) is removed and mu is conserved to O((rho/L)^2). Diagnostic only.
  function fo_mu(st) result(mu)
    type(fo_state_t), intent(in) :: st
    real(dp) :: mu, s, th, ph, vpar, Bgc
    integer :: status
    call fo_to_gc(st, s, th, ph, vpar, status, Bmod_gc=Bgc)
    if (status /= FO_OK) then
      mu = 0.0_dp; return
    end if
    mu = 0.5_dp*st%mass*max(st%v(1)**2 + st%v(2)**2 + st%v(3)**2 - vpar**2, &
                            0.0_dp)/max(Bgc, 1.0e-30_dp)
  end function fo_mu

  ! Guiding-centre reduction for output: remove the Larmor vector in Cartesian and
  ! report the centre in (s, theta_B, phi_B) with the parallel speed at the centre.
  ! status: FO_OK / FO_LOSS / FO_LOCATE_FAIL.
  subroutine fo_to_gc(st, s, th, ph, vpar, status, Bmod_gc)
    type(fo_state_t), intent(in) :: st
    real(dp), intent(out) :: s, th, ph, vpar
    integer, intent(out) :: status
    real(dp), intent(out), optional :: Bmod_gc
    real(dp) :: u_gc(3), Bmod_local

    call fo_to_reference_gc(st, u_gc, vpar, status, Bmod_local)
    if (status /= FO_OK .and. status /= FO_LOSS) then
      s = 0.0_dp
      th = 0.0_dp
      ph = 0.0_dp
      if (present(Bmod_gc)) Bmod_gc = 0.0_dp
      return
    end if
    s = u_gc(1)**2
    th = u_gc(2)
    ph = u_gc(3)
    if (present(Bmod_gc)) Bmod_gc = Bmod_local
  end subroutine fo_to_gc

  subroutine fo_to_reference_gc(st, u_gc, vpar, status, Bmod_gc)
    type(fo_state_t), intent(in) :: st
    real(dp), intent(out) :: u_gc(3), vpar
    integer, intent(out) :: status
    real(dp), intent(out), optional :: Bmod_gc
    real(dp) :: u_p(3), x_gc(3), qc
    real(dp) :: bhat(3), eperp(3), Bmod
    real(dp) :: vpar_p, vperp_cart(3), rho_l(3)

    u_gc = 0.0_dp
    vpar = 0.0_dp
    if (present(Bmod_gc)) Bmod_gc = 0.0_dp

    call locate(st%x, st%u, u_p, bhat, eperp, Bmod, status, &
                    st%reference_field, st%coil_field)
    if (status /= FO_OK) return
    ! Confinement loss: the particle reaches the last closed surface. The chart and
    ! its field end there; past it the inverse pins rho at 1 and the field would be
    ! the clamped edge value. Pushing on would decide the fate of every guiding
    ! centre within a Larmor radius of the edge by that unphysical field.
    if (u_p(1) >= 1.0_dp) then
        u_gc = u_p
        vpar = st%v(1)*bhat(1) + st%v(2)*bhat(2) + st%v(3)*bhat(3)
        if (present(Bmod_gc)) Bmod_gc = Bmod
        status = FO_LOSS
        return
    end if
    qc = st%charge/st%ro0

    ! Larmor vector from the particle's perpendicular velocity at x (Cartesian):
    ! rho = (m/(qc|B|)) bhat x v_perp; x_gc = x - rho.
    vpar_p = st%v(1)*bhat(1) + st%v(2)*bhat(2) + st%v(3)*bhat(3)
    vperp_cart = st%v - vpar_p*bhat
    rho_l = (st%mass/(qc*Bmod))*cross(bhat, vperp_cart)
    x_gc = st%x - rho_l

        call locate(x_gc, u_p, u_gc, bhat, eperp, Bmod, status, &
                    st%reference_field, st%coil_field)
    if (status /= FO_OK) return
    vpar = st%v(1)*bhat(1) + st%v(2)*bhat(2) + st%v(3)*bhat(3)
    if (present(Bmod_gc)) Bmod_gc = Bmod
  end subroutine fo_to_reference_gc

  ! Pseudo-Cartesian near-axis chart w=(X,Y,phi)=(rho cos th, rho sin th, phi).
  ! The chartmap polar chart (rho,theta) is singular at the magnetic axis: the
  ! covariant basis column Jc(:,2)=dx/dtheta ~ rho vanishes, so det(Jc)->0 and both
  ! the inverse Newton (ill-conditioned in theta) and the field assembly degrade.
  ! The (X,Y) basis stays regular through rho=0 (Pfefferle et al.,
  ! arXiv:1412.5464; libneo flux_pseudocartesian). Returns the regular chart
  ! Jacobian Jw(a,i)=dx_a/dw_i and the trig used to map field components.
  subroutine pseudocart_basis(u, Jc, Jw, cth, sth, rho)
    real(dp), intent(in) :: u(3), Jc(3,3)
    real(dp), intent(out) :: Jw(3,3), cth, sth, rho
    integer :: a
    rho = max(u(1), 1.0e-30_dp)
    cth = cos(u(2)); sth = sin(u(2))
    do a = 1, 3
      Jw(a,1) = Jc(a,1)*cth - Jc(a,2)*(sth/rho)   ! e_X = dx/dX
      Jw(a,2) = Jc(a,1)*sth + Jc(a,2)*(cth/rho)   ! e_Y = dx/dY
      Jw(a,3) = Jc(a,3)                           ! e_phi
    end do
  end subroutine pseudocart_basis

  ! Pseudo-Cartesian w=(X,Y,phi) -> logical u=(rho,theta,phi). rho>=0 and the
  ! atan2 branch make the axis an ordinary point (no reflect hack on the inverse).
  pure subroutine w_to_u(w, u)
    real(dp), intent(in) :: w(3)
    real(dp), intent(out) :: u(3)
    u(1) = sqrt(w(1)**2 + w(2)**2)
    u(2) = atan2(w(2), w(1))
    u(3) = w(3)
  end subroutine w_to_u

  ! An arbitrary unit vector perpendicular to b, regular everywhere. The gyrophase
  ! reference is gauge: only b and |v_perp| are physical, and the guiding-centre
  ! reduction recovers v_perp from v directly, not from this choice. Gram-Schmidt
  ! off the least-aligned axis so the subtraction never cancels.
  pure subroutine perp_ref(b, e)
    real(dp), intent(in) :: b(3)
    real(dp), intent(out) :: e(3)
    real(dp) :: a(3), d, n
    if (abs(b(3)) < 0.9_dp) then
      a = [0.0_dp, 0.0_dp, 1.0_dp]
    else
      a = [1.0_dp, 0.0_dp, 0.0_dp]
    end if
    d = a(1)*b(1) + a(2)*b(2) + a(3)*b(3)
    e = a - d*b
    n = sqrt(e(1)**2 + e(2)**2 + e(3)**2)
    e = e/max(n, 1.0e-30_dp)
  end subroutine perp_ref

  ! A chart Jacobian is usable when its determinant is well above the round-off
  ! floor relative to its size (the chartmap is singular at the magnetic axis,
  ! rho->0). Rejecting near-singular Jc keeps the field push and the inversion off
  ! the axis singularity instead of producing Inf/NaN.
  pure logical function jacobian_ok(Jc)
    real(dp), intent(in) :: Jc(3,3)
    real(dp) :: det, scale
    det = Jc(1,1)*(Jc(2,2)*Jc(3,3) - Jc(2,3)*Jc(3,2)) &
        - Jc(1,2)*(Jc(2,1)*Jc(3,3) - Jc(2,3)*Jc(3,1)) &
        + Jc(1,3)*(Jc(2,1)*Jc(3,2) - Jc(2,2)*Jc(3,1))
    scale = sqrt(sum(Jc**2))
    jacobian_ok = (det == det) .and. abs(det) > 1.0e-8_dp*max(scale, 1.0e-30_dp)**3
  end function jacobian_ok

  pure function cross(a, b) result(cr)
    real(dp), intent(in) :: a(3), b(3)
    real(dp) :: cr(3)
    cr(1) = a(2)*b(3) - a(3)*b(2)
    cr(2) = a(3)*b(1) - a(1)*b(3)
    cr(3) = a(1)*b(2) - a(2)*b(1)
  end function cross

  pure subroutine inv3(A, Ainv)
    real(dp), intent(in) :: A(3,3)
    real(dp), intent(out) :: Ainv(3,3)
    real(dp) :: det
    det = A(1,1)*(A(2,2)*A(3,3) - A(2,3)*A(3,2)) &
        - A(1,2)*(A(2,1)*A(3,3) - A(2,3)*A(3,1)) &
        + A(1,3)*(A(2,1)*A(3,2) - A(2,2)*A(3,1))
    Ainv(1,1) = (A(2,2)*A(3,3) - A(2,3)*A(3,2))/det
    Ainv(1,2) = (A(1,3)*A(3,2) - A(1,2)*A(3,3))/det
    Ainv(1,3) = (A(1,2)*A(2,3) - A(1,3)*A(2,2))/det
    Ainv(2,1) = (A(2,3)*A(3,1) - A(2,1)*A(3,3))/det
    Ainv(2,2) = (A(1,1)*A(3,3) - A(1,3)*A(3,1))/det
    Ainv(2,3) = (A(1,3)*A(2,1) - A(1,1)*A(2,3))/det
    Ainv(3,1) = (A(2,1)*A(3,2) - A(2,2)*A(3,1))/det
    Ainv(3,2) = (A(1,2)*A(3,1) - A(1,1)*A(3,2))/det
    Ainv(3,3) = (A(1,1)*A(2,2) - A(1,2)*A(2,1))/det
  end subroutine inv3

end module orbit_fo_boris
