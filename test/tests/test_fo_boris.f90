module tilted_field
    ! A module function: an internal one passed as an argument needs a trampoline.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none

contains

    function tilted_strength(u) result(bmod)
        real(dp), intent(in) :: u(3)
        real(dp) :: bmod

        bmod = 1.0_dp + 0.3_dp*cos(u(2) - 5.0_dp*u(3)) + 0.01_dp*sin(u(2))
    end function tilted_strength

end module tilted_field

program test_fo_boris
  ! Validate the full-orbit (FO) Boris pusher (orbit_fo_boris) on the real
  ! reactor-scale Boozer field. The particle is a charged particle in a static B
  ! field: the Boris rotation is exact per step, there is NO nonlinear solve (no
  ! convergence floor), and the Cartesian advance is regular through the magnetic
  ! axis, the gyro-resolved counterpart to the guiding-center model.
  !
  ! Gates:
  !   (1) energy |dE/E0| bounded < 1e-3 over many gyroperiods (passing and trapped),
  !   (2) NEAR-AXIS: a particle whose orbit reaches small s crosses the axis region
  !       with energy still bounded and no integrator failure,
  !   (3) a confined particle stays 0 < s < 1 over the run (no spurious loss).
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use, intrinsic :: iso_fortran_env, only: dp => real64
  use parmot_mod, only: ro0
    use simple, only: init_params, init_fo, orbit_timestep_fo, &
                      orbit_timestep_fo_bridge, tracer_t
  use simple_main, only: init_field
    use orbit_fo_boris, only: fo_state_t, fo_init, fo_step, fo_step_rkng, &
                              fo_step_rkng_adaptive, &
                    fo_energy, fo_mu, fo_to_gc, accept_or_fail, FO_OK, FO_LOCATE_FAIL, &
                              FO_PARASITIC, cpp_restart
  use orbit_fo_field, only: fo_eval_field
  use reference_coordinates, only: ref_coords
  use params, only: field_input, coord_input, integmode, relerr, dtaumin, orbit_coord, &
                      orbit_model, ORBIT_GC, ORBIT_CPP_BORIS
  use velo_mod, only: isw_field_type
  use magfie_sub, only: BOOZER, magfie_refcoords, magfie_vmec
  use alpha_lifetime_sub, only: toroidal_regularized_position_map
  use field_can_mod, only: integ_to_ref, ref_to_integ
  use boozer_coordinates_mod, only: use_B_r, use_del_tp_B
  use boozer_sub, only: get_boozer_coordinates
  implicit none

  integer, parameter :: ans_s = 5, ans_tp = 5, amultharm = 5
  type(tracer_t) :: norb
  real(dp) :: ro0_bar
  integer :: nfail

  nfail = 0
  isw_field_type = BOOZER
  field_input = 'wout.nc'; coord_input = 'wout.nc'
  orbit_coord = 1; integmode = 1; relerr = 1.0d-13
  call init_field(norb, 'wout.nc', ans_s, ans_tp, amultharm, integmode)
  use_B_r = .true.; use_del_tp_B = .true.
  call get_boozer_coordinates
  call init_params(norb, 2, 4, 3.5e6_dp, 16384, 1, 1.0d-13)
  dtaumin = norb%dtaumin
  ro0_bar = ro0/sqrt(2.0_dp)

  ! Precondition: the chartmap Jacobian must be in the documented convention. The
  ! field assembly and the Cartesian inverse Newton both rely on it; a transposed
  ! Jacobian flips the field while Boris still conserves energy, so check it here.
  call check_covariant_basis_convention(nfail)
  call check_reference_fallback_field(nfail)
  call check_reference_axis_bridge(nfail)
  call check_toroidal_position_map(nfail)
    call check_full_orbit_wrapper_success(nfail)
    call check_cpp_min_steps(nfail)
    call check_stellarator_asymmetry(nfail)

  ! passing (lambda=0.9), trapped (lambda=0.2), and an inner orbit driven toward
  ! the axis (small s, lambda=0.7) to exercise the near-axis crossing.
  call run_fo([0.5_dp, 0.5_dp, 0.2_dp, 1.0_dp, 0.9_dp], ro0_bar, 'passing', nfail)
  call run_fo([0.5_dp, 0.5_dp, 0.2_dp, 1.0_dp, 0.2_dp], ro0_bar, 'trapped', nfail)
  call run_fo([0.04_dp, 0.5_dp, 0.2_dp, 1.0_dp, 0.7_dp], ro0_bar, 'near-axis', nfail)

    ! Classical Pauli particle with the same pusher at 64 times the full-orbit step
    ! (256 steps per transit, h omega_c >> 1): the trapped orbit must bounce, which
    ! needs the mirror force, and conserve E = v^2/2 + mu|B|.
    call run_cpp([0.3_dp, 0.5_dp, 0.2_dp, 1.0_dp, 0.1_dp], 'cpp trapped', nfail)
    call check_cpp_parasitic_mode(nfail)
    call check_unreported_steps(nfail)

    ! Runge-Kutta-Nystrom on the same orbits. Full orbit is genuinely
    ! y'' = f(t,y,y'), so RKNG applies directly with no reformulation -- the one
    ! place a Nystrom-family method fits SIMPLE without a transplant.
   call run_fo_rkng([0.5_dp, 0.5_dp, 0.2_dp, 1.0_dp, 0.9_dp], ro0_bar, 'passing', nfail)
   call run_fo_rkng([0.5_dp, 0.5_dp, 0.2_dp, 1.0_dp, 0.2_dp], ro0_bar, 'trapped', nfail)
    call run_fo_rkng_adaptive([0.5_dp, 0.5_dp, 0.2_dp, 1.0_dp, 0.9_dp], ro0_bar, &
                              'passing', nfail)
    call run_fo_rkng_adaptive([0.5_dp, 0.5_dp, 0.2_dp, 1.0_dp, 0.2_dp], ro0_bar, &
                              'trapped', nfail)

  ! A marker exiting the boundary must be located (so the guiding-centre loss test
  ! runs), never turned into a confined fault.
  call test_accept_classification(nfail)

  if (nfail == 0) then
    print *, 'ALL FO-BORIS TESTS PASSED'
  else
    print *, 'FO-BORIS TESTS FAILED: ', nfail
    error stop 1
  end if

contains

    subroutine check_full_orbit_wrapper_success(nfail)
        integer, intent(inout) :: nfail
        real(dp), parameter :: z0(5) = [0.5_dp, 0.5_dp, 0.2_dp, 1.0_dp, 0.9_dp]
        type(fo_state_t) :: state, reference
        real(dp) :: z(5), position_start(3), s, theta, phi, vpar
        integer :: ierr, status

        call init_fo(state, z0, dtaumin)
        reference = state
        position_start = state%x

        ! Establish success independently of the wrapper's returned status.
        call fo_step(reference, status)
        call check('wrapper fixture Boris step succeeds', status == FO_OK, nfail)
        if (status /= FO_OK) return
        call fo_to_gc(reference, s, theta, phi, vpar, status)
        call check('wrapper fixture guiding-centre recovery succeeds', &
                   status == FO_OK, nfail)
        if (status /= FO_OK) return

        z = z0
        ierr = -987654321
        call orbit_timestep_fo(state, z, ierr)
        call check('successful full-orbit wrapper returns zero', ierr == 0, nfail)
        call check('successful full-orbit wrapper advances position', &
                   maxval(abs(state%x - position_start)) > 0.0_dp, nfail)
        call check('successful full-orbit wrapper writes finite coordinates', &
                   all(ieee_is_finite(z)), nfail)
    end subroutine check_full_orbit_wrapper_success

  subroutine check_reference_axis_bridge(nfail)
    integer, intent(inout) :: nfail
    real(dp) :: z(5), x_reference(3)
    integer :: ierr

    x_reference = [0.01_dp, 0.7_dp, 0.2_dp]
    call ref_to_integ(x_reference, z(1:3))
    z(4:5) = [1.0_dp, 0.2_dp]
    call orbit_timestep_fo_bridge(norb%fo, z, dtaumin, ierr)
    call check('native-reference axis bridge succeeds', ierr == 0, nfail)
    if (ierr /= 0) return
    call integ_to_ref(z(1:3), x_reference)
    call check('native-reference axis bridge stays finite', &
      all(ieee_is_finite(x_reference)) .and. all(ieee_is_finite(z(4:5))), &
      nfail)
    call check('native-reference axis bridge preserves momentum shell', &
      z(4) == 1.0_dp, nfail)
  end subroutine check_reference_axis_bridge

  subroutine check_reference_fallback_field(nfail)
    integer, intent(inout) :: nfail
    real(dp), parameter :: x(3) = [0.36_dp, 0.7_dp, 0.2_dp]
    real(dp) :: bmod, sqrtg, bder(3), hcov(3), hctr(3), hcurl(3)
    real(dp) :: bmod_ref, sqrtg_ref, bder_ref(3), hcov_ref(3)
    real(dp) :: hctr_ref(3), hcurl_ref(3), relative_derivative_error

    call magfie_refcoords(x, bmod, sqrtg, bder, hcov, hctr, hcurl)
    call magfie_vmec(x, bmod_ref, sqrtg_ref, bder_ref, hcov_ref, hctr_ref, &
      hcurl_ref)
    call check('generic fallback field is finite', &
      ieee_is_finite(bmod) .and. ieee_is_finite(sqrtg) .and. &
      all(ieee_is_finite(bder)) .and. all(ieee_is_finite(hcov)) .and. &
      all(ieee_is_finite(hctr)) .and. all(ieee_is_finite(hcurl)), nfail)
    call check('generic fallback field preserves B', &
      abs(bmod - bmod_ref) <= 1.0e-12_dp*abs(bmod_ref), nfail)
    relative_derivative_error = maxval(abs(bder - bder_ref))/ &
      max(maxval(abs(bder_ref)), 1.0e-12_dp)
    call check('generic fallback field derivatives match VMEC', &
      relative_derivative_error < 1.0e-4_dp, nfail)
  end subroutine check_reference_fallback_field

  subroutine check_toroidal_position_map(nfail)
    integer, intent(inout) :: nfail
    real(dp), parameter :: x(3) = [0.36_dp, 0.7_dp, 0.2_dp]
    real(dp) :: x_regular(3), x_roundtrip(3), displacement, closure
    integer :: ierr

    call toroidal_regularized_position_map(x, 0.5_dp, 1, x_regular, ierr)
    call check('toroidal position map succeeds', ierr == 0, nfail)
    if (ierr /= 0) return
    call toroidal_regularized_position_map(x_regular, 0.5_dp, -1, &
      x_roundtrip, ierr)
    call check('inverse toroidal position map succeeds', ierr == 0, nfail)
    if (ierr /= 0) return
    displacement = maxval(abs(x_regular - x))
    closure = maxval(abs(x_roundtrip - x))
    print '(a,es10.2,a,es10.2)', '  toroidal map displacement=', displacement, &
      ' first-order closure=', closure
    call check('toroidal position map leaves phi unchanged', &
      x_regular(3) == x(3) .and. x_roundtrip(3) == x(3), nfail)
    call check('toroidal position map closes to first order', &
      closure < max(0.01_dp*displacement, 1.0e-10_dp), nfail)
  end subroutine check_toroidal_position_map

  ! accept_or_fail must LOCATE (FO_OK) a marker that clamped to the edge while its warm
  ! guess was already near the edge -- a genuine LCFS exit, so fo_to_gc can flag the
  ! guiding-centre loss -- while a mid-radius seam glitch and a near-axis stall stay
  ! faults (FO_LOCATE_FAIL), never spurious losses. This pins the exiting-boundary fix.
  subroutine test_accept_classification(nfail)
    integer, intent(inout) :: nfail
    real(dp), parameter :: tol = 1.0e-6_dp, edge = 1.0_dp, scale = 1.0_dp
    real(dp), parameter :: big = 1.0_dp     ! residual well above EDGE_FRAC*scale
    call expect_status(accept_or_fail(0.5_dp, 1.0e-9_dp, scale, tol, edge, 0.5_dp), &
                       FO_OK, 'converged interior located', nfail)
    call expect_status(accept_or_fail(0.01_dp, big, scale, tol, edge, 0.01_dp), &
                       FO_LOCATE_FAIL, 'near-axis stall stays fault', nfail)
    call expect_status(accept_or_fail(edge, big, scale, tol, edge, 0.5_dp), &
                       FO_LOCATE_FAIL, 'mid-radius glitch stays fault', nfail)
    call expect_status(accept_or_fail(edge, big, scale, tol, edge, 0.98_dp), &
                       FO_OK, 'edge exit located for GC loss test', nfail)
  end subroutine test_accept_classification

  subroutine expect_status(got, want, tag, nfail)
    integer, intent(in) :: got, want
    character(*), intent(in) :: tag
    integer, intent(inout) :: nfail
    if (got /= want) then
      print *, 'FAIL accept_or_fail: ', tag, ' got', got, ' want', want
      nfail = nfail + 1
    else
      print *, 'ok: ', tag
    end if
  end subroutine expect_status

    ! RKNG on the same orbits, gated on ORDER rather than on an energy bound.
    !
    ! Comparing RKNG's energy drift against Boris's would be a category error.
    ! Boris conserves energy structurally -- its magnetic rotation is exact for
    ! constant B, so the drift is round-off at any step size and says nothing about
    ! accuracy. For a non-structure-preserving method the energy error IS the
    ! truncation error, so the meaningful check is that it falls at the design rate
    ! when the step is refined. In a static magnetic field the exact flow conserves
    ! energy identically, which makes this an independent oracle: no reference
    ! trajectory and no recorded output are involved.
    !
    ! The tableau is order 3, so halving the step should cut the energy error by
    ! about 8. The gate is a rate above 2.5 across the refinement, loose enough for
    ! the pre-asymptotic wobble and tight enough to fail an order defect.
    subroutine run_fo_rkng(z0, ro0_bar, tag, nfail)
        real(dp), intent(in) :: z0(5), ro0_bar
        character(*), intent(in) :: tag
        integer, intent(inout) :: nfail
        real(dp) :: err(3), rate
        integer :: k, nsub(3)

        nsub = [1, 2, 4]
        do k = 1, 3
            call rkng_energy_error(z0, ro0_bar, nsub(k), err(k), nfail, tag)
        end do

        rate = -1.0_dp
        if (err(3) > 0.0_dp .and. err(1) > 0.0_dp) &
            rate = log(err(1)/err(3))/log(4.0_dp)

        print '(a,a,a,es10.2,a,es10.2,a,es10.2,a,f6.2)', '  rkng ', tag, &
            ' |dE/E0| at h, h/2, h/4 = ', err(1), ', ', err(2), ', ', err(3), &
            '   observed order = ', rate
        call check('rkng '//tag//' energy error converges at order >= 2.5', &
                   rate > 2.5_dp, nfail)
    end subroutine run_fo_rkng

    subroutine rkng_energy_error(z0, ro0_bar, nsub, emax, nfail, tag)
        real(dp), intent(in) :: z0(5), ro0_bar
        integer, intent(in) :: nsub
        real(dp), intent(out) :: emax
        integer, intent(inout) :: nfail
        character(*), intent(in) :: tag
        type(fo_state_t) :: st
        real(dp) :: bmod, mu, vpar_bar, vperp0, E0, E
        real(dp) :: s, th, ph, vpar
        real(dp) :: Acov(3), dA(3, 3), dBmod(3), hcov(3)
        integer :: it, ierr, nstep, lost

        call fo_eval_field([sqrt(z0(1)), z0(2), z0(3)], Acov, dA, bmod, dBmod, hcov)
        mu = 0.5_dp*z0(4)**2*(1.0_dp - z0(5)**2)/bmod*2.0_dp
        vpar_bar = z0(4)*z0(5)*sqrt(2.0_dp)
        vperp0 = sqrt(max(2.0_dp*mu*bmod, 0.0_dp))

        nstep = 2000
        call fo_init(st, z0(1:3), vpar_bar, vperp0, mu, 1.0_dp, &
                     1.0_dp, dtaumin/sqrt(2.0_dp), ro0_bar, z0(4))
        E0 = fo_energy(st); emax = 0.0_dp; lost = 0
        do it = 1, nstep
            call fo_step_rkng(st, ierr, nsub)
            if (ierr /= 0) then; lost = 1; exit; end if
            call fo_to_gc(st, s, th, ph, vpar, ierr)
            if (ierr /= 0) then; lost = 1; exit; end if
            if (s <= 0.0_dp .or. s >= 1.0_dp) exit
            E = fo_energy(st)
            emax = max(emax, abs((E - E0)/E0))
        end do
        call check('rkng '//tag//' step never failed', lost == 0, nfail)
    end subroutine rkng_energy_error

    ! Error control has to make the achieved error track the REQUESTED tolerance,
    ! which a fixed step cannot do and a broken embedded estimate would not do
    ! either -- it would still give small errors at small rtol. So the gate is the
    ! log-log slope of energy drift against rtol, which must be near 1, plus the
    ! requirement that a tighter tolerance actually costs more force evaluations.
    !
    ! The oracle is exact: a static magnetic force does no work, so every part of
    ! the energy drift is truncation error.
    subroutine run_fo_rkng_adaptive(z0, ro0_bar, tag, nfail)
        real(dp), intent(in) :: z0(5), ro0_bar
        character(*), intent(in) :: tag
        integer, intent(inout) :: nfail
        real(dp) :: tols(3), err(3), slope
        integer :: k, nfev(3)

        tols = [1.0e-5_dp, 1.0e-7_dp, 1.0e-9_dp]
        do k = 1, 3
            call rkng_adaptive_energy_error(z0, ro0_bar, tols(k), err(k), nfev(k), &
                                            nfail, tag)
        end do

        slope = -1.0_dp
        if (err(3) > 0.0_dp .and. err(1) > 0.0_dp) &
            slope = log10(err(1)/err(3))/log10(tols(1)/tols(3))

        print '(a,a,a,es10.2,a,es10.2,a,es10.2,a,f6.2,a,i0)', '  rkng-adaptive ', &
            tag, ' |dE/E0| at rtol 1e-5, 1e-7, 1e-9 = ', err(1), ', ', err(2), ', ', &
            err(3), '   err/tol slope = ', slope, '   nfev = ', nfev(3)
        call check('rkng-adaptive '//tag//' error tracks the requested tolerance', &
                   slope > 0.6_dp .and. slope < 1.4_dp, nfail)
        call check('rkng-adaptive '//tag//' tighter tolerance costs more work', &
                   nfev(3) > nfev(1), nfail)
    end subroutine run_fo_rkng_adaptive

    subroutine rkng_adaptive_energy_error(z0, ro0_bar, rtol, emax, nfev_total, &
                                          nfail, tag)
        real(dp), intent(in) :: z0(5), ro0_bar, rtol
        real(dp), intent(out) :: emax
        integer, intent(out) :: nfev_total
        integer, intent(inout) :: nfail
        character(*), intent(in) :: tag
        type(fo_state_t) :: st
        real(dp) :: bmod, mu, vpar_bar, vperp0, E0, E, h_carry
        real(dp) :: s, th, ph, vpar
        real(dp) :: Acov(3), dA(3, 3), dBmod(3), hcov(3)
        integer :: it, ierr, nstep, lost, nfev

        call fo_eval_field([sqrt(z0(1)), z0(2), z0(3)], Acov, dA, bmod, dBmod, hcov)
        mu = 0.5_dp*z0(4)**2*(1.0_dp - z0(5)**2)/bmod*2.0_dp
        vpar_bar = z0(4)*z0(5)*sqrt(2.0_dp)
        vperp0 = sqrt(max(2.0_dp*mu*bmod, 0.0_dp))

        nstep = 2000
        call fo_init(st, z0(1:3), vpar_bar, vperp0, mu, 1.0_dp, &
                     1.0_dp, dtaumin/sqrt(2.0_dp), ro0_bar, z0(4))
        E0 = fo_energy(st); emax = 0.0_dp; lost = 0
        h_carry = 0.0_dp; nfev_total = 0
        do it = 1, nstep
            call fo_step_rkng_adaptive(st, rtol, rtol*1.0e-3_dp, h_carry, ierr, nfev)
            nfev_total = nfev_total + nfev
            if (ierr /= 0) then; lost = 1; exit; end if
            call fo_to_gc(st, s, th, ph, vpar, ierr)
            if (ierr /= 0) then; lost = 1; exit; end if
            if (s <= 0.0_dp .or. s >= 1.0_dp) exit
            E = fo_energy(st)
            emax = max(emax, abs((E - E0)/E0))
        end do
        call check('rkng-adaptive '//tag//' step never failed', lost == 0, nfail)
    end subroutine rkng_adaptive_energy_error

    ! Step scans with 192 alphas (3.5 MeV, 5.87 T, minor radius 1.704 m). The guiding
    ! centre loses none of them.
    ! LandremanSengupta2019 section 5.4 (nfp 4, R0 124.6 m): 4 lost at 288 steps, 0 at 320.
    ! DESC HELIOTRON vacuum (nfp 19, R0 17.9 m): 2 lost at 192 steps, 0 at 224.
    subroutine check_cpp_min_steps(nfail)
        use orbit_fo_boris, only: cpp_min_steps
        integer, intent(inout) :: nfail
        integer :: n

        n = cpp_min_steps(4, 1.246d4, 4.59d0)
 call check('CPP step limit excludes lossy steps, A = 73', n > 288 .and. n < 384, nfail)
        n = cpp_min_steps(19, 1.79d3, 4.59d0)
        call check('CPP step limit excludes lossy steps, 19 periods', &
                   n > 192 .and. n < 288, nfail)
    end subroutine check_cpp_min_steps

    subroutine check_stellarator_asymmetry(nfail)
        use orbit_fo_field, only: stellarator_asymmetry
        use tilted_field, only: tilted_strength
        use new_vmec_stuff_mod, only: nper
        use simple, only: pauli_field_strength
        use util, only: twopi
        integer, intent(inout) :: nfail
        real(dp) :: asymmetry

        asymmetry = stellarator_asymmetry(pauli_field_strength, twopi/nper)
    call check('stellarator-symmetric equilibrium passes', asymmetry < 1.0e-5_dp, nfail)
        ! B = 1 + 0.3 cos(theta - 5 phi) + 0.01 sin(theta): the odd part counts twice,
        ! relative to the smallest B = 1 - 0.3 - 0.01 at theta = -pi/2, 5 phi = pi/2.
        asymmetry = stellarator_asymmetry(tilted_strength, twopi/5)
        call check('asymmetry is twice the odd part of |B|', &
                   abs(asymmetry - 0.02_dp/0.69_dp) < 1.0e-12_dp, nfail)
    end subroutine check_stellarator_asymmetry

    ! Set up through init_fo, as a production run does, so that the test also covers
    ! the selection of the mirror force by orbit_model.
    subroutine run_cpp(z0, tag, nfail)
        real(dp), intent(in) :: z0(5)
        character(*), intent(in) :: tag
        integer, intent(inout) :: nfail
        type(fo_state_t) :: st
        real(dp) :: bmod, mu, vpar_bar, E0, E, Emax, s, th, ph, vpar, bgc
        real(dp) :: Acov(3), dA(3, 3), dBmod(3), hcov(3)
        integer :: it, ierr, nstep, lost, nbounce
        real(dp) :: vpar_prev

        call fo_eval_field([sqrt(z0(1)), z0(2), z0(3)], Acov, dA, bmod, dBmod, hcov)
        mu = 0.5_dp*z0(4)**2*(1.0_dp - z0(5)**2)/bmod*2.0_dp
        vpar_bar = z0(4)*z0(5)*sqrt(2.0_dp)
        orbit_model = ORBIT_CPP_BORIS
        call init_fo(st, z0, 64.0_dp*dtaumin)
        orbit_model = ORBIT_GC
        E0 = 0.5_dp*vpar_bar**2 + mu*bmod
        Emax = 0.0_dp; lost = 0; nbounce = 0; vpar_prev = vpar_bar
        nstep = 20000
        do it = 1, nstep
            call fo_step(st, ierr)
            if (ierr /= 0) then; lost = 1; exit; end if
            call fo_to_gc(st, s, th, ph, vpar, ierr, Bmod_gc=bgc)
            if (ierr /= 0 .or. s <= 0.0_dp .or. s >= 1.0_dp) then; lost = 1; exit; end if
            E = 0.5_dp*(st%v(1)**2 + st%v(2)**2 + st%v(3)**2) + mu*bgc
            Emax = max(Emax, abs((E - E0)/E0))
            if (vpar*vpar_prev < 0.0_dp) nbounce = nbounce + 1
            vpar_prev = vpar
        end do
        print '(a,a,a,es10.2,a,i0,a,i0)', '  ', tag, '  max|dE/E0|=', Emax, &
            '  turning points=', nbounce, '  lost=', lost
        call check(tag//' stays confined', lost == 0, nfail)
        call check(tag//' bounces (mirror force)', nbounce >= 4, nfail)
       call check(tag//' energy v^2/2 + mu|B| bounded (<1e-2)', Emax < 1.0e-2_dp, nfail)
    end subroutine run_cpp

    ! A Pauli particle whose v_perp is far above the drift carries the odd-even mode
    ! of the scheme. The step must report it. The restart must keep the guiding
    ! centre and the energy and put all kinetic energy into the parallel motion.
    subroutine check_cpp_parasitic_mode(nfail)
        integer, intent(inout) :: nfail
        real(dp), parameter :: z0(5) = [0.3_dp, 0.5_dp, 0.2_dp, 1.0_dp, 0.8_dp]
        type(fo_state_t) :: st, at_rest
        real(dp) :: speed, side(3), before(3), after(3), vpar, bgc, energy
        real(dp) :: bmod
        integer :: i, ierr

        orbit_model = ORBIT_CPP_BORIS
        call init_fo(st, z0, 64.0_dp*dtaumin)
        orbit_model = ORBIT_GC
        speed = norm2(st%v)
        do i = 1, 2
            call fo_step(st, ierr)
            call check('cpp steps regularly before the kick', ierr == FO_OK, nfail)
        end do
        side = [-st%v(2), st%v(1), 0.0_dp]
        st%v = st%v + 0.3_dp*speed*side/norm2(side)
        call fo_step(st, ierr)
        call check('cpp reports the parasitic mode', ierr == FO_PARASITIC, nfail)

        ! The guiding centre of a particle at rest is its position.
        at_rest = st
        at_rest%v = 0.0_dp
       call fo_to_gc(at_rest, before(1), before(2), before(3), vpar, ierr, Bmod_gc=bmod)
        energy = fo_energy(st) + st%mu*bmod
        call fo_to_gc(st, before(1), before(2), before(3), vpar, ierr)
        call cpp_restart(st, ierr)
        call check('cpp restart succeeds', ierr == FO_OK, nfail)
        call fo_to_gc(st, after(1), after(2), after(3), vpar, ierr, Bmod_gc=bgc)
        call check('cpp restart keeps the guiding centre', &
                   maxval(abs(after - before)) < 1.0e-9_dp, nfail)
        call check('cpp restart keeps the energy', &
                   abs(fo_energy(st) + st%mu*bgc - energy) < 1.0e-9_dp*energy, nfail)
        call check('cpp restart ends the gyration', &
                   abs(vpar - norm2(st%v)) < 1.0e-9_dp*speed, nfail)
        call fo_step(st, ierr)
        call check('cpp continues after the restart', ierr == FO_OK, nfail)
    end subroutine check_cpp_parasitic_mode

    ! Steps whose position is not reported skip the conversion to the guiding centre
    ! well inside the plasma. Losses, the step at which they happen, and the state at
    ! the end must be those of a run that converts after every step.
    subroutine check_unreported_steps(nfail)
        integer, intent(inout) :: nfail
        integer, parameter :: MARKERS = 24, STEPS = 6000
        real(dp) :: z(5), z_all(5), z_few(5)
        type(fo_state_t) :: fo_all, fo_few
        integer :: marker, step, ierr_all, ierr_few, lost, kept, stale, different

        lost = 0; kept = 0; stale = 0; different = 0
        do marker = 1, MARKERS
            z = [0.3_dp + 0.6_dp*real(marker, dp)/MARKERS, 2.4_dp*marker, &
              0.9_dp*marker, 1.0_dp, -0.5_dp + real(mod(7*marker, MARKERS), dp)/MARKERS]
            orbit_model = ORBIT_CPP_BORIS
            call init_fo(fo_all, z, 64.0_dp*dtaumin)
            orbit_model = ORBIT_GC
            fo_few = fo_all; z_all = z; z_few = z
            do step = 1, STEPS
                call orbit_timestep_fo(fo_all, z_all, ierr_all)
                call orbit_timestep_fo(fo_few, z_few, ierr_few, report=step == STEPS)
                if (ierr_all /= ierr_few) different = different + 1
                if (ierr_all /= 0 .or. ierr_few /= 0) exit
                if (any(z_few /= z_all)) stale = stale + 1
            end do
            if (any(abs(z_few - z_all) > 1.0e-9_dp)) different = different + 1
            if (ierr_all == 0) kept = kept + 1
            if (ierr_all /= 0) lost = lost + 1
        end do
      print '(a,i0,a,i0,a,i0)', '  unreported steps: lost ', lost, ' confined ', kept, &
            ' skipped conversions ', stale
        call check('unreported steps cover losses and confined orbits', &
                   lost >= 3 .and. kept >= 3, nfail)
        call check('unreported steps skip conversions', stale > STEPS, nfail)
        call check('unreported steps change no orbit', different == 0, nfail)
    end subroutine check_unreported_steps

  subroutine run_fo(z0, ro0_bar, tag, nfail)
    real(dp), intent(in) :: z0(5), ro0_bar
    character(*), intent(in) :: tag
    integer, intent(inout) :: nfail
    type(fo_state_t) :: st
    real(dp) :: bmod, mu, vpar_bar, vperp0, E0, E, Emax, smin, smax
    real(dp) :: s, th, ph, vpar
    real(dp) :: Acov(3), dA(3,3), dBmod(3), hcov(3)
    real(dp) :: mu0, mui, mumin, mumax, mu_first, mu_last, mu_drift
    integer :: it, ierr, nstep, lost, nwin, nfw, nlw

    ! |B| at the guiding centre from the chartmap field (rho = sqrt(s)).
    call fo_eval_field([sqrt(z0(1)), z0(2), z0(3)], Acov, dA, bmod, dBmod, hcov)
    mu = 0.5_dp*z0(4)**2*(1.0_dp - z0(5)**2)/bmod*2.0_dp
    vpar_bar = z0(4)*z0(5)*sqrt(2.0_dp)
    vperp0 = sqrt(max(2.0_dp*mu*bmod, 0.0_dp))

    nstep = 20000   ! ~ many hundred gyroperiods at np16384
    call fo_init(st, z0(1:3), vpar_bar, vperp0, mu, 1.0_dp, &
                 1.0_dp, dtaumin/sqrt(2.0_dp), ro0_bar, z0(4))
    E0 = fo_energy(st); Emax = 0.0_dp
    mu0 = fo_mu(st); mumin = mu0; mumax = mu0
    smin = z0(1); smax = z0(1); lost = 0
    ! secular drift: gyro-average mu over the first and last tenth of the run and
    ! compare the averages. The window must span many gyroperiods (the Boris
    ! rotation is ~0.16 rad/step, so one gyroperiod is ~40 steps); nstep/10 = 2000
    ! steps averages ~50 gyroperiods, removing the gyro-ripple so what survives is
    ! the true secular drift. A short window leaves ripple phase aliased into the
    ! difference and overstates the drift.
    nwin = nstep/10; mu_first = 0.0_dp; mu_last = 0.0_dp; nfw = 0; nlw = 0
    do it = 1, nstep
      call fo_step(st, ierr)
      if (ierr /= 0) then; lost = 1; exit; end if
      call fo_to_gc(st, s, th, ph, vpar, ierr)
      if (ierr /= 0) then; lost = 1; exit; end if
      if (s <= 0.0_dp .or. s >= 1.0_dp) exit
      smin = min(smin, s); smax = max(smax, s)
      E = fo_energy(st)
      Emax = max(Emax, abs((E - E0)/E0))
      mui = fo_mu(st)
      mumin = min(mumin, mui); mumax = max(mumax, mui)
      if (it <= nwin) then; mu_first = mu_first + mui; nfw = nfw + 1; end if
      if (it > nstep - nwin) then; mu_last = mu_last + mui; nlw = nlw + 1; end if
    end do
    mu_drift = -1.0_dp
    if (nfw > 0 .and. nlw > 0) &
      mu_drift = abs(mu_last/nlw - mu_first/nfw)/(mu_first/nfw)
    print '(a,a,a,f7.4,a,f7.4,a,es10.2,a,i0)', '  ', tag, ' s band [', smin, &
      ',', smax, ']  max|dE/E0|=', Emax, '  ierr_lost=', lost
    print '(a,a,a,es10.2,a,es10.2)', '    ', tag, ' mu oscillation |dmu/mu0|=', &
      (mumax - mumin)/mu0, '  secular gyro-avg drift=', mu_drift
    call check(tag//' energy bounded (<1e-3)', Emax < 1.0e-3_dp, nfail)
    call check(tag//' step never failed (no nonconv: explicit)', lost == 0, nfail)
    ! mu is an adiabatic invariant, not exact: well conserved for a deep-trapped
    ! orbit (small FLR), but it genuinely degrades for grazing/near-axis orbits
    ! where the gyroradius is no longer small -- that breakdown is the physics the
    ! full orbit is meant to capture, not a defect. Hard-assert only the trapped
    ! case; the others are reported.
    if (tag == 'trapped') &
      call check(tag//' mu adiabatic: secular drift < 1e-2', &
                 mu_drift >= 0.0_dp .and. mu_drift < 1.0e-2_dp, nfail)
  end subroutine run_fo

  ! The FO field assembly builds B = curl A through ref_coords%covariant_basis,
  ! which must return Jc(i,k) = d x_i / d u_k (Cartesian component i, logical
  ! coord k). A transposed Jc (the libneo cart-spline chartmap bug) silently flips
  ! the field: the Boris energy gates still pass, but the orbits are wrong. Catch
  ! that directly by checking covariant_basis against a finite difference of
  ! evaluate_cart at a generic off-axis, off-seam interior point.
  subroutine check_covariant_basis_convention(nfail)
    integer, intent(inout) :: nfail
    real(dp) :: u(3), up(3), um(3), Jc(3,3), Jfd(3,3), xp(3), xm(3), du, rel
    integer :: k

    u = [0.6_dp, 0.7_dp, 0.3_dp]
    du = 1.0e-6_dp
    call ref_coords%covariant_basis(u, Jc)
    do k = 1, 3
      up = u; up(k) = u(k) + du
      um = u; um(k) = u(k) - du
      call ref_coords%evaluate_cart(up, xp)
      call ref_coords%evaluate_cart(um, xm)
      Jfd(:, k) = (xp - xm)/(2.0_dp*du)
    end do
    rel = maxval(abs(Jc - Jfd))/max(maxval(abs(Jfd)), 1.0e-30_dp)
    print '(a,es10.2)', '  covariant_basis vs FD(evaluate_cart) rel err = ', rel
    call check('chartmap Jacobian convention (not transposed)', rel < 1.0e-4_dp, &
               nfail)
  end subroutine check_covariant_basis_convention

  subroutine check(name, cond, nfail)
    character(*), intent(in) :: name
    logical, intent(in) :: cond
    integer, intent(inout) :: nfail
    if (cond) then
      print '(a,a)', 'PASS  ', name
    else
      print '(a,a)', 'FAIL  ', name
      nfail = nfail + 1
    end if
  end subroutine check

end program test_fo_boris
