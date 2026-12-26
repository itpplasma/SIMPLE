module collis_alp
    use, intrinsic :: iso_c_binding, only: c_float, c_int64_t, c_loc
    use, intrinsic :: iso_fortran_env, only: wp => real64
    use orbit_kernel_types, only: collisions_t, NO_COLLISIONS
    use orbit_kernels, only: collide_marker
    implicit none

    !> Columns of the background that the collision kernel reads, and the mode of the
    !> Lorentz operator.
    integer, parameter :: COLLISION_COLUMNS = 16, COLLISIONS_LORENTZ = 5

    integer, parameter :: nsorts = 3
    real(wp) :: collision_s_max = 1.0_wp

    real(wp), dimension(nsorts) :: efcolf, velrat, enrat
    ! Coulomb logarithm at the reference speed and the ratio of classical to
    ! quantum minimum impact parameter there; a zero ratio keeps it constant.
    real(wp), dimension(nsorts) :: clog_ref = 0.0_wp, clog_bratio = 0.0_wp
    ! Species of the radial collision profile, set by init_collision_profiles.
    real(wp) :: profile_am1 = 0.0_wp, profile_am2 = 0.0_wp
    real(wp) :: profile_Z1 = 0.0_wp, profile_Z2 = 0.0_wp
    real(wp) :: profile_ealpha = 0.0_wp
    real(wp) :: profile_test_mass = 4.0_wp, profile_test_charge = 2.0_wp
    logical :: profile_ready = .false.
    ! Radially uniform coefficients override the profile when set.
    logical :: uniform_ready = .false.
    real(wp), dimension(nsorts) :: uniform_efcolf = 0.0_wp, &
                                   uniform_velrat = 0.0_wp, uniform_enrat = 0.0_wp, &
                                   uniform_clog = 0.0_wp, uniform_bratio = 0.0_wp
    real(wp) :: lorentz_nu = 0.0_wp
    real(wp) :: lorentz_dhh = 0.0_wp

contains

    subroutine configure_lorentz_nustar(nu_star, major_radius_cm, iota, vref)
        real(wp), intent(in) :: nu_star, major_radius_cm, iota, vref

        if (nu_star < 0.0_wp) error stop 'nu_star_standard must be nonnegative'
        if (major_radius_cm <= 0.0_wp) &
            error stop 'lorentz_major_radius_cm must be positive'
        if (abs(iota) <= tiny(1.0_wp)) error stop 'lorentz_iota must be nonzero'
        if (vref <= 0.0_wp) error stop 'Lorentz reference velocity must be positive'

        lorentz_nu = nu_star*abs(iota)*vref/major_radius_cm
        ! stost advances in path length d tau = vref dt.  This coefficient gives
        ! the Lorentz generator (nu/2) d/dlambda[(1-lambda^2)d/dlambda].
        lorentz_dhh = lorentz_nu/(2.0_wp*vref)
    end subroutine configure_lorentz_nustar

    !> Pitch scattering at the constant rate of configure_lorentz_nustar.
    subroutine stost_lorentz(z, dtauc, ierr)
        real(wp), intent(inout) :: z(5)
        real(wp), intent(in) :: dtauc
        integer, intent(out) :: ierr
        type(collisions_t) :: table
        real(c_float), target :: rows(COLLISION_COLUMNS, 2)

        ierr = 1
        if (abs(z(5)) > 1.0_wp) return
        rows = 0.0_c_float
        table = NO_COLLISIONS
        table%rows = c_loc(rows)
        table%num_points = 2
        table%mode = COLLISIONS_LORENTZ
        table%lorentz_rate = lorentz_dhh
        call collide_state(table, 0.0_wp, dtauc, random_id(), 0_c_int64_t, z, ierr)
    end subroutine stost_lorentz

    subroutine coleff(p, dpp, dhh, fpeff)
        real(wp), intent(in) :: p
        real(wp), intent(out) :: dpp, dhh, fpeff

        call coleff_local(p, efcolf, velrat, enrat, dpp, dhh, fpeff, &
                          clog_ref, clog_bratio)
    end subroutine coleff

    subroutine coleff_local(p, efcolf_loc, velrat_loc, enrat_loc, dpp, dhh, fpeff, &
                            clog_loc, bratio_loc)
        real(wp), intent(in) :: p
       real(wp), intent(in) :: efcolf_loc(nsorts), velrat_loc(nsorts), enrat_loc(nsorts)
        real(wp), intent(out) :: dpp, dhh, fpeff
        real(wp), intent(in), optional :: clog_loc(nsorts), bratio_loc(nsorts)

        integer :: i
        real(wp) :: plim, xbeta, dp, dh, dpd, f, df

        plim = max(p, 1.d-8)

        dpp = 0.0d0
        dhh = 0.0d0
        fpeff = 0.0d0

        do i = 1, nsorts
            xbeta = p*velrat_loc(i)
            call onseff(xbeta, dp, dh, dpd)
            call log_factor(i, p, velrat_loc, f, df, clog_loc, bratio_loc)
            dpp = dpp + f*dp*efcolf_loc(i)
            dhh = dhh + f*dh*efcolf_loc(i)
            ! The speed derivative of the logarithm enters the Ito drift.
            fpeff = fpeff + (f*(dpd/plim - 2.0d0*dp*p*enrat_loc(i)) + df*dp) &
                    *efcolf_loc(i)
        end do

        dhh = dhh/plim**2
    end subroutine coleff_local

    subroutine onseff(v, dp, dh, dpd)
        real(wp), intent(in) :: v
        real(wp), intent(out) :: dp, dh, dpd

        ! Full precision: the difference er/v3 - 2 ex/v2 below cancels the
        ! leading digits for small v.
        real(wp), parameter :: sqp = sqrt(4.0_wp*atan(1.0_wp))
        real(wp), parameter :: cons = 4.0_wp/(3.0_wp*sqp)
        real(wp) :: v2, v3, ex, er

        v2 = v**2
        v3 = v2*v
        if (v < 0.01d0) then
            dp = cons*(1.d0 - 0.6d0*v2)
            dh = cons*(1.d0 - 0.2d0*v2)
            dpd = 2.d0*cons*(1.d0 - 1.2d0*v2)
        else if (v > 6.d0) then
            dp = 1.d0/v3
            dh = (1.d0 - 0.5d0/v2)/v
            dpd = -1.d0/v3
        else
            ex = exp(-v2)/sqp
            er = erf(v)
            dp = er/v3 - 2.d0*ex/v2
            dh = er*(1.d0 - 0.5d0/v2)/v + ex/v2
            dpd = 4.d0*ex - dp
        end if
    end subroutine onseff

    !> Coulomb logarithm at speed p relative to the reference speed, f = L(p)/L(1),
    !> and df = (dL/dp)/L(1). L = ln(lambda_D/b_min) with b_min the larger of the
    !> classical and quantum impact parameters at the mean relative speed
    !> vbar**2 = v0**2*(p**2 + 1/velrat**2).
    subroutine log_factor(i, p, velrat_loc, f, df, clog_loc, bratio_loc)
        integer, intent(in) :: i
        real(wp), intent(in) :: p, velrat_loc(nsorts)
        real(wp), intent(out) :: f, df
        real(wp), intent(in), optional :: clog_loc(nsorts), bratio_loc(nsorts)

        real(wp) :: w, q, lmin, lmin1

        f = 1.0_wp
        df = 0.0_wp
        if (.not. (present(clog_loc) .and. present(bratio_loc))) return
        if (bratio_loc(i) <= 0.0_wp .or. velrat_loc(i) <= 0.0_wp) return
        w = p**2 + 1.0_wp/velrat_loc(i)**2
        q = w/(1.0_wp + 1.0_wp/velrat_loc(i)**2)
        ! Logarithms of b_min relative to the quantum value at p = 1.
        lmin1 = max(log(bratio_loc(i)), 0.0_wp)
        if (log(bratio_loc(i)) - log(q) >= -0.5_wp*log(q)) then
            lmin = log(bratio_loc(i)) - log(q)
            df = 2.0_wp*p/w
        else
            lmin = -0.5_wp*log(q)
            df = p/w
        end if
        f = (clog_loc(i) - (lmin - lmin1))/clog_loc(i)
        df = df/clog_loc(i)
    end subroutine log_factor

    subroutine loacol_alpha(am1, am2, Z1, Z2, densi1, densi2, tempi1, tempi2, &
                            tempe, ealpha, v0, dchichi, slowrate, &
                            dchichi_norm, slowrate_norm, test_mass, test_charge)
        real(wp), intent(in) :: am1, am2, Z1, Z2, densi1, densi2
        real(wp), intent(in) :: tempi1, tempi2, tempe, ealpha
        real(wp), intent(in), optional :: test_mass, test_charge
        real(wp), intent(out) :: v0, dchichi, slowrate, dchichi_norm, slowrate_norm

        call compute_collision_coeffs(am1, am2, Z1, Z2, densi1, densi2, &
                                      tempi1, tempi2, tempe, ealpha, v0, &
                                      efcolf, velrat, enrat, test_mass, test_charge, &
                                      clog_ref, clog_bratio)

        call compute_rates(v0, dchichi, slowrate, dchichi_norm, slowrate_norm)
    end subroutine loacol_alpha

    subroutine compute_collision_coeffs(am1, am2, Z1, Z2, densi1, densi2, &
                                        tempi1, tempi2, tempe, ealpha, v0, &
                                        efcolf_out, velrat_out, enrat_out, &
                                        test_mass, test_charge, clog_out, bratio_out)
        use util, only: pi, hbar, pmass => p_mass, emass => e_mass, &
                        e_cgs => e_charge, ev_cgs => ev
        real(wp), intent(in) :: am1, am2, Z1, Z2, densi1, densi2
        real(wp), intent(in) :: tempi1, tempi2, tempe, ealpha
        real(wp), intent(in), optional :: test_mass, test_charge
        real(wp), intent(out) :: v0
      real(wp), intent(out) :: efcolf_out(nsorts), velrat_out(nsorts), enrat_out(nsorts)
        real(wp), intent(out), optional :: clog_out(nsorts), bratio_out(nsorts)

        real(wp) :: dense, vti1, vti2, vte
        real(wp) :: alami1, alami2, alame, frecol_base, mass, charge
        real(wp) :: debye, field_mass(nsorts), field_charge(nsorts), vth2(nsorts)
        real(wp) :: clog(nsorts), bratio(nsorts), reduced, vbar2, bcl, bqm
        integer :: i

        mass = 4.0_wp
        charge = 2.0_wp
        if (present(test_mass)) mass = test_mass
        if (present(test_charge)) charge = test_charge
        if (mass <= 0.0_wp .or. charge <= 0.0_wp) &
            error stop "Collision test species must have positive mass and charge"

        enrat_out(1) = ealpha/tempi1
        enrat_out(2) = ealpha/tempi2
        enrat_out(3) = ealpha/tempe

        v0 = sqrt(2.d0*ealpha*ev_cgs/(mass*pmass))
        vti1 = sqrt(2.d0*tempi1*ev_cgs/(pmass*am1))
        vti2 = sqrt(2.d0*tempi2*ev_cgs/(pmass*am2))
        vte = sqrt(2.d0*tempe*ev_cgs/emass)

        velrat_out(1) = v0/vti1
        velrat_out(2) = v0/vti2
        velrat_out(3) = v0/vte

        dense = densi1*Z1 + densi2*Z2
        if (dense == 0.0_wp) then
            efcolf_out = 0.0_wp
            if (present(clog_out)) clog_out = 0.0_wp
            if (present(bratio_out)) bratio_out = 0.0_wp
            return
        end if
        ! ln(lambda_D/b_min) for each field species, with Debye screening by
        ! electrons and both ions and b_min the larger of the classical and
        ! quantum impact parameters at vbar**2 = v0**2 + vth**2.
        debye = 1.0_wp/sqrt(4.0_wp*pi*e_cgs**2*(densi1*Z1**2/(tempi1*ev_cgs) &
                                 + densi2*Z2**2/(tempi2*ev_cgs) + dense/(tempe*ev_cgs)))
        field_mass = [am1*pmass, am2*pmass, emass]
        field_charge = [Z1, Z2, 1.0_wp]
        vth2 = [vti1**2, vti2**2, vte**2]
        do i = 1, nsorts
            reduced = mass*pmass*field_mass(i)/(mass*pmass + field_mass(i))
            vbar2 = v0**2 + vth2(i)
            bcl = charge*field_charge(i)*e_cgs**2/(reduced*vbar2)
            bqm = hbar/(2.0_wp*reduced*sqrt(vbar2))
            clog(i) = log(debye/max(bcl, bqm))
            bratio(i) = bcl/bqm
        end do
        if (any(clog <= 0.0_wp)) error stop &
            "Coulomb logarithm is not positive; plasma is not weakly coupled"
        alami1 = clog(1)
        alami2 = clog(2)
        alame = clog(3)
        if (present(clog_out)) clog_out = clog
        if (present(bratio_out)) bratio_out = bratio

        frecol_base = 2.d0*pi*dense*e_cgs**4*charge**2/((mass*pmass)**2*v0**3)
        frecol_base = frecol_base/v0

        efcolf_out(1) = frecol_base*Z1**2*alami1*densi1/dense
        efcolf_out(2) = frecol_base*Z2**2*alami2*densi2/dense
        efcolf_out(3) = frecol_base*alame

        efcolf_out = efcolf_out*velrat_out
    end subroutine compute_collision_coeffs

    subroutine compute_rates(v0, dchichi, slowrate, dchichi_norm, slowrate_norm)
        real(wp), intent(in) :: v0
        real(wp), intent(out) :: dchichi, slowrate, dchichi_norm, slowrate_norm

        real(wp) :: p, dpp, dhh, fpeff

        p = 1.d0
        call coleff(p, dpp, dhh, fpeff)

        dchichi = dhh*v0
        slowrate = abs(fpeff)*v0
        dchichi_norm = dhh
        slowrate_norm = abs(fpeff)
    end subroutine compute_rates

    subroutine init_collision_profiles(am1, am2, Z1, Z2, ealpha, v0, &
                                       test_mass, test_charge)
        use simple_profiles, only: profile_max_s

        real(wp), intent(in) :: am1, am2, Z1, Z2, ealpha, v0
        real(wp), intent(in), optional :: test_mass, test_charge

        collision_s_max = profile_max_s()
        profile_am1 = am1
        profile_am2 = am2
        profile_Z1 = Z1
        profile_Z2 = Z2
        profile_ealpha = ealpha
        profile_test_mass = 4.0_wp
        profile_test_charge = 2.0_wp
        if (present(test_mass)) profile_test_mass = test_mass
        if (present(test_charge)) profile_test_charge = test_charge
        if (profile_test_mass <= 0.0_wp .or. profile_test_charge <= 0.0_wp) &
            error stop "Collision test species must have positive mass and charge"
        profile_ready = .true.
        uniform_ready = .false.
    end subroutine init_collision_profiles

    !> Without clog_in and bratio_in the Coulomb logarithm is speed independent.
    subroutine set_uniform_coeffs(efcolf_in, velrat_in, enrat_in, clog_in, bratio_in)
        real(wp), intent(in) :: efcolf_in(nsorts), velrat_in(nsorts), enrat_in(nsorts)
        real(wp), intent(in), optional :: clog_in(nsorts), bratio_in(nsorts)

        uniform_efcolf = efcolf_in
        uniform_velrat = velrat_in
        uniform_enrat = enrat_in
        uniform_clog = 0.0_wp
        uniform_bratio = 0.0_wp
        if (present(clog_in) .and. present(bratio_in)) then
            uniform_clog = clog_in
            uniform_bratio = bratio_in
        end if
        uniform_ready = .true.
    end subroutine set_uniform_coeffs

 subroutine get_local_coeffs(s, efcolf_loc, velrat_loc, enrat_loc, clog_loc, bratio_loc)
        use simple_profiles, only: get_plasma_params

        real(wp), intent(in) :: s
      real(wp), intent(out) :: efcolf_loc(nsorts), velrat_loc(nsorts), enrat_loc(nsorts)
        real(wp), intent(out), optional :: clog_loc(nsorts), bratio_loc(nsorts)

        real(wp) :: s_clamped, Te, Ti1, Ti2, ni1, ni2, v0_loc
        real(wp) :: densi1_loc, densi2_loc

        if (uniform_ready) then
            efcolf_loc = uniform_efcolf
            if (present(clog_loc)) clog_loc = uniform_clog
            if (present(bratio_loc)) bratio_loc = uniform_bratio
            velrat_loc = uniform_velrat
            enrat_loc = uniform_enrat
            return
        end if
        if (.not. profile_ready) then
            ! Without a plasma the operator is vacuum.
            efcolf_loc = 0.0_wp
            velrat_loc = 0.0_wp
            enrat_loc = 0.0_wp
            if (present(clog_loc)) clog_loc = 0.0_wp
            if (present(bratio_loc)) bratio_loc = 0.0_wp
            return
        end if
        ! Direct evaluation: a linear table in s misrepresents steep edge
        ! profiles by up to 89 % in pitch frequency with 100 intervals.
        s_clamped = max(0.0d0, min(collision_s_max, s))
        call get_plasma_params(s_clamped, Te, Ti1, Ti2, ni1, ni2)
        ! Preserve exact vacuum; retain the floor for positive densities.
        if (ni1 == 0.0_wp .and. ni2 == 0.0_wp) then
            densi1_loc = 0.0_wp
            densi2_loc = 0.0_wp
        else
            densi1_loc = max(ni1*1.0d-6, 1.0d0)
            densi2_loc = max(ni2*1.0d-6, 1.0d0)
        end if
        call compute_collision_coeffs(profile_am1, profile_am2, profile_Z1, &
                                      profile_Z2, densi1_loc, densi2_loc, &
                                      max(Ti1, 1.0d0), max(Ti2, 1.0d0), &
                                      max(Te, 1.0d0), profile_ealpha, v0_loc, &
                                      efcolf_loc, velrat_loc, enrat_loc, &
                                      profile_test_mass, profile_test_charge, &
                                      clog_loc, bratio_loc)
    end subroutine get_local_coeffs

    !> Collisions of the state z over the path length dtauc with the generated
    !> kernel and a random stream of its own. iswmode: 1 all terms, 2 without
    !> pitch scattering, 3 drag only, 4 pitch scattering only.
    subroutine stost(z, dtauc, iswmode, ierr, max_substep_fraction, s_profile)
        use finite_check, only: is_finite

        integer, intent(in) :: iswmode
        real(wp), intent(in) :: dtauc
        real(wp), intent(inout) :: z(5)
        integer, intent(out) :: ierr
        real(wp), intent(in), optional :: max_substep_fraction
        !> Normalised toroidal flux of the profiles at z. Defaults to z(1),
        !> which is s only for integ_coords TEST, CANFLUX, VMEC and BOOZER;
        !> tracers pass profile_radius%profile_s(z(1:3)).
        real(wp), intent(in), optional :: s_profile
        type(collisions_t) :: table
        real(c_float), target :: rows(COLLISION_COLUMNS, 2)
        real(wp) :: s

        ierr = 1
        table = NO_COLLISIONS
        if (present(max_substep_fraction)) table%substep_fraction = max_substep_fraction
        s = z(1)
        if (present(s_profile)) s = s_profile
        if (.not. all(is_finite(z)) .or. .not. is_finite(dtauc) .or. &
            .not. is_finite(table%substep_fraction) .or. .not. is_finite(s)) return
        if (z(4) <= 0.0_wp .or. abs(z(5)) > 1.0_wp .or. dtauc < 0.0_wp .or. &
            table%substep_fraction <= 0.0_wp .or. &
            table%substep_fraction > 0.25_wp .or. &
            iswmode < 1 .or. iswmode > 4) return
        ierr = 0
        if (dtauc == 0.0_wp) return
        rows(:, 1) = collision_row(s)
        ! A vacuum neither advances the state nor consumes random numbers.
        if (all(rows(1:11:5, 1) == 0.0_c_float)) return
        rows(:, 2) = rows(:, 1)
        table%rows = c_loc(rows)
        table%num_points = 2
        table%mode = iswmode
        call collide_state(table, 0.0_wp, dtauc, random_id(), 0_c_int64_t, z, ierr)
    end subroutine stost

    !> The collisions number `index` of the marker `id` over the path length tau at the
    !> radius x of the table. z is unchanged if ierr is not 0.
    subroutine collide_state(table, x, tau, id, index, z, ierr)
        use finite_check, only: is_finite
        type(collisions_t), intent(in) :: table
        real(wp), intent(in) :: x, tau
        integer(c_int64_t), intent(in) :: id, index
        real(wp), intent(inout) :: z(5)
        integer, intent(out) :: ierr
        real(wp) :: p, par

        p = z(4)
        par = z(4)*z(5)
        call collide_marker(table, x, tau, id, index, p, par, ierr)
       if (ierr == 0 .and. .not. (is_finite(p) .and. is_finite(par) .and. p > 0.0_wp)) &
            ierr = 2
        if (ierr /= 0) return
        z(4) = p
        z(5) = max(-1.0_wp, min(1.0_wp, par/p))
    end subroutine collide_state

    function random_id() result(id)
        integer(c_int64_t) :: id
        real(wp) :: u

        call random_number(u)
        id = int(u*2.0_wp**53, c_int64_t)
    end function random_id

    !> The background at s as the collision kernel reads it.
    function collision_row(s) result(row)
        real(wp), intent(in) :: s
        real(c_float) :: row(COLLISION_COLUMNS)
        real(wp), dimension(nsorts) :: strength, velocity, energy, clog, ratio
        integer :: i

        call get_local_coeffs(s, strength, velocity, energy, clog, ratio)
        row = 0.0_c_float
        do i = 1, nsorts
            row(5*i - 4:5*i - 2) = real([strength(i), velocity(i), energy(i)], c_float)
            if (clog(i) > 0.0_wp .and. ratio(i) > 0.0_wp) &
                row(5*i - 1:5*i) = real([log(ratio(i)), 1.0_wp/clog(i)], c_float)
        end do
        ! A species without a thermal speed leaves that of the marker as the scale.
        where (velocity <= 0.0_wp) velocity = sqrt(energy)
        if (any(strength > 0.0_wp .and. velocity > 0.0_wp)) row(COLLISION_COLUMNS) = &
            real(1.0_wp/maxval(velocity, mask=strength > 0.0_wp), c_float)
    end function collision_row

    !> Tabulate the background over 0 <= x <= 1, where s_of_x(x) is the normalised
    !> toroidal flux of the profiles. rows must outlive the table. The linear
    !> interpolation between 4097 points follows profiles that drop to zero at the edge.
    subroutine tabulate_collisions(s_of_x, rows, table)
        interface
            function s_of_x(x) result(s)
                import :: wp
                real(wp), intent(in) :: x
                real(wp) :: s
            end function s_of_x
        end interface
        real(c_float), allocatable, target, intent(out) :: rows(:, :)
        type(collisions_t), intent(inout) :: table
        integer, parameter :: INTERVALS = 4096
        integer :: i

        allocate (rows(COLLISION_COLUMNS, 0:INTERVALS))
        do i = 0, INTERVALS
            rows(:, i) = collision_row(s_of_x(real(i, wp)/INTERVALS))
        end do
        table%rows = c_loc(rows)
        table%num_points = INTERVALS + 1
        table%x_min = 0.0_wp
        table%inv_h_step = real(INTERVALS, wp)
    end subroutine tabulate_collisions

    !> One Euler-Maruyama step of the full operator in (p, lambda), term for
    !> term the step of ASCOT5 (itpplasma/ascot5 mccc_gc_euler.c), so that
    !> both codes apply the same kick for the same noise w:
    !>   p' = p + fpeff*h + sqrt(2*dpp*h)*w(1),
    !>   lambda' = lambda - 2*dhh*h*lambda + sqrt(2*dhh*h*(1 - lambda**2))*w(2),
    !> with p' reflected below ASCOT5's cutoff 0.1*sqrt(T_e/m) and lambda'
    !> reflected at +-1. iswmode as in stost.
    subroutine stost_euler(z, dtauc, iswmode, w, ierr, s_profile)
        use finite_check, only: is_finite

        real(wp), intent(inout) :: z(5)
        real(wp), intent(in) :: dtauc, w(2)
        integer, intent(in) :: iswmode
        integer, intent(out) :: ierr
        real(wp), intent(in), optional :: s_profile

        real(wp) :: p, lam, dpp, dhh, fpeff, cutoff
        real(wp) :: efcolf_loc(nsorts), velrat_loc(nsorts), enrat_loc(nsorts)
        real(wp) :: clog_loc(nsorts), bratio_loc(nsorts)

        ierr = 0
        if (.not. all(is_finite(z)) .or. .not. is_finite(dtauc) .or. &
            .not. all(is_finite(w)) .or. z(4) <= 0.0_wp .or. &
            abs(z(5)) > 1.0_wp .or. dtauc < 0.0_wp .or. &
            iswmode < 1 .or. iswmode > 4) then
            ierr = 1
            return
        end if
        if (present(s_profile)) then
            call get_local_coeffs(s_profile, efcolf_loc, velrat_loc, enrat_loc, &
                                  clog_loc, bratio_loc)
        else
            call get_local_coeffs(z(1), efcolf_loc, velrat_loc, enrat_loc, &
                                  clog_loc, bratio_loc)
        end if
        if (all(efcolf_loc == 0.0_wp)) return
        p = z(4)
        lam = z(5)
        call coleff_local(p, efcolf_loc, velrat_loc, enrat_loc, dpp, dhh, fpeff, &
                          clog_loc, bratio_loc)
        if (iswmode /= 4) then
            z(4) = p + fpeff*dtauc
            if (iswmode < 3) z(4) = z(4) + sqrt(2.0_wp*dpp*dtauc)*w(1)
            ! enrat(3) = E0/T_e and p = v/v0 with v0**2 = 2*E0/m.
            cutoff = 0.1_wp/sqrt(2.0_wp*enrat_loc(3))
            if (z(4) < cutoff) z(4) = 2.0_wp*cutoff - z(4)
        end if
        if (iswmode == 1 .or. iswmode == 4) then
            z(5) = lam - 2.0_wp*dhh*dtauc*lam &
                   + sqrt(2.0_wp*dhh*dtauc*(1.0_wp - lam**2))*w(2)
            if (abs(z(5)) > 1.0_wp) z(5) = sign(2.0_wp - abs(z(5)), z(5))
        end if
        if (.not. all(is_finite(z)) .or. z(4) <= 0.0_wp) ierr = 1
    end subroutine stost_euler

    !> Standard normal number (seed, marker, step, component) shared with
    !> ASCOT5; src/collision_noise.c.
    function collision_noise_normal(seed, marker, step, component) result(x)
        use, intrinsic :: iso_c_binding, only: c_double, c_int64_t
        integer(8), intent(in) :: seed, marker, step, component
        real(wp) :: x
        interface
            function simple_collision_noise_normal(seed, id, step, component) &
                bind(C, name='simple_collision_noise_normal') result(r)
                import :: c_double, c_int64_t
                integer(c_int64_t), value :: seed, id, step, component
                real(c_double) :: r
            end function simple_collision_noise_normal
        end interface
        x = real(simple_collision_noise_normal(int(seed, c_int64_t), &
                                         int(marker, c_int64_t), int(step, c_int64_t), &
                                               int(component, c_int64_t)), wp)
    end function collision_noise_normal

end module collis_alp
