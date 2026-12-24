program test_profiles
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use simple_profiles
    use collis_alp
    use params, only: facE_al, particle_energy_eV, resolve_particle_energy, &
                      deterministic, ran_seed, reset_seed_if_deterministic
    implicit none

    logical :: all_passed
    integer :: n_failed

    all_passed = .true.
    n_failed = 0

    call test_file_exterior_profiles()
    call test_tabulated_profiles()
    call test_power_series_evaluation(all_passed, n_failed)
    call test_edge_values_beyond_lcfs(all_passed, n_failed)
    call test_two_power_evaluation(all_passed, n_failed)
    call test_zero_density_operator(all_passed, n_failed)
    call test_flat_profile_coefficients(all_passed, n_failed)
    call test_peaked_profile_collision_rates(all_passed, n_failed)
    call test_steep_edge_coefficients(all_passed, n_failed)
    call test_flat_intermediate_values(all_passed, n_failed)
    call test_slowing_down_distribution(all_passed, n_failed)
    call test_loss_fraction_flat_vs_scalar(all_passed, n_failed)
    call test_maxwellian_fixed_point(all_passed, n_failed)
    call test_explicit_particle_energy(all_passed, n_failed)
    call test_lorentz_legendre_relaxation(all_passed, n_failed)
    call test_lorentz_large_steps(all_passed, n_failed)
    call test_deterministic_particle_streams(all_passed, n_failed)
#ifdef USE_FORTPLOT
    call plot_collision_frequency_comparison()
#endif

    if (all_passed) then
        print *, 'All profile tests passed'
    else
        print *, 'FAILED: ', n_failed, ' profile tests failed'
        error stop 1
    end if

contains

    subroutine test_deterministic_particle_streams(passed, nfail)
        logical, intent(inout) :: passed
        integer, intent(inout) :: nfail
        real(dp) :: first(16), replay(16), other(16)
        integer :: seedsize
        integer, allocatable :: legacy_seed(:)

        print *, 'Testing deterministic per-particle random streams...'
        deterministic = .true.
        ran_seed = 314159
        call reset_seed_if_deterministic
        call random_seed(size=seedsize)
        allocate (legacy_seed(seedsize))
        call random_seed(get=legacy_seed)
#ifdef __GFORTRAN__
        ! Recorded runs rest on it. Other compilers get different seed words.
        if (any(legacy_seed /= ran_seed)) then
            print *, '  FAIL: untagged legacy seed state changed'
            passed = .false.
            nfail = nfail + 1
        end if
#endif
        call reset_seed_if_deterministic(17)
        call random_number(first)
        call reset_seed_if_deterministic(17)
        call random_number(replay)
        call reset_seed_if_deterministic(18)
        call random_number(other)
        if (any(first /= replay) .or. all(first == other)) then
            print *, '  FAIL: particle streams do not replay/separate'
            passed = .false.
            nfail = nfail + 1
        else
            print *, '  PASS: same particle replays; different particles separate'
        end if
        deterministic = .false.
    end subroutine test_deterministic_particle_streams

    subroutine test_explicit_particle_energy(passed, nfail)
        logical, intent(inout) :: passed
        integer, intent(inout) :: nfail

        real(dp) :: energy
        integer :: status

        print *, 'Testing explicit particle energy and legacy fallback...'
        facE_al = 1000.0_dp
        particle_energy_eV = -1.0_dp
        call resolve_particle_energy(energy, status)
        if (status /= 0 .or. abs(energy - 3500.0_dp) > 1.0e-12_dp) then
            print *, '  FAIL: facE_al fallback', energy, status
            passed = .false.
            nfail = nfail + 1
        end if

        facE_al = 1.0_dp
        particle_energy_eV = 3000.0_dp
        call resolve_particle_energy(energy, status)
        if (status /= 0 .or. abs(energy - 3000.0_dp) > 1.0e-12_dp) then
            print *, '  FAIL: explicit energy', energy, status
            passed = .false.
            nfail = nfail + 1
        end if

        facE_al = 1000.0_dp
        particle_energy_eV = 3000.0_dp
        call resolve_particle_energy(energy, status)
        if (status == 0) then
            print *, '  FAIL: inconsistent explicit and legacy energies accepted'
            passed = .false.
            nfail = nfail + 1
        else
            print *, '  PASS: explicit energy, fallback, and consistency check'
        end if

        facE_al = 1.0_dp
        particle_energy_eV = -1.0_dp
    end subroutine test_explicit_particle_energy

    subroutine test_lorentz_legendre_relaxation(passed, nfail)
        logical, intent(inout) :: passed
        integer, intent(inout) :: nfail

        integer, parameter :: nparticle = 40000, nstep = 200
        real(dp), parameter :: vref = 10.0_dp, radius = 5.0_dp
        real(dp), parameter :: iota = 0.2_dp, nustar = 1.0_dp
        real(dp), parameter :: dt = 0.005_dp, lambda0 = 0.5_dp
        real(dp), parameter :: moment_tolerance = 1.2e-2_dp
        real(dp) :: z(5), p1_mean, p2_mean, p1_exact, p2_exact, nu
        integer :: i, k, ierr, seed_size
        integer, allocatable :: seed(:)

        print *, 'Testing Lorentz Legendre relaxation...'
        call random_seed(size=seed_size)
        allocate (seed(seed_size))
        seed = 271828
        call random_seed(put=seed)
        deallocate (seed)

        call configure_lorentz_nustar(nustar, radius, iota, vref)
        p1_mean = 0.0_dp
        p2_mean = 0.0_dp
        do i = 1, nparticle
            z = [0.5_dp, 0.0_dp, 0.0_dp, 1.0_dp, lambda0]
            do k = 1, nstep
                call stost_lorentz(z, vref*dt, ierr)
                if (ierr /= 0) exit
            end do
            if (ierr /= 0) then
                print *, '  FAIL: Lorentz step left pitch domain', ierr, z(5)
                passed = .false.
                nfail = nfail + 1
                return
            end if
            if (abs(z(4) - 1.0_dp) > 0.0_dp) then
                print *, '  FAIL: monoenergetic collision changed momentum', z(4)
                passed = .false.
                nfail = nfail + 1
                return
            end if
            p1_mean = p1_mean + z(5)
            p2_mean = p2_mean + 0.5_dp*(3.0_dp*z(5)**2 - 1.0_dp)
        end do
        p1_mean = p1_mean/real(nparticle, dp)
        p2_mean = p2_mean/real(nparticle, dp)

        nu = nustar*abs(iota)*vref/radius
        p1_exact = lambda0*exp(-nu*real(nstep, dp)*dt)
        p2_exact = 0.5_dp*(3.0_dp*lambda0**2 - 1.0_dp) &
                   *exp(-3.0_dp*nu*real(nstep, dp)*dt)
        if (abs(p1_mean - p1_exact) > moment_tolerance .or. &
            abs(p2_mean - p2_exact) > moment_tolerance) then
            print *, '  FAIL: moments numerical/exact', p1_mean, p1_exact, &
                p2_mean, p2_exact
            passed = .false.
            nfail = nfail + 1
        else
            print *, '  PASS: P1/P2 analytic decay and fixed momentum', &
                p1_mean, p2_mean
        end if
    end subroutine test_lorentz_legendre_relaxation

    !> A call spanning many collision times starts at the pole lambda = 1,
    !> where the noise vanishes and one Euler drift kick of -nu*dt*lambda
    !> leaves [-1, 1]. Pitch must stay there and P1, P2 must still decay as
    !> exp(-nu t) and exp(-3 nu t), also on the uniform-equilibrium path.
    subroutine test_lorentz_large_steps(passed, nfail)
        logical, intent(inout) :: passed
        integer, intent(inout) :: nfail

        integer, parameter :: nparticle = 40000, ncase = 3
        real(dp), parameter :: vref = 10.0_dp, radius = 5.0_dp
        real(dp), parameter :: iota = 0.2_dp, nustar = 1.0_dp
        real(dp), parameter :: moment_tolerance = 1.2e-2_dp
        ! nu*dt per call and number of calls: 4 substepped calls up to
        ! nu*t = 1, one substepped call with nu*dt = 10, one call past
        ! the equilibrium threshold.
        real(dp), parameter :: nudt(ncase) = [0.25_dp, 10.0_dp, 100.0_dp]
        integer, parameter :: ncall(ncase) = [4, 1, 1]
        real(dp) :: z(5), p1_mean, p2_mean, p1_exact, p2_exact, nu, nut
        integer :: icase, i, k, ierr, seed_size
        integer, allocatable :: seed(:)

        print *, 'Testing Lorentz steps of many collision times...'
        call random_seed(size=seed_size)
        allocate (seed(seed_size))
        seed = 314159
        call random_seed(put=seed)
        deallocate (seed)

        call configure_lorentz_nustar(nustar, radius, iota, vref)
        nu = nustar*abs(iota)*vref/radius
        do icase = 1, ncase
            p1_mean = 0.0_dp
            p2_mean = 0.0_dp
            do i = 1, nparticle
                z = [0.5_dp, 0.0_dp, 0.0_dp, 1.0_dp, 1.0_dp]
                do k = 1, ncall(icase)
                    call stost_lorentz(z, vref*nudt(icase)/nu, ierr)
                    if (ierr /= 0 .or. abs(z(5)) > 1.0_dp) then
                        print *, '  FAIL: Lorentz step left pitch domain', &
                            nudt(icase), ierr, z(5)
                        passed = .false.
                        nfail = nfail + 1
                        return
                    end if
                end do
                p1_mean = p1_mean + z(5)
                p2_mean = p2_mean + 0.5_dp*(3.0_dp*z(5)**2 - 1.0_dp)
            end do
            p1_mean = p1_mean/real(nparticle, dp)
            p2_mean = p2_mean/real(nparticle, dp)
            nut = nudt(icase)*real(ncall(icase), dp)
            p1_exact = exp(-nut)
            p2_exact = exp(-3.0_dp*nut)
            if (abs(p1_mean - p1_exact) > moment_tolerance .or. &
                abs(p2_mean - p2_exact) > moment_tolerance) then
                print *, '  FAIL: moments numerical/exact at nu*t =', nut, &
                    p1_mean, p1_exact, p2_mean, p2_exact
                passed = .false.
                nfail = nfail + 1
                return
            end if
            print *, '  PASS: nu*t, P1, P2 =', nut, p1_mean, p2_mean
        end do
    end subroutine test_lorentz_large_steps

    subroutine test_file_exterior_profiles()
        real(dp) :: te, ti1, ti2, ni1, ni2, ef(3), vr(3), er(3)
        real(dp) :: edge(3)
        integer :: unit

        call reset_profiles()
        open (newunit=unit, file='test-plasma.dat', status='replace')
        write (unit, *) 3
        write (unit, *) 0, 1000, 1000, 1000, 1e19_dp, 1e18_dp
        write (unit, *) 1, 1000, 1000, 1000, 1e19_dp, 1e18_dp
        write (unit, *) 2, 1000, 1000, 1000, 0, 0
        close (unit)
        open (newunit=unit, file='test-profiles.in', status='replace')
        write (unit, '(a)') "&profiles profile_file='test-plasma.dat' /"
        close (unit)
        call read_profiles('test-profiles.in')
        call get_plasma_params(1.5_dp, te, ti1, ti2, ni1, ni2)
        if (abs(ni1/1e19_dp - 0.5_dp) > 1e-14_dp) &
            error stop 'Exterior file density was clamped to LCFS'
        if (abs(ni2/1e18_dp - 0.5_dp) > 1e-14_dp) &
            error stop 'Exterior impurity density was clamped to LCFS'
        call init_collision_profiles(1.0_dp, 12.0_dp, 1.0_dp, 6.0_dp, &
                                     55000.0_dp, 1.0_dp)
        call get_local_coeffs(1.0_dp, edge, vr, er)
        call get_local_coeffs(1.5_dp, ef, vr, er)
        if (any(ef >= edge) .or. any(ef <= 0)) &
            error stop 'Exterior collision coefficients ignore profile table'
        call get_local_coeffs(2.5_dp, ef, vr, er)
        if (any(ef /= 0)) error stop 'Exterior vacuum was not retained'
        call reset_profiles()
        call init_collision_profiles(1.0_dp, 12.0_dp, 1.0_dp, 6.0_dp, &
                                     55000.0_dp, 1.0_dp)
        if (collision_s_max /= 1) error stop 'Profile reset retained exterior grid'
        open (newunit=unit, file='test-plasma.dat', status='old')
        close (unit, status='delete')
        open (newunit=unit, file='test-profiles.in', status='old')
        close (unit, status='delete')
    end subroutine test_file_exterior_profiles

    subroutine test_tabulated_profiles()
        real(dp) :: table(6, 3), te, ti1, ti2, ni1, ni2
        real(dp), allocatable :: snapshot(:, :)
        character(:), allocatable :: configuration
        integer :: status

        call reset_profiles()
        table(1, :) = [0.0_dp, 0.25_dp, 1.0_dp]
        table(2, :) = [1000.0_dp, 2000.0_dp, 5000.0_dp]
        table(3, :) = 3000.0_dp
        table(4, :) = 4000.0_dp
        table(5, :) = [1e19_dp, 2e19_dp, 5e19_dp]
        table(6, :) = 2e19_dp
        call set_profile_table(3, table, status)
        if (status /= 0) error stop 'Valid tabulated profiles rejected'
        call export_profile_configuration(configuration, snapshot)
        if (any(shape(snapshot) /= shape(table))) error stop 'Profile snapshot shape'
        if (any(snapshot /= table)) error stop 'Profile snapshot changed values'
        if (index(configuration, 'TE_SCALE') == 0) &
            error stop 'Profile snapshot omitted analytic configuration'
        call get_plasma_params(0.5_dp, te, ti1, ti2, ni1, ni2)
        if (abs(te - 3000.0_dp) > 1e-9_dp) error stop 'Profile interpolation'
        if (abs(ni1/1e19_dp - 3.0_dp) > 1e-12_dp) error stop 'Density units'
        table(1, 2) = 0.0_dp
        call set_profile_table(3, table, status)
        if (status == 0) error stop 'Duplicate radial abscissa accepted'
        call reset_profiles()
        call get_plasma_params(0.0_dp, te, ti1, ti2, ni1, ni2)
        if (abs(te - 1e4_dp) > 1e-9_dp) error stop 'Profile reset retained IDS table'
        call export_profile_configuration(configuration, snapshot)
        if (size(snapshot, 2) /= 0) error stop 'Profile snapshot retained reset table'
    end subroutine test_tabulated_profiles

    ! Flat profiles reproduce the scalar collision operator up to floating-point
    ! round-off, not bit-for-bit: the grid is built by an independent per-node
    ! evaluation and read back through linear interpolation. Compare on a
    ! relative scale tied to round-off.
    pure logical function rel_close(a, b)
        real(dp), intent(in) :: a, b
        real(dp), parameter :: rtol = 1.0d-12
        rel_close = abs(a - b) <= rtol*max(abs(a), abs(b), tiny(1.0_dp))
    end function rel_close

    subroutine test_edge_values_beyond_lcfs(passed, nfail)
        ! Beyond s = 1 every caller (collisions, thermal stop) must see the
        ! edge values. The W10 ion temperature fit of 20180822.12 turns
        ! negative just outside the LCFS and grows to MeV by s = 2.
        logical, intent(inout) :: passed
        integer, intent(inout) :: nfail
        real(dp), parameter :: ti_coef(10) = [1.0_dp, -4.2665891630390531_dp, &
                 33.308477812418346_dp, -165.39598779023646_dp, 432.09552058231782_dp, &
                 -546.71747663361998_dp, 177.40660993985139_dp, 292.51203798640370_dp, &
                                          -300.00224127494835_dp, 80.072313387229258_dp]
        real(dp), parameter :: radii(3) = [1.05_dp, 1.5_dp, 2.5_dp]
        real(dp) :: edge(5), outside(5), s_out
        integer :: i

        print *, 'Testing profile values beyond the LCFS...'
        active_profile = POWER_SERIES
        Te_scale = 1579.1743069883589_dp; Ti1_scale = Te_scale; Ti2_scale = Te_scale
        Te_coef = ti_coef; Ti1_coef = ti_coef; Ti2_coef = ti_coef
        ni1_scale = 3.9e19_dp; ni2_scale = 1.0e18_dp
        ni1_coef = 0.0_dp; ni2_coef = 0.0_dp; ni1_coef(1) = 1.0_dp; ni2_coef(1) = 1.0_dp
        call get_plasma_params(1.0_dp, edge(1), edge(2), edge(3), edge(4), edge(5))
        do i = 1, 3
            s_out = radii(i)
            call get_plasma_params(s_out, outside(1), outside(2), outside(3), &
                                   outside(4), outside(5))
            if (any(outside /= edge)) then
                print *, '  FAIL: power series at s =', s_out, 'gives', outside(2), &
                    'eV, edge', edge(2)
                passed = .false.
                nfail = nfail + 1
                return
            end if
        end do
        if (abs(edge(2) - 20.0_dp) > 0.1_dp) then
            print *, '  FAIL: edge ion temperature', edge(2)
            passed = .false.
            nfail = nfail + 1
            return
        end if
        print *, '  PASS: edge values hold beyond the LCFS'
    end subroutine test_edge_values_beyond_lcfs

    subroutine test_power_series_evaluation(passed, nfail)
        logical, intent(inout) :: passed
        integer, intent(inout) :: nfail

        real(dp) :: coef(MAX_POWER_SERIES), result, expected
        real(dp), parameter :: tol = 1.0d-12

        print *, 'Testing power series evaluation...'

        coef = 0.0d0
        coef(1) = 1.0d0
        coef(2) = -1.0d0
        result = eval_power_series(0.5d0, 1.0d0, coef)
        expected = 0.5d0
        if (abs(result - expected) > tol) then
            print *, '  FAIL: 1-s at s=0.5 expected', expected, 'got', result
            passed = .false.
            nfail = nfail + 1
        else
            print *, '  PASS: 1-s at s=0.5'
        end if

        coef = 0.0d0
        coef(1) = 1.0d0
        coef(2) = -2.0d0
        coef(3) = 1.0d0
        result = eval_power_series(0.5d0, 1.0d0, coef)
        expected = 0.25d0
        if (abs(result - expected) > tol) then
            print *, '  FAIL: (1-s)^2 at s=0.5 expected', expected, 'got', result
            passed = .false.
            nfail = nfail + 1
        else
            print *, '  PASS: (1-s)^2 at s=0.5'
        end if

        result = eval_power_series(0.0d0, 100.0d0, coef)
        expected = 100.0d0
        if (abs(result - expected) > tol) then
            print *, '  FAIL: scale at s=0 expected', expected, 'got', result
            passed = .false.
            nfail = nfail + 1
        else
            print *, '  PASS: scale at s=0'
        end if
    end subroutine test_power_series_evaluation

    subroutine test_two_power_evaluation(passed, nfail)
        logical, intent(inout) :: passed
        integer, intent(inout) :: nfail

        real(dp) :: result, expected
        real(dp), parameter :: tol = 1.0d-12

        print *, 'Testing two-power evaluation...'

        result = eval_two_power(0.5d0, 1.0d0, 1.0d0, 2.0d0)
        expected = 0.25d0
        if (abs(result - expected) > tol) then
            print *, '  FAIL: (1-s)^2 at s=0.5 expected', expected, 'got', result
            passed = .false.
            nfail = nfail + 1
        else
            print *, '  PASS: (1-s)^2 at s=0.5'
        end if

        result = eval_two_power(0.5d0, 1.0d0, 1.0d0, 3.5d0)
        expected = 0.5d0**3.5d0
        if (abs(result - expected) > tol) then
            print *, '  FAIL: (1-s)^3.5 at s=0.5 expected', expected, 'got', result
            passed = .false.
            nfail = nfail + 1
        else
            print *, '  PASS: (1-s)^3.5 at s=0.5'
        end if

        result = eval_two_power(0.0d0, 10010.0d0, 1.0d0, 2.0d0)
        expected = 10010.0d0
        if (abs(result - expected) > tol) then
            print *, '  FAIL: on-axis value expected', expected, 'got', result
            passed = .false.
            nfail = nfail + 1
        else
            print *, '  PASS: on-axis value'
        end if

        result = eval_two_power(1.0d0, 10010.0d0, 1.0d0, 2.0d0)
        expected = 0.0d0
        if (abs(result - expected) > tol) then
            print *, '  FAIL: edge value expected', expected, 'got', result
            passed = .false.
            nfail = nfail + 1
        else
            print *, '  PASS: edge value is zero'
        end if

        result = eval_two_power(1.0d0, 10010.0d0, 1.0d0, 0.0d0)
        expected = 10010.0d0
        if (abs(result - expected) > tol) then
            print *, '  FAIL: flat profile at edge expected', expected, 'got', result
            passed = .false.
            nfail = nfail + 1
        else
            print *, '  PASS: flat profile at edge gives scale'
        end if
    end subroutine test_two_power_evaluation

    subroutine test_zero_density_operator(passed, nfail)
        logical, intent(inout) :: passed
        integer, intent(inout) :: nfail
        real(dp) :: v0, rates(4), ec(nsorts), vr(nsorts), er(nsorts)
        real(dp) :: z(5), initial(5)
        integer :: mode, ierr
        logical :: vacuum_ok

        call loacol_alpha(2.0_dp, 3.0_dp, 1.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, &
                          1000.0_dp, 1000.0_dp, 1000.0_dp, 35000.0_dp, v0, &
                          rates(1), rates(2), rates(3), rates(4))
        vacuum_ok = all(rates == 0.0_dp) .and. all(efcolf == 0.0_dp)
        active_profile = POWER_SERIES
        Te_scale = 1000.0_dp; Ti1_scale = 1000.0_dp; Ti2_scale = 1000.0_dp
        Te_coef = 0.0_dp; Ti1_coef = 0.0_dp; Ti2_coef = 0.0_dp
        Te_coef(1) = 1.0_dp; Ti1_coef(1) = 1.0_dp; Ti2_coef(1) = 1.0_dp
        ni1_scale = 0.0_dp; ni2_scale = 0.0_dp
        call init_collision_profiles(2.0_dp, 3.0_dp, 1.0_dp, 1.0_dp, 35000.0_dp, v0)
        call get_local_coeffs(0.37_dp, ec, vr, er)
        vacuum_ok = vacuum_ok .and. all(ec == 0.0_dp)
        initial = [0.37_dp, 0.2_dp, 0.3_dp, 0.8_dp, -0.4_dp]
        do mode = 1, 4
            z = initial
            call stost(z, 1.0e4_dp, mode, ierr)
            vacuum_ok = vacuum_ok .and. ierr == 0 .and. all(z == initial)
        end do
        if (vacuum_ok) then
          print *, '  PASS: zero-density rates and all collision modes are exact vacuum'
        else
            print *, '  FAIL: zero-density operator changes the particle state'
            passed = .false.
            nfail = nfail + 1
        end if
    end subroutine test_zero_density_operator

    subroutine test_flat_profile_coefficients(passed, nfail)
        logical, intent(inout) :: passed
        integer, intent(inout) :: nfail

        real(dp) :: am1, am2, Z1, Z2, ealpha, v0
        real(dp) :: densi1, densi2, tempi1, tempi2, tempe
        real(dp) :: dchichi, slowrate, dchichi_norm, slowrate_norm
        real(dp) :: efcolf_scalar(nsorts), velrat_scalar(nsorts), enrat_scalar(nsorts)
       real(dp) :: efcolf_profile(nsorts), velrat_profile(nsorts), enrat_profile(nsorts)
        real(dp), parameter :: tol = 1.0d-10
        integer :: i

        print *, 'Testing flat profile vs scalar coefficients...'

        am1 = 2.0d0
        am2 = 3.0d0
        Z1 = 1.0d0
        Z2 = 1.0d0
        densi1 = 0.5d14
        densi2 = 0.5d14
        tempi1 = 1.0d4
        tempi2 = 1.0d4
        tempe = 1.0d4
        ealpha = 3.5d6

        call loacol_alpha(am1, am2, Z1, Z2, densi1, densi2, tempi1, tempi2, tempe, &
                          ealpha, v0, dchichi, slowrate, dchichi_norm, slowrate_norm)
        efcolf_scalar = efcolf
        velrat_scalar = velrat
        enrat_scalar = enrat

        profile_type = "two_power"
        active_profile = TWO_POWER
        Te_scale = tempe
        Te_p1 = 1.0d0
        Te_p2 = 0.0d0
        Ti1_scale = tempi1
        Ti1_p1 = 1.0d0
        Ti1_p2 = 0.0d0
        Ti2_scale = tempi2
        Ti2_p1 = 1.0d0
        Ti2_p2 = 0.0d0
        ni1_scale = densi1*1.0d6
        ni1_p1 = 1.0d0
        ni1_p2 = 0.0d0
        ni2_scale = densi2*1.0d6
        ni2_p1 = 1.0d0
        ni2_p2 = 0.0d0

        call init_collision_profiles(am1, am2, Z1, Z2, ealpha, v0)

        call get_local_coeffs(0.5d0, efcolf_profile, velrat_profile, enrat_profile)

        do i = 1, nsorts
         if (abs(efcolf_profile(i) - efcolf_scalar(i))/abs(efcolf_scalar(i)) > tol) then
                print *, '  FAIL: efcolf mismatch for species', i
                print *, '    scalar:', efcolf_scalar(i), 'profile:', efcolf_profile(i)
                passed = .false.
                nfail = nfail + 1
            end if
         if (abs(velrat_profile(i) - velrat_scalar(i))/abs(velrat_scalar(i)) > tol) then
                print *, '  FAIL: velrat mismatch for species', i
                passed = .false.
                nfail = nfail + 1
            end if
            if (abs(enrat_profile(i) - enrat_scalar(i))/abs(enrat_scalar(i)) > tol) then
                print *, '  FAIL: enrat mismatch for species', i
                passed = .false.
                nfail = nfail + 1
            end if
        end do

        print *, '  PASS: flat profile coefficients match scalar'
    end subroutine test_flat_profile_coefficients

    subroutine test_peaked_profile_collision_rates(passed, nfail)
        logical, intent(inout) :: passed
        integer, intent(inout) :: nfail

        real(dp) :: am1, am2, Z1, Z2, ealpha, v0
        real(dp) :: densi1, densi2, tempi1, tempi2, tempe
        real(dp) :: dchichi, slowrate, dchichi_norm, slowrate_norm
        real(dp) :: efcolf_core(nsorts), efcolf_edge(nsorts)
        real(dp) :: velrat_core(nsorts), velrat_edge(nsorts)
        real(dp) :: enrat_core(nsorts), enrat_edge(nsorts)
        real(dp) :: s_core, s_edge

        print *, 'Testing peaked profile produces different collision rates...'

        am1 = 2.0d0
        am2 = 3.0d0
        Z1 = 1.0d0
        Z2 = 1.0d0
        densi1 = 0.5d14
        densi2 = 0.5d14
        tempi1 = 1.0d4
        tempi2 = 1.0d4
        tempe = 1.0d4
        ealpha = 3.5d6

        call loacol_alpha(am1, am2, Z1, Z2, densi1, densi2, tempi1, tempi2, tempe, &
                          ealpha, v0, dchichi, slowrate, dchichi_norm, slowrate_norm)

        profile_type = "two_power"
        active_profile = TWO_POWER
        Te_scale = 10010.0d0
        Te_p1 = 1.0d0
        Te_p2 = 2.0d0
        Ti1_scale = 10010.0d0
        Ti1_p1 = 1.0d0
        Ti1_p2 = 2.0d0
        Ti2_scale = 0.0d0
        Ti2_p1 = 1.0d0
        Ti2_p2 = 0.0d0
        ni1_scale = 1.822d21
        ni1_p1 = 1.0d0
        ni1_p2 = 3.5d0
        ni2_scale = 0.0d0
        ni2_p1 = 1.0d0
        ni2_p2 = 0.0d0

        call init_collision_profiles(am1, am2, Z1, Z2, ealpha, v0)

        s_core = 0.04d0
        s_edge = 0.64d0

        call get_local_coeffs(s_core, efcolf_core, velrat_core, enrat_core)
        call get_local_coeffs(s_edge, efcolf_edge, velrat_edge, enrat_edge)

        if (efcolf_core(1) <= efcolf_edge(1)) then
            print *, '  FAIL: core collision rate should be higher than edge'
            print *, '    core efcolf(1):', efcolf_core(1)
            print *, '    edge efcolf(1):', efcolf_edge(1)
            passed = .false.
            nfail = nfail + 1
        else
            print *, '  PASS: core has higher collision rate than edge'
            print *, '    core/edge ratio:', efcolf_core(1)/efcolf_edge(1)
        end if
    end subroutine test_peaked_profile_collision_rates

    ! Between radial nodes the coefficients must follow the profile itself, not
    ! a linear interpolation of coefficients, which fails on steep edges.
    subroutine test_steep_edge_coefficients(passed, nfail)
        logical, intent(inout) :: passed
        integer, intent(inout) :: nfail

        real(dp) :: ef(nsorts), vr(nsorts), er(nsorts)
        real(dp) :: ef_ref(nsorts), vr_ref(nsorts), er_ref(nsorts)
        real(dp) :: Te, Ti1, Ti2, ni1, ni2, v0, s
        integer :: k

        print *, 'Testing coefficients between nodes on a steep edge profile...'
        profile_type = "two_power"
        active_profile = TWO_POWER
        Te_scale = 1.5d4; Te_p1 = 12.0d0; Te_p2 = 3.0d0
        Ti1_scale = 1.5d4; Ti1_p1 = 12.0d0; Ti1_p2 = 3.0d0
        Ti2_scale = 1.5d4; Ti2_p1 = 12.0d0; Ti2_p2 = 3.0d0
        ni1_scale = 5.0d19; ni1_p1 = 12.0d0; ni1_p2 = 1.0d0
        ni2_scale = 5.0d19; ni2_p1 = 12.0d0; ni2_p2 = 1.0d0
        call init_collision_profiles(2.0_dp, 3.0_dp, 1.0_dp, 1.0_dp, 55000.0_dp, v0)
        do k = 0, 9
            s = 0.9905_dp + 0.001_dp*k
            call get_local_coeffs(s, ef, vr, er)
            call get_plasma_params(s, Te, Ti1, Ti2, ni1, ni2)
            ni1 = max(ni1*1.0d-6, 1.0d0)
            ni2 = max(ni2*1.0d-6, 1.0d0)
            call compute_collision_coeffs(2.0_dp, 3.0_dp, 1.0_dp, 1.0_dp, ni1, ni2, &
                                          max(Ti1, 1.0d0), max(Ti2, 1.0d0), &
                                          max(Te, 1.0d0), 55000.0_dp, v0, &
                                          ef_ref, vr_ref, er_ref, 4.0_dp, 2.0_dp)
            if (maxval(abs(ef/ef_ref - 1)) > 1.0d-13 .or. &
                maxval(abs(vr/vr_ref - 1)) > 1.0d-13 .or. &
                maxval(abs(er/er_ref - 1)) > 1.0d-13) then
                print *, '  FAIL: steep edge coefficients at s =', s
                print *, '    relative error:', maxval(abs(ef/ef_ref - 1))
                passed = .false.
                nfail = nfail + 1
                return
            end if
        end do
        print *, '  PASS: coefficients follow the steep edge profile between nodes'
    end subroutine test_steep_edge_coefficients

    ! Flat radial profiles must reproduce the scalar (constant-coefficient)
    ! collision operator to round-off. This checks every intermediate value the
    ! stochastic step depends on: the interpolated coefficients at off-node s
    ! and the coleff outputs dpp/dhh/fpeff over the whole momentum range.
    subroutine test_flat_intermediate_values(passed, nfail)
        logical, intent(inout) :: passed
        integer, intent(inout) :: nfail

        real(dp) :: am1, am2, Z1, Z2, ealpha, v0
        real(dp) :: densi1, densi2, tempi1, tempi2, tempe
        real(dp) :: dchichi, slowrate, dchichi_norm, slowrate_norm
        real(dp) :: efs(nsorts), vrs(nsorts), ers(nsorts)
        real(dp) :: efl(nsorts), vrl(nsorts), erl(nsorts), cll(nsorts), brl(nsorts)
        real(dp) :: dpp_s, dhh_s, fp_s, dpp_l, dhh_l, fp_l
        real(dp) :: s, p
        integer :: i, j, k
        logical :: coeff_ok, oper_ok

        print *, 'Testing flat profile reproduces scalar at all intermediate values...'

        am1 = 2.0d0; am2 = 3.0d0; Z1 = 1.0d0; Z2 = 1.0d0; ealpha = 3.5d6
        ni1_scale = 0.5d20; ni2_scale = 0.5d20
        Te_scale = 1.2d4; Ti1_scale = 1.0d4; Ti2_scale = 0.8d4
        densi1 = ni1_scale*1.0d-6; densi2 = ni2_scale*1.0d-6
        tempi1 = Ti1_scale; tempi2 = Ti2_scale; tempe = Te_scale

        call loacol_alpha(am1, am2, Z1, Z2, densi1, densi2, tempi1, tempi2, tempe, &
                          ealpha, v0, dchichi, slowrate, dchichi_norm, slowrate_norm)
        efs = efcolf; vrs = velrat; ers = enrat

        call set_flat_two_power()
        call init_collision_profiles(am1, am2, Z1, Z2, ealpha, v0)

        ! Interpolated coefficients must match the scalar values to round-off,
        ! including at s between grid nodes where the interpolation weight is
        ! nontrivial.
        coeff_ok = .true.
        do j = 0, 200
            s = (dble(j) + 0.37d0)/200.5d0
            if (s > 1.0d0) cycle
            call get_local_coeffs(s, efl, vrl, erl)
            do i = 1, nsorts
                if (.not. rel_close(efl(i), efs(i)) .or. &
                    .not. rel_close(vrl(i), vrs(i)) .or. &
                    .not. rel_close(erl(i), ers(i))) coeff_ok = .false.
            end do
        end do
        if (coeff_ok) then
            print *, '  PASS: efcolf/velrat/enrat match scalar at all s'
        else
            print *, '  FAIL: interpolated coefficients differ from scalar'
            passed = .false.; nfail = nfail + 1
        end if

        ! The diffusion/drag outputs must match between the constant operator
        ! (coleff, module coefficients) and the local operator (coleff_local,
        ! interpolated coefficients) over the full momentum range.
        oper_ok = .true.
        s = 0.413d0
        call get_local_coeffs(s, efl, vrl, erl, cll, brl)
        do k = 1, 200
            p = dble(k)/100.0d0
            call coleff(p, dpp_s, dhh_s, fp_s)
            call coleff_local(p, efl, vrl, erl, dpp_l, dhh_l, fp_l, cll, brl)
            if (.not. rel_close(dpp_l, dpp_s) .or. &
                .not. rel_close(dhh_l, dhh_s) .or. &
                .not. rel_close(fp_l, fp_s)) oper_ok = .false.
        end do
        if (oper_ok) then
            print *, '  PASS: dpp/dhh/fpeff match at all p'
        else
            print *, '  FAIL: coleff_local differs from coleff'
            passed = .false.; nfail = nfail + 1
        end if
    end subroutine test_flat_intermediate_values

    ! The deterministic drag operator slows a particle from v0 toward the thermal
    ! bath. Residence time per momentum bin is the steady-state slowing-down
    ! distribution n(p) for a constant source. The classical (Spitzer) result is
    ! n(p) ~ p^2/(p^3 + p_c^3) with p_c the critical velocity. This checks that
    ! shape and that the flat-profile and constant operators give the same
    ! distribution to round-off.
    subroutine test_slowing_down_distribution(passed, nfail)
        logical, intent(inout) :: passed
        integer, intent(inout) :: nfail

        integer, parameter :: nbin = 14
        real(dp), parameter :: plo = 0.30d0, phi = 0.92d0
        real(dp), parameter :: pstop = 0.25d0
        real(dp) :: am1, am2, Z1, Z2, ealpha, v0
        real(dp) :: densi1, densi2, tempi1, tempi2, tempe
        real(dp) :: dchichi, slowrate, dchichi_norm, slowrate_norm
        real(dp) :: hist_scalar(nbin), hist_flat(nbin), hist_ana(nbin)
        real(dp) :: pcen(nbin), dbin
        real(dp) :: dpp, dhh, fpeff, dtauc
        real(dp) :: f_hi, f_lo, p_hi, p_lo, acoef, xc3, xc, model, relmax
        integer :: ib
        logical :: same, shape_ok, form_ok

        print *, 'Testing slowing-down distribution vs analytic...'

        am1 = 2.0d0; am2 = 3.0d0; Z1 = 1.0d0; Z2 = 1.0d0; ealpha = 3.5d6
        ni1_scale = 0.5d20; ni2_scale = 0.5d20
        Te_scale = 1.0d4; Ti1_scale = 1.0d4; Ti2_scale = 1.0d4
        densi1 = ni1_scale*1.0d-6; densi2 = ni2_scale*1.0d-6
        tempi1 = Ti1_scale; tempi2 = Ti2_scale; tempe = Te_scale

        call loacol_alpha(am1, am2, Z1, Z2, densi1, densi2, tempi1, tempi2, tempe, &
                          ealpha, v0, dchichi, slowrate, dchichi_norm, slowrate_norm)
        call set_flat_two_power()

        dbin = (phi - plo)/dble(nbin)
        do ib = 1, nbin
            pcen(ib) = plo + (dble(ib) - 0.5d0)*dbin
        end do

        call coleff(0.5d0, dpp, dhh, fpeff)
        dtauc = 0.004d0*dbin/abs(fpeff)

        ! Variant "old constant mode": grid is the constant scalar coefficients.
        call fill_constant_grid()
        call drag_residence(dtauc, plo, phi, nbin, pstop, hist_scalar)

        ! Variant "new flat-profile mode": grid built from the flat profile.
        call init_collision_profiles(am1, am2, Z1, Z2, ealpha, v0)
        call drag_residence(dtauc, plo, phi, nbin, pstop, hist_flat)

        call normalize(hist_scalar, nbin)
        call normalize(hist_flat, nbin)

        ! Both variants must yield the same slowing-down distribution to round-off.
        same = .true.
        do ib = 1, nbin
            if (.not. rel_close(hist_flat(ib), hist_scalar(ib))) same = .false.
        end do
        if (same) then
            print *, '  PASS: flat-profile and constant distributions match'
        else
            print *, '  FAIL: slowing-down distribution differs between variants'
            passed = .false.; nfail = nfail + 1
        end if

        ! Critical velocity p_c from the analytic drag form |fpeff|=A(p^3+p_c^3)/p^2.
        p_hi = 0.90d0; p_lo = 0.35d0
        call coleff(p_hi, dpp, dhh, f_hi)
        f_hi = abs(f_hi)
        call coleff(p_lo, dpp, dhh, f_lo)
        f_lo = abs(f_lo)
        acoef = (f_hi*p_hi**2 - f_lo*p_lo**2)/(p_hi**3 - p_lo**3)
        xc3 = (f_hi*p_hi**2)/acoef - p_hi**3
        xc = sign(abs(xc3)**(1.0d0/3.0d0), xc3)

        ! Analytic slowing-down distribution n(p) ~ p^2/(p^3 + p_c^3).
        do ib = 1, nbin
            hist_ana(ib) = pcen(ib)**2/(pcen(ib)**3 + xc3)
        end do
        call normalize(hist_ana, nbin)

        shape_ok = .true.; relmax = 0.0d0
        do ib = 1, nbin
            relmax = max(relmax, abs(hist_scalar(ib) - hist_ana(ib))/hist_ana(ib))
        end do
        if (relmax > 0.04d0) shape_ok = .false.
        if (shape_ok) then
            print *, '  PASS: distribution matches p^2/(p^3+pc^3), max reldev', relmax
        else
            print *, '  FAIL: distribution deviates from analytic, max reldev', relmax
            passed = .false.; nfail = nfail + 1
        end if

        ! The drag operator must be of Spitzer slowing-down form with a physical
        ! critical velocity (between thermal and birth speed).
        form_ok = (xc > 0.2d0 .and. xc < 0.5d0)
        relmax = 0.0d0
        do ib = 1, nbin
            call coleff(pcen(ib), dpp, dhh, fpeff)
            model = acoef*(pcen(ib)**3 + xc3)/pcen(ib)**2
            relmax = max(relmax, abs(abs(fpeff) - model)/abs(fpeff))
        end do
        if (relmax > 0.03d0) form_ok = .false.
        if (form_ok) then
            print *, '  PASS: drag is Spitzer form, pc/v0 =', xc, ' max reldev', relmax
        else
            print *, '  FAIL: drag not Spitzer form, pc/v0 =', xc, ' max reldev', relmax
            passed = .false.; nfail = nfail + 1
        end if
    end subroutine test_slowing_down_distribution

    ! End-to-end stochastic check: an ensemble of alphas under the full collision
    ! operator (pitch scattering, energy scattering, drag). With a fixed RNG seed
    ! the flat-profile mode and the constant mode see the same collision
    ! coefficients up to round-off, so they must give the same thermalized
    ! fraction and the same final (momentum, pitch) coordinates to round-off.
    subroutine test_loss_fraction_flat_vs_scalar(passed, nfail)
        logical, intent(inout) :: passed
        integer, intent(inout) :: nfail

        integer, parameter :: npart = 64, nstep = 400
        real(dp), parameter :: p_therm = 0.1d0
        real(dp) :: am1, am2, Z1, Z2, ealpha, v0
        real(dp) :: densi1, densi2, tempi1, tempi2, tempe
        real(dp) :: dchichi, slowrate, dchichi_norm, slowrate_norm
        real(dp) :: dpp, dhh, fpeff, dtauc
        real(dp) :: zend_s(2, npart), zend_f(2, npart)
        integer :: nlost_s, nlost_f, ip
        logical :: coords_ok

        print *, 'Testing thermalized fraction and end coordinates (flat vs scalar)...'

        am1 = 2.0d0; am2 = 3.0d0; Z1 = 1.0d0; Z2 = 1.0d0; ealpha = 3.5d6
        ni1_scale = 0.5d20; ni2_scale = 0.5d20
        Te_scale = 1.0d4; Ti1_scale = 1.0d4; Ti2_scale = 1.0d4
        densi1 = ni1_scale*1.0d-6; densi2 = ni2_scale*1.0d-6
        tempi1 = Ti1_scale; tempi2 = Ti2_scale; tempe = Te_scale

        call loacol_alpha(am1, am2, Z1, Z2, densi1, densi2, tempi1, tempi2, tempe, &
                          ealpha, v0, dchichi, slowrate, dchichi_norm, slowrate_norm)
        call set_flat_two_power()

        call coleff(1.0d0, dpp, dhh, fpeff)
        dtauc = 2.0d-3/abs(fpeff)

        call fill_constant_grid()
        call run_ensemble(npart, nstep, dtauc, p_therm, nlost_s, zend_s)

        call init_collision_profiles(am1, am2, Z1, Z2, ealpha, v0)
        call run_ensemble(npart, nstep, dtauc, p_therm, nlost_f, zend_f)

        coords_ok = .true.
        do ip = 1, npart
            if (.not. rel_close(zend_f(1, ip), zend_s(1, ip)) .or. &
                .not. rel_close(zend_f(2, ip), zend_s(2, ip))) coords_ok = .false.
        end do

        if (nlost_f == nlost_s .and. coords_ok) then
            print *, '  PASS: thermalized', nlost_s, 'of', npart, &
                'and end coordinates match'
        else
            if (nlost_f /= nlost_s) print *, '  FAIL: thermalized count differs', &
                nlost_s, nlost_f
            if (.not. coords_ok) print *, '  FAIL: end coordinates differ'
            passed = .false.; nfail = nfail + 1
        end if
    end subroutine test_loss_fraction_flat_vs_scalar

    ! Acceptance test (issue #363): the background Maxwellian is the fixed point
    ! of the collision operator. An ensemble sampled from the Maxwellian at the
    ! background temperature, evolved under energy scattering and drag, keeps its
    ! mean energy and its shape. enrat = E_alpha/T sets the equilibrium width:
    ! f(p) ~ p^2 exp(-enrat p^2), <p^2> = 3/(2 enrat).
    subroutine test_maxwellian_fixed_point(passed, nfail)
        logical, intent(inout) :: passed
        integer, intent(inout) :: nfail

        integer, parameter :: npart = 8000, nstep = 4000, nbin = 12
        real(dp) :: am1, am2, Z1, Z2, ealpha, v0
        real(dp) :: densi1, densi2, tempi1, tempi2, tempe
        real(dp) :: dchichi, slowrate, dchichi_norm, slowrate_norm
        real(dp) :: enr, sig, dpp, dhh, fpeff, dtauc, twopi
        real(dp) :: p0(npart), z(5)
        real(dp) :: h_init(nbin), h_final(nbin), h_ana(nbin)
        real(dp) :: plo, phi, db, pc, p2_init, p2_final, p2_eq
        real(dp) :: u1, u2, u3, u4, vx, vy, vz, reldev_shape, reldev_ana, ratio
        integer :: ip, it, ib, ierr
        logical :: moment_ok, shape_ok

        print *, 'Testing Maxwellian fixed point of the collision operator...'

        am1 = 2.0d0; am2 = 3.0d0; Z1 = 1.0d0; Z2 = 1.0d0; ealpha = 3.5d6
        tempe = 1.0d4; tempi1 = 1.0d4; tempi2 = 1.0d4
        ni1_scale = 0.5d20; ni2_scale = 0.5d20
        Te_scale = tempe; Ti1_scale = tempi1; Ti2_scale = tempi2
        densi1 = ni1_scale*1.0d-6; densi2 = ni2_scale*1.0d-6

        call loacol_alpha(am1, am2, Z1, Z2, densi1, densi2, tempi1, tempi2, tempe, &
                          ealpha, v0, dchichi, slowrate, dchichi_norm, slowrate_norm)
        call set_flat_two_power()
        call init_collision_profiles(am1, am2, Z1, Z2, ealpha, v0)

        enr = enrat(1)
        sig = 1.0d0/sqrt(2.0d0*enr)
        p2_eq = 1.5d0/enr
        twopi = 8.0d0*atan(1.0d0)
        call coleff(1.0d0/sqrt(enr), dpp, dhh, fpeff)
        dtauc = 0.01d0/enr/max(dpp, abs(fpeff))

        plo = 0.0d0; phi = 4.0d0/sqrt(enr); db = (phi - plo)/dble(nbin)
        h_init = 0.0d0; h_final = 0.0d0

        call seed_rng()
        ! sample Maxwellian momenta p = |v|, each Cartesian component ~ N(0, sig^2)
        p2_init = 0.0d0
        do ip = 1, npart
            call random_number(u1); call random_number(u2)
            call random_number(u3); call random_number(u4)
            vx = sig*sqrt(-2.0d0*log(u1 + 1.0d-30))*cos(twopi*u2)
            vy = sig*sqrt(-2.0d0*log(u1 + 1.0d-30))*sin(twopi*u2)
            vz = sig*sqrt(-2.0d0*log(u3 + 1.0d-30))*cos(twopi*u4)
            p0(ip) = sqrt(vx*vx + vy*vy + vz*vz)
            p2_init = p2_init + p0(ip)**2
            ib = int((p0(ip) - plo)/db) + 1
            if (ib >= 1 .and. ib <= nbin) h_init(ib) = h_init(ib) + 1.0d0
        end do

        ! evolve with energy scattering + drag (iswmode = 2)
        p2_final = 0.0d0
        do ip = 1, npart
            z = 0.0d0; z(1) = 0.5d0; z(4) = p0(ip); z(5) = 0.0d0
            do it = 1, nstep
                call stost(z, dtauc, 2, ierr)
            end do
            p2_final = p2_final + z(4)**2
            ib = int((z(4) - plo)/db) + 1
            if (ib >= 1 .and. ib <= nbin) h_final(ib) = h_final(ib) + 1.0d0
        end do

        do ib = 1, nbin
            pc = plo + (dble(ib) - 0.5d0)*db
            h_ana(ib) = pc*pc*exp(-enr*pc*pc)
        end do
        call normalize(h_init, nbin)
        call normalize(h_final, nbin)
        call normalize(h_ana, nbin)

        ratio = (p2_final/dble(npart))/p2_eq
        moment_ok = (ratio > 0.95d0 .and. ratio < 1.05d0)
        if (moment_ok) then
            print *, '  PASS: mean energy preserved, <p^2> final/eq =', ratio
        else
            print *, '  FAIL: mean energy drifted, <p^2> final/eq =', ratio
            passed = .false.; nfail = nfail + 1
        end if

        reldev_shape = 0.0d0; reldev_ana = 0.0d0
        do ib = 1, nbin
            if (h_init(ib) > 0.05d0) then
                reldev_shape = max(reldev_shape, &
                                   abs(h_final(ib) - h_init(ib))/h_init(ib))
                reldev_ana = max(reldev_ana, abs(h_final(ib) - h_ana(ib))/h_ana(ib))
            end if
        end do
        shape_ok = (reldev_shape < 0.1d0 .and. reldev_ana < 0.1d0)
        if (shape_ok) then
            print *, '  PASS: distribution stays Maxwellian, max reldev', &
                max(reldev_shape, reldev_ana)
        else
            print *, '  FAIL: distribution distorted, reldev init/ana', &
                reldev_shape, reldev_ana
            passed = .false.; nfail = nfail + 1
        end if
    end subroutine test_maxwellian_fixed_point

    subroutine set_flat_two_power()
        profile_type = "two_power"
        active_profile = TWO_POWER
        Te_p1 = 1.0d0; Te_p2 = 0.0d0
        Ti1_p1 = 1.0d0; Ti1_p2 = 0.0d0
        Ti2_p1 = 1.0d0; Ti2_p2 = 0.0d0
        ni1_p1 = 1.0d0; ni1_p2 = 0.0d0
        ni2_p1 = 1.0d0; ni2_p2 = 0.0d0
    end subroutine set_flat_two_power

    subroutine fill_constant_grid()
        call set_uniform_coeffs(efcolf, velrat, enrat, clog_ref, clog_bratio)
    end subroutine fill_constant_grid

    subroutine drag_residence(dtauc, plo, phi, nbin, pstop, hist)
        real(dp), intent(in) :: dtauc, plo, phi, pstop
        integer, intent(in) :: nbin
        real(dp), intent(out) :: hist(nbin)

        real(dp) :: z(5), p, dbin
        integer :: it, ib, ierr
        integer, parameter :: maxstep = 2000000

        dbin = (phi - plo)/dble(nbin)
        hist = 0.0d0
        z = 0.0d0; z(1) = 0.5d0; z(4) = 1.0d0; z(5) = 0.0d0
        do it = 1, maxstep
            call stost(z, dtauc, 3, ierr)
            p = z(4)
            if (p < pstop) exit
            if (p >= plo .and. p < phi) then
                ib = int((p - plo)/dbin) + 1
                if (ib >= 1 .and. ib <= nbin) hist(ib) = hist(ib) + 1.0d0
            end if
        end do
    end subroutine drag_residence

    subroutine run_ensemble(npart, nstep, dtauc, p_therm, nlost, zend)
        integer, intent(in) :: npart, nstep
        real(dp), intent(in) :: dtauc, p_therm
        integer, intent(out) :: nlost
        real(dp), intent(out) :: zend(2, npart)

        real(dp) :: z(5)
        integer :: ip, it, ierr

        call seed_rng()
        nlost = 0
        do ip = 1, npart
            z = 0.0d0; z(1) = 0.5d0
            z(4) = 0.2d0 + 0.8d0*(dble(ip) - 0.5d0)/dble(npart)
            z(5) = -0.99d0 + 1.98d0*(dble(ip) - 0.5d0)/dble(npart)
            do it = 1, nstep
                call stost(z, dtauc, 1, ierr)
                if (z(4) < p_therm) exit
            end do
            zend(1, ip) = z(4); zend(2, ip) = z(5)
            if (z(4) < p_therm) nlost = nlost + 1
        end do
    end subroutine run_ensemble

    subroutine seed_rng()
        integer :: n, i
        integer, allocatable :: seed(:)
        call random_seed(size=n)
        allocate (seed(n))
        do i = 1, n
            seed(i) = 4242 + i*7
        end do
        call random_seed(put=seed)
    end subroutine seed_rng

    subroutine normalize(h, n)
        integer, intent(in) :: n
        real(dp), intent(inout) :: h(n)
        real(dp) :: s
        s = sum(h)
        if (s > 0.0d0) h = h/s
    end subroutine normalize

#ifdef USE_FORTPLOT
    subroutine plot_collision_frequency_comparison()
        use fortplot, only: figure, plot, savefig, xlabel, ylabel, title, legend

        real(dp) :: am1, am2, Z1, Z2, ealpha, v0
        real(dp) :: densi1, densi2, tempi1, tempi2, tempe
        real(dp) :: dchichi, slowrate, dchichi_norm, slowrate_norm
        real(dp) :: efcolf_loc(nsorts), velrat_loc(nsorts), enrat_loc(nsorts)
        real(dp) :: efcolf_onaxis
        integer, parameter :: npts = 101
        real(dp) :: s_arr(npts), efcolf_profile(npts), efcolf_flat(npts)
        real(dp) :: s, ds
        integer :: i

        print *, 'Generating collision frequency comparison plot...'

        am1 = 2.0d0
        am2 = 3.0d0
        Z1 = 1.0d0
        Z2 = 1.0d0
        ealpha = 3.5d6

        profile_type = "two_power"
        active_profile = TWO_POWER
        Te_scale = 10010.0d0
        Te_p1 = 1.0d0
        Te_p2 = 2.0d0
        Ti1_scale = 10010.0d0
        Ti1_p1 = 1.0d0
        Ti1_p2 = 2.0d0
        Ti2_scale = 0.0d0
        Ti2_p1 = 1.0d0
        Ti2_p2 = 0.0d0
        ni1_scale = 1.822d21
        ni1_p1 = 1.0d0
        ni1_p2 = 3.5d0
        ni2_scale = 0.0d0
        ni2_p1 = 1.0d0
        ni2_p2 = 0.0d0

        densi1 = ni1_scale*1.0d-6
        densi2 = ni2_scale*1.0d-6
        tempi1 = Ti1_scale
        tempi2 = Ti2_scale
        tempe = Te_scale

        call loacol_alpha(am1, am2, Z1, Z2, densi1, densi2, tempi1, tempi2, tempe, &
                          ealpha, v0, dchichi, slowrate, dchichi_norm, slowrate_norm)
        efcolf_onaxis = efcolf(1)

        call init_collision_profiles(am1, am2, Z1, Z2, ealpha, v0)

        ds = 1.0d0/dble(npts - 1)
        do i = 1, npts
            s = dble(i - 1)*ds
            s_arr(i) = s
            call get_local_coeffs(s, efcolf_loc, velrat_loc, enrat_loc)
            efcolf_profile(i) = efcolf_loc(1)
            efcolf_flat(i) = efcolf_onaxis
        end do

        call figure()
        call plot(s_arr, efcolf_profile, label="Peaked profile", linestyle="b-")
        call plot(s_arr, efcolf_flat, label="Uniform (on-axis)", linestyle="r--")
        call xlabel("s (normalized toroidal flux)")
        call ylabel("Collision frequency [1/s]")
        call title("Collision Frequency: Profile vs Uniform")
        call legend()
        call savefig("collision_frequency_comparison.png")

        print *, '  Saved plot to collision_frequency_comparison.png'
    end subroutine plot_collision_frequency_comparison
#endif

end program test_profiles
