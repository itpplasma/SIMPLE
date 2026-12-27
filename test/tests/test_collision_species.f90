program test_collision_species
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use collis_alp, only: compute_collision_coeffs, loacol_alpha, &
                          init_collision_profiles, efcolf, get_local_coeffs
    use run_collisions, only: init_collisions
    use params, only: m_ion, n_e, v0, particle_energy_eV_effective
    use velo_mod, only: isw_field_type
    use magfie_sub, only: TEST
    use util, only: ion_mass
    implicit none
    real(dp), parameter :: energy = 55000.0_dp, temperature = 1000.0_dp
    real(dp), parameter :: proton_mass = 1.67262192369e-24_dp, ev = 1.602176634e-12_dp
    real(dp) :: alpha(3), coefficients(3), ratios(3), energies(3), speed
    real(dp) :: pitch_rate, drag_rate, pitch_norm, drag_norm
    real(dp) :: local(3), local_ratios(3), local_energies(3), clog_alpha(3), clog(3)
    ! CODATA 2018 masses of p, d, t and the alpha particle in g.
    real(dp), parameter :: nuclei(4) = [1.67262192369e-24_dp, 3.3435837724e-24_dp, &
                                        5.0073567446e-24_dp, 6.6446573357e-24_dp]
    real(dp), parameter :: helion = 5.0064127796e-24_dp
    integer :: mass

    do mass = 1, 4
        if (abs(ion_mass(real(mass, dp), mass/2)*proton_mass/nuclei(mass) - 1) > &
            1e-9_dp) error stop 'Ion mass is not the mass of the nucleus'
    end do
    if (abs(ion_mass(3.0_dp, 2)*proton_mass/helion - 1) > 1e-9_dp) &
        error stop 'Ion mass is not the mass of 3He'
    if (ion_mass(3.9_dp, 2) /= 3.9_dp) error stop 'Fractional mass was changed'

    call compute_collision_coeffs(1.0_dp, 12.0_dp, 1.0_dp, 6.0_dp, &
                          1.0e13_dp, 1.0e12_dp, temperature, temperature, temperature, &
                                  energy, speed, alpha, ratios, energies, &
                                  clog_out=clog_alpha)
    do mass = 1, 4
        call compute_collision_coeffs(1.0_dp, 12.0_dp, 1.0_dp, 6.0_dp, &
                          1.0e13_dp, 1.0e12_dp, temperature, temperature, temperature, &
                energy, speed, coefficients, ratios, energies, real(mass, dp), 1.0_dp, &
                                      clog_out=clog)
        ! Kinetic energy and Maxwellian speeds are independent dimensional oracles.
        if (abs(0.5_dp*mass*proton_mass*speed**2/(energy*ev) - 1) > 1e-13_dp) &
            error stop 'Test-particle kinetic energy is wrong'
        if (maxval(abs(energies - energy/temperature)) > 1e-13_dp) &
            error stop 'Collision Maxwellian energy scale is wrong'
        ! At fixed energy, the electron coefficient per Coulomb logarithm
        ! scales as Z_test^2/sqrt(A).
        if (abs(coefficients(3)/alpha(3)*clog_alpha(3)/clog(3) - &
                0.5_dp/sqrt(real(mass, dp))) > &
            1e-13_dp) error stop 'Electron collision mass/charge scaling is wrong'
        if (abs(ratios(1) - sqrt(energy/(mass*temperature))) > 1e-13_dp) &
            error stop 'Main-ion relative speed is wrong'
        if (any(coefficients <= 0)) error stop 'Missing main-ion or impurity collisions'
        call loacol_alpha(1.0_dp, 12.0_dp, 1.0_dp, 6.0_dp, &
                          1.0e13_dp, 1.0e12_dp, temperature, temperature, temperature, &
                          energy, speed, pitch_rate, drag_rate, pitch_norm, drag_norm, &
                          real(mass, dp), 1.0_dp)
        if (any(efcolf /= coefficients)) error stop 'Scalar initialization lost species'
        call init_collision_profiles(1.0_dp, 12.0_dp, 1.0_dp, 6.0_dp, &
                                     energy, speed, real(mass, dp), 1.0_dp)
        call get_local_coeffs(0.0_dp, local, local_ratios, local_energies)
        if (any(local <= 0)) error stop 'Profile initialization lost collisions'
        ! Exercise the production initializer, including its orbit-speed guard.
        m_ion = real(mass, dp)
        n_e = 1
        particle_energy_eV_effective = energy
        v0 = speed
        isw_field_type = TEST
        call init_collisions
        call get_local_coeffs(0.0_dp, local, local_ratios, local_energies)
        if (any(efcolf /= local)) &
            error stop 'Scalar and profile species disagree'
    end do
    print *, 'PASS: H, D and variable charge Coulomb collision coefficients'
end program test_collision_species
