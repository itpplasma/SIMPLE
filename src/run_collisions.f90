!> Collisions of the traced particles with the plasma.
module run_collisions
    use, intrinsic :: iso_c_binding, only: c_int64_t, c_float
    use neo_random, only: random_number
    use util, only: twopi
    use collis_alp, only: loacol_alpha, init_collision_profiles, &
                          configure_lorentz_nustar, stost_euler, &
                          collision_noise_normal, collide_state, &
                          tabulate_collisions, lorentz_dhh, COLLISIONS_LORENTZ
    use orbit_kernel_types, only: collisions_t, NO_COLLISIONS
    use params, only: swcoll, dtaumin, v0, particle_stream_id, orbit_model, &
                      ORBIT_GC, thermal_stop_factor

    implicit none

    private
    public :: init_collisions, set_collision_interval, collisions_due, &
              vector_collisions, same_radius, collide, collide_full_orbit, &
              thermalized, COLLISIONS_FULL, collision_kind, collisions_of_s, &
              collisions_of_radius, background_of_s, trace_steps

    integer, parameter :: dp = kind(1.0d0)
    ! Collision operator, fixed by init_collisions from collision_model.
    integer, parameter :: COLLISIONS_FULL = 0, COLLISIONS_LORENTZ_NUSTAR = 1
    integer :: collision_kind = COLLISIONS_FULL

    !> stost mode of the full operator: 1 all terms, 2 without pitch
    !> scattering, 4 pitch scattering only (collision_model full_no_pitch,
    !> pitch_only), for isolating one term against another code.
    integer :: full_operator_mode = 1

    !> The background over s for the scalar path and over the radius of the tracer for the
    !> vector paths, and the number of steps of a trace.
    type(collisions_t) :: collisions_of_s = NO_COLLISIONS, &
                          collisions_of_radius = NO_COLLISIONS
    real(c_float), allocatable, target :: background_of_s(:, :), &
                                          background_of_radius(:, :)
    integer(8) :: trace_steps = 0

contains

    subroutine init_collisions
        use profile_radius, only: init_profile_radius, profile_s_of_radius
        use params, only: am1, am2, Z1, Z2, particle_energy_eV_effective, &
                          collision_model, nu_star_standard, lorentz_major_radius_cm, &
                          lorentz_iota, lorentz_nu, dchichi, slowrate, &
                        dchichi_norm, slowrate_norm, v0, m_ion, n_e, collision_scheme, &
                          run_seed
        use simple_profiles, only: get_plasma_params
        use magfie_sub, only: BOOZER
        use velo_mod, only: isw_field_type
        use boozer_coordinates_mod, only: use_B_r

        real(dp) :: v0_coll, ealpha
        real(dp) :: densi1, densi2, tempi1, tempi2, tempe

        ealpha = particle_energy_eV_effective
        collision_kind = COLLISIONS_FULL
        full_operator_mode = 1
        if (trim(collision_model) == 'full_no_pitch') full_operator_mode = 2
        if (trim(collision_model) == 'pitch_only') full_operator_mode = 4
        if (trim(collision_model) == 'drag_only') full_operator_mode = 3
        collisions_of_s%seed = run_seed()
        if (trim(collision_model) == 'lorentz_nustar') then
            collision_kind = COLLISIONS_LORENTZ_NUSTAR
            call configure_lorentz_nustar(nu_star_standard, &
                                          lorentz_major_radius_cm, lorentz_iota, v0)
            lorentz_nu = nu_star_standard*abs(lorentz_iota)*v0 &
                         /lorentz_major_radius_cm
            dchichi = lorentz_nu
            slowrate = 0.0_dp
            dchichi_norm = lorentz_nu/v0
            slowrate_norm = 0.0_dp
            collisions_of_s%mode = COLLISIONS_LORENTZ
            collisions_of_s%lorentz_rate = lorentz_dhh
            call tabulate_collisions(same_radius, background_of_s, collisions_of_s)
            collisions_of_radius = collisions_of_s
            return
        end if
        call get_plasma_params(0.0_dp, tempe, tempi1, tempi2, densi1, densi2)
        tempe = max(tempe, 1.0_dp)
        tempi1 = max(tempi1, 1.0_dp)
        tempi2 = max(tempi2, 1.0_dp)
        densi1 = densi1*1.0d-6
        densi2 = densi2*1.0d-6

        call loacol_alpha(am1, am2, Z1, Z2, densi1, densi2, tempi1, tempi2, tempe, &
                          ealpha, v0_coll, dchichi, slowrate, dchichi_norm, &
                          slowrate_norm, m_ion, real(n_e, dp))

        if (abs(v0_coll - v0) > 1d-6) then
            error stop 'simple_main.init_collisions: v0_coll != v0'
        end if

        call init_collision_profiles(am1, am2, Z1, Z2, ealpha, v0, &
                                     m_ion, real(n_e, dp))
        call init_profile_radius
        collisions_of_s%mode = full_operator_mode
        collisions_of_s%thermal_stop = thermal_stop_factor
        call tabulate_collisions(same_radius, background_of_s, collisions_of_s)
        if (.not. vector_collisions()) return
        collisions_of_radius = collisions_of_s
        if (orbit_model == ORBIT_GC .and. &
            .not. (isw_field_type == BOOZER .and. use_B_r)) then
            call tabulate_collisions(profile_s_of_radius, background_of_radius, &
                                     collisions_of_radius)
        else
            call tabulate_collisions(square, background_of_radius, collisions_of_radius)
        end if
    end subroutine init_collisions

    !> The collisions act after every collision_interval steps, by default 16 times per path
    !> length 2 pi R0 and thus often against the structure of the field.
    subroutine set_collision_interval
        use params, only: collision_interval, collision_scheme, steps_per_turn

        collisions_of_s%interval = collision_interval
        if (collision_interval == 0) &
            collisions_of_s%interval = max(1, steps_per_turn/16)
        if (trim(collision_scheme) == 'euler') then
            collisions_of_s%interval = 1
            print '(a,es24.17,a)', ' collision step h = ', dtaumin/v0, &
                ' s (one euler collision step per microstep)'
        end if
        collisions_of_radius%interval = collisions_of_s%interval
    end subroutine set_collision_interval

    !> True after the step number `steps` of a marker if its collisions follow.
    logical function collisions_due(steps)
        integer(8), intent(in) :: steps

        collisions_due = .false.
        if (.not. swcoll) return
        collisions_due = mod(steps, int(collisions_of_s%interval, 8)) == 0 .or. &
                         steps == trace_steps
    end function collisions_due

    !> True if the vector paths apply the collisions of this run.
    logical function vector_collisions()
        use params, only: collision_scheme
        use profile_radius, only: radius_is_enough

       vector_collisions = trim(collision_scheme) == 'adaptive' .and. radius_is_enough()
    end function vector_collisions

    function same_radius(x) result(s)
        real(dp), intent(in) :: x
        real(dp) :: s
        s = x
    end function same_radius

    !> The chart of the full orbits and GENERAL_BOOZER have the radius sqrt(s).
    function square(x) result(s)
        real(dp), intent(in) :: x
        real(dp) :: s
        s = x**2
    end function square

    !> The collisions of the steps up to the number `steps` since the last ones, on
    !> momentum and pitch. s_profile is profile_s(z(1:3)); the Lorentz model does not use
    !> it.
    subroutine collide(z, s_profile, ierr_coll, ipart, steps)
        use params, only: collision_scheme, collision_noise, collision_noise_seed
        real(dp), intent(inout) :: z(5)
        real(dp), intent(in) :: s_profile
        integer, intent(out) :: ierr_coll
        integer, intent(in) :: ipart
        integer(8), intent(in) :: steps

        real(dp) :: w(2), u(2), dt
        integer(8) :: marker, step

        dt = dtaumin
        step = steps - 1
        if (trim(collision_scheme) == 'euler') then
            select case (trim(collision_noise))
            case ('counter')
                ! Components 3 and 4 are ASCOT5's speed and pitch noise.
                marker = int(particle_stream_id(ipart), 8)
                w(1) = collision_noise_normal(collision_noise_seed, marker, step, 3_8)
                w(2) = collision_noise_normal(collision_noise_seed, marker, step, 4_8)
            case ('zero')
                w = 0.0_dp
            case default
                call random_number(u)
                u(1) = 1.0_dp - u(1)
                w(1) = sqrt(-2.0_dp*log(u(1)))*cos(twopi*u(2))
                w(2) = sqrt(-2.0_dp*log(u(1)))*sin(twopi*u(2))
            end select
            call stost_euler(z, dt, full_operator_mode, w, ierr_coll, &
                             s_profile=s_profile)
        else
            step = step/collisions_of_s%interval
            dt = dtaumin*real(steps - step*collisions_of_s%interval, dp)
            call collide_state(collisions_of_s, s_profile, dt, &
                               int(particle_stream_id(ipart), c_int64_t), step, z, &
                               ierr_coll)
        end if
        if (ierr_coll /= 0) then
            print *, 'Error in stost: ', ierr_coll, 'z = ', z, 'dtaumin = ', dtaumin
        end if
    end subroutine collide

    !> As collide for a full orbit or Pauli particle, whose guiding centre is z.
    subroutine collide_full_orbit(fo, z, steps, ipart, ierr)
        use orbit_fo_boris, only: fo_collide, fo_state_t
        type(fo_state_t), intent(inout) :: fo
        real(dp), intent(inout) :: z(5)
        integer(8), intent(in) :: steps
        integer, intent(in) :: ipart
        integer, intent(out) :: ierr
        integer(8) :: index

        index = (steps - 1)/collisions_of_s%interval
        call fo_collide(fo, collisions_of_s, &
                        dtaumin*real(steps - index*collisions_of_s%interval, dp), &
                        int(particle_stream_id(ipart), c_int64_t), index, ierr)
        z(4) = fo%pabs
    end subroutine collide_full_orbit

    !> True once a collisional marker's kinetic energy is below
    !> thermal_stop_factor times the local main-ion temperature.
    logical function thermalized(z, s_profile)
        use simple_profiles, only: get_plasma_params
        use params, only: particle_energy_eV_effective
        real(dp), intent(in) :: z(5), s_profile
        real(dp) :: te, ti1, ti2, ni1, ni2

        thermalized = .false.
        if (thermal_stop_factor <= 0.0_dp) return
        if (collision_kind == COLLISIONS_LORENTZ_NUSTAR) return
        call get_plasma_params(max(0.0_dp, s_profile), te, ti1, ti2, ni1, ni2)
        thermalized = z(4)**2*particle_energy_eV_effective < thermal_stop_factor*ti1
    end function thermalized

end module run_collisions
