module diag_orbit
!> Diagnostic routines for plotting single orbit trajectories
!> Provides trajectory plotting functionality for the Nth particle using
!> full SIMPLE initialization and real orbit integration

    use, intrinsic :: iso_fortran_env, only: dp => real64
use params, only: dtaumin, ntestpart, ntimstep, ntau, zstart, &
    special_ants_file, reuse_batch, num_surf, sbeg, integmode, relerr, reset_seed_if_deterministic
    use field_can_mod, only: field_can_t, get_val, eval_field => evaluate, ref_to_integ
    use field_can_base, only: n_field_evaluations, n_field_evaluations_d2
    use orbit_symplectic_base, only: symplectic_integrator_t, SYMPLECTIC_STEP_OK
    use orbit_symplectic, only: orbit_timestep_sympl_midpoint
    use simple, only: init_sympl

    implicit none
    private

    public :: integrate_orbit_with_trajectory_debug

contains

!> Integration wrapper that plots the trajectory of the Nth particle
    subroutine integrate_orbit_with_trajectory_debug(si, f, particle_number)
        type(symplectic_integrator_t), intent(inout) :: si
        type(field_can_t), intent(inout) :: f
        integer, intent(in) :: particle_number

        real(dp), allocatable :: s_traj(:), theta_traj(:), phi_traj(:), time_traj(:)
        real(dp), allocatable :: pphi_traj(:)
        integer, allocatable :: newton_iter_traj(:)
        real(dp) :: z(5)
        integer :: it, ktau, point_idx, status
        integer(8) :: evaluations_start, iterations_start
        real(dp) :: current_time
        integer :: total_points

        ! Validate particle number
        if (particle_number < 1 .or. particle_number > ntestpart) then
            print '(A,I0,A,I0)', 'ERROR: Invalid particle number ', particle_number, &
                '. Must be between 1 and ', ntestpart
            return
        end if

        ! CRITICAL: Follow simple_main.f90 trace_orbit EXACTLY
        ! 1. Reset random seed if deterministic
        call reset_seed_if_deterministic

        ! 2. Get particle coordinates and transform ref -> integ (CRITICAL STEP MISSING!)
        call ref_to_integ(zstart(1:3, particle_number), z(1:3))
        z(4:5) = zstart(4:5, particle_number)

        ! 3. Initialize symplectic integrator with TRANSFORMED coordinates
        if (integmode > 0) then
            call init_sympl(si, f, z, dtaumin, dtaumin, relerr, integmode)
        end if

        current_time = 0.0_dp

        ! Calculate total number of timesteps (macrosteps * substeps + initial)
        total_points = ntimstep*ntau + 1
        evaluations_start = n_field_evaluations

        ! Allocate trajectory arrays
        allocate (s_traj(total_points))
        allocate (theta_traj(total_points))
        allocate (phi_traj(total_points))
        allocate (pphi_traj(total_points))
        allocate (newton_iter_traj(total_points))
        allocate (time_traj(total_points))

        ! Store initial conditions (0 Newton iterations for initial state)
        s_traj(1) = si%z(1)
        theta_traj(1) = si%z(2)
        phi_traj(1) = si%z(3)
        pphi_traj(1) = si%z(4)
        newton_iter_traj(1) = 0
        time_traj(1) = current_time

        ! Initialize field at starting position
        call eval_field(f, si%z(1), si%z(2), si%z(3), 0)
        call get_val(f, si%z(4))

        point_idx = 1

        do it = 1, ntimstep
            do ktau = 1, ntau
                ! Each Newton iteration evaluates second derivatives once.
                iterations_start = n_field_evaluations_d2
                call orbit_timestep_sympl_midpoint(si, f, status)
                if (status /= SYMPLECTIC_STEP_OK) exit
                current_time = current_time + dtaumin

                point_idx = point_idx + 1
                s_traj(point_idx) = si%z(1)
                theta_traj(point_idx) = si%z(2)
                phi_traj(point_idx) = si%z(3)
                pphi_traj(point_idx) = si%z(4)
            newton_iter_traj(point_idx) = int(n_field_evaluations_d2 - iterations_start)
                time_traj(point_idx) = current_time
            end do
            if (status /= SYMPLECTIC_STEP_OK) exit
        end do

        ! Write trajectory data to files for external plotting
        call write_trajectory_data(time_traj(1:point_idx), s_traj(1:point_idx), &
               theta_traj(1:point_idx), phi_traj(1:point_idx), pphi_traj(1:point_idx), &
                              newton_iter_traj(1:point_idx), point_idx, particle_number)

        ! Output field evaluation count
        print '(A,I0)', 'Total field evaluations: ', &
            n_field_evaluations - evaluations_start

        ! Cleanup
       deallocate (s_traj, theta_traj, phi_traj, pphi_traj, newton_iter_traj, time_traj)

    end subroutine integrate_orbit_with_trajectory_debug

  subroutine write_trajectory_data(time_traj, s_traj, theta_traj, phi_traj, pphi_traj, &
                                     newton_iter_traj, npoints, particle_number)
        integer, intent(in) :: npoints, particle_number
    real(dp), dimension(npoints), intent(in) :: time_traj, s_traj, theta_traj, phi_traj, pphi_traj
        integer, dimension(npoints), intent(in) :: newton_iter_traj

        integer :: i
        character(len=100) :: filename

      write (filename, '(A,I0,A)') 'orbit_trajectory_particle_', particle_number, '.dat'

        open (unit=20, file=filename, status='replace')
        write (20, '(A)') '# Time    s    theta    phi    pphi    newton_iters'
        do i = 1, npoints
        write(20, '(5ES16.8,I8)') time_traj(i), s_traj(i), theta_traj(i), phi_traj(i), pphi_traj(i), newton_iter_traj(i)
        end do
        close (20)

    end subroutine write_trajectory_data

end module diag_orbit
