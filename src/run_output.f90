!> Results of a run: collection from the processes and output files.
module run_output
    use simple_mpi, only: mpi_ranks, mpi_gather_r64, mpi_gather_int, &
                          mpi_reduce_sum_r64, mpi_reduce_sum_int
    use params, only: ntestpart, num_surf, dtaumin, v0, confpart_pass, &
                      confpart_trap, unresolved_orbits, times_lost, orbit_exit_code, &
                      boundary_event_radial_residual, boundary_event_time_width, &
                      iclass, zstart, zend, trap_par, perp_inv, class_scores, &
                      ntimstep, classification_enabled, wall_hit, wall_hit_triangle, &
                      wall_hit_cart, wall_hit_normal_cart, wall_hit_cos_incidence, &
                      wall_hit_angle_rad, kt_macro, ORBIT_EXIT_LCFS, &
                      ORBIT_EXIT_WALL, ORBIT_EXIT_NUMERICAL_DOMAIN, &
                      orbit_warning_hold_count, orbit_first_warning_step, &
                      orbit_terminal_exit_code, orbit_terminal_time
    use nbi_torque, only: nbi_tally_enabled, nbi_tally_write
    use thermal_ntv, only: ntv_tally_enabled, ntv_tally_write
    use run_wall, only: wall

    implicit none

    private
    public :: gather_results, needs_bminmax_cache, write_output, write_results_file, &
              write_results

    integer, parameter :: dp = kind(1.0d0)

contains

    subroutine gather_results
        ! Rank 0 receives the per-particle results of every rank and the sums
        ! of the per-time-step counters.
        use params, only: class_passing, class_lost
        use nbi_torque, only: nbi_tally_reduce

        if (mpi_ranks == 1) return
        call mpi_gather_r64(zend, size(zend, 1), ntestpart)
        call mpi_gather_r64(times_lost, 1, ntestpart)
        call mpi_gather_r64(trap_par, 1, ntestpart)
        call mpi_gather_r64(perp_inv, 1, ntestpart)
        call mpi_gather_r64(boundary_event_radial_residual, 1, ntestpart)
        call mpi_gather_r64(boundary_event_time_width, 1, ntestpart)
        call mpi_gather_int(orbit_exit_code, 1, ntestpart)
        if (allocated(orbit_warning_hold_count)) then
            call mpi_gather_int(orbit_warning_hold_count, 1, ntestpart)
            call mpi_gather_int(orbit_first_warning_step, 1, ntestpart)
            call mpi_gather_int(orbit_terminal_exit_code, 1, ntestpart)
            call mpi_gather_r64(orbit_terminal_time, 1, ntestpart)
        end if
        call mpi_gather_int(iclass, 3, ntestpart)
        call mpi_gather_r64(class_scores, size(class_scores, 1), ntestpart)
        call gather_logical(class_passing)
        call gather_logical(class_lost)
        call mpi_gather_int(wall_hit_triangle, 1, ntestpart)
        block
            integer, allocatable :: hit(:)
            hit = int(wall_hit)
            call mpi_gather_int(hit, 1, ntestpart)
            wall_hit = int(hit, kind(wall_hit))
        end block
        call mpi_gather_r64(wall_hit_cart, 3, ntestpart)
        call mpi_gather_r64(wall_hit_normal_cart, 3, ntestpart)
        call mpi_gather_r64(wall_hit_cos_incidence, 1, ntestpart)
        call mpi_gather_r64(wall_hit_angle_rad, 1, ntestpart)
        call mpi_reduce_sum_r64(confpart_pass, ntimstep)
        call mpi_reduce_sum_r64(confpart_trap, ntimstep)
        call mpi_reduce_sum_int(unresolved_orbits, ntimstep)
        if (nbi_tally_enabled) call nbi_tally_reduce()
    contains
        subroutine gather_logical(a)
            logical, intent(inout) :: a(:)
            integer, allocatable :: b(:)

            b = merge(1, 0, a)
            call mpi_gather_int(b, 1, ntestpart)
            a = b /= 0
        end subroutine gather_logical
    end subroutine gather_results

    logical function needs_bminmax_cache()
        ! Match the current readers.
        if (classification_enabled()) then
            needs_bminmax_cache = num_surf > 1
        else
            needs_bminmax_cache = num_surf /= 1
        end if
    end function needs_bminmax_cache

    subroutine write_output
        use field_can_base, only: n_field_evaluations, n_field_evaluations_d1, &
                                  n_field_evaluations_d2
        integer(8) :: total_field_evaluations
        integer(8) :: total_field_evaluations_d1, total_field_evaluations_d2

        ! Sum field evaluations across all threads
        total_field_evaluations = 0
        total_field_evaluations_d1 = 0
        total_field_evaluations_d2 = 0
        !$omp parallel reduction(+:total_field_evaluations, &
        !$omp&                   total_field_evaluations_d1, &
        !$omp&                   total_field_evaluations_d2)
        total_field_evaluations = total_field_evaluations + n_field_evaluations
        total_field_evaluations_d1 = total_field_evaluations_d1 + &
                                     n_field_evaluations_d1
        total_field_evaluations_d2 = total_field_evaluations_d2 + &
                                     n_field_evaluations_d2
        !$omp end parallel

        print *, "Total field evaluations: ", total_field_evaluations
        ! Split by derivative depth: first derivatives only (what explicit
        ! Runge-Kutta paths need) versus second derivatives (what the implicit
        ! symplectic Jacobians need). The two cost different amounts, so a fair
        ! cost-per-accuracy comparison has to weight them separately.
        print *, "  first-derivative  (mode_secders=0): ", total_field_evaluations_d1
        print *, "  second-derivative (mode_secders>0): ", total_field_evaluations_d2

        call write_results

        call write_results_file
        if (nbi_tally_enabled) call nbi_tally_write('nbi_torque.dat')
        if (ntv_tally_enabled) call ntv_tally_write('thermal_ntv.dat')
    end subroutine write_output

    subroutine write_results_file
        use params, only: output_results_netcdf, marker_weights_input
        use netcdf_results_output, only: write_results_netcdf

        if (output_results_netcdf) then
            if (allocated(marker_weights_input)) then
                call write_results_netcdf('results.nc', wall%facet_count, &
                                          marker_weights_input)
            else
                call write_results_netcdf('results.nc', wall%facet_count)
            end if
        end if
    end subroutine write_results_file

    subroutine write_results
        !> Write the per-particle and confined-fraction result files from the
        !> shared result arrays after particle tracing has reached a team-safe
        !> point. Confined fractions are conditional on the numerically resolved
        !> population at each time. Particles not yet finished (for example in an
        !> explicitly requested partial write) keep times_lost = -1.
        use finite_check, only: quiet_nan

        integer :: i, num_lost, resolved_count, unit
        real(dp) :: inverse_times_lost_sum, norm, pass_fraction, trap_fraction

        norm = real(max(ntestpart, 1), dp)

        open (newunit=unit, file='orbit_exit_code.dat', status='replace', &
              action='write')
        close (unit)

        open (newunit=unit, file='times_lost.dat', status='replace', &
              action='write', recl=1024)
        num_lost = 0
        inverse_times_lost_sum = 0.0d0
        do i = 1, ntestpart
            if (orbit_exit_code(i) >= ORBIT_EXIT_NUMERICAL_DOMAIN) then
                times_lost(i) = quiet_nan()
            end if
            write (unit, *) i, times_lost(i), trap_par(i), zstart(1, i), &
                perp_inv(i), zend(:, i)
            if (orbit_exit_code(i) == ORBIT_EXIT_LCFS .or. &
                orbit_exit_code(i) == ORBIT_EXIT_WALL) then
                if (times_lost(i) > 0d0) then
                    num_lost = num_lost + 1
                    inverse_times_lost_sum = inverse_times_lost_sum + &
                                             1.0/times_lost(i)
                end if
            end if
        end do
        close (unit)

        open (newunit=unit, file='orbit_exit_code.dat', status='replace', &
              action='write', recl=1024)
        do i = 1, ntestpart
            write (unit, *) i, orbit_exit_code(i), &
                times_lost(i), boundary_event_radial_residual(i), &
                boundary_event_time_width(i)
        end do
        close (unit)

        if (allocated(orbit_warning_hold_count)) then
            open (newunit=unit, file='orbit_warning_holds.dat', status='replace', &
                  action='write')
            do i = 1, ntestpart
                if (orbit_warning_hold_count(i) == 0) cycle
                write (unit, *) i, orbit_warning_hold_count(i), &
                    orbit_first_warning_step(i), orbit_terminal_exit_code(i), &
                    orbit_terminal_time(i)
            end do
            close (unit)
        end if

        open (newunit=unit, file='avg_inverse_t_lost.dat', status='replace', &
              action='write', recl=1024)
        if (num_lost > 0) then
            write (unit, *) inverse_times_lost_sum/num_lost
        else
            write (unit, *) 0d0
        end if
        close (unit)

        open (newunit=unit, file='confined_fraction.dat', status='replace', &
              action='write', recl=1024)
        do i = 1, ntimstep
            resolved_count = ntestpart - unresolved_orbits(i)
            if (resolved_count > 0) then
                pass_fraction = confpart_pass(i)/real(resolved_count, dp)
                trap_fraction = confpart_trap(i)/real(resolved_count, dp)
            else
                pass_fraction = quiet_nan()
                trap_fraction = quiet_nan()
            end if
            write (unit, *) dble(kt_macro(i))*dtaumin/v0, pass_fraction, &
                trap_fraction, resolved_count
        end do
        close (unit)

        open (newunit=unit, file='unresolved_fraction.dat', status='replace', &
              action='write', recl=1024)
        do i = 1, ntimstep
            write (unit, *) dble(kt_macro(i))*dtaumin/v0, &
                real(unresolved_orbits(i), dp)/norm, ntestpart
        end do
        close (unit)

        if (classification_enabled()) then
            open (newunit=unit, file='class_parts.dat', recl=1024)
            do i = 1, ntestpart
                write (unit, *) i, zstart(1, i), perp_inv(i), iclass(:, i)
            end do
            close (unit)

            ! Continuous fast-classifier scores and validation diagnostics, in
            ! a separate file so class_parts.dat keeps its column contract.
            open (newunit=unit, file='class_scores.dat', status='replace', &
                  action='write', recl=1024)
            do i = 1, ntestpart
                write (unit, *) i, class_scores(:, i), trap_par(i)
            end do
            close (unit)

            if (needs_bminmax_cache()) then
                block
                    use bminmax_mod, only: nsbmnx, hsbmnx, bmin_arr, bmax_arr

                    open (newunit=unit, file='bminmax.dat', recl=1024)
                    do i = 0, nsbmnx
                        write (unit, *) hsbmnx*dble(i), bmin_arr(i), bmax_arr(i)
                    end do
                    close (unit)
                end block
            end if
        end if
    end subroutine write_results

end module run_output
