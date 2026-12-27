!> Wall and edge of the plasma: set-up and crossing of an orbit.
module run_wall
    use, intrinsic :: iso_fortran_env, only: int8
    use util, only: twopi
    use field_can_mod, only: integ_to_ref, ref_to_integ
    use params, only: wall_input, wall_units, wall_hit, wall_hit_triangle, &
                      wall_hit_cart, wall_query_min_rho, wall_query_rho_lcfs, &
                      chart_boundary_kind, chart_boundary_kind_effective, &
                      wall_hit_normal_cart, wall_hit_cos_incidence, &
                      wall_hit_angle_rad, ORBIT_EXIT_LCFS, ORBIT_EXIT_WALL, &
                      ORBIT_EXIT_NUMERICAL_DOMAIN
    use chartmap_metadata, only: chartmap_metadata_t, read_chartmap_metadata
    use reference_coordinates, only: ref_coords
    use stl_wall_intersection, only: stl_wall_t, stl_wall_init, &
                                     stl_wall_first_hit_segment_with_normal
    use libneo_coordinates, only: chartmap_coordinate_system_t

    implicit none

    private
    public :: init_stl_wall_if_enabled, locate_wall_segment, query_wall_segment, &
              wall_enabled, map_boundary_exit_code, chartmap_cart_scale_to_m, &
              invariant_edge_radius, wall

    integer, parameter :: dp = kind(1.0d0)
    logical, save :: wall_enabled = .false.
    integer, save :: map_boundary_exit_code = ORBIT_EXIT_LCFS
    real(dp), save :: chartmap_cart_scale_to_m = -1.0d0
    real(dp), save :: invariant_edge_radius = 1.0_dp
    real(dp), save :: reference_rho_lcfs = 1.0_dp
    type(stl_wall_t), save :: wall

contains

    subroutine init_stl_wall_if_enabled(coord_file)
        character(len=*), intent(in) :: coord_file

        type(chartmap_metadata_t) :: meta
        character(len=16) :: units

        wall_enabled = .false.
        map_boundary_exit_code = ORBIT_EXIT_LCFS
        chart_boundary_kind_effective = 'lcfs'
        chartmap_cart_scale_to_m = -1.0d0
        wall_query_rho_lcfs = -1.0d0
        reference_rho_lcfs = 1.0_dp

        if (.not. allocated(ref_coords)) then
            if (len_trim(wall_input) == 0) return
            error stop "wall_input set but reference coordinates not initialized"
        end if

        select type (ref_coords)
        class is (chartmap_coordinate_system_t)
            call read_chartmap_metadata(coord_file, meta)
            chartmap_cart_scale_to_m = meta%cart_scale_to_m
            select case (trim(chart_boundary_kind))
            case ('auto')
                if (abs(meta%rho_lcfs - 1d0) <= 1d-12) then
                    map_boundary_exit_code = ORBIT_EXIT_LCFS
                    chart_boundary_kind_effective = 'lcfs'
                else
                    map_boundary_exit_code = ORBIT_EXIT_NUMERICAL_DOMAIN
                    chart_boundary_kind_effective = 'domain'
                end if
            case ('lcfs')
                map_boundary_exit_code = ORBIT_EXIT_LCFS
                chart_boundary_kind_effective = 'lcfs'
            case ('wall')
                map_boundary_exit_code = ORBIT_EXIT_WALL
                chart_boundary_kind_effective = 'wall'
            case ('domain')
                map_boundary_exit_code = ORBIT_EXIT_NUMERICAL_DOMAIN
                chart_boundary_kind_effective = 'domain'
            end select
            if (meta%rho_lcfs > 0.0_dp .and. meta%rho_lcfs <= 1.0_dp) then
                invariant_edge_radius = meta%rho_lcfs**2
                reference_rho_lcfs = meta%rho_lcfs
            end if
        class default
            if (len_trim(wall_input) == 0) return
            error stop "wall_input requires chartmap reference coordinates"
        end select

        if (len_trim(wall_input) == 0) return

        ! A straight chord can falsely cross an exterior wall before the orbit
        ! leaves the plasma. Facets inside the flux surface need earlier queries.
        wall_query_rho_lcfs = meta%rho_lcfs
        if (wall_query_min_rho >= 0.0_dp) wall_query_rho_lcfs = wall_query_min_rho

        units = adjustl(wall_units)
        select case (trim(units))
        case ("m", "M")
            call stl_wall_init(wall, trim(wall_input), 1.0d0)
        case ("mm", "MM")
            call stl_wall_init(wall, trim(wall_input), 1.0d-3)
        case default
            print *, "init_stl_wall_if_enabled: invalid wall_units=", trim(wall_units)
            error stop "wall_units must be m or mm"
        end select

        wall_enabled = .true.
    end subroutine init_stl_wall_if_enabled

    subroutine locate_wall_segment(z, z_start, z_end, ipart, x_start_m, &
                     u_start, x_end_m, u_end, field_period, start_step, segment_steps, &
                                   hit, hit_step)
        real(dp), intent(inout) :: z(5)
        real(dp), intent(in) :: z_start(5), z_end(5)
        integer, intent(in) :: ipart
        real(dp), intent(in) :: x_start_m(3), u_start(3), x_end_m(3), u_end(3)
        real(dp), intent(in) :: field_period
        real(dp), intent(in) :: start_step, segment_steps
        logical, intent(out) :: hit
        real(dp), intent(out) :: hit_step

        real(dp) :: x_hit_m(3), x_hit(3), normal_m(3), vhat(3)
        real(dp) :: segment_length, hit_distance, hit_fraction, cos_inc
        real(dp) :: u_hit(3), theta_delta, phi_delta
        integer :: ierr_from_cart, triangle

        hit = .false.
        hit_step = start_step + segment_steps
        if (wall_query_rho_lcfs > 0.0_dp .and. &
            u_end(1) <= wall_query_rho_lcfs) return
        call stl_wall_first_hit_segment_with_normal( &
            wall, x_start_m, x_end_m, hit, x_hit_m, normal_m, triangle)
        if (.not. hit) return

        x_hit = x_hit_m/chartmap_cart_scale_to_m
        wall_hit_triangle(ipart) = triangle
        wall_hit(ipart) = 1_int8
        wall_hit_cart(:, ipart) = x_hit
        wall_hit_normal_cart(:, ipart) = normal_m

        vhat = x_end_m - x_start_m
        segment_length = sqrt(sum(vhat*vhat))
        hit_fraction = 1d0
        if (segment_length > 0d0) then
            hit_distance = sqrt(sum((x_hit_m - x_start_m)**2))
            hit_fraction = min(1d0, max(0d0, hit_distance/segment_length))
            vhat = vhat/segment_length
            cos_inc = min(1d0, max(0d0, abs(sum(vhat*normal_m))))
            wall_hit_cos_incidence(ipart) = cos_inc
            wall_hit_angle_rad(ipart) = acos(cos_inc)
        end if

        ierr_from_cart = 0
        select type (ccs => ref_coords)
        class is (chartmap_coordinate_system_t)
            call ccs%from_cart(x_hit, u_hit, ierr_from_cart)
        class default
            ierr_from_cart = 1
        end select

        if (ierr_from_cart /= 0) then
            theta_delta = modulo(u_end(2) - u_start(2) + 0.5d0*twopi, &
                                 twopi) - 0.5d0*twopi
            phi_delta = modulo(u_end(3) - u_start(3) + 0.5d0*field_period, &
                               field_period) - 0.5d0*field_period
            u_hit(1) = u_start(1) + hit_fraction*(u_end(1) - u_start(1))
            u_hit(2) = u_start(2) + hit_fraction*theta_delta
            u_hit(3) = u_start(3) + hit_fraction*phi_delta
        end if
        call ref_to_integ(u_hit, z(1:3))
        z(4:5) = z_start(4:5) + hit_fraction*(z_end(4:5) - z_start(4:5))
        hit_step = start_step + hit_fraction*segment_steps
    end subroutine locate_wall_segment

    subroutine query_wall_segment(z, z_start, ipart, x_start_m, u_start, &
                                  field_period, start_step, segment_steps, hit, &
                                  hit_step, x_end_m, u_end)
        real(dp), intent(inout) :: z(5)
        real(dp), intent(in) :: z_start(5)
        integer, intent(in) :: ipart
        real(dp), intent(in) :: x_start_m(3), u_start(3)
        real(dp), intent(in) :: field_period, start_step, segment_steps
        logical, intent(out) :: hit
        real(dp), intent(out) :: hit_step, x_end_m(3), u_end(3)
        real(dp) :: z_end(5), x_end(3)

        z_end = z
        call integ_to_ref(z(1:3), u_end)
        call ref_coords%evaluate_cart(u_end, x_end)
        x_end_m = x_end*chartmap_cart_scale_to_m
        call locate_wall_segment(z, z_start, z_end, ipart, x_start_m, u_start, &
                                 x_end_m, u_end, field_period, start_step, &
                                 segment_steps, hit, hit_step)
    end subroutine query_wall_segment

end module run_wall
