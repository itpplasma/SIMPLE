module spline_field
    ! The quintic splines of the active field as the orbit kernels read them.
    use, intrinsic :: iso_c_binding, only: c_double, c_int, c_size_t, c_ptr, c_loc, &
                                                                              c_null_ptr
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use field_can_meiss, only: spl_field_batch
    use field_can_albert, only: spl_albert_batch, spl_r_batch, Ath_norm
    use boozer_sub, only: boozer_state, get_boozer_batch_splines
    use get_can_sub, only: get_canflux_batch_splines
    use magfie_sub, only: BOOZER, CANFLUX, MEISS, ALBERT, REFCOORDS, refcoords_splines
    use new_vmec_stuff_mod, only: nper
    use boozer_coordinates_mod, only: use_B_r
    use velo_mod, only: isw_field_type
    use batch_interpolate_types, only: BatchSplineData1D, BatchSplineData3D

    implicit none
    private

    public :: GENERAL_BOOZER, field_c_t, fill_field, covariant_field, field_is_quintic

    !> Boozer coordinates with B_rho, which are not canonical, in the radius sqrt(s). The
    !> spline holds |B|, |grad s| and B_rho.
    integer, parameter :: GENERAL_BOOZER = 5

    type, bind(c) :: field_c_t
        type(c_ptr) :: aphi_coeff
        integer(c_size_t) :: aphi_count
        integer(c_int) :: aphi_num_points, aphi_periodic
        real(c_double) :: aphi_x_min, aphi_h_step
        type(c_ptr) :: bcov_coeff
        integer(c_size_t) :: bcov_count
        integer(c_int) :: bcov_num_points, bcov_periodic
        real(c_double) :: bcov_x_min, bcov_h_step
        type(c_ptr) :: field_coeff
        integer(c_size_t) :: field_count
        type(c_ptr) :: label_coeff
        integer(c_int) :: field_num_points(3), field_periodic(3)
        real(c_double) :: field_x_min(3), field_h_step(3), field_inv_h_step(3)
        real(c_double) :: field_period(3)
        real(c_double) :: torflux, potential_slope
        integer(c_int) :: nper, kind
    end type field_c_t

contains

    !> True when the active field has the quintic splines that the generated kernels
    !> evaluate.
    logical function field_is_quintic()
        type(BatchSplineData1D), pointer :: aphi, bcov
        type(BatchSplineData3D), pointer :: field3d
        logical :: ready

        field_is_quintic = .false.
        if (covariant_field()) then
            call covariant_splines(field3d)
            if (associated(field3d)) field_is_quintic = all(field3d%order == 5)
        else if (isw_field_type == CANFLUX) then
            call get_canflux_batch_splines(aphi, field3d, ready)
            if (ready) field_is_quintic = aphi%order == 5 .and. all(field3d%order == 5)
        else if (isw_field_type == BOOZER) then
            call get_boozer_batch_splines(aphi, bcov, field3d, ready)
            if (.not. ready) return
            field_is_quintic = aphi%order == 5 .and. aphi%num_quantities == 1 .and. &
                               bcov%order == 5 .and. bcov%num_quantities == 2 .and. &
                               all(field3d%order == 5) .and. &
                               field3d%num_quantities == merge(3, 1, use_B_r)
        end if
    end function field_is_quintic

    !> Fields given by covariant components of A and h in their own coordinates.
    logical function covariant_field()
        covariant_field = any(isw_field_type == [MEISS, ALBERT, REFCOORDS])
    end function covariant_field

    subroutine covariant_splines(splines)
        type(BatchSplineData3D), pointer, intent(out) :: splines

        select case (isw_field_type)
        case (MEISS)
            splines => spl_field_batch
        case (ALBERT)
            splines => spl_albert_batch
        case default
            splines => refcoords_splines()
        end select
    end subroutine covariant_splines

    subroutine fill_field(field)
        use vector_potentail_mod, only: canflux_torflux => torflux
        type(field_c_t), intent(out) :: field
        type(BatchSplineData1D), pointer :: aphi, bcov
        type(BatchSplineData3D), pointer :: field3d
        logical :: ready

        field%bcov_coeff = c_null_ptr
        field%bcov_count = 0
        field%label_coeff = c_null_ptr
        field%potential_slope = 0.0_dp
        field%kind = findloc([BOOZER, CANFLUX, MEISS, ALBERT, REFCOORDS], &
                             isw_field_type, dim=1) - 1
        if (isw_field_type == BOOZER .and. use_B_r) field%kind = GENERAL_BOOZER
        if (covariant_field()) then
            call covariant_splines(field3d)
            field%aphi_coeff = c_null_ptr
            field%aphi_count = 0
            field%torflux = 0.0_dp
            field%potential_slope = Ath_norm
            if (isw_field_type == ALBERT) field%label_coeff = c_loc(spl_r_batch%coeff)
            field%nper = nper
            call fill_field_3d(field, field3d)
            return
        end if
        if (isw_field_type == CANFLUX) then
            call get_canflux_batch_splines(aphi, field3d, ready)
            field%torflux = canflux_torflux
            field%nper = nper
        else
            call get_boozer_batch_splines(aphi, bcov, field3d, ready)
            field%bcov_coeff = c_loc(bcov%coeff)
            field%bcov_count = size(bcov%coeff, kind=c_size_t)
            field%bcov_num_points = bcov%num_points
            field%bcov_periodic = merge(1, 0, bcov%periodic)
            field%bcov_x_min = bcov%x_min
            field%bcov_h_step = bcov%h_step
            field%torflux = boozer_state%torflux
            field%nper = boozer_state%nper
        end if

        field%aphi_coeff = c_loc(aphi%coeff)
        field%aphi_count = size(aphi%coeff, kind=c_size_t)
        field%aphi_num_points = aphi%num_points
        field%aphi_periodic = merge(1, 0, aphi%periodic)
        field%aphi_x_min = aphi%x_min
        field%aphi_h_step = aphi%h_step
        call fill_field_3d(field, field3d)
    end subroutine fill_field

    subroutine fill_field_3d(field, field3d)
        type(field_c_t), intent(inout) :: field
        type(BatchSplineData3D), pointer, intent(in) :: field3d

        field%field_coeff = c_loc(field3d%coeff)
        field%field_count = size(field3d%coeff, kind=c_size_t)
        field%field_num_points = field3d%num_points
        field%field_periodic = merge(1, 0, field3d%periodic)
        field%field_x_min = field3d%x_min
        field%field_h_step = field3d%h_step
        field%field_inv_h_step = field3d%inv_h_step
        field%field_period = field3d%period
    end subroutine fill_field_3d

end module spline_field
