module orbit_kernels
    ! The generated steps for the instruction set of this processor, and the collisions of
    ! single markers with them.
    use, intrinsic :: iso_c_binding, only: c_int
    use orbit_kernel_types
    use kernels_baseline, only: kernels_of_baseline
#ifdef SIMPLE_SIMD_X86
    use kernels_avx2, only: kernels_of_avx2
    use kernels_avx512, only: kernels_of_avx512
#endif
    implicit none
    private

    public :: best_kernels, kernel_instruction_set, collide_marker, collide_vector

    interface
        integer(c_int) function simple_cpu_isa() bind(c, name='simple_cpu_isa')
            import :: c_int
        end function simple_cpu_isa
    end interface

contains

    !> The steps for the kind of field (0 to 4 as in spline_field), and for a Pauli
    !> particle instead of a full orbit if `pauli`.
    function best_kernels(kind, pauli) result(k)
        integer, intent(in) :: kind
        logical, intent(in) :: pauli
        type(kernels_t) :: k

        select case (simple_cpu_isa())
#ifdef SIMPLE_SIMD_X86
        case (2)
            k = kernels_of_avx512(kind, pauli)
        case (1)
            k = kernels_of_avx2(kind, pauli)
#endif
        case default
            k = kernels_of_baseline(kind, pauli)
        end select
    end function best_kernels

    !> Instruction set of the kernels that best_kernels takes.
    function kernel_instruction_set() result(name)
        character(:), allocatable :: name

        name = 'baseline'
#ifdef SIMPLE_SIMD_X86
        if (simple_cpu_isa() == 1) name = 'avx2'
        if (simple_cpu_isa() == 2) name = 'avx512'
#endif
    end function kernel_instruction_set

    !> Collisions number `index` of the marker `id` over the path length tau at the radius
    !> x of the table, for the speed p over that at birth and its part par along the field.
    !> ierr is 1 for an invalid rate, 4 if a substep is too short to advance and 5 if there
    !> are too many.
    subroutine collide_marker(c, x, tau, id, index, p, par, ierr)
        type(collisions_t), intent(in) :: c
        real(dp), intent(in) :: x, tau
        integer(i8), intent(in) :: id, index
        real(dp), intent(inout) :: p, par
        integer, intent(out) :: ierr
        type(kernels_t) :: k
        real(sp), dimension(lanes) :: change, change_par
        integer(int32) :: fast(lanes), status(lanes)

        k = best_kernels(0, .false.)
        change = 0.0_sp
        change_par = 0.0_sp
     call k%collide(c, spread(real(x, sp), 1, lanes), spread(real(tau, sp), 1, lanes), &
                       spread(id, 1, lanes), spread(index, 1, lanes), first_lane(), &
                       spread(real(p, sp), 1, lanes), spread(real(par, sp), 1, lanes), &
                       change, change_par, fast, status)
        ierr = status(1)
        p = p + real(change(1), dp)
        par = par + real(change_par(1), dp)
    end subroutine collide_marker

    !> The same for the velocity v, whose size is sqrt(2) times that speed.
    subroutine collide_vector(c, x, tau, id, index, v, ierr)
        type(collisions_t), intent(in) :: c
        real(dp), intent(in) :: x, tau
        integer(i8), intent(in) :: id, index
        real(dp), intent(inout) :: v(3)
        integer, intent(out) :: ierr
        type(kernels_t) :: k
        real(dp) :: all(lanes, 3)
        real(sp) :: growth(lanes)
        integer(int32) :: fast(lanes), status(lanes)

        k = best_kernels(0, .false.)
        all = spread(v, 1, lanes)
        call k%collide_velocity(c, spread(real(x, sp), 1, lanes), &
                                spread(real(tau, sp), 1, lanes), spread(id, 1, lanes), &
                                spread(index, 1, lanes), first_lane(), &
                                all(:, 1), all(:, 2), all(:, 3), growth, fast, status)
        ierr = status(1)
        v = all(1, :)
    end subroutine collide_vector

    pure function first_lane() result(take)
        integer(int32) :: take(lanes)

        take = LANE_OFF
        take(1) = LANE_ON
    end function first_lane

end module orbit_kernels
