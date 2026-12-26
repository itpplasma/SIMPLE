module spline_nodes
    ! B-spline form of splines on a uniform grid: one coefficient per grid point and
    ! quantity instead of the polynomials of every cell, for the generated steps.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    private

    public :: quintic_nodes, cubic_nodes

    !> Inverse of the matrix with the powers of t of the quintic weights B_i(t), power by
    !> column of the text, i by row.
    real(dp), parameter :: INVERSE(0:5, 0:5) = reshape([ &
                                     1.0_dp, -2.0_dp, 3.5_dp, -5.0_dp, 4.8_dp, 0.0_dp, &
                                     1.0_dp, -1.0_dp, 0.5_dp, 0.5_dp, -1.2_dp, 0.0_dp, &
                                      1.0_dp, 0.0_dp, -0.5_dp, 0.0_dp, 0.8_dp, 0.0_dp, &
                                     1.0_dp, 1.0_dp, 0.5_dp, -0.5_dp, -1.2_dp, 0.0_dp, &
                                       1.0_dp, 2.0_dp, 3.5_dp, 5.0_dp, 4.8_dp, 0.0_dp, &
                            1.0_dp, 3.0_dp, 8.5_dp, 22.5_dp, 54.8_dp, 120.0_dp], [6, 6])

contains

    !> The nodes(first:, j1, j2, j3), 0 <= j < n + 4, of the quantities whose cell
    !> polynomials with the grid spacing h are in coeff. Adjacent cells agree in them if
    !> the fourth derivatives are continuous, else the form does not exist and
    !> `exists` is false. That is checked for a sample of the nodes.
    subroutine quintic_nodes(coeff, h, first, nodes, exists)
        real(dp), intent(in), contiguous :: coeff(:, 0:, 0:, 0:, 0:, 0:, 0:)
        real(dp), intent(in) :: h(3)
        integer, intent(in) :: first
        real(dp), intent(inout), contiguous :: nodes(:, 0:, 0:, 0:)
        logical, intent(out) :: exists

        real(dp), parameter :: TOLERANCE = 1.0e-6_dp
        integer, parameter :: SAMPLE = 61
        real(dp), allocatable :: weight(:, :, :, :), scale(:), jump(:)
        real(dp) :: other(size(coeff, 1))
        integer, allocatable :: cell(:, :, :)
        integer :: d, j, j1, j2, j3, last, p, shift, n(3)

        n = [size(coeff, 5), size(coeff, 6), size(coeff, 7)]
        last = first + size(coeff, 1) - 1
        allocate (weight(0:5, 0:maxval(n) + 3, 3, 0:1), cell(0:maxval(n) + 3, 3, 0:1))
        do shift = 0, 1
            do d = 1, 3
                do j = 0, n(d) + 3
                    cell(j, d, shift) = max(0, j - 5, min(n(d) - 2, j - 2 - shift))
                    weight(:, j, d, shift) = INVERSE(:, j - cell(j, d, shift))* &
                                             [(h(d)**p, p=0, 5)]
                end do
            end do
        end do
        allocate (scale(size(coeff, 1)), jump(size(coeff, 1)), source=0.0_dp)
        !$omp parallel do collapse(2) private(j1, other) reduction(max: scale, jump)
        do j3 = 0, n(3) + 3
            do j2 = 0, n(2) + 3
                do j1 = 0, n(1) + 3
                    call node([j1, j2, j3], 0, nodes(first:last, j1, j2, j3))
                    scale = max(scale, abs(nodes(first:last, j1, j2, j3)))
                    if (mod(j1 + (n(1) + 4)*(j2 + (n(2) + 4)*j3), SAMPLE) /= 0) cycle
                    call node([j1, j2, j3], 1, other)
                    jump = max(jump, abs(nodes(first:last, j1, j2, j3) - other))
                end do
            end do
        end do
        !$omp end parallel do
        exists = all(jump <= TOLERANCE*scale)

    contains

        !> Node j from the polynomial of the cell `side` further down where there is one.
        !> The indices are an argument because the private ones of the threads are not
        !> those of the host.
        pure subroutine node(j, side, value)
            integer, intent(in) :: j(3), side
            real(dp), intent(out) :: value(size(coeff, 1))
            real(dp) :: line(size(coeff, 1))
            integer :: p1, p2, p3

            value = 0.0_dp
            associate (c1 => cell(j(1), 1, side), c2 => cell(j(2), 2, side), &
                       c3 => cell(j(3), 3, side))
                do p3 = 0, 5
                    do p2 = 0, 5
                        line = 0.0_dp
                        do p1 = 0, 5
                            line = line + weight(p1, j(1), 1, side)* &
                                   coeff(:, p1, p2, p3, c1, c2, c3)
                        end do
                        value = value + weight(p3, j(3), 3, side)* &
                                weight(p2, j(2), 2, side)*line
                    end do
                end do
            end associate
        end subroutine node

    end subroutine quintic_nodes

    !> The nodes(:, j1, j2, j3), 0 <= j < n + 2, of the cubic splines through values, of
    !> which the last two directions are periodic with equal first and last points.
    subroutine cubic_nodes(values, nodes)
        real(dp), intent(in) :: values(:, :, :, :)
        real(dp), allocatable, intent(out) :: nodes(:, :, :, :)
        real(dp), allocatable :: along(:, :, :, :), both(:, :, :, :)
        integer :: i, j, k, q, n(3), nq

        nq = size(values, 1)
        n = [size(values, 2), size(values, 3), size(values, 4)]
    allocate (along(nq, 0:n(1) + 1, n(2), n(3)), both(nq, 0:n(1) + 1, 0:n(2) + 1, n(3)))
        allocate (nodes(nq, 0:n(1) + 1, 0:n(2) + 1, 0:n(3) + 1))
        !$omp parallel private(i, j, k, q)
        !$omp do collapse(2)
        do k = 1, n(3)
            do j = 1, n(2)
                do q = 1, nq
                    call line_nodes(values(q, :, j, k), .false., along(q, :, j, k))
                end do
            end do
        end do
        !$omp end do
        !$omp do collapse(2)
        do k = 1, n(3)
            do i = 0, n(1) + 1
                do q = 1, nq
                    call line_nodes(along(q, i, :, k), .true., both(q, i, :, k))
                end do
            end do
        end do
        !$omp end do
        !$omp do collapse(2)
        do j = 0, n(2) + 1
            do i = 0, n(1) + 1
                do q = 1, nq
                    call line_nodes(both(q, i, j, :), .true., nodes(q, i, j, :))
                end do
            end do
        end do
        !$omp end do
        !$omp end parallel
    end subroutine cubic_nodes

    !> Coefficients a(-1:n) of the cubic B-splines through f(0:n-1), which solve
    !> a(j-1) + 4 a(j) + a(j+1) = 6 f(j). A periodic f has f(n-1) = f(0). Otherwise the
    !> third derivative is continuous at the points next to the ends.
    pure subroutine line_nodes(f, periodic, a)
        real(dp), intent(in) :: f(0:)
        logical, intent(in) :: periodic
        real(dp), intent(out) :: a(-1:)
        ! The inverse of the periodic operator is a pair of recursive filters with this pole.
        real(dp), parameter :: POLE = sqrt(3.0_dp) - 2.0_dp
        integer, parameter :: REACH = 32
        real(dp) :: work(0:size(f) - 1), sum
        integer :: j, m, n

        n = size(f)
        if (periodic) then
            m = n - 1
            sum = 0.0_dp
            do j = REACH, 0, -1
                sum = sum*POLE + f(modulo(-j, m))
            end do
            work(0) = sum
            do j = 1, m - 1
                work(j) = f(j) + POLE*work(j - 1)
            end do
            sum = 0.0_dp
            do j = REACH, 0, -1
                sum = sum*POLE + work(modulo(m - 1 + j, m))
            end do
            a(m - 1) = -POLE*sum
            do j = m - 2, 0, -1
                a(j) = POLE*(a(j + 1) - work(j))
            end do
            a(0:m - 1) = 6.0_dp*a(0:m - 1)
            a(-1) = a(m - 1)
            a(m) = a(0)
            a(m + 1) = a(modulo(1, m))
            return
        end if
        a(1) = (8.0_dp*f(1) - f(0) - f(2))/6.0_dp
        a(n - 2) = (8.0_dp*f(n - 2) - f(n - 1) - f(n - 3))/6.0_dp
        work(1) = 0.0_dp
        do j = 2, n - 3
            work(j) = 1.0_dp/(4.0_dp - work(j - 1))
            a(j) = (6.0_dp*f(j) - a(j - 1))*work(j)
        end do
        do j = n - 3, 2, -1
            a(j) = a(j) - work(j)*a(j + 1)
        end do
        a(0) = 6.0_dp*f(1) - 4.0_dp*a(1) - a(2)
        a(-1) = 6.0_dp*f(0) - 4.0_dp*a(0) - a(1)
        a(n - 1) = 6.0_dp*f(n - 2) - 4.0_dp*a(n - 2) - a(n - 3)
        a(n) = 6.0_dp*f(n - 1) - 4.0_dp*a(n - 1) - a(n - 2)
    end subroutine line_nodes

end module spline_nodes
