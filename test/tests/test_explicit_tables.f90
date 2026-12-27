program test_explicit_tables
    !> The order of every explicit method from steps of an equation with a known solution,
    !> the table of the kernels, and the bounds of the errors of a long oscillation.
    use, intrinsic :: iso_fortran_env, only: dp => real64, sp => real32
    use explicit_tables, only: set_table, stages, table, kernel_weights, &
                               frequency_error, energy_rate, METHODS, MOST_STAGES

    implicit none
    integer, parameter :: ORDER(8) = [3, 4, 5, 5, 5, 6, 7, 8]
    real(dp), parameter :: STEPS_Y(3) = [0.25_dp, 0.5_dp, 1.0_dp]
    integer, parameter :: STEPS = 20000
    real(dp), parameter :: PI = acos(-1.0_dp)
    real(dp) :: coarse, fine, observed, y, change, error, angle, z(2), next(2)
    real(sp) :: weights(MOST_STAGES**2)
    integer :: m, i, j, k
    logical :: failed

  failed = maxval(abs(table(:4, 4) - [1, 2, 2, 1]/6.0_dp)) > 1.0e-15_dp .or. stages /= 4
    if (failed) print *, 'the default is not RK4'
    do m = 1, size(METHODS)
        call set_table(METHODS(m))
        coarse = error_of(12)
        fine = error_of(24)
        observed = log(coarse/fine)/log(2.0_dp)
        print '(a18,a,f6.2,a,es9.1)', METHODS(m), ' order', observed, ', error', fine
        ! A wrong coefficient lowers the order. Coarse steps can converge faster.
        if (observed < ORDER(m) - 0.4_dp) then
            print *, 'expected at least', ORDER(m)
            failed = .true.
        end if

        ! Rounding grows with products of two coefficients, up to 207 in vern6.
     if (worst_condition(ORDER(m)) > 1.0e-14_dp*max(1.0_dp, maxval(abs(table))**2)) then
            print *, 'order conditions violated by', worst_condition(ORDER(m))
            failed = .true.
        end if

        weights = kernel_weights()
        do i = 1, stages
            do j = 1, i
                if (abs(weights((j - 1)*MOST_STAGES + i - j + 1) - table(j, i)) > &
                    1.0e-6_dp*max(1.0_dp, abs(table(j, i)))) failed = .true.
            end do
        end do

        do k = 1, size(STEPS_Y)
            y = STEPS_Y(k)
            ! The published digits of the tables leave changes of about 1e-11.
            change = abs(sum(oscillation_step([1.0_dp, 0.0_dp], y)**2) - 1.0_dp)
            if (abs(change - y*energy_rate(METHODS(m), y)) > 2.0e-11_dp) then
                print *, 'energy changes by', change, 'instead of', &
                    y*energy_rate(METHODS(m), y)
                failed = .true.
            end if

            ! With restoration by the momentum, as the kernels do it.
            z = [1.0_dp, 0.0_dp]
            angle = 0.0_dp
            do i = 1, STEPS
                next = oscillation_step(z, y)
                if (next(2)**2 > 0.01_dp) &
                    next(2) = sign(sqrt(max(1.0_dp - next(1)**2, 0.0_dp)), next(2))
                angle = angle + atan2(z(1)*next(2) - z(2)*next(1), sum(z*next))
                z = next
            end do
            error = abs(angle/(STEPS*y) - 1.0_dp)
            print '(18x,a,f5.2,2(a,es9.1))', ' y', y, ', frequency error', error, &
                ', bound', frequency_error(METHODS(m), y)
            ! The angle at the end is known to one turn of the total.
            if (error > frequency_error(METHODS(m), y) + 2.0_dp*PI/(STEPS*y)) then
                failed = .true.
            end if
        end do
    end do
    if (failed) error stop 'test_explicit_tables failed'

contains

    !> Largest violation of the order conditions up to order 5 of the trees that contain
    !> every coefficient, in terms of b, A and c = A 1.
    pure real(dp) function worst_condition(order) result(worst)
        integer, intent(in) :: order
        real(dp) :: a(stages, stages), b(stages), c(stages), ac(stages)
        integer :: i

        a = 0.0_dp
        do i = 2, stages
            a(i, :i - 1) = table(:i - 1, i - 1)
        end do
        b = table(:stages, stages)
        c = sum(a, 2)
        ac = matmul(a, c)
   worst = max(abs(sum(b) - 1), abs(sum(b*c) - 1.0_dp/2), abs(sum(b*c**2) - 1.0_dp/3), &
                    abs(sum(b*ac) - 1.0_dp/6))
        if (order >= 4) worst = max(worst, abs(sum(b*c**3) - 1.0_dp/4), &
                 abs(sum(b*c*ac) - 1.0_dp/8), abs(sum(b*matmul(a, c**2)) - 1.0_dp/12), &
                                    abs(sum(b*matmul(a, ac)) - 1.0_dp/24))
        if (order >= 5) worst = max(worst, abs(sum(b*c**4) - 1.0_dp/5), &
                                    abs(sum(b*matmul(a, matmul(a, ac))) - 1.0_dp/120), &
                                    abs(sum(b*c*matmul(a, ac)) - 1.0_dp/30))
    end function worst_condition

    !> z' = z z* (i z + cos t (z - exp(i t))), whose solution from z = 1 is exp(i t).
    pure function rate(t, z) result(f)
        real(dp), intent(in) :: t, z(2)
        real(dp) :: f(2), square

        square = sum(z**2)
        f = square*[-z(2), z(1)] + cos(t)*square*(z - [cos(t), sin(t)])
    end function rate

    real(dp) function error_of(steps)
        integer, intent(in) :: steps
        real(dp), parameter :: T_END = 4.0_dp
        real(dp) :: z(2), z0(2), k(2, MOST_STAGES), h, t
        integer :: n, i

        h = T_END/steps
        z = [1.0_dp, 0.0_dp]
        do n = 1, steps
            z0 = z
            t = (n - 1)*h
            k(:, 1) = rate(t, z)
            do i = 1, stages
                z = z0 + h*matmul(k(:, :i), table(:i, i))
                if (i < stages) k(:, i + 1) = rate(t + h*sum(table(:i, i)), z)
            end do
        end do
        error_of = maxval(abs(z - [cos(T_END), sin(T_END)]))
    end function error_of

    pure function oscillation_step(z0, y) result(z)
        real(dp), intent(in) :: z0(2), y
        real(dp) :: z(2), k(2, MOST_STAGES)
        integer :: i

        z = z0
        do i = 1, stages
            k(:, i) = [-z(2), z(1)]
            z = z0 + y*matmul(k(:, :i), table(:i, i))
        end do
    end function oscillation_step
end program test_explicit_tables
