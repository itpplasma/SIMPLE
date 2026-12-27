module explicit_tables
    ! Coefficients of the explicit Runge-Kutta methods of the guiding centre. The kernels
    ! take fixed steps, so the embedded error estimates are left out.
    use, intrinsic :: iso_fortran_env, only: sp => real32, dp => real64

    implicit none
    private
    public :: set_table, stages, table, explicit_table, kernel_weights, largest_step, &
              METHODS, MOST_STAGES

    integer, parameter :: MOST_STAGES = 12
    character(17), parameter :: METHODS(8) = [character(17) :: &
                                              'bogacki-shampine3', &
                                              'rk4', &
                                              'cash-karp5', &
                                              'dopri5', &
                                              'tsit5', &
                                              'vern6', &
                                              'vern7', &
                                              'dop853']
    integer, private :: i

    !> The method of the run, see explicit_table.
    integer, protected :: stages = 4
    real(dp), protected :: table(MOST_STAGES, MOST_STAGES) = reshape([ &
                         0.5_dp, (0.0_dp, i=1, 11), 0.0_dp, 0.5_dp, (0.0_dp, i=1, 10), &
                                             0.0_dp, 0.0_dp, 1.0_dp, (0.0_dp, i=1, 9), &
                             1.0_dp/6, 1.0_dp/3, 1.0_dp/3, 1.0_dp/6, (0.0_dp, i=1, 8), &
                                         (0.0_dp, i=1, 96)], [MOST_STAGES, MOST_STAGES])

contains

    subroutine set_table(method)
        character(*), intent(in) :: method
        real(dp), allocatable :: a(:, :)

        a = explicit_table(method)
        stages = size(a, 1)
        table = 0.0_dp
        table(:stages, :stages) = a
    end subroutine set_table

    !> a(j, i): what the rate of stage j adds to the point after stage i, in steps. The
    !> last column holds the weights of the step. Empty if the method is unknown.
    pure function explicit_table(method) result(a)
        character(*), intent(in) :: method
        real(dp), allocatable :: a(:, :)

        select case (method)
        case ('bogacki-shampine3')  ! Bogacki and Shampine 1989, order 3
            allocate (a(3, 3), source=0.0_dp)
            a(:1, 1) = [0.5_dp]
            a(:2, 2) = [0.0_dp, 0.75_dp]
            a(:3, 3) = [2.0_dp/9, 1.0_dp/3, 4.0_dp/9]
        case ('rk4')  ! the classical method, order 4
            allocate (a(4, 4), source=0.0_dp)
            a(:1, 1) = [0.5_dp]
            a(:2, 2) = [0.0_dp, 0.5_dp]
            a(:3, 3) = [0.0_dp, 0.0_dp, 1.0_dp]
            a(:4, 4) = [1.0_dp/6, 1.0_dp/3, 1.0_dp/3, 1.0_dp/6]
        case ('cash-karp5')  ! Cash and Karp 1990, order 5
            allocate (a(6, 6), source=0.0_dp)
            a(:1, 1) = [0.2_dp]
            a(:2, 2) = [0.075_dp, 0.225_dp]
            a(:3, 3) = [0.3_dp, -0.9_dp, 1.2_dp]
            a(:4, 4) = [-0.2037037037037037_dp, 2.5_dp, -2.5925925925925926_dp, &
                        1.2962962962962963_dp]
         a(:5, 5) = [0.029495804398148147_dp, 0.341796875_dp, 0.041594328703703706_dp, &
                        0.40034541377314814_dp, 0.061767578125_dp]
            a(:6, 6) = [0.09788359788359788_dp, 0.0_dp, 0.4025764895330113_dp, &
                        0.21043771043771045_dp, 0.0_dp, 0.2891022021456804_dp]
        case ('dopri5')  ! Dormand and Prince 1980, order 5
            allocate (a(6, 6), source=0.0_dp)
            a(:1, 1) = [0.2_dp]
            a(:2, 2) = [0.075_dp, 0.225_dp]
       a(:3, 3) = [0.9777777777777777_dp, -3.7333333333333334_dp, 3.5555555555555554_dp]
      a(:4, 4) = [2.9525986892242035_dp, -11.595793324188385_dp, 9.822892851699436_dp, &
                        -0.2908093278463649_dp]
      a(:5, 5) = [2.8462752525252526_dp, -10.757575757575758_dp, 8.906422717743473_dp, &
                        0.2784090909090909_dp, -0.2735313036020583_dp]
            a(:6, 6) = [0.09114583333333333_dp, 0.0_dp, 0.44923629829290207_dp, &
                   0.6510416666666666_dp, -0.322376179245283_dp, 0.13095238095238096_dp]
        case ('tsit5')  ! Tsitouras 2011, order 5
            allocate (a(6, 6), source=0.0_dp)
            a(:1, 1) = [0.161_dp]
            a(:2, 2) = [-0.008480655492356989_dp, 0.335480655492357_dp]
        a(:3, 3) = [2.8971530571054935_dp, -6.359448489975075_dp, 4.3622954328695815_dp]
      a(:4, 4) = [5.325864828439257_dp, -11.748883564062828_dp, 7.4955393428898365_dp, &
                        -0.09249506636175525_dp]
         a(:5, 5) = [5.86145544294642_dp, -12.92096931784711_dp, 8.159367898576159_dp, &
                        -0.071584973281401_dp, -0.028269050394068383_dp]
            a(:6, 6) = [0.09646076681806523_dp, 0.01_dp, 0.4798896504144996_dp, &
                      1.379008574103742_dp, -3.290069515436081_dp, 2.324710524099774_dp]
        case ('vern6')  ! Verner 2010, most efficient of order 6
            allocate (a(8, 8), source=0.0_dp)
            a(:1, 1) = [0.06_dp]
            a(:2, 2) = [0.019239962962962962_dp, 0.07669337037037037_dp]
            a(:3, 3) = [0.035975_dp, 0.0_dp, 0.107925_dp]
            a(:4, 4) = [1.3186834152331484_dp, 0.0_dp, -5.042058063628562_dp, &
                        4.220674648395414_dp]
            a(:5, 5) = [-41.872591664327516_dp, 0.0_dp, 159.4325621631375_dp, &
                        -122.11921356501003_dp, 5.531743066200054_dp]
            a(:6, 6) = [-54.430156935316504_dp, 0.0_dp, 207.06725136501848_dp, &
                    -158.61081378459_dp, 6.991816585950242_dp, -0.018597231062203234_dp]
            a(:7, 7) = [-54.66374178728198_dp, 0.0_dp, 207.95280625538936_dp, &
                -159.2889574744995_dp, 7.018743740796944_dp, -0.018338785905045722_dp, &
                        -0.0005119484997882099_dp]
            a(:8, 8) = [0.03438957868357036_dp, 0.0_dp, 0.0_dp, 0.2582624555633503_dp, &
                   0.4209371189673537_dp, 4.40539646966931_dp, -176.48311902429865_dp, &
                        172.36413340141507_dp]
        case ('vern7')  ! Verner 2010, most efficient of order 7
            allocate (a(9, 9), source=0.0_dp)
            a(:1, 1) = [0.005_dp]
            a(:2, 2) = [-1.07679012345679_dp, 1.185679012345679_dp]
            a(:3, 3) = [0.04083333333333333_dp, 0.0_dp, 0.1225_dp]
            a(:4, 4) = [0.6389139236255726_dp, 0.0_dp, -2.455672638223657_dp, &
                        2.272258714598084_dp]
            a(:5, 5) = [-2.6615773750187572_dp, 0.0_dp, 10.804513886456137_dp, &
                        -8.3539146573962_dp, 0.820487594956657_dp]
            a(:6, 6) = [6.067741434696772_dp, 0.0_dp, -24.711273635911088_dp, &
                    20.427517930788895_dp, -1.9061579788166472_dp, 1.006172249242068_dp]
            a(:7, 7) = [12.054670076253203_dp, 0.0_dp, -49.75478495046899_dp, &
                   41.142888638604674_dp, -4.461760149974004_dp, 2.042334822239175_dp, &
                        -0.09834843665406107_dp]
            a(:8, 8) = [10.138146522881808_dp, 0.0_dp, -42.6411360317175_dp, &
                  35.76384003992257_dp, -4.3480228403929075_dp, 2.0098622683770357_dp, &
                        0.3487490460338272_dp, -0.27143900510483127_dp]
           a(:9, 9) = [0.04715561848627222_dp, 0.0_dp, 0.0_dp, 0.25750564298434153_dp, &
                0.26216653977412624_dp, 0.15216092656738558_dp, 0.4939969170032485_dp, &
                        -0.29430311714032503_dp, 0.08131747232495111_dp]
        case ('dop853')  ! Dormand and Prince, Hairer 1993, order 8
            allocate (a(12, 12), source=0.0_dp)
            a(:1, 1) = [0.05260015195876773_dp]
            a(:2, 2) = [0.0197250569845379_dp, 0.0591751709536137_dp]
            a(:3, 3) = [0.02958758547680685_dp, 0.0_dp, 0.08876275643042054_dp]
            a(:4, 4) = [0.2413651341592667_dp, 0.0_dp, -0.8845494793282861_dp, &
                        0.924834003261792_dp]
          a(:5, 5) = [0.037037037037037035_dp, 0.0_dp, 0.0_dp, 0.17082860872947386_dp, &
                        0.12546768756682242_dp]
            a(:6, 6) = [0.037109375_dp, 0.0_dp, 0.0_dp, 0.17025221101954405_dp, &
                        0.06021653898045596_dp, -0.017578125_dp]
           a(:7, 7) = [0.03709200011850479_dp, 0.0_dp, 0.0_dp, 0.17038392571223998_dp, &
              0.10726203044637328_dp, -0.015319437748624402_dp, 0.008273789163814023_dp]
            a(:8, 8) = [0.6241109587160757_dp, 0.0_dp, 0.0_dp, -3.3608926294469414_dp, &
                   -0.868219346841726_dp, 27.59209969944671_dp, 20.154067550477894_dp, &
                        -43.48988418106996_dp]
           a(:9, 9) = [0.47766253643826434_dp, 0.0_dp, 0.0_dp, -2.4881146199716677_dp, &
                  -0.590290826836843_dp, 21.230051448181193_dp, 15.279233632882423_dp, &
                        -33.28821096898486_dp, -0.020331201708508627_dp]
           a(:10, 10) = [-0.9371424300859873_dp, 0.0_dp, 0.0_dp, 5.186372428844064_dp, &
                  1.0914373489967295_dp, -8.149787010746927_dp, -18.52006565999696_dp, &
                   22.739487099350505_dp, 2.4936055526796523_dp, -3.0467644718982196_dp]
            a(:11, 11) = [2.273310147516538_dp, 0.0_dp, 0.0_dp, -10.53449546673725_dp, &
                   -2.0008720582248625_dp, -17.9589318631188_dp, 27.94888452941996_dp, &
                  -2.8589982771350235_dp, -8.87285693353063_dp, 12.360567175794303_dp, &
                          0.6433927460157636_dp]
            a(:12, 12) = [0.054293734116568765_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, &
                   4.450312892752409_dp, 1.8915178993145003_dp, -5.801203960010585_dp, &
                0.3111643669578199_dp, -0.1521609496625161_dp, 0.20136540080403034_dp, &
                          0.04471061572777259_dp]
        case default
            allocate (a(0, 0))
        end select
    end function explicit_table

    !> The table as the kernels read it: the entry (stage - 1)*MOST_STAGES + i is what the
    !> rate of this stage adds to the point i - 1 stages after the next one.
    pure function kernel_weights() result(weights)
        real(sp) :: weights(MOST_STAGES**2)
        integer :: stage, i

        weights = 0.0_sp
        do stage = 1, stages
            do i = 1, stages - stage + 1
            weights((stage - 1)*MOST_STAGES + i) = real(table(stage, stage + i - 1), sp)
            end do
        end do
    end function kernel_weights

    !> Largest y = h omega of a trace over the phase P = omega T of an oscillation.
    !> A step multiplies exp(i omega t) by R(i y) instead of exp(i y), with the stability
    !> polynomial R of the table. The energy changes by P (|R|**2 - 1)/y in total, limited to
    !> 3**5/72, and the frequency by a part that is limited to that of RK4 at y = 1. For RK4
    !> with P > 3**5 this is y P**(1/5) <= 3, for which the losses of the equilibria in
    !> docs/reference/numerical-settings.md do not depend on the step.
    pure real(dp) function largest_step(method, phase) result(y)
        character(*), intent(in) :: method
        real(dp), intent(in) :: phase
        real(dp), parameter :: MOST_CHANGE = 3.0_dp**5/72.0_dp, RATIO = 1.002_dp
        real(dp), parameter :: LONGEST = 4.0_dp
        real(dp) :: powers(0:MOST_STAGES), next, detuning
        complex(dp) :: r

        powers = stability(method)
        r = polynomial(stability('rk4'), 1.0_dp)
        detuning = abs(atan2(aimag(r), real(r)) - 1.0_dp)
        y = 1.0e-4_dp
        do while (y < LONGEST)
            next = y*RATIO
            r = polynomial(powers, next)
            if (abs(change(powers, next))*max(phase, 3.0_dp**5) > MOST_CHANGE*next) exit
            ! R(i y) exp(-i y) turns by the error of one step.
            r = r*exp(cmplx(0.0_dp, -next, dp))
            if (abs(atan2(aimag(r), real(r))) > detuning*next) exit
            y = next
        end do
    end function largest_step

    !> |R(i y)|**2 - 1 without the cancellation of its leading terms.
    pure real(dp) function change(powers, y)
        real(dp), intent(in) :: powers(0:), y
        real(dp) :: square(0:2*MOST_STAGES)
        integer :: i, j

        square = 0.0_dp
        do i = 0, MOST_STAGES
            do j = 0, MOST_STAGES
                ! i**i times the conjugate of i**j, whose odd powers cancel.
                if (mod(i + j, 2) == 0) square(i + j) = square(i + j) + &
                     merge(1.0_dp, -1.0_dp, mod(abs(i - j), 4) == 0)*powers(i)*powers(j)
            end do
        end do
        square(0) = 0.0_dp
        where (abs(square) < 1.0e-11_dp) square = 0.0_dp
        change = 0.0_dp
        do i = 2*MOST_STAGES, 0, -1
            change = change*y + square(i)
        end do
    end function change

    pure complex(dp) function polynomial(powers, y) result(r)
        real(dp), intent(in) :: powers(0:), y
        integer :: i

        r = 0.0_dp
        do i = MOST_STAGES, 0, -1
            r = r*cmplx(0.0_dp, y, dp) + powers(i)
        end do
    end function polynomial

    !> Coefficients of R(z) = 1 + z b (1 + z A + z**2 A**2 + ...) 1.
    pure function stability(method) result(powers)
        character(*), intent(in) :: method
        real(dp) :: powers(0:MOST_STAGES)
        real(dp), allocatable :: a(:, :), at(:), next(:)
        integer :: s, i, k

        a = explicit_table(method)
        s = size(a, 1)
        allocate (at(s), next(s))
        powers = 0.0_dp
        powers(0) = 1.0_dp
        at = 1.0_dp
        do i = 1, s
            powers(i) = dot_product(a(:, s), at)
            next(1) = 0.0_dp
            do k = 2, s
                next(k) = dot_product(a(:k - 1, k - 1), at(:k - 1))
            end do
            at = next
        end do
    end function stability
end module explicit_tables
