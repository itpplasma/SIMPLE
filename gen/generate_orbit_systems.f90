program generate_orbit_systems
    ! Residuals and Newton Jacobians of the implicit symplectic guiding-centre
    ! schemes from one symbolic statement each. Every field quantity is an
    ! opaque applied function of the stage state; its partial derivatives bind
    ! to the members of field_can_t, and each Jacobian is the symbolic
    ! derivative of its residual. The same file states v_par, H and p_theta
    ! once and generates their derivatives up to second order, and the
    ! guiding-centre rates of a Boozer field for OpenACC.
    use, intrinsic :: iso_fortran_env, only: error_unit
    use fortsym_expr, only: expr_t, sym, num, func, operator(+), operator(-), &
                            operator(*), operator(/), operator(**), sqrt, &
                            pi_expr
    use fortsym_diff, only: diff, partial_derivative
    use fortsym_chain, only: chain_t, fold_numbers
    use fortsym_context, only: context_t
    use fortsym_kernel, only: kernel_spec_t
    use fortsym_kernel_emit, only: kernel_emit_spec_t, TARGET_FORTRAN_OPENACC, &
                                   TARGET_CUDA, PRECISION_REAL32
    use fortsym_jet, only: derivative_set_t, partials, radial_mixed, jet_names_t, &
                           members, listed, suffixed, bind, jet
    use fortsym_emit, only: kernel_t, emit
    use fortgen_horner_emit, only: horner_kernel_spec_t, emit_horner_kernel
    use fortgen_kernel_target, only: HORNER_CUDA => TARGET_CUDA, TARGET_FORTRAN_CPU
    use fortgen_layout, only: rename_identifiers
    use fortgen_program_parse, only: program_t, parse_program
    use fortgen_program_ir, only: flat_t
    use fortgen_program_flatten, only: instance_t, flatten_program
    use fortgen_program_emit, only: emit_program_lanes, emit_lanes_support, &
                                    emit_program_device, &
                                    DEVICE_CUDA, DEVICE_METAL
    use fortgen_string, only: fg_str => str, fg_chars => chars
    use fortsym_string, only: str_t, str, chars, itoa, indexed, words
    implicit none

    type :: stage_t
        type(expr_t) :: H, pth, vpar, hth, hph
    end type stage_t

    !> Hessian packing of field_can_t: the upper 3x3 triangle by rows, then
    !> the p_phi column.
    integer, parameter :: PACKED(4, 4) = reshape([1, 2, 3, 7, 2, 4, 5, 8, &
                                                  3, 5, 6, 9, 7, 8, 9, 10], [4, 4])
    type(context_t) :: kernel_scope
    type(derivative_set_t) :: second_without_pphi
    logical :: first_in_file
    !> The formulas that orbit_gc_program.f90 calls, as procedures of its language.
    character(:), allocatable :: formulas
    character(4096) :: output_dir
    character(256) :: fortsym_revision
    integer :: unit, s

    formulas = ''
    output_dir = 'src/generated'
    if (command_argument_count() > 0) call get_command_argument(1, output_dir)
    fortsym_revision = ''
    if (command_argument_count() > 1) call get_command_argument(2, fortsym_revision)

    ! The kernels go to include files so that the OpenACC steps can compile
    ! the Euler and midpoint kernels in their own scope.
    open (newunit=unit, file=trim(output_dir)//'/orbit_systems_midpoint.inc', &
          status='replace', action='write')
    first_in_file = .true.
    call emit_midpoint(unit)
    close (unit)

    open (newunit=unit, file=trim(output_dir)//'/orbit_systems_euler1.inc', &
          status='replace', action='write')
    first_in_file = .true.
    call emit_euler1(unit)
    close (unit)

    open (newunit=unit, file=trim(output_dir)//'/orbit_systems_kernels.inc', &
          status='replace', action='write')
    first_in_file = .true.
    call emit_euler2(unit)
    do s = 1, 4
        call emit_gauss(unit, s)
    end do
    call emit_lobatto(unit, 3)
    call emit_rates_canonical(unit)
    call emit_geometry_gradient_transport(unit)
    close (unit)

    open (newunit=unit, file=trim(output_dir)//'/gpu_derivatives2_radial_mixed.inc', &
          status='replace', action='write')
    first_in_file = .true.
    ! Second derivatives with a radial or p_phi index, for the two-variable
    ! Euler Newton system; d2/dp_phi2 is never stored.
    second_without_pphi = partials(4, 2)
    second_without_pphi = second_without_pphi%without([0, 0, 0, 2])
    call emit_field_derivatives(unit, 'gpu_radial_mixed_second_derivatives', &
                                radial_or_pphi(second_without_pphi), .true., .true.)
    close (unit)

    call emit_rates_boozer(output_dir)
    call emit_cuda_euler1_boozer(output_dir)
    call emit_shared_midpoint(output_dir, 'boozer')
    call emit_shared_midpoint(output_dir, 'flux')
    call emit_shared_midpoint(output_dir, 'canonical')
    call emit_cuda_rates(output_dir, 'boozer')
    call emit_cuda_rates(output_dir, 'flux')
    call emit_cuda_rates_covariant(output_dir)
    call emit_shared_quintic(output_dir)
    call emit_shared_collisions(output_dir)
    call emit_steps(output_dir)

    open (newunit=unit, file=trim(output_dir)//'/field_can_derivatives.inc', &
          status='replace', action='write')
    first_in_file = .true.
    call emit_field_derivatives(unit, 'get_val', partials(4, 0), .false., .false.)
    call emit_field_derivatives(unit, 'get_derivatives', partials(4, 1), .false., &
                                .false.)
    call emit_field_derivatives(unit, 'get_derivatives2', second_without_pphi, &
                                .false., .false.)
    close (unit)

    open (newunit=unit, file=trim(output_dir)//'/boozer_h_derivatives.inc', &
          status='replace', action='write')
    first_in_file = .true.
    call emit_boozer_h(unit, 'boozer_h_first', [integer ::])
    call emit_boozer_h(unit, 'boozer_h_rr', [1])
    call emit_boozer_h(unit, 'boozer_h_rmix', [1, 2, 3])
    call emit_boozer_h(unit, 'boozer_h_all', [1, 2, 3, 4, 5, 6])
    close (unit)

    open (newunit=unit, file=trim(output_dir)//'/orbit_systems_generated.f90', &
          status='replace', action='write')
    write (unit, '(a)') 'module orbit_systems_generated'
   write (unit, '(a)') '    ! Generated by gen/generate_orbit_systems.f90. Do not edit.'
    write (unit, '(a)') '    use field_can_base, only: field_can_t'
    write (unit, '(a)') '    implicit none'
    write (unit, '(a)') 'contains'
    write (unit, '(a)') "    include 'orbit_systems_euler1.inc'"
    write (unit, '(a)') "    include 'orbit_systems_midpoint.inc'"
    write (unit, '(a)') "    include 'orbit_systems_kernels.inc'"
    write (unit, '(a)') 'end module orbit_systems_generated'
    close (unit)

contains

    function x(i) result(e)
        integer, intent(in) :: i
        type(expr_t) :: e
        e = sym('x', i)
    end function x

    function z(i) result(e)
        integer, intent(in) :: i
        type(expr_t) :: e
        e = sym('z', i)
    end function z

    !> The second derivatives of `set` with a radial or p_phi index.
    function radial_or_pphi(set) result(subset)
        type(derivative_set_t), intent(in) :: set
        type(derivative_set_t) :: subset
        subset = set%of_order(2)
        subset = subset%touching([1, 4])
    end function radial_or_pphi

    !> Value, gradient and packed Hessian of the field_can_t quantity `name`
    !> of variable `field`: field%name, field%dname, field%d2name.
    function field_can(field, name) result(names)
        character(*), intent(in) :: field, name
        type(jet_names_t) :: names
        names = members(field//'%'//name, field//'%d'//name, field//'%d2'//name, &
                        PACKED)
    end function field_can

    !> Start a kernel with its own symbols and bindings.
    subroutine new_kernel()
        call kernel_scope%close()
        call kernel_scope%open()
    end subroutine new_kernel

    !> Field quantities of field_can_t variable `field` at the state
    !> (r, th, ph, pph); registers their bindings.
    function stage(field, r, th, ph, pph) result(q)
        character(*), intent(in) :: field
        type(expr_t), intent(in) :: r, th, ph, pph
        type(stage_t) :: q
        type(expr_t) :: args4(4), args3(3)

        args4 = [r, th, ph, pph]
        args3 = [r, th, ph]
        q%H = func('H_'//tag(field), args4)
        q%pth = func('pth_'//tag(field), args4)
        q%vpar = func('vpar_'//tag(field), args4)
        q%hth = func('hth_'//tag(field), args3)
        q%hph = func('hph_'//tag(field), args3)
        call bind(q%H, field_can(field, 'H'))
        call bind(q%pth, field_can(field, 'pth'))
        call bind(q%vpar, field_can(field, 'vpar'))
        call bind(q%hth, field_can(field, 'hth'))
        call bind(q%hph, field_can(field, 'hph'))
    end function stage

    function tag(field) result(text)
        character(*), intent(in) :: field
        character(:), allocatable :: text
        integer :: k
        text = ''
        do k = 1, len(field)
            select case (field(k:k))
            case ('a':'z', 'A':'Z', '0':'9')
                text = text//field(k:k)
            end select
        end do
    end function tag

    function d(q, i) result(e)
        type(expr_t), intent(in) :: q
        integer, intent(in) :: i
        type(expr_t) :: e
        e = partial_derivative(q, i)
    end function d

    !> Canonical poloidal momentum rate, H' = dH/dr / dp_theta/dr and the
    !> rates of the guiding-centre equations at one stage.
    function hprime(q) result(e)
        type(stage_t), intent(in) :: q
        type(expr_t) :: e
        e = d(q%H, 1)/d(q%pth, 1)
    end function hprime

    function pthdot(q) result(e)
        type(stage_t), intent(in) :: q
        type(expr_t) :: e
        e = -(d(q%H, 2) - hprime(q)*d(q%pth, 2))
    end function pthdot

    function phdot(q) result(e)
        type(stage_t), intent(in) :: q
        type(expr_t) :: e
        e = (q%vpar - hprime(q)*q%hth)/q%hph
    end function phdot

    function pphdot(q) result(e)
        type(stage_t), intent(in) :: q
        type(expr_t) :: e
        e = -(d(q%H, 3) - hprime(q)*d(q%pth, 3))
    end function pphdot

    !> Guiding-centre rates (r, theta, phi, p_phi) in canonical coordinates.
    !> Every RHS of the explicit integrators derives from this statement.
    function gc_rates(q, dH, dpth) result(rates)
        type(stage_t), intent(in) :: q
        type(expr_t), intent(in) :: dH(3), dpth(3)
        type(expr_t) :: rates(4), hp

        hp = dH(1)/dpth(1)
        rates(1) = -(dH(2) + (dpth(3)*q%vpar - q%hth*dH(3))/q%hph) &
                   /dpth(1)
        rates(2) = hp
        rates(3) = (q%vpar - hp*q%hth)/q%hph
        rates(4) = -(dH(3) - hp*dpth(3))
    end function gc_rates

    subroutine emit_rates_canonical(unit)
        integer, intent(in) :: unit
        type(stage_t) :: f
        type(expr_t) :: rates(4), state(4)
        type(kernel_t) :: k, jac
        integer :: i, j

        call new_kernel()
        state = [sym('r_'), sym('th_'), sym('ph_'), sym('pph_')]
        f = stage('f', state(1), state(2), state(3), state(4))
        rates = gc_rates(f, [d(f%H, 1), d(f%H, 2), d(f%H, 3)], &
                         [d(f%pth, 1), d(f%pth, 2), d(f%pth, 3)])
        do i = 1, 4
            call k%assign(indexed('zdot', i), rates(i))
        end do
        call emit_one(unit, 'gc_rates_canonical', k, 'zdot', '(4)', &
                      ['f'], [character(6) ::], [character(6) ::])
        do j = 1, 4
            do i = 1, 4
                call jac%assign(indexed('jac', i, j), diff(rates(i), state(j)))
            end do
        end do
        call emit_one(unit, 'gc_rates_canonical_jacobian', jac, 'jac', &
                      '(4, 4)', ['f'], [character(6) ::], [character(6) ::])
    end subroutine emit_rates_canonical

    !> Transport geometric gradients to the corrected Newton stage using
    !> the Hessians already evaluated for the implicit solve.
    subroutine emit_geometry_gradient_transport(unit)
        integer, intent(in) :: unit
        character(4), parameter :: names(5) = &
                                   [character(4) :: 'Ath', 'Aph', 'hth', 'hph', 'Bmod']
        type(expr_t) :: state(3), quantity, gradient, transported
        type(kernel_t) :: k
        integer :: i, j, q

        call new_kernel()
        state = [sym('r_'), sym('th_'), sym('ph_')]
        do q = 1, 5
            quantity = func('geometry_'//trim(names(q)), state)
            call bind(quantity, field_can('f', trim(names(q))))
            do i = 1, 3
                gradient = diff(quantity, state(i))
                transported = gradient
                do j = 1, 3
                    transported = transported + diff(gradient, state(j))*sym('dz', j)
                end do
                call k%assign(indexed('gradients', i, q), transported)
            end do
        end do
        call emit_one(unit, 'gc_geometry_gradient_transport', k, &
                      'gradients', '(3, 5)', ['f'], ['dz'], ['(3)'])
    end subroutine emit_geometry_gradient_transport

    subroutine emit_euler1(unit)
        integer, intent(in) :: unit
        type(stage_t) :: f
        type(expr_t) :: res(2), dt, pthold

        call new_kernel()
        dt = sym('dt')
        pthold = sym('pthold')
        f = stage('f', x(1), z(2), z(3), x(2))
        res = euler1_residual(f%pth, [d(f%H, 1), d(f%H, 2), d(f%H, 3)], &
                              [d(f%pth, 1), d(f%pth, 2), d(f%pth, 3)], x(2), z(4), &
                              pthold, dt)
        call emit_pair(unit, 'euler1', res, 2, ['f'], &
                       [character(6) :: 'dt', 'pthold', 'z', 'x'], ['(4)', '(2)'])
    end subroutine emit_euler1

    !> Explicit-implicit Euler residual (Newton unknowns r and p_phi at fixed
    !> angles) from p_theta and the gradients of H and p_theta at the new
    !> state; the Fortran and CUDA kernels share this statement.
    function euler1_residual(pth, dh, dpth, pph, pph_old, pthold, dt) result(res)
        type(expr_t), intent(in) :: pth, dh(3), dpth(3), pph, pph_old, pthold, dt
        type(expr_t) :: res(2)

        res(1) = dpth(1)*(pth - pthold) + dt*(dh(2)*dpth(1) - dh(1)*dpth(2))
        res(2) = dpth(1)*(pph - pph_old) + dt*(dh(3)*dpth(1) - dh(1)*dpth(3))
    end function euler1_residual

    subroutine emit_euler2(unit)
        integer, intent(in) :: unit
        type(stage_t) :: f
        type(expr_t) :: res(3), dt, pthold

        call new_kernel()
        dt = sym('dt')
        pthold = sym('pthold')
        f = stage('f', x(1), x(2), x(3), z(4))
        res(1) = f%pth - pthold
        res(2) = d(f%pth, 1)*(x(2) - z(2)) - dt*d(f%H, 1)
        res(3) = d(f%pth, 1)*f%hph*(x(3) - z(3)) &
                 - dt*(d(f%pth, 1)*f%vpar - d(f%H, 1)*f%hth)
        call emit_pair(unit, 'euler2', res, 3, ['f'], &
                       [character(6) :: 'dt', 'pthold', 'z', 'x'], ['(4)', '(3)'])
    end subroutine emit_euler2

    subroutine emit_midpoint(unit)
        ! x = (r at the midpoint, theta, phi, p_phi at the end point). r at the end
        ! point follows from p_theta(end) = 2 p_theta(mid) - pthold.
        integer, intent(in) :: unit
        type(stage_t) :: fm
        type(expr_t) :: res(4), mid(4)
        integer :: i

        call new_kernel()
        ! The midpoint angles and momentum, (x + z)/2, enter as symbols of
        ! their own so that the chain-rule factor 1/2 multiplies each
        ! midpoint derivative once.
        do i = 2, 4
            mid(i) = sym('mid'//itoa(i))
        end do
        fm = stage('fmid', x(1), mid(2), mid(3), mid(4))
        res = midpoint_residual(fm, [d(fm%H, 1), d(fm%H, 2), d(fm%H, 3)], &
                                [d(fm%pth, 1), d(fm%pth, 2), d(fm%pth, 3)], &
                                [x(2) - z(2), x(3) - z(3), x(4) - z(4)])
        mid(1) = num(0)
        call emit_pair(unit, 'midpoint', res, 4, ['fmid'], &
                       [character(6) :: 'dt', 'pthold', 'z', 'x'], ['(4)', '(4)'], &
                       mid=mid, mid_factor=num(1)/num(2))
    end subroutine emit_midpoint

    !> Midpoint residual from the field quantities q and the gradients of H and
    !> p_theta at the midpoint and the increments dz of theta, phi and p_phi
    !> over the step. The Fortran and CUDA kernels share this statement.
    function midpoint_residual(q, dh, dpth, dz) result(res)
        type(stage_t), intent(in) :: q
        type(expr_t), intent(in) :: dh(3), dpth(3), dz(3)
        type(expr_t) :: res(4), dt

        dt = sym('dt')
        res(1) = dpth(1)*(q%pth - sym('pthold')) &
                 + num(1)/num(2)*dt*(dpth(1)*dh(2) - dpth(2)*dh(1))
        res(2) = dpth(1)*dz(1) - dt*dh(1)
        res(3) = dpth(1)*q%hph*dz(2) - dt*(dpth(1)*q%vpar - dh(1)*q%hth)
        res(4) = dpth(1)*dz(3) + dt*(dh(3)*dpth(1) - dh(1)*dpth(3))
    end function midpoint_residual

    subroutine emit_gauss(unit, s)
        ! x(4k-3:4k) = (r, theta, phi, p_phi) at stage k.
        integer, intent(in) :: unit, s
        type(stage_t) :: f(s)
        type(expr_t) :: res(4*s), dt, pthold, h
        integer :: k, l

        call new_kernel()
        dt = sym('dt')
        pthold = sym('pthold')
        do k = 1, s
            f(k) = stage('fs('//itoa(k)//')', x(4*k - 3), x(4*k - 2), &
                         x(4*k - 1), x(4*k))
        end do
        do k = 1, s
            res(4*k - 3) = f(k)%pth - pthold
            res(4*k - 2) = x(4*k - 2) - z(2)
            res(4*k - 1) = x(4*k - 1) - z(3)
            res(4*k) = x(4*k) - z(4)
            do l = 1, s
                h = dt*sym('a', k, l)
                res(4*k - 3) = res(4*k - 3) - h*pthdot(f(l))
                res(4*k - 2) = res(4*k - 2) - h*hprime(f(l))
                res(4*k - 1) = res(4*k - 1) - h*phdot(f(l))
                res(4*k) = res(4*k) - h*pphdot(f(l))
            end do
        end do
        call emit_pair(unit, 'gauss'//itoa(s), res, 4*s, ['fs'], &
                       [character(6) :: 'dt', 'pthold', 'z', 'a', 'x'], &
                       [character(16) :: '(4)', '('//itoa(s)//', '//itoa(s)//')', &
                        '('//itoa(4*s)//')'], &
                       stages=s)
    end subroutine emit_gauss

    subroutine emit_lobatto(unit, s)
        ! Lobatto IIIA-IIIB: x(1:2) = (r, p_phi) at the first stage, whose
        ! angles are those of z; x(4k-5:4k-2) = (r, theta, phi, p_phi) at
        ! stage k >= 2.
        integer, intent(in) :: unit, s
        type(stage_t) :: f(s)
        type(expr_t) :: res(4*s - 2), dt, pthold, h, hhat
        integer :: k, l, m

        call new_kernel()
        dt = sym('dt')
        pthold = sym('pthold')
        f(1) = stage('fs(1)', x(1), z(2), z(3), x(2))
        do k = 2, s
            m = 4*k - 2
            f(k) = stage('fs('//itoa(k)//')', x(m - 3), x(m - 2), x(m - 1), x(m))
        end do
        res(1) = f(1)%pth - pthold
        res(2) = x(2) - z(4)
        do l = 1, s
            hhat = dt*sym('ahat', 1, l)
            res(1) = res(1) - hhat*pthdot(f(l))
            res(2) = res(2) - hhat*pphdot(f(l))
        end do
        do k = 2, s
            m = 4*k - 2
            res(m - 3) = f(k)%pth - pthold
            res(m - 2) = x(m - 2) - z(2)
            res(m - 1) = x(m - 1) - z(3)
            res(m) = x(m) - z(4)
            do l = 1, s
                h = dt*sym('a', k, l)
                hhat = dt*sym('ahat', k, l)
                res(m - 3) = res(m - 3) - hhat*pthdot(f(l))
                res(m - 2) = res(m - 2) - h*hprime(f(l))
                res(m - 1) = res(m - 1) - h*phdot(f(l))
                res(m) = res(m) - hhat*pphdot(f(l))
            end do
        end do
        call emit_pair(unit, 'lobatto'//itoa(s), res, 4*s - 2, ['fs'], &
                       [character(6) :: 'dt', 'pthold', 'z', 'a', 'ahat', 'x'], &
                       [character(16) :: '(4)', '('//itoa(s)//', '//itoa(s)//')', &
                        '('//itoa(s)//', '//itoa(s)//')', '('//itoa(4*s - 2)//')'], &
                       stages=s)
    end subroutine emit_lobatto

    !> v_par, H and p_theta of field_can_t at (r, theta, phi, p_phi) and their
    !> partials in `set`. v_par = (p_phi - A_phi/ro0)/h_phi is a named
    !> intermediate, so every derivative reuses v_par and the lower
    !> derivatives of v_par instead of re-expanding it. `radial_mixed` reads
    !> the values and gradients that get_derivatives already stored in f and
    !> drops d2Phie: SIMPLE's electric potential is linear in s. Reading them
    !> back from f, as the hand-written device code did, keeps the OpenACC
    !> Euler kernel at its register count. `reciprocal` multiplies by named
    !> reciprocals instead of dividing.
    subroutine emit_field_derivatives(unit, name, set, radial_mixed, reciprocal)
        integer, intent(in) :: unit
        character(*), intent(in) :: name
        type(derivative_set_t), intent(in) :: set
        logical, intent(in) :: radial_mixed, reciprocal
        type(chain_t) :: c
        type(kernel_t) :: k
        type(expr_t) :: x(4), phie, q(3), e
        type(expr_t), allocatable :: old(:), new(:)
        integer :: i, j

        call new_kernel()
        x = [sym('r_'), sym('th_'), sym('ph_'), sym('pphi')]
        phie = field_function('Phie', x(1:3))
        call c%init(x)
        call gc_quantities(c, x(4), field_function('Aph', x(1:3)), &
                         field_function('Ath', x(1:3)), field_function('hth', x(1:3)), &
                        field_function('hph', x(1:3)), field_function('Bmod', x(1:3)), &
                           phie, stored('mu', 'f%mu'), stored('ro0', 'f%ro0'), &
                           q(1), q(2), q(3))
        call k%jet(q, [field_can('f', 'vpar'), field_can('f', 'H'), &
                       field_can('f', 'pth')], set, chain=c)
        if (radial_mixed) then
            allocate (old(0), new(0))
            do i = 1, 3
                do j = i, 3
                    old = [old, partial_derivative(partial_derivative(phie, i), j)]
                    new = [new, num(0)]
                end do
            end do
            old = [old, q(1)]
            new = [new, stored('vpar_f', 'f%vpar')]
            do i = 1, 4
                e = c%d(q(1), i)
                if (c%index_of(e) == 0) cycle
                old = [old, e]
                new = [new, stored('dvpar_f'//itoa(i), indexed('f%dvpar', i))]
            end do
            call k%substitute(old, new)
        end if
        call emit_with_locals(unit, name, k, c, reciprocal)
    end subroutine emit_field_derivatives

    !> v_par = (p_phi - A_phi/ro0)/h_phi as a named intermediate of chain c,
    !> H = v_par^2/2 + mu B + Phi_e and p_theta = h_theta v_par + A_theta/ro0.
    subroutine gc_quantities(c, pph, aph, ath, hth, hph, bmod, phie, mu, ro0, &
                             vpar, h, pth)
        type(chain_t), intent(inout) :: c
        type(expr_t), intent(in) :: pph, aph, ath, hth, hph, bmod, phie, mu, ro0
        type(expr_t), intent(out) :: vpar, h, pth

        vpar = c%let('vpar', (pph - aph/ro0)/hph)
        h = vpar**2/2 + mu*bmod + phie
        pth = hth*vpar + ath/ro0
    end subroutine gc_quantities

    !> A value that an earlier kernel stored in field_can_t: an opaque
    !> application bound to its member.
    function stored(head, member) result(e)
        character(*), intent(in) :: head, member
        type(expr_t) :: e

        e = func(head)
        call bind(e, members(member))
    end function stored

    !> A field_can_t quantity of (r, theta, phi) bound to its value, gradient
    !> and packed Hessian members f%<head>, f%d<head>, f%d2<head>.
    function field_function(head, x3) result(e)
        character(*), intent(in) :: head
        type(expr_t), intent(in) :: x3(3)
        type(expr_t) :: e

        e = func(head, x3)
        call bind(e, field_can('f', head))
    end function field_function

    !> A kernel (f, pphi) that assigns the chain intermediates as locals and
    !> the outputs to the members of the inout field_can_t f.
    subroutine emit_with_locals(unit, name, k, c, reciprocal)
        integer, intent(in) :: unit
        character(*), intent(in) :: name
        type(kernel_t), intent(in) :: k
        type(chain_t), intent(in) :: c
        logical, intent(in) :: reciprocal
        type(kernel_spec_t) :: spec

        spec = spec_of(name)
        if (k%reads('pphi', c)) then
            spec%args = words('f pphi')
            spec%arg_types = [str('type(field_can_t)'), str('real(dp)')]
            spec%arg_intents = words('inout in')
        else
            spec%args = words('f')
            spec%arg_types = [str('type(field_can_t)')]
            spec%arg_intents = words('inout')
        end if
        allocate (spec%outputs(0))
        spec%reciprocal_temporaries = reciprocal
        call write_source(unit, chars(emit(k, spec, chain=c)))
    end subroutine emit_with_locals

    !> h_theta = B_theta/B and h_phi = B_phi/B of a Boozer field, with
    !> covariant components B_theta(r), B_phi(r) passed as arguments and
    !> B(r, theta, phi) read from f, and their gradients and the packed
    !> Hessian entries `hessian` written to f. The same kernels serve the CPU
    !> evaluation and, included in simple_gpu, the OpenACC one. Gradients stay
    !> unfolded so that they round like the hand-written chain they replaced.
    subroutine emit_boozer_h(unit, name, hessian)
        integer, intent(in) :: unit
        character(*), intent(in) :: name
        integer, intent(in) :: hessian(:)
        character(3), parameter :: hname(2) = ['hth', 'hph'], bname(2) = ['Bth', 'Bph']
        type(expr_t) :: x(3), h(2), b
        type(expr_t), allocatable :: d(:)
        type(derivative_set_t) :: first, second
        type(jet_names_t) :: out
        type(kernel_t) :: k
        type(kernel_spec_t) :: spec
        integer :: m, i

        call new_kernel()
        x = [sym('r_'), sym('th_'), sym('ph_')]
        b = field_function('Bmod', x)
        first = partials(3, 1)
        second = partials(3, 2)
        second = second%of_order(2)
        second%orders = second%orders(:, hessian)
        spec = spec_of(name)
        allocate (spec%args(0))
        do m = 1, 2
            h(m) = func(bname(m), x(1:1))
            call bind(h(m), listed(words(bname(m)//' d'//bname(m)//' d2'//bname(m))))
            h(m) = h(m)/b
            spec%args = [spec%args, str(bname(m)), str('d'//bname(m))]
            if (size(hessian) > 0) spec%args = [spec%args, str('d2'//bname(m))]
        end do
        do m = 1, 2
            out = members('f%'//hname(m), 'f%d'//hname(m), 'f%d2'//hname(m))
            d = jet(h(m), first, x)
            do i = 1, first%count()
                call k%assign(out%of(first%orders(:, i)), d(i))
            end do
            d = jet(h(m), second, x)
            do i = 1, second%count()
                call k%assign(out%of(second%orders(:, i)), fold_numbers(d(i)))
            end do
        end do

        spec%args = [str('f'), spec%args]
        spec%arg_types = [str('type(field_can_t)'), &
                          [(str('real(dp)'), i=2, size(spec%args))]]
        spec%arg_intents = [str('inout'), [(str('in'), i=2, size(spec%args))]]
        allocate (spec%outputs(0))
        call write_source(unit, chars(emit(k, spec)))
    end subroutine emit_boozer_h

    !> Guiding-centre rates of a Boozer field: B(r, theta, phi) and the
    !> profiles A_phi, B_theta, B_phi of r, with dA_theta/dr = torflux. They
    !> follow gc_rates with h_theta = B_theta/B and h_phi = B_phi/B. Only
    !> q = p_phi - A_phi/ro0 and v_par/B = q/B_phi are named: q is never
    !> expanded, so v_par keeps its precision near v_par = 0, and with v_par
    !> = B v_par/B written out, B cancels from p_theta and dp_theta/dphi
    !> vanishes exactly.
    subroutine emit_rates_boozer(output_dir)
        character(*), intent(in) :: output_dir
        type(chain_t) :: c
        type(kernel_t) :: k
        type(kernel_emit_spec_t) :: spec
        type(expr_t) :: x(4), mu, ro0, aphi, btheta, bphi, ath, bmod, vpar, h, pth
        type(expr_t) :: dh(3), dpth(3), hth, hph, rates(4), hp
        type(str_t), allocatable :: sources(:)
        integer :: i, unit

        call new_kernel()
        x = [sym('r_'), sym('th_'), sym('ph_'), sym('pph')]
        mu = sym('mu')
        ro0 = sym('ro0')
        aphi = func('aphi', x(1:1))
        btheta = func('btheta', x(1:1))
        bphi = func('bphi', x(1:1))
        ath = func('ath', x(1:1))
        bmod = func('bmod', x(1:3))
        call bind(aphi, listed(words('aphi daphi')))
        call bind(btheta, listed(words('btheta dbtheta')))
        call bind(bphi, listed(words('bphi dbphi')))
        call bind(ath, listed([str(''), str('torflux')]))
        call bind(bmod, listed(words('bmod dbmod_r dbmod_theta dbmod_phi')))
        call c%init(x)
        hth = btheta/bmod
        hph = bphi/bmod
        vpar = bmod*c%let('vpar_over_b', c%let('q', x(4) - aphi/ro0)/bphi)
        h = vpar**2/2 + mu*bmod
        pth = hth*vpar + ath/ro0
        do i = 1, 3
            dh(i) = c%d(h, i)
            dpth(i) = c%d(pth, i)
        end do
        hp = dh(1)/dpth(1)
        rates(1) = -(dh(2) - hth/hph*dh(3))/dpth(1)
        rates(2) = hp
        rates(3) = (vpar - hp*hth)/hph
        rates(4) = -(dh(3) - hp*dpth(3))

        spec = ir_spec_of('gc_rates_boozer')
        spec%args = words('pph mu ro0 torflux aphi daphi btheta dbtheta bphi dbphi '// &
                          'bmod dbmod_r dbmod_theta dbmod_phi')
        spec%outputs = words('rdot thdot phdot pphdot')
        do i = 1, 4
            call k%assign(chars(spec%outputs(i)), fold_numbers(rates(i)))
        end do
       sources = emit(k, spec, [TARGET_FORTRAN_OPENACC], chain=c, share_products=.true.)
        open (newunit=unit, file=trim(output_dir)//'/gc_rates_boozer.inc', &
              status='replace', action='write')
        first_in_file = .true.
        call write_source(unit, chars(sources(1)))
        close (unit)
    end subroutine emit_rates_boozer

    !> CUDA device kernels of the explicit-implicit Euler step on the quintic
    !> Boozer splines (simple_cuda_euler.cu): the spline cell polynomials, and
    !> the Newton residual, Jacobian and the quantities of the extrapolated
    !> angle advance from the raw spline values. A_phi is a spline in
    !> s = sigma r, B_vartheta, B_varphi and |B| are splines in rho = sqrt(s);
    !> sigma = -1 is the axis continuation r < 0 of eval_field_booz.
    subroutine emit_cuda_euler1_boozer(output_dir)
        character(*), intent(in) :: output_dir
        type(chain_t) :: c
        type(kernel_t) :: k
        type(stage_t) :: q
        type(expr_t), allocatable :: splines(:)
        type(expr_t) :: dt, pthold, pph_old
        type(expr_t) :: dh(3), dpth(3), res(2), roots(21)
        type(str_t), allocatable :: inputs(:), args(:), outputs(:)
        integer :: i, unit

        call new_kernel()
        dt = sym('dt')
        pthold = sym('pthold')
        pph_old = sym('pph_old')
        call boozer_chain(c, q, splines)
        do i = 1, 3
            dh(i) = c%d(q%H, i)
            dpth(i) = c%d(q%pth, i)
        end do
        res = euler1_residual(q%pth, dh, dpth, sym('pph'), pph_old, pthold, dt)
        roots = [res(1), res(2), c%d(res(1), 1), c%d(res(2), 1), c%d(res(1), 4), &
                 c%d(res(2), 4), q%pth, dpth(1), c%d(q%pth, 4), dh(1), c%d(dh(1), 1), &
                 c%d(dh(1), 4), c%d(dpth(1), 1), c%d(dpth(1), 4), q%vpar, &
                 c%d(q%vpar, 1), c%d(q%vpar, 4), q%hth, c%d(q%hth, 1), q%hph, &
                 c%d(q%hph, 1)]

        ! The values and radial-mixed partials of each spline are inputs
        ! <name>, <name>_r, <name>_t, <name>_p, <name>_rr, <name>_rt, <name>_rp.
        inputs = spline_inputs(splines, 'boozer', .true., 2)
        outputs = [words('fvec1 fvec2 jac11 jac21 jac12 jac22'), aux_names()]
        do i = 1, size(roots)
            call k%assign(chars(outputs(i)), fold_numbers(roots(i)))
        end do

        open (newunit=unit, file=trim(output_dir)//'/cuda_euler1_boozer.cuh', &
              status='replace', action='write')
        first_in_file = .true.
        write (unit, '(a)') '// Generated by gen/generate_orbit_systems.f90. '// &
            'Do not edit.'
        write (unit, '(a)') '#pragma once'
        call emit_cuda_spline_leaves(unit)
        args = [words('r th ph pph sigma mu ro0 torflux dt pthold pph_old'), inputs]
        call emit_cuda(unit, 'euler1_boozer_system', k, args, outputs, c)
        call emit_cuda_euler1_advance(unit)
        close (unit)
    end subroutine emit_cuda_euler1_boozer

    !> Field quantities at the state (r, th, ph, pph) from the Boozer splines
    !> A_phi(s), B_vartheta(rho), B_varphi(rho) and |B|(rho, th, ph), returned
    !> in this order in `splines`.
    subroutine boozer_chain(c, q, splines)
        type(chain_t), intent(inout) :: c
        type(stage_t), intent(out) :: q
        type(expr_t), allocatable, intent(out) :: splines(:)
        type(expr_t) :: x(4), s, rho

        x = [sym('r'), sym('th'), sym('ph'), sym('pph')]
        call c%init(x)
        s = c%let('s', sym('sigma')*x(1))
        rho = c%let('rho', sqrt(s))
        splines = [func('aphi', [s]), func('bth', [rho]), func('bph', [rho]), &
                   func('bmod', [rho, x(2), x(3)])]
        q%hth = c%let('hth', splines(2)/splines(4))
        q%hph = c%let('hph', splines(3)/splines(4))
        call gc_quantities(c, x(4), splines(1), sym('torflux')*s, q%hth, q%hph, &
                           splines(4), num(0), sym('mu'), sym('ro0'), q%vpar, q%H, &
                           q%pth)
    end subroutine boozer_chain

    !> Field quantities at the state (r, th, ph, pph) in canonical flux coordinates
    !> from the splines A_phi(s) and sqrt(g), B_theta, B_phi (rho, th, ph), returned
    !> in this order in `splines`. The derivative of A_phi enters through
    !> B**2 = (A_theta' B_phi - A_phi' B_theta)/sqrt(g).
    subroutine flux_chain(c, q, splines)
        type(chain_t), intent(inout) :: c
        type(stage_t), intent(out) :: q
        type(expr_t), allocatable, intent(out) :: splines(:)
        type(expr_t) :: x(4), s, rho, bmod

        x = [sym('r'), sym('th'), sym('ph'), sym('pph')]
        call c%init(x)
        s = c%let('s', sym('sigma')*x(1))
        rho = c%let('rho', sqrt(s))
        splines = [func('aphi', [s]), func('sqg', [rho, x(2), x(3)]), &
                   func('bth', [rho, x(2), x(3)]), func('bph', [rho, x(2), x(3)])]
        bmod = c%let('bmod', sqrt((sym('torflux')*splines(4) &
                                   - diff(splines(1), s)*splines(3))/splines(2)))
        q%hth = c%let('hth', splines(3)/bmod)
        q%hph = c%let('hph', splines(4)/bmod)
        call gc_quantities(c, x(4), splines(1), sym('torflux')*s, q%hth, q%hph, &
                           bmod, num(0), sym('mu'), sym('ro0'), q%vpar, q%H, q%pth)
    end subroutine flux_chain

    !> Field quantities at the state (r, th, ph, pph) in canonical coordinates with
    !> A_r = h_r = 0 from the splines A_theta, A_phi, h_theta, h_phi and |B| of
    !> (r, th, ph), returned in this order in `splines`.
    subroutine canonical_chain(c, q, splines)
        type(chain_t), intent(inout) :: c
        type(stage_t), intent(out) :: q
        type(expr_t), allocatable, intent(out) :: splines(:)
        type(expr_t) :: x(4)

        x = [sym('r'), sym('th'), sym('ph'), sym('pph')]
        call c%init(x)
        splines = [func('ath', x(1:3)), func('aphi', x(1:3)), func('hth', x(1:3)), &
                   func('hph', x(1:3)), func('bmod', x(1:3))]
        q%hth = splines(3)
        q%hph = splines(4)
        call gc_quantities(c, x(4), splines(2), splines(1), q%hth, q%hph, splines(5), &
                           num(0), sym('mu'), sym('ro0'), q%vpar, q%H, q%pth)
    end subroutine canonical_chain

    subroutine field_chain(field, c, q, splines)
        character(*), intent(in) :: field
        type(chain_t), intent(inout) :: c
        type(stage_t), intent(out) :: q
        type(expr_t), allocatable, intent(out) :: splines(:)

        select case (field)
        case ('boozer')
            call boozer_chain(c, q, splines)
        case ('flux')
            call flux_chain(c, q, splines)
        case ('canonical')
            call canonical_chain(c, q, splines)
        case default
            error stop 'field_chain: unknown field'
        end select
    end subroutine field_chain

    !> Bind the splines of field_chain to the input names <name>, <name>_r,
    !> <name>_t, ... of their partials up to `order` and return those names.
    !> `radial` keeps only the second derivatives with a radial index. In flux
    !> coordinates A_phi enters differentiated and needs one order more.
    function spline_inputs(splines, field, radial, order) result(inputs)
        type(expr_t), intent(in) :: splines(:)
        character(*), intent(in) :: field
        logical, intent(in) :: radial
        integer, intent(in) :: order
        type(str_t), allocatable :: inputs(:)
        character(4), allocatable :: names(:)
        type(jet_names_t) :: partial_names
        type(derivative_set_t) :: set
        integer :: i

        names = ['aphi', 'bth ', 'bph ', 'bmod']
        if (field == 'flux') names = ['aphi', 'sqg ', 'bth ', 'bph ']
        if (field == 'canonical') names = ['ath ', 'aphi', 'hth ', 'hph ', 'bmod']
        allocate (inputs(0))
        do i = 1, size(names)
            set = partials(splines(i)%nargs(), order)
            if (field == 'flux' .and. i == 1) set = partials(1, order + 1)
            if (radial) set = radial_mixed(splines(i)%nargs())
            partial_names = suffixed(trim(names(i)), ['r', 't', 'p'])
            call bind(splines(i), partial_names, set)
            inputs = [inputs, partial_names%all(set)]
        end do
    end function spline_inputs

    !> The midpoint step in the coordinates of `field` for the CPU and the GPU: the
    !> 4-equation system of emit_midpoint, whose unknowns are r at the midpoint and theta,
    !> phi and p_phi at the end point, with its Jacobian and without, and p_theta with its
    !> gradient. Every input is a value at the midpoint, dth, dph and dpph are the increments
    !> over the step. The form suits single precision. The caller forms the differences of large terms in
    !> double precision: gap = A_theta/ro0 - pthold at the midpoint, with its derivatives,
    !> and p_phi - A_phi/ro0, passed as pph with aphi = 0. dpth is p_theta - pthold.
    subroutine emit_shared_midpoint(output_dir, field)
        character(*), intent(in) :: output_dir, field
        type(chain_t) :: c
        type(kernel_t) :: system, residual, settled
        type(stage_t) :: q
        type(stage_t) :: from_start
        type(expr_t), allocatable :: splines(:)
        type(expr_t) :: dh(3), dpth(3), dz(3), res(4), entry, gap, dr, bmod
        type(str_t), allocatable :: args(:), outputs(:), entries(:), inputs(:)
        integer :: i, j, unit

        call new_kernel()
        call field_chain(field, c, q, splines)
        dz = [sym('dth'), sym('dph'), sym('dpph')]
        do i = 1, 3
            dh(i) = c%d(q%H, i)
            dpth(i) = c%d(q%pth, i)
        end do
        if (field == 'canonical') then
            gap = func('gap', [sym('r'), sym('th'), sym('ph')])
            args = words('pph mu ro0 dt gap gap_r gap_t gap_p dth dph dpph')
        else
            gap = func('gap', [sym('r')])
            args = words('r pph sigma mu ro0 torflux dt gap gap_r dth dph dpph')
        end if
        call bind(gap, suffixed('gap', ['r', 't', 'p']), partials(gap%nargs(), 1))
        from_start = q
        from_start%pth = q%hth*q%vpar + gap
        res = midpoint_residual(from_start, dh, dpth, dz)
        inputs = spline_inputs(splines, field, .false., 2)
        outputs = words('fvec1 fvec2 fvec3 fvec4 dpth dpth_r dpth_t dpth_p dpth_pph')
        do i = 1, 4
            call system%assign('fvec'//itoa(i), fold_numbers(res(i)))
            call residual%assign('fvec'//itoa(i), fold_numbers(res(i)))
        end do
        do i = 5, 9
            entry = from_start%pth
            if (i > 5) entry = c%d(q%pth, i - 5)
            call system%assign(chars(outputs(i)), fold_numbers(entry))
            call residual%assign(chars(outputs(i)), fold_numbers(entry))
        end do
        allocate (entries(0))
        do j = 1, 4
            do i = 1, 4
                entry = c%d(res(i), j)
                if (j > 1) entry = num(1)/num(2)*entry + diff(res(i), dz(j - 1))
                entries = [entries, str('jac'//itoa(i)//itoa(j))]
                call system%assign(chars(entries(size(entries))), fold_numbers(entry))
            end do
        end do
        call system%substitute([sym('pthold')], [num(0)])
        call residual%substitute([sym('pthold')], [num(0)])

        ! The state at the radius that p_theta decides, one Newton step from r.
        bmod = diff(q%H, sym('mu'))
        dr = -from_start%pth/c%d(q%pth, 1)
        call settled%assign('dr', fold_numbers(dr))
        call settled%assign('vpar_end', fold_numbers(q%vpar + c%d(q%vpar, 1)*dr))
        call settled%assign('hth_end', fold_numbers(q%hth + c%d(q%hth, 1)*dr))
        call settled%assign('hph_end', fold_numbers(q%hph + c%d(q%hph, 1)*dr))
        call settled%assign('bmod_end', fold_numbers(bmod + c%d(bmod, 1)*dr))

        open (newunit=unit, file=trim(output_dir)//'/midpoint_'//field//'.h', &
              status='replace', action='write')
        first_in_file = .true.
        write (unit, '(a)') '// Generated by gen/generate_orbit_systems.f90. '// &
            'Do not edit.'
        write (unit, '(a)') '#pragma once'
        call emit_cuda(unit, 'midpoint_'//field//'_step_system', system, &
                       [args, inputs], [outputs, entries], c, shared=.true.)
        inputs = spline_inputs(splines, field, .false., 1)
        call emit_cuda(unit, 'midpoint_'//field//'_step_residual', residual, &
                       [args, inputs], outputs, c, shared=.true.)
        call emit_cuda(unit, 'midpoint_'//field//'_settled', settled, &
                     [args, inputs], words('dr vpar_end hth_end hph_end bmod_end'), c, &
                       shared=.true.)
        close (unit)
        call add_midpoint_formula(field, 'step_system', system, &
                                  [args, spline_inputs(splines, field, .false., 2)], &
                                  [outputs, entries], c)
        call add_midpoint_formula(field, 'step_residual', residual, [args, inputs], &
                                  outputs, c)
        call add_midpoint_formula(field, 'settled', settled, [args, inputs], &
                                  words('dr vpar_end hth_end hph_end bmod_end'), c)
    end subroutine emit_shared_midpoint

    !> CUDA device kernels of the explicit step in single precision: the
    !> guiding-centre rates with v_par, H and h_phi, by which the step restores the
    !> energy. The caller forms p_phi - A_phi/ro0 in double precision and passes it
    !> as pph with aphi = 0.
    subroutine emit_cuda_rates(output_dir, field)
        character(*), intent(in) :: output_dir, field
        type(chain_t) :: c
        type(kernel_t) :: k
        type(stage_t) :: q
        type(expr_t), allocatable :: splines(:)
        type(expr_t) :: dh(3), dpth(3), rates(4)
        type(str_t), allocatable :: inputs(:)
        integer :: i, unit

        call new_kernel()
        call field_chain(field, c, q, splines)
        do i = 1, 3
            dh(i) = c%d(q%H, i)
            dpth(i) = c%d(q%pth, i)
        end do
        rates = gc_rates(q, dh, dpth)
        inputs = spline_inputs(splines, field, .false., 1)
        do i = 1, 4
            call k%assign('zdot'//itoa(i), fold_numbers(rates(i)))
        end do
        call k%assign('vpar_out', q%vpar)
        call k%assign('h_out', q%H)
        call k%assign('hph_out', q%hph)

        open (newunit=unit, file=trim(output_dir)//'/cuda_rates_'//field//'.cuh', &
              status='replace', action='write')
        first_in_file = .true.
        write (unit, '(a)') '// Generated by gen/generate_orbit_systems.f90. '// &
            'Do not edit.'
        write (unit, '(a)') '#pragma once'
        call emit_cuda(unit, 'gc_rates_'//field//'_real32', k, &
                       [words('r pph sigma mu ro0 torflux'), inputs], &
                       words('zdot1 zdot2 zdot3 zdot4 vpar_out h_out hph_out'), c, &
                       PRECISION_REAL32)
        close (unit)
    end subroutine emit_cuda_rates

    !> CUDA device kernels of the explicit step in single precision for the state
    !> (x1, x2, x3, v_par) in any coordinates. The guiding-centre equations need only the
    !> covariant components of A and of the field direction h, |B| and their first
    !> derivatives, here <name>_<j> for the derivative by x_j. With
    !> B*^i = eps_ijk d_j(A_k/ro0 + v_par h_k),
    !>   dx^i/dt = (v_par B*^i + eps_ijk h_j mu d_k B)/(h.B*),
    !>   dv_par/dt = -mu B*^i d_i B/(h.B*).
    !> `canonical` has A_1 = h_1 = 0.
    subroutine emit_cuda_rates_covariant(output_dir)
        character(*), intent(in) :: output_dir
        integer :: unit

        open (newunit=unit, file=trim(output_dir)//'/cuda_rates_covariant.cuh', &
              status='replace', action='write')
        first_in_file = .true.
        write (unit, '(a)') '// Generated by gen/generate_orbit_systems.f90. '// &
            'Do not edit.'
        write (unit, '(a)') '#pragma once'
        call emit_covariant(unit, 'gc_rates_canonical_covariant_real32', 2)
        call emit_covariant(unit, 'gc_rates_covariant_real32', 1)
        close (unit)
    end subroutine emit_cuda_rates_covariant

    !> The components of A and h below `first` vanish.
    subroutine emit_covariant(unit, name, first)
        integer, intent(in) :: unit, first
        character(*), intent(in) :: name
        type(kernel_t) :: k
        type(expr_t) :: a(3, 3), h(3), dh(3, 3), db(3), v, mu, bstar(3), drift(3), &
                        parallel, force
        type(str_t), allocatable :: args(:)
        integer :: i, j, l, m

        call new_kernel()
        v = sym('vpar')
        mu = sym('mu')
        args = words('vpar mu ro0 b')
        h = num(0)
        a = num(0)
        dh = num(0)
        do i = first, 3
            call add_argument(args, 'h'//itoa(i), h(i))
            do j = 1, 3
                if (i == j) cycle
                call add_argument(args, 'a'//itoa(i)//'_'//itoa(j), a(j, i))
                call add_argument(args, 'h'//itoa(i)//'_'//itoa(j), dh(j, i))
            end do
        end do
        do i = 1, 3
            call add_argument(args, 'b_'//itoa(i), db(i))
        end do
        parallel = num(0)
        force = num(0)
        do i = 1, 3
            l = modulo(i, 3) + 1
            m = modulo(i + 1, 3) + 1
            bstar(i) = (a(l, m) - a(m, l))/sym('ro0') + v*(dh(l, m) - dh(m, l))
            drift(i) = mu*(h(l)*db(m) - h(m)*db(l))
            parallel = parallel + h(i)*bstar(i)
            force = force - mu*bstar(i)*db(i)
        end do
        do i = 1, 3
            call k%assign('zdot'//itoa(i), &
                          fold_numbers((v*bstar(i) + drift(i))/parallel))
        end do
        call k%assign('zdot4', fold_numbers(force/parallel))
        call k%assign('h_out', v**2/2 + mu*sym('b'))
        call emit_cuda(unit, name, k, args, words('zdot1 zdot2 zdot3 zdot4 h_out'), &
                       precision=PRECISION_REAL32)
    end subroutine emit_covariant

    subroutine add_argument(args, text, e)
        type(str_t), allocatable, intent(inout) :: args(:)
        character(*), intent(in) :: text
        type(expr_t), intent(out) :: e

        args = [args, str(text)]
        e = sym(text)
    end subroutine add_argument

    !> Kernels for the splines of the single-precision steps:
    !> the quintic B-spline weights of a uniform cell with 0 <= t <= 1 and their two
    !> derivatives, the cubic ones and their first derivatives, and the increment of a quintic cell polynomial over its value at
    !> x = 0 with the first three derivatives.
    !> The guiding-centre collision operator for SIMPLE_KERNEL (simd_vector.h, CUDA and
    !> double precision). derive_collision_operator.f90 proves the rates from the
    !> Rosenbluth potentials.
    subroutine emit_shared_collisions(output_dir)
        character(*), intent(in) :: output_dir
        integer, parameter :: TERMS = 17  ! exact to double precision for x <= 1
        type(kernel_t) :: series, closed, logarithm, rates, kick
        type(expr_t) :: c(0:TERMS), x, x2, gauss, g, f, df, a, velrat, h, lam, perp
        type(expr_t) :: along, first, second, factorial
        integer :: k, unit

        call new_kernel()
        x = sym('x')
        x2 = sym('x2')
        gauss = sym('gauss')  ! exp(-x**2)/sqrt(pi)

        ! g(x) = erf(x)/x**3 - 2 gauss/x**2, which cancels for small x.
        factorial = num(1)
        do k = 0, TERMS
            if (k > 0) factorial = factorial*num(k)
            c(k) = num(4*(-1)**k)/(num(2*k + 3)*factorial)
        end do
        call series%assign('g', sym('inv_sqrt_pi')*horner(c, x2))
        call closed%assign('g', (sym('erf_x')/x - 2*gauss)/x**2)

        ! Coulomb logarithm relative to that at p = 1, and its derivative in p. share is 1
        ! where the classical and 1/2 where the quantum impact parameter is the larger one.
        velrat = sym('velrat')
       call logarithm%assign('f', num(1) + (sym('share')*sym('log_q') - sym('offset')) &
                              *sym('inv_clog'))
        call logarithm%assign('df', 2*sym('share')*sym('p')*velrat**2/(1 + x2) &
                              *sym('inv_clog'))

        f = sym('f')
        df = sym('df')
        g = sym('g')
        a = sym('strength')
        call rates%assign('dpar', a*f*g)
        call rates%assign('dperp', a*f*((x2 - num(1)/num(2))*g + 2*gauss))
        call rates%assign('drift', a*g*(df - 2*f*sym('p')*(velrat**2 + sym('enrat'))))

        ! The velocity p (lam, perp, 0) relative to the field line gets the increment
        ! `along` in its direction and first, second across it.
        lam = sym('lam')
        perp = sym('perp')
        h = sym('h')
        along = sym('drift')*h + sqrt(2*sym('dpar')*h)*sym('n1')
        first = sqrt(2*sym('dperp')*h)*sym('n2')
        second = sqrt(2*sym('dperp')*h)*sym('n3')
        call kick%assign('along', along)
        call kick%assign('across1', first)
        call kick%assign('across2', second)
        call kick%assign('dp2', along*(2*sym('p') + along) + first**2 + second**2)
        call kick%assign('dparallel', lam*along - perp*first)

        open (newunit=unit, file=trim(output_dir)//'/collisions.h', &
              status='replace', action='write')
        first_in_file = .true.
        write (unit, '(a)') '// Generated by gen/generate_orbit_systems.f90. '// &
            'Do not edit.'
        write (unit, '(a)') '#pragma once'
        call emit_cuda(unit, 'chandrasekhar_series', series, words('x2 inv_sqrt_pi'), &
                       words('g'), shared=.true.)
        call emit_cuda(unit, 'chandrasekhar_closed', closed, words('x erf_x gauss'), &
                       words('g'), shared=.true.)
        call emit_cuda(unit, 'coulomb_logarithm', logarithm, &
                      words('p x2 velrat log_q share offset inv_clog'), words('f df'), &
                       shared=.true.)
        call emit_cuda(unit, 'collision_rates', rates, &
                       words('p x2 g gauss strength velrat enrat f df'), &
                       words('dpar dperp drift'), shared=.true.)
        call emit_cuda(unit, 'collision_kick', kick, &
                       words('p lam perp dpar dperp drift h n1 n2 n3'), &
                       words('along across1 across2 dp2 dparallel'), shared=.true.)
        close (unit)
        call add_scalar_formula('chandrasekhar_series', series, 'x2 inv_sqrt_pi', 'g')
        call add_scalar_formula('chandrasekhar_closed', closed, 'x erf_x gauss', 'g')
        call add_scalar_formula('coulomb_logarithm', logarithm, &
                                'p x2 velrat log_q share offset inv_clog', 'f df')
        call add_scalar_formula('collision_rates', rates, &
                                'p x2 g gauss strength velrat enrat f df', &
                                'dpar dperp drift')
        call add_scalar_formula('collision_kick', kick, &
                                'p lam perp dpar dperp drift h n1 n2 n3', &
                                'along across1 across2 dp2 dparallel')
    end subroutine emit_shared_collisions

    subroutine emit_shared_quintic(output_dir)
        character(*), intent(in) :: output_dir
        type(kernel_t) :: weights, curvature, cubic, unused, profile, values, slopes
        type(expr_t) :: c(0:5)
        integer :: unit

        call new_kernel()
        call bspline_weights(5, weights, curvature)
        call bspline_weights(5, slopes, unused, values)
        call bspline_weights(3, cubic, unused)
        c = [num(0), sym('c1'), sym('c2'), sym('c3'), sym('c4'), sym('c5')]
        call profile%assign('dy', horner(c, sym('x')))
        call profile%assign('y_r', horner(derivative(c), sym('x')))
        call profile%assign('y_rr', horner(derivative(derivative(c)), sym('x')))
        call profile%assign('y_rrr', &
                            horner(derivative(derivative(derivative(c))), sym('x')))

        open (newunit=unit, file=trim(output_dir)//'/quintic.h', &
              status='replace', action='write')
        first_in_file = .true.
        write (unit, '(a)') '// Generated by gen/generate_orbit_systems.f90. '// &
            'Do not edit.'
        write (unit, '(a)') '#pragma once'
        call emit_cuda(unit, 'bspline5_weights', weights, words('t'), &
                       [words('w0 w1 w2 w3 w4 w5'), words('d0 d1 d2 d3 d4 d5')], &
                       shared=.true.)
        call emit_cuda(unit, 'bspline5_curvatures', curvature, words('t'), &
                       words('e0 e1 e2 e3 e4 e5'), shared=.true.)
        call emit_cuda(unit, 'bspline3_weights', cubic, words('t'), &
                       [words('w0 w1 w2 w3'), words('d0 d1 d2 d3')], shared=.true.)
        call emit_cuda(unit, 'quintic_profile', profile, &
                       words('x c1 c2 c3 c4 c5'), words('dy y_r y_rr y_rrr'), &
                       shared=.true.)
        close (unit)
        call add_formula('bspline5_weights', weights, words('t'), &
                         [words('w0 w1 w2 w3 w4 w5'), words('d0 d1 d2 d3 d4 d5')], &
                         't, w, d', ['real(wp), intent(in) :: t          ', &
                                     'real(wp), intent(out) :: w(6), d(6)'], &
                         [numbered('w', 0, 5), numbered('d', 0, 5)], &
                         [elements('w', 6), elements('d', 6)])
        call add_formula('bspline5_curvatures', curvature, words('t'), &
                         words('e0 e1 e2 e3 e4 e5'), 't, e', &
                         ['real(wp), intent(in) :: t    ', &
                          'real(wp), intent(out) :: e(6)'], &
                         numbered('e', 0, 5), elements('e', 6))
        call add_formula('quintic_profile', profile, words('x c1 c2 c3 c4 c5'), &
                         words('dy y_r y_rr y_rrr'), 'x, c, dy, y', &
                         ['real(wp), intent(in) :: x, c(5)  ', &
                          'real(wp), intent(out) :: dy, y(3)'], &
                         [numbered('c', 1, 5), words('y_r y_rr y_rrr')], &
                         [elements('c', 5), elements('y', 3)])
        call add_formula('bspline5_values_dp', values, words('t'), &
                         words('w0 w1 w2 w3 w4 w5'), 't, w', &
                         ['real(dp), intent(in) :: t    ', &
                          'real(dp), intent(out) :: w(6)'], &
                         numbered('w', 0, 5), elements('w', 6), 'dp')
    end subroutine emit_shared_quintic

    !> Weights B_0 ... B_n of the B-splines of degree n on a uniform cell, their
    !> derivatives d_i and second derivatives e_i.
    !> `values` gets the weights without their derivatives.
    subroutine bspline_weights(n, weights, curvature, values)
        integer, intent(in) :: n
        type(kernel_t), intent(inout) :: weights, curvature
        type(kernel_t), intent(inout), optional :: values
        type(expr_t) :: c(0:n)
        integer :: i, j, p, total

        do i = 0, n
            ! B_i(t) = sum_j (-1)**j binomial(n + 1, j) (t + n - i - j)**n/n! over the
            ! nonnegative bases, expanded in powers of t.
            do p = 0, n
                total = 0
                do j = 0, n - i
                    total = total + (-1)**j*binomial(n + 1, j)*(n - i - j)**(n - p)
                end do
                c(p) = num(total*binomial(n, p))/num(product([(j, j=1, n)]))
            end do
            call weights%assign('w'//itoa(i), horner(c, sym('t')))
            if (present(values)) call values%assign('w'//itoa(i), horner(c, sym('t')))
            call weights%assign('d'//itoa(i), horner(derivative(c), sym('t')))
            call curvature%assign('e'//itoa(i), &
                                  horner(derivative(derivative(c)), sym('t')))
        end do
    end subroutine bspline_weights

    pure integer function binomial(n, k)
        integer, intent(in) :: n, k
        integer :: i

        binomial = 1
        do i = 1, k
            binomial = binomial*(n - k + i)/i
        end do
    end function binomial

    function horner(c, x) result(p)
        type(expr_t), intent(in) :: c(0:), x
        type(expr_t) :: p
        integer :: i

        p = c(ubound(c, 1))
        do i = ubound(c, 1) - 1, 0, -1
            p = c(i) + x*p
        end do
        p = fold_numbers(p)
    end function horner

    !> Coefficients of the derivative of sum_i c(i) x**i.
    function derivative(c) result(dc)
        type(expr_t), intent(in) :: c(0:)
        type(expr_t) :: dc(0:ubound(c, 1) - 1)
        integer :: i

        do i = 1, ubound(c, 1)
            dc(i - 1) = num(i)*c(i)
        end do
    end function derivative

    !> After convergence the CUDA step moves p_theta and the field quantities
    !> of the last Newton evaluation to the converged (r, p_phi) to first order,
    !> as sympl_euler1_extrapolate_field, and advances the angles, as
    !> sympl_euler1_advance_angles. The Fortran CPU step keeps its own copy
    !> because a different rounding changes the golden-record orbits.
    !> The field quantities that euler1_boozer_system returns after its
    !> residual and Jacobian and euler1_boozer_advance reads.
    function aux_names() result(names)
        type(str_t), allocatable :: names(:)
        names = [words('pth dpth_r dpth_p dh_r d2h_rr d2h_rp d2pth_rr d2pth_rp'), &
                 words('vpar dvpar_r dvpar_p hth dhth_r hph dhph_r')]
    end function aux_names

    function named(name) result(e)
        character(*), intent(in) :: name
        type(expr_t) :: e
        e = sym(name)
    end function named

    subroutine emit_cuda_euler1_advance(unit)
        integer, intent(in) :: unit
        type(expr_t) :: dr, dp, pth, dh1, dpth1, vpar, hth, hph, hp
        type(kernel_t) :: advance

        dr = named('dr')
        dp = named('dp')
        pth = named('pth') + named('dpth_r')*dr + named('dpth_p')*dp
        dh1 = named('dh_r') + named('d2h_rr')*dr + named('d2h_rp')*dp
        dpth1 = named('dpth_r') + named('d2pth_rr')*dr + named('d2pth_rp')*dp
        vpar = named('vpar') + named('dvpar_r')*dr + named('dvpar_p')*dp
        hth = named('hth') + named('dhth_r')*dr
        hph = named('hph') + named('dhph_r')*dr
        hp = dh1/dpth1
        call advance%assign('pth_new', pth)
        call advance%assign('z2_new', named('z2') + named('dt')*hp)
        call advance%assign('z3_new', named('z3') + named('dt')*(vpar - hp*hth)/hph)
        call emit_cuda(unit, 'euler1_boozer_advance', advance, &
                       [words('dr dp dt z2 z3'), aux_names()], &
                       words('pth_new z2_new z3_new'))
    end subroutine emit_cuda_euler1_advance

    !> FortGen Horner cell kernels of the libneo quintic batch splines, with
    !> libneo's coefficient layout: |B| value, gradient and the three
    !> second derivatives with a radial index; 1D value and two derivatives
    !> for one and two quantities.
    subroutine emit_cuda_spline_leaves(unit)
        integer, intent(in) :: unit

        call emit_spline_leaf(unit, 'spline3d_o555_rmix_nq1', radial_mixed(3), &
                              [5, 5, 5], 1)
        call emit_spline_leaf(unit, 'spline1d_o5_d2_nq1', partials(1, 2), [5, 0, 0], 1)
        call emit_spline_leaf(unit, 'spline1d_o5_d2_nq2', partials(1, 2), [5, 0, 0], 2)
    end subroutine emit_cuda_spline_leaves

    subroutine emit_spline_leaf(unit, name, derivatives, degree, nq)
        integer, intent(in) :: unit, degree(3), nq
        character(*), intent(in) :: name
        type(derivative_set_t), intent(in) :: derivatives
        type(horner_kernel_spec_t) :: spec

        spec%target = HORNER_CUDA
        spec%name = fg_str(name)
        spec%derivatives = derivatives
        spec%degree = degree
        spec%nq = nq
        call emit_horner(unit, spec)
    end subroutine emit_spline_leaf

    subroutine emit_horner(unit, spec)
        integer, intent(in) :: unit
        type(horner_kernel_spec_t), intent(in) :: spec
        character(:), allocatable :: source, message
        logical :: ok

        source = fg_chars(emit_horner_kernel(spec, ok, message))
        if (.not. ok) then
            print *, 'Horner emission failed: ', message
            error stop 1
        end if
        call write_source(unit, source)
    end subroutine emit_horner

    !> `shared` emits templates over the real type for the CUDA and the vectorised CPU
    !> tracer.
    subroutine emit_cuda(unit, name, k, args, outputs, c, precision, shared)
        integer, intent(in) :: unit
        character(*), intent(in) :: name
        type(kernel_t), intent(in) :: k
        type(str_t), intent(in) :: args(:), outputs(:)
        type(chain_t), intent(in), optional :: c
        integer, intent(in), optional :: precision
        logical, intent(in), optional :: shared
        type(kernel_emit_spec_t) :: spec
        type(str_t), allocatable :: sources(:)

        spec = ir_spec_of(name)
        if (present(precision)) spec%precision = precision
        spec%policy%small_power_limit = 5
        spec%args = args
        spec%outputs = outputs
        sources = emit(k, spec, [TARGET_CUDA], chain=c, share_products=.true.)
        if (present(shared)) then
            call write_source(unit, as_template(chars(sources(1)), name))
        else
            call write_source(unit, chars(sources(1)))
        end if
    end subroutine emit_cuda

    !> A midpoint kernel as a procedure with arrays: d are the increments, da and db the
    !> derivatives of the profiles, y, dy and d2y those of the splines in three
    !> dimensions, fv, grad and jac the results.
    subroutine add_midpoint_formula(field, name, k, args, outputs, c)
        character(*), intent(in) :: field, name
        type(kernel_t), intent(in) :: k
        type(str_t), intent(in) :: args(:), outputs(:)
        type(chain_t), intent(in) :: c
        type(str_t), allocatable :: from(:), to(:), quantity(:)
        character(:), allocatable :: dummies, last, size_of_y
        character(96) :: declarations(4)
        character(3), parameter :: PARTIAL(9) = &
                         ['_r ', '_t ', '_p ', '_rr', '_rt', '_rp', '_tt', '_tp', '_pp']
        integer :: i, j, first
        logical :: second

        second = name == 'step_system'
        from = [words('dth dph dpph'), numbered('fvec', 1, 4), &
                words('dpth_r dpth_t dpth_p dpth_pph'), &
                words('jac11 jac21 jac31 jac41 jac12 jac22 jac32 jac42'), &
                words('jac13 jac23 jac33 jac43 jac14 jac24 jac34 jac44')]
        to = [elements('d', 3), elements('fv', 4), elements('grad', 4), &
              [(str(indexed('jac', modulo(i, 4) + 1, i/4 + 1)), i=0, 15)]]
        last = ''
        if (second) last = 'd2y, '
        declarations(2) = 'real(wp), intent(out) :: fv(4), dpth, grad(4)'
        if (second) declarations(2) = trim(declarations(2))//', jac(4, 4)'
        first = 1
        select case (field)
        case ('boozer')
          dummies = 'r, pph, sigma, mu, ro0, torflux, dt, gap, gap_r, d, aphi, da, '// &
                      'b, db, y, dy, '//last
            declarations(1) = 'real(wp), intent(in) :: r, pph, sigma, mu, ro0, '// &
                              'torflux, dt, gap, gap_r, d(3), aphi'
            declarations(3) = 'real(wp), intent(in) :: da(3), b(2), db(3, 2)'
            size_of_y = 'y, dy(3), d2y(6)'
            from = [from, words('aphi_r aphi_rr bth bph bth_r bth_rr bph_r bph_rr'), &
                    words('bmod bmod_r bmod_t bmod_p bmod_rr bmod_rt'), &
                    words('bmod_rp bmod_tt bmod_tp bmod_pp')]
            to = [to, elements('da', 2), elements('b', 2), &
                  words('db(1,1) db(2,1) db(1,2) db(2,2) y'), elements('dy', 3), &
                  elements('d2y', 6)]
            quantity = [str('')]
            first = 2
        case ('flux')
          dummies = 'r, pph, sigma, mu, ro0, torflux, dt, gap, gap_r, d, aphi, da, '// &
                      'y, dy, '//last
            declarations(1) = 'real(wp), intent(in) :: r, pph, sigma, mu, ro0, '// &
                              'torflux, dt, gap, gap_r, d(3), aphi'
            declarations(3) = 'real(wp), intent(in) :: da(3)'
            size_of_y = 'y(3), dy(3, 3), d2y(6, 3)'
            from = [from, words('aphi_r aphi_rr aphi_rrr')]
            to = [to, elements('da', 3)]
            quantity = words('sqg bth bph')
        case default
            dummies = 'pph, mu, ro0, dt, gap, dgap, d, zero, y, dy, '//last
        declarations(1) = 'real(wp), intent(in) :: pph, mu, ro0, dt, gap, dgap(3), '// &
                              'd(3), zero'
            declarations(3) = ''
            size_of_y = 'y(3), dy(3, 5), d2y(6, 5)'
            from = [from, words('gap_r gap_t gap_p ath aphi hth hph bmod')]
            to = [to, elements('dgap', 3), words('zero zero'), elements('y', 3)]
            quantity = words('ath aphi hth hph bmod')
        end select
        declarations(4) = 'real(wp), intent(in) :: '//size_of_y
        if (.not. second) declarations(4) = &
            declarations(4) (:index(declarations(4), ', d2y') - 1)
        do i = first, size(quantity)
            if (field == 'flux') then
                from = [from, quantity(i)]
                to = [to, str(indexed('y', i))]
            end if
            do j = 1, size(PARTIAL)
                from = [from, str(chars(quantity(i))//trim(PARTIAL(j)))]
                if (j <= 3) to = [to, str(indexed('dy', j, i))]
                if (j > 3) to = [to, str(indexed('d2y', j - 3, i))]
            end do
        end do
        if (name == 'settled') then
            declarations(2) = 'real(wp), intent(out) :: dr, vpar_end, hth_end, '// &
                              'hph_end, bmod_end'
            dummies = dummies//'dr, vpar_end, hth_end, hph_end, bmod_end'
        else
            dummies = dummies//'fv, dpth, grad'
        end if
        if (second) dummies = dummies//', jac'
        call add_formula('midpoint_'//field//'_'//name, k, args, outputs, dummies, &
                         declarations, from, to, chain=c)
    end subroutine add_midpoint_formula

    !> Append the kernel k with scalar arguments and outputs to `formulas`.
    subroutine add_scalar_formula(name, k, args, outputs)
        character(*), intent(in) :: name, args, outputs
        type(kernel_t), intent(in) :: k
        type(str_t) :: none(0)
        character(:), allocatable :: from, to
        character(96) :: declarations(2)

        from = replaced(args, ' ', ', ')
        to = replaced(outputs, ' ', ', ')
        declarations(1) = 'real(wp), intent(in) :: '//from
        declarations(2) = 'real(wp), intent(out) :: '//to
        call add_formula(name, k, words(args), words(outputs), &
                         from//', '//to, declarations, none, none)
    end subroutine add_scalar_formula

    !> Append the kernel k to `formulas` with the given dummy arguments, whose elements
    !> `to` stand for the names `from` of its arguments and outputs.
 subroutine add_formula(name, k, args, outputs, dummies, declarations, from, to, kind, &
                           chain)
        character(*), intent(in) :: name, dummies, declarations(:)
        type(kernel_t), intent(in) :: k
        type(str_t), intent(in) :: args(:), outputs(:), from(:), to(:)
        character(*), intent(in), optional :: kind
        type(chain_t), intent(in), optional :: chain
        type(kernel_emit_spec_t) :: spec
        type(str_t), allocatable :: sources(:)
        character(:), allocatable :: body, wp
        character(32) :: old(size(from)), new(size(to))
        integer :: i, first, last

        spec = ir_spec_of(name)
        spec%policy%small_power_limit = 5
        spec%args = args
        spec%outputs = outputs
       sources = emit(k, spec, [TARGET_FORTRAN_CPU], chain=chain, share_products=.true.)
        body = chars(sources(1))
        ! What follows the declarations of the arguments and outputs.
        first = index(body, 'intent(out)')
        do
            last = index(body(first:), new_line('a'))
            first = first + last
            if (body(first - 2:first - 2) /= '&') exit
        end do
        last = index(body, 'end subroutine') - 1
        do i = 1, size(from)
            old(i) = chars(from(i))
            new(i) = chars(to(i))
        end do
        wp = 'wp'
        if (present(kind)) wp = kind
        body = rename_identifiers(replaced(replaced(body(first:last), '(real64)', &
                                                   '('//wp//')'), '_real64', '_'//wp), &
                                  old, new)
        formulas = formulas//'pure subroutine '//name//'('//dummies//')'//new_line('a')
        do i = 1, size(declarations)
            if (len_trim(declarations(i)) > 0) &
                formulas = formulas//trim(declarations(i))//new_line('a')
        end do
        formulas = formulas//body//'end subroutine '//name//new_line('a')
    end subroutine add_formula

    !> base//first ... base//last
    function numbered(base, first, last) result(names)
        character(*), intent(in) :: base
        integer, intent(in) :: first, last
        type(str_t) :: names(last - first + 1)
        integer :: i

        do i = first, last
            names(i - first + 1) = str(base//itoa(i))
        end do
    end function numbered

    !> name(1) ... name(n)
    function elements(name, n) result(texts)
        character(*), intent(in) :: name
        integer, intent(in) :: n
        type(str_t) :: texts(n)
        integer :: i

        do i = 1, n
            texts(i) = str(indexed(name, i))
        end do
    end function elements

    !> The midpoint step of gen/orbit_gc_program.f90 with the formulas of this file for
    !> each kind of field.
    subroutine emit_steps(output_dir)
        character(*), intent(in) :: output_dir
        character(6), parameter :: KINDS(4) = ['boozer', 'flux  ', 'meiss ', 'albert']
        character(11), parameter :: STEPS(3) = ['double_step', 'gc_step    ', &
                                                'gc_kick    ']
        integer, parameter :: QUANTITIES(4) = [1, 3, 5, 5], POTENTIALS(4) = [0, 0, 2, 1]
        type(program_t) :: program
        type(instance_t) :: instance
        character(:), allocatable :: message, text, interfaces
        integer :: i, k, lanes, cuda, metal
        logical :: ok

        call parse_program(file_text('gen/orbit_gc_program.f90')//'module formulas'// &
                           new_line('a')//'contains'//new_line('a')//formulas, &
                           program, ok, message)
        if (.not. ok) call stop_with(message)
        open (newunit=lanes, file=trim(output_dir)//'/orbit_gc_lanes.inc', &
              status='replace', action='write')
        call emit_lanes_support(interfaces, text)
        write (lanes, '(a)') text
        open (newunit=cuda, file=trim(output_dir)//'/orbit_gc_lanes_head.inc', &
              status='replace', action='write')
        write (cuda, '(a)') interfaces
        close (cuda)
        open (newunit=cuda, file=trim(output_dir)//'/orbit_gc_steps.cuh', &
              status='replace', action='write')
        open (newunit=metal, file=trim(output_dir)//'/orbit_gc_steps.metal.h', &
              status='replace', action='write')
        instance%uniform = [fg_str('f'), fg_str('c')]
        instance%kinds = [fg_str('wp=sp')]
        call add_instance(program, instance, 'collide', '', [lanes, cuda, metal])
        do k = 1, size(KINDS)
            instance%bind = [fg_str('kind='//itoa(k - 1)), &
                             fg_str('nq='//itoa(QUANTITIES(k))), &
                             fg_str('np='//itoa(POTENTIALS(k)))]
            instance%external = [fg_str('double_step=double_step_'//trim(KINDS(k))), &
                                 fg_str('collide=collide')]
            do i = 1, size(STEPS)
                ! double_step first, which gc_step calls.
                instance%out_of_line = i == 1
                instance%kinds = [fg_str(trim(merge('wp=dp', 'wp=sp', i == 1)))]
                call add_instance(program, instance, trim(STEPS(i)), &
                                  '_'//trim(KINDS(k)), [lanes, cuda, metal])
            end do
        end do
        close (lanes)
        close (cuda)
        close (metal)
    end subroutine emit_steps

    !> Write the instance of `procedure` named procedure//suffix for the vector lanes, CUDA
    !> and Metal to units(1:3).
    subroutine add_instance(program, instance, procedure, suffix, units)
        type(program_t), intent(in) :: program
        type(instance_t), intent(inout) :: instance
        character(*), intent(in) :: procedure, suffix
        integer, intent(in) :: units(3)
        type(flat_t) :: flat
        character(:), allocatable :: source, message
        logical :: ok

        instance%procedure = fg_str(procedure)
        instance%name = fg_str(procedure//suffix)
        call flatten_program(program, instance, flat, ok, message)
        if (.not. ok) call stop_with(message)
        call emit_program_lanes(flat, source)
        write (units(1), '(a)') source
        call emit_program_device(flat, DEVICE_CUDA, source)
        write (units(2), '(a)') source
        call emit_program_device(flat, DEVICE_METAL, source)
        write (units(3), '(a)') source
    end subroutine add_instance

    subroutine stop_with(message)
        character(*), intent(in) :: message

        write (error_unit, '(a)') message
        error stop 1
    end subroutine stop_with

    function file_text(path) result(text)
        character(*), intent(in) :: path
        character(:), allocatable :: text
        integer :: unit, length

        open (newunit=unit, file=path, access='stream', form='unformatted', &
              status='old', action='read')
        inquire (unit, size=length)
        allocate (character(length) :: text)
        read (unit) text
        close (unit)
    end function file_text

    !> The CUDA source of the kernel `name` as a template over the type `real`, with
    !> SIMPLE_KERNEL for its qualifiers.
    function as_template(source, name) result(text)
        character(*), intent(in) :: source, name
        character(:), allocatable :: text
        character(*), parameter :: QUALIFIERS = '__device__ __forceinline__'
        character(*), parameter :: HEAD = 'template <typename real>'//new_line('a')

        text = with_typed_literals(source)
        text = replaced(text, 'extern "C" '//QUALIFIERS, HEAD//'SIMPLE_KERNEL')
        text = replaced(text, QUALIFIERS//' '//name//'_out', &
                        HEAD//'SIMPLE_KERNEL '//name//'_out<real>')
        text = replaced(text, 'struct '//name, HEAD//'struct '//name)
        text = replaced(text, '    '//name//'_out out;', &
                        '    '//name//'_out<real> out;')
        text = replaced(text, 'const '//name//'_in &in', &
                        'LOCAL const '//name//'_in<real> &in')
        text = replaced(text, 'double* ', 'LOCAL double* ')
        text = replaced(text, 'double', 'real')
        text = replaced(text, '#include <math.h>'//new_line('a'), '')
    end function as_template

    !> Wrap the floating-point literals of a C source: 0.5 becomes real(0.5).
    function with_typed_literals(source) result(text)
        character(*), intent(in) :: source
        character(:), allocatable :: text
        character(*), parameter :: DIGITS = '0123456789'
        character(*), parameter :: WORD = DIGITS//'_abcdefghijklmnopqrstuvwxyz'// &
                                   'ABCDEFGHIJKLMNOPQRSTUVWXYZ'
        integer :: first, last, n
        logical :: starts

        text = ''
        first = 1
        do while (first <= len(source))
            starts = scan(source(first:first), DIGITS) > 0
            if (starts .and. first > 1) &
                starts = scan(source(first - 1:first - 1), WORD) == 0
            n = 1
            if (starts) then
                n = verify(source(first:)//' ', WORD//'.') - 1
                last = first + n
                if (scan(source(last - 1:last - 1), 'eE') > 0) &
                    n = n + 1 + verify(source(last + 1:)//' ', DIGITS) - 1
            end if
            if (starts .and. index(source(first:first + n - 1), '.') > 0) then
                text = text//'real('//source(first:first + n - 1)//')'
            else
                text = text//source(first:first + n - 1)
            end if
            first = first + n
        end do
    end function with_typed_literals

    function replaced(source, old, new) result(text)
        character(*), intent(in) :: source, old, new
        character(:), allocatable :: text
        integer :: first, at

        text = ''
        first = 1
        do
            at = index(source(first:), old)
            if (at == 0) exit
            text = text//source(first:first + at - 2)//new
            first = first + at - 1 + len(old)
        end do
        text = text//source(first:)
    end function replaced

    !> Name, temporaries and provenance shared by every Fortran leaf.
    function spec_of(name) result(spec)
        character(*), intent(in) :: name
        type(kernel_spec_t) :: spec

        spec%name = str(name)
        spec%temp_prefix = str('t')
        spec%generator = str('gen/generate_orbit_systems.f90')
        if (len_trim(fortsym_revision) > 0) &
            spec%generator_revision = str('fortsym '//trim(fortsym_revision))
        spec%regenerate_command = str('generate_orbit_systems src/generated '// &
                                      trim(fortsym_revision))
        spec%openacc_routine_seq = .true.
    end function spec_of

    !> Name, temporaries and provenance shared by every IR leaf.
    function ir_spec_of(name) result(spec)
        character(*), intent(in) :: name
        type(kernel_emit_spec_t) :: spec

        spec%name = str(name)
        spec%temp_prefix = str('t')
        spec%generator = str('gen/generate_orbit_systems.f90')
        if (len_trim(fortsym_revision) > 0) &
            spec%generator_revision = str('fortsym '//trim(fortsym_revision))
        spec%regenerate_command = str('generate_orbit_systems src/generated '// &
                                      trim(fortsym_revision))
    end function ir_spec_of

    subroutine write_source(unit, source)
        integer, intent(in) :: unit
        character(*), intent(in) :: source
        character(:), allocatable :: text

        text = source
        do while (len(text) > 0)
            if (text(len(text):len(text)) /= new_line('a')) exit
            text = text(:len(text) - 1)
        end do
        if (.not. first_in_file) write (unit, '(a)') ''
        first_in_file = .false.
        write (unit, '(a)') text
    end subroutine write_source

    !> Emit `<name>_residual` and `<name>_jacobian`, each with only the
    !> arguments its expressions read. Real arguments are listed in `reals`
    !> with the shapes of the array ones (all but dt and pthold) in `shapes`.
    subroutine emit_pair(unit, name, res, n, fields, reals, shapes, stages, &
                         mid, mid_factor)
        integer, intent(in) :: unit, n
        character(*), intent(in) :: name
        type(expr_t), intent(in) :: res(n)
        character(*), intent(in) :: fields(:), reals(:), shapes(:)
        integer, intent(in), optional :: stages
        !> Symbols that stand for mid_factor*(x(j) + z(j)), j = 2, 3, 4.
        type(expr_t), intent(in), optional :: mid(4), mid_factor
        type(kernel_t) :: residual, jacobian
        type(expr_t) :: entry
        integer :: i, j

        do i = 1, n
            call residual%assign(indexed('fvec', i), res(i))
        end do
        call emit_one(unit, name//'_residual', residual, 'fvec', &
                      '('//itoa(n)//')', fields, reals, shapes, stages)

        do j = 1, n
            do i = 1, n
                entry = diff(res(i), x(j))
                if (present(mid) .and. j >= 2 .and. j <= 4) &
                    entry = entry + mid_factor*diff(res(i), mid(j))
                call jacobian%assign(indexed('jac', i, j), entry)
            end do
        end do
        call emit_one(unit, name//'_jacobian', jacobian, 'jac', &
                      '('//itoa(n)//', '//itoa(n)//')', fields, reals, shapes, stages)
    end subroutine emit_pair

    subroutine emit_one(unit, name, k, output, output_shape, fields, reals, shapes, &
                        stages)
        integer, intent(in) :: unit
        character(*), intent(in) :: name, output, output_shape
        type(kernel_t), intent(in) :: k
        character(*), intent(in) :: fields(:), reals(:), shapes(:)
        integer, intent(in), optional :: stages
        type(kernel_spec_t) :: spec
        integer :: i, kshape

        spec = spec_of(name)
        allocate (spec%args(0), spec%arg_shapes(0), spec%arg_types(0))
        kshape = 0
        do i = 1, size(reals)
            if (trim(reals(i)) /= 'dt' .and. trim(reals(i)) /= 'pthold') &
                kshape = kshape + 1
            if (.not. k%reads(trim(reals(i)))) cycle
            spec%args = [spec%args, str(trim(reals(i)))]
            spec%arg_types = [spec%arg_types, str('real(dp)')]
            if (trim(reals(i)) == 'dt' .or. trim(reals(i)) == 'pthold') then
                spec%arg_shapes = [spec%arg_shapes, str('')]
            else
                spec%arg_shapes = [spec%arg_shapes, str(trim(shapes(kshape)))]
            end if
        end do
        do i = 1, size(fields)
            spec%args = [spec%args, str(trim(fields(i)))]
            spec%arg_types = [spec%arg_types, str('type(field_can_t)')]
            if (present(stages)) then
                spec%arg_shapes = [spec%arg_shapes, str(indexed('', stages))]
            else
                spec%arg_shapes = [spec%arg_shapes, str('')]
            end if
        end do
        spec%outputs = [str(output)]
        spec%output_shapes = [str(output_shape)]
        call write_source(unit, chars(emit(k, spec)))
    end subroutine emit_one

end program generate_orbit_systems
