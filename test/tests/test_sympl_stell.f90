program test_sympl

    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use orbit_symplectic
    use orbit_symplectic_quasi, only: f_quasi => f, si_quasi => si
    use orbit_quasi_implicit, only: orbit_timestep_quasi, select_quasi_stepper
    use simple
    use simple_main, only: init_field
    use params, only: coord_input, field_input
    use new_vmec_stuff_mod, only: rmajor
    use diag_mod, only: icounter
    use timing, only: get_wtime

implicit none
save

integer :: ierr, kt

double precision :: z0(4), vpar0, dt

type(field_can_t) :: f
type(symplectic_integrator_t) :: integ_euler1, integ_euler2, integ_midpoint, integ_gauss2, &
    integ_gauss4, integ_gauss6, integ_lobatto4
type(tracer_t) :: norb

integer :: npoiper2
real(8) :: rbig, dtau, dtaumax

integer :: nt
    logical :: full_test = .false.
    character(16) :: arg

    if (command_argument_count() > 0) then
        call get_command_argument(1, arg)
        if (command_argument_count() /= 1 .or. trim(arg) /= "--full") &
            error stop "usage: test_sympl.x [--full]"
        full_test = .true.
    end if

field_input = 'wout.nc'
coord_input = 'wout.nc'
call init_field(norb, 'wout.nc', 5, 5, 3, 2)

npoiper2 = 64
rbig = rmajor*1.0d2
dtaumax = twopi*rbig/npoiper2
dtau = dtaumax

call init_params(norb, 2, 4, 3.5d6, npoiper2, 1, 1d-8)  ! fusion alphas)

! Initial conditions
z0(1) = 0.4d0  ! r
z0(2) = 0.7d0  ! theta
z0(3) = 0.1d0  ! phi
vpar0 = 0.8d0  ! parallel velocity
call eval_field(f, z0(1), z0(2), z0(3), 0)

f%mu = .5d0**2*(1.d0-vpar0**2)/f%Bmod*2d0 ! mu by factor 2 from other modules
f%ro0 = ro0/dsqrt(2d0) ! ro0 = mc/e*v0, different by sqrt(2) from other modules
f%vpar = vpar0*dsqrt(2d0) ! vpar_bar = vpar/sqrt(T/m), different by sqrt(2) from other modules

print *, f%ro0, f%mu
z0(4) = vpar0*f%hph + f%Aph/f%ro0  ! p_phi


npoiper2 = 48
dt = twopi*rbig/npoiper2

    if (full_test) then
        nt = 10000*npoiper2/64
    else
        ! Two periods exercise every stepper; retain the long plotting trace in slow.
        nt = 2*npoiper2
    end if

call orbit_sympl_init(integ_euler1, f, z0, dt, 1, 1d-12, 1)
call test_single(integ_euler1, 'euler1.out')
call orbit_sympl_init(integ_euler2, f, z0, dt, 1, 1d-12, 2)
call test_single(integ_euler2, 'euler2.out')
print *, ''

call orbit_sympl_init(integ_gauss2, f, z0, dt, 1, 1d-12, 4)
call test_single(integ_gauss2, 'gauss2.out')
call orbit_sympl_init(integ_midpoint, f, z0, dt, 1, 1d-12, 3)
call test_single(integ_midpoint, 'midpoint.out')
print *, ''

call orbit_sympl_init(integ_gauss4, f, z0, dt, 1, 1d-12, 5)
call test_single(integ_gauss4, 'gauss4.out')
call orbit_sympl_init(integ_lobatto4, f, z0, dt, 1, 1d-12, 15)
call test_single(integ_lobatto4, 'lobatto4.out')
call orbit_sympl_init(integ_gauss6, f, z0, dt, 1, 1d-12, 6)
call test_single(integ_gauss6, 'gauss6.out')
print *, ''

call orbit_sympl_init(integ_euler1, f, z0, dt, 1, 1d-12, 1)
call test_quasi(integ_euler1, 'euler11.out')
call orbit_sympl_init(integ_euler2, f, z0, dt, 1, 1d-12, 2)
call test_quasi(integ_euler2, 'euler21.out')
print *, ''

call orbit_sympl_init(integ_midpoint, f, z0, dt, 1, 1d-12, 3)
call test_quasi(integ_midpoint, 'midpointq.out')
call orbit_sympl_init(integ_gauss2, f, z0, dt, 1, 1d-12, 4)
call test_quasi(integ_gauss2, 'gauss2q.out')
print *, ''

call orbit_sympl_init(integ_gauss4, f, z0, dt, 1, 1d-12, 5)
call test_quasi(integ_gauss4, 'gauss4q.out')
print *, ''

call orbit_sympl_init(integ_gauss6, f, z0, dt, 1, 1d-12, 6)
call test_quasi(integ_gauss6, 'gauss6q.out')
print *, ''


contains

    subroutine check_fast_step(z, energy, status)
        use, intrinsic :: iso_fortran_env, only: dp => real64
        real(dp), intent(in) :: z(4), energy
        integer, intent(in) :: status
        if (full_test) return
        if (status /= 0) error stop 'stellarator stepper failed'
        if (.not. all(ieee_is_finite(z)) .or. .not. ieee_is_finite(energy)) &
            error stop 'nonfinite stellarator state'
    end subroutine check_fast_step

subroutine test_single(si, outname)
    type(symplectic_integrator_t) :: si
    character(*) :: outname

    double precision :: starttime, endtime
    double precision, allocatable :: out(:, :)

    allocate(out(5,nt))

    icounter = 0
    out=0d0

    out(1:4,1) = z0
    out(5,1) = f%H
    starttime = get_wtime()
    do kt = 2, nt
        ierr = 0
        call orbit_timestep_sympl(si, f, ierr)
            call check_fast_step(si%z, f%H, ierr)
        if (.not. ierr==0) then
            print *, si%z
            exit
        endif
        out(1:4,kt) = si%z
        out(5,kt) = f%H
    end do
    endtime = get_wtime()
    print *, outname(1:10), endtime-starttime, icounter

    open(unit=20, file=outname, action='write', recl=4096)
    do kt = 1, nt
        write(20,*) out(:,kt)
    end do
    close(20)
    deallocate(out)
end subroutine test_single

subroutine test_quasi(si, outname)
    type(symplectic_integrator_t) :: si
    character(*) :: outname

    double precision :: starttime, endtime
    double precision, allocatable :: out(:, :)

    allocate(out(5,nt))

    icounter = 0
    out(:,1:)=0d0

    out(1:4,1) = z0
    out(5,1) = f%H

    f_quasi = f
    si_quasi = si
    call select_quasi_stepper(si%mode)

    starttime = get_wtime()
    do kt = 2, nt
        ierr = 0
        call orbit_timestep_quasi(ierr)
            call check_fast_step(si_quasi%z, f_quasi%H, ierr)
        if (.not. ierr==0) then
            print *, si%z
            exit
        endif
        out(1:4,kt) = si_quasi%z
        out(5,kt) = f_quasi%H
    end do
    endtime = get_wtime()
    print *, outname(1:10), endtime-starttime, icounter

    open(unit=20, file=outname, action='write', recl=4096)
    do kt = 1, nt
        write(20,*) out(:,kt)
    end do
    close(20)
    deallocate(out)

end subroutine test_quasi

end program test_sympl
