#ifndef _OPENMP
  function omp_get_thread_num()
      integer :: omp_get_thread_num
      omp_get_thread_num = 0
  end function omp_get_thread_num
#endif

  module util

      implicit none

      double precision, parameter  :: pi = 3.141592653589793d0
      double precision, parameter  :: twopi = 6.283185307179586d0
! CODATA 2018 in Gaussian units; c and e are exact in the 2019 SI.
      double precision, parameter  :: c = 2.99792458d10
      double precision, parameter  :: e_charge = 4.803204712570263d-10
      double precision, parameter  :: e_mass = 9.1093837015d-28
      double precision, parameter  :: p_mass = 1.67262192369d-24
      double precision, parameter  :: ev = 1.602176634d-12
      double precision, parameter  :: hbar = 1.054571817d-27
      double precision, parameter  :: sqrt2 = dsqrt(2.0d0)

  contains

      !> The lines from here to the end of a formatted file.
      function text_of_unit(unit) result(text)
          integer, intent(in) :: unit
          character(:), allocatable :: text
          character(4096) :: part
          integer :: length, status

          text = ''
          do
              read (unit, '(a)', advance='no', size=length, iostat=status) part
              if (is_iostat_end(status)) exit
              if (status > 0) error stop 'text_of_unit: cannot read the file'
              text = text//part(:length)
              if (is_iostat_eor(status)) text = text//new_line('a')
          end do
      end function text_of_unit

      !> A namelist without the blanks that fill its character values.
      pure function without_fill(text) result(short)
          character(*), intent(in) :: text
          character(:), allocatable :: short
          character(len(text)) :: kept
          integer :: i, n

          n = 0
          do i = 1, len(text)
              if (text(i:i) == "'") n = len_trim(kept(:n))
              n = n + 1
              kept(n:n) = text(i:i)
          end do
          short = kept(:n)
      end function without_fill

      pure function ion_mass(mass_number, charge_number) result(mass)
          !> Mass of an ion in proton masses. Whole mass numbers 1 to 4 are the
          !> nuclei p, d, t, 3He and 4He (CODATA 2018), 4 m_p being 0.69 % above
          !> the alpha mass. Any other value is taken in proton masses.
          double precision, intent(in) :: mass_number
          integer, intent(in) :: charge_number
          double precision :: mass

          mass = mass_number
          if (mass_number == 2d0) mass = 1.99900750139d0
          if (mass_number == 3d0) mass = 2.99371703414d0
          if (mass_number == 3d0 .and. charge_number == 2) mass = 2.99315267167d0
          if (mass_number == 4d0) mass = 3.97259969009d0
      end function ion_mass

! From: http://fortranwiki.org/fortran/show/newunit
! This is a simple function to search for an available unit.
! LUN_MIN and LUN_MAX define the range of possible LUNs to check.
! The UNIT value is returned by the function, and also by the optional
! argument. This allows the function to be used directly in an OPEN
! statement, and optionally save the result in a local variable.
! If no units are available, -1 is returned.
      integer function newunit(unit)
          integer, intent(out), optional :: unit
! local
          integer, parameter :: LUN_MIN = 10, LUN_MAX = 1000
          logical :: opened
          integer :: lun
! begin
          newunit = -1
          do lun = LUN_MIN, LUN_MAX
              inquire (unit=lun, opened=opened)
              if (.not. opened) then
                  newunit = lun
                  exit
              end if
          end do
          if (present(unit)) unit = newunit
      end function newunit

  end module util
