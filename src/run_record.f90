module run_record
    !> What results.nc holds besides the results so that tools/repeat_run.py can
    !> repeat the run: the settings, the checksums of the input files, the
    !> revisions and the choices the run made itself.
    use, intrinsic :: iso_fortran_env, only: compiler_options, compiler_version
    use netcdf
    implicit none
    private

    public :: record_config_file, record_input_files, write_run_record

    !> Set where the markers are traced.
    character(16), public :: tracing_path = 'scalar'
    integer, public :: devices_in_use = 0

    character(:), allocatable :: config_file_text, input_files

contains

    subroutine record_config_file(filename)
        use util, only: text_of_unit
        character(*), intent(in) :: filename
        integer :: unit, status

        config_file_text = ''
        open (newunit=unit, file=filename, status='old', action='read', iostat=status)
        if (status /= 0) return
        config_file_text = text_of_unit(unit)
        close (unit)
    end subroutine record_config_file

    !> The checksums are taken before the trace, since a file can be replaced
    !> during a long run.
    subroutine record_input_files
        use params, only: output_results_netcdf, netcdffile, field_input, &
                          coord_input, wall_input, profile_label_file, &
                          marker_weight_file, startmode, nbi_file, &
                          special_ants_file, reuse_batch, isw_field_type
        use magfie_sub, only: TEST
        use simple_mpi, only: mpi_is_root
        use simple_profiles, only: profile_file

        input_files = ''
        if (.not. (output_results_netcdf .and. mpi_is_root())) return
        if (isw_field_type /= TEST) then
            call add_file(netcdffile)
            call add_file(field_input)
            call add_file(coord_input)
        end if
        call add_file(wall_input)
        call add_file(profile_label_file)
        call add_file(profile_file)
        call add_file(marker_weight_file)
        if (startmode == 3 .and. special_ants_file) then
            call add_file('start_ants.dat')
        else if (any(startmode == [2, 3, 4, 6])) then
            call add_file('start.dat')
        end if
        if (startmode == 4 .and. reuse_batch) call add_file('batch.dat')
        if (startmode == 8) call add_file(nbi_file)
    end subroutine record_input_files

    subroutine add_file(filename)
        use sha256, only: sha256_of_file
        character(*), intent(in) :: filename
        character(64) :: digest

        if (len_trim(filename) == 0) return
        if (index(input_files, '  '//trim(filename)//new_line('a')) > 0) return
        digest = sha256_of_file(trim(filename))
        if (len_trim(digest) == 0) return
        ! The format of the program sha256sum.
        input_files = input_files//digest//'  '//trim(filename)//new_line('a')
    end subroutine add_file

    subroutine write_run_record(ncid)
        use orbit_kernels, only: kernel_instruction_set
        use params, only: resolved_config
        use simple_mpi, only: mpi_ranks
        use version, only: simple_version, dependency_versions
        integer, intent(in) :: ncid
        integer :: threads
        !$ integer, external :: omp_get_max_threads

        threads = 1
        !$ threads = omp_get_max_threads()
        call put_text('resolved_config', resolved_config())
        if (allocated(config_file_text)) &
            call put_text('config_file_text', config_file_text)
        if (allocated(input_files)) call put_text('input_files_sha256', input_files)
        call put_text('simple_version', simple_version())
        call put_text('dependency_versions', dependency_versions())
        call put_text('compiler_version', compiler_version())
        call put_text('compiler_options', compiler_options())
        call put_text('tracing_path', trim(tracing_path))
        call put_text('cpu_instruction_set', kernel_instruction_set())
        call put_count('openmp_threads', threads)
        call put_count('mpi_ranks', mpi_ranks)
        call put_count('gpu_devices', devices_in_use)

    contains

        subroutine put_text(name, value)
            character(*), intent(in) :: name, value

            call check(name, nf90_put_att(ncid, nf90_global, name, value))
        end subroutine put_text

        subroutine put_count(name, value)
            character(*), intent(in) :: name
            integer, intent(in) :: value

            call check(name, nf90_put_att(ncid, nf90_global, name, value))
        end subroutine put_count

        subroutine check(name, status)
            character(*), intent(in) :: name
            integer, intent(in) :: status

            if (status == nf90_noerr) return
            print *, 'NetCDF error at ', name, ': ', trim(nf90_strerror(status))
            error stop 'Cannot write the run record'
        end subroutine check
    end subroutine write_run_record

end module run_record
