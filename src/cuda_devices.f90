module cuda_devices
    !> The CUDA devices of this process.
    use, intrinsic :: iso_c_binding, only: c_int
    implicit none
    private

    public :: device_count, select_device

    interface
        function cuda_get_device_count(count) bind(c, name='cudaGetDeviceCount') &
            result(ierr)
            import :: c_int
            integer(c_int), intent(out) :: count
            integer(c_int) :: ierr
        end function cuda_get_device_count

        function cuda_set_device(device) bind(c, name='cudaSetDevice') result(ierr)
            import :: c_int
            integer(c_int), value :: device
            integer(c_int) :: ierr
        end function cuda_set_device
    end interface

contains

    !> Devices for a trace of npart markers: gpu_num_devices, or every visible one if it
    !> is 0.
    integer function device_count(npart) result(ndev)
        use params, only: gpu_num_devices
        integer, intent(in) :: npart
        integer(c_int) :: available

        ndev = 1
        if (cuda_get_device_count(available) /= 0_c_int) return
        ndev = int(available)
        if (gpu_num_devices > 0) ndev = min(ndev, gpu_num_devices)
        ndev = max(1, min(ndev, npart))
    end function device_count

    !> Make device dev = 0, ..., ndev - 1 of this process current for this thread.
    subroutine select_device(dev, ndev)
        use simple_mpi, only: mpi_node_rank
        integer, intent(in) :: dev, ndev
        integer(c_int) :: available

        if (cuda_get_device_count(available) /= 0_c_int) available = 1
        ! Ranks on one node start at different devices.
        if (cuda_set_device(int(mod(mpi_node_rank*ndev + dev, available), c_int)) &
            /= 0_c_int) error stop 'cudaSetDevice failed'
    end subroutine select_device

end module cuda_devices
