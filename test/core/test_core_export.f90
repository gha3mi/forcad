module test_core_export
    implicit none(type, external)
    private
    public :: patch_files_valid, combined_files_valid

contains

    logical function patch_files_valid(prefix) result(valid)
        character(*), intent(in) :: prefix
        integer :: patch

        valid = .false.
        do patch = 1, 2
            if (.not. vtk_header_valid(prefix//'_'//achar(48+patch)//'.vtk')) return
        end do
        valid = .true.
    end function patch_files_valid

    logical function combined_files_valid(prefix) result(valid)
        character(*), intent(in) :: prefix
        character(3), parameter :: dataset(*) = [character(3) :: 'Xc', 'Xg', 'Xth']
        integer :: i

        valid = .false.
        do i = 1, size(dataset)
            if (.not. vtk_header_valid(prefix//'_'//trim(dataset(i))//'.vtk')) return
        end do
        valid = .true.
    end function combined_files_valid

    logical function vtk_header_valid(path) result(valid)
        character(*), intent(in) :: path
        character(80) :: header
        integer :: unit, io

        valid = .false.
        open(newunit=unit, file=path, action='read', status='old', iostat=io)
        if (io /= 0) return
        read(unit, '(a)', iostat=io) header
        close(unit)
        if (io == 0) valid = index(header, '# vtk DataFile Version') == 1
    end function vtk_header_valid

end module test_core_export
