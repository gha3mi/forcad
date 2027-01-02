module test_studio_source_export
    use test_studio_checks, only: check_result, require_result, source_text
    use forunittest, only: unit_tests
    use forcad_core, only: rk, volume
    use forcad_studio, only: document_t => document, target_t => target
    implicit none(type, external)
    private

    integer, parameter, public :: source_export_checks = 7
    character(*), parameter :: check_group = "studio_source_export"
    public :: run_source_export_tests

contains

    subroutine run_source_export_tests(ut, ti, directory)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        character(*), intent(in) :: directory
        type(document_t), target :: project, restored
        type(volume) :: block
        type(target_t) :: solid
        character(:), allocatable :: path, source

        call project%initialize(directory)
        call block%box([2.0_rk, 3.0_rk, 4.0_rk], [2, 2, 2])
        call project%add(block, solid, "Saved solid")
        path = directory//"export.fcad"
        call project%save(path)
        call restored%open(path)
        if (.not. require_result(ut, ti, check_group, "Reopen the volume before export", &
            project%err%ok .and. restored%err%ok .and. restored%exists(solid))) return

        path = directory//"rebuild.f90"
        call restored%export_fortran(path)
        if (.not. require_result(ut, ti, check_group, "Saved project exports as Fortran", restored%err%ok)) return
        source = source_text(path)
        call check_result(ut, ti, check_group, "Export rebuilds the solid through the public API", &
            index(source, "use forcad_core, only:") > 0 .and. index(source, "call build_volume_") > 0)
        call check_result(ut, ti, check_group, "Export is independent of Studio and Qt", &
            index(source, "use forcad_studio") == 0 .and. index(source, "use qt") == 0)
        call check_source_export(ut, ti, path)
    end subroutine run_source_export_tests

    subroutine check_source_export(ut, ti, source)
        use forcad_studio_fortran_text, only: quoted, source_writer
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        character(*), intent(in) :: source
        type(source_writer) :: writer
        character(:), allocatable :: literal, staged
        integer :: io, unit
        logical :: complete

        staged=source//'.part'
        open(newunit=unit,file=staged,status='replace',action='write',access='stream',form='unformatted',iostat=io)
        if(io==0)then
            writer%unit=unit
            call writer%line('program example')
            call writer%line('end program example')
            close(unit,iostat=io)
        end if
        complete=io==0.and.writer%complete(staged)
        open(newunit=unit,file=staged,status='replace',action='write',access='stream',form='unformatted',iostat=io)
        if(io==0)then
            write(unit,iostat=io)'program example',new_line(' ')
            close(unit)
        end if
        call check_result(ut,ti,check_group,'Only a complete staged source can replace the existing file', &
            complete.and.io==0.and..not.writer%complete(staged))

        open(newunit=unit,file=source,status='old',action='read',access='stream',form='unformatted',iostat=io)
        if(io==0)then
            writer%unit=unit
            call writer%line('unwritable')
            close(unit)
        end if
        call check_result(ut, ti, check_group, 'Writer retains the first I/O error', io==0.and.writer%status/=0)

        ! Apostrophe, reverse solidus, newline and the UTF-8 bytes for e acute.
        literal=quoted("O'Neil"//char(92)//char(10)//char(195)//char(169))
        call check_result(ut, ti, check_group, 'Names are emitted as data, including UTF-8 bytes', &
            literal=="'O'//char(39)//'Neil'//char(92)//''//char(10)//''//char(195)//''//char(169)//''")
    end subroutine check_source_export

end module test_studio_source_export
