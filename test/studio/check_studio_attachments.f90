module forcad_test_studio_attachments
    use forunittest, only: unit_tests
    use studio_storage_paths, only: studio_project_directory
    use studio_chat_attachment, only: studio_attachment, prepare_studio_attachment, discard_attachment_copy
    implicit none
    private
    public :: run_studio_attachments_tests

contains

    subroutine run_studio_attachments_tests(ut, ti, output_dir)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        character(*), intent(in) :: output_dir

        character(*), parameter :: contents = 'x,y'//new_line('a')//'2,3'
        type(studio_attachment) :: first, second
        character(:), allocatable :: source, staged, error
        character(:), allocatable :: private_dir
        character(32) :: rule
        integer :: unit, status
        logical :: exists, distinct

        private_dir = studio_project_directory(output_dir)
        open(newunit=unit, file=private_dir//'/.gitignore', status='old', action='read', iostat=status)
        rule=''
        if (status==0) then
            read(unit,'(a)',iostat=status) rule
            close(unit)
        end if
        call ut%test(ti)%check(name="Private project files are ignored by Git", group="studio_attachments", &
            res=status==0 .and. rule=='*', expected=.true.)
        ti = ti + 1
        source = output_dir//'outline.csv'
        open(newunit=unit, file=source, status='replace', access='stream', form='unformatted')
        write(unit) contents
        close(unit)
        call prepare_studio_attachment(source, output_dir, first, error)
        call ut%test(ti)%check(name="A project file can be attached", group="studio_attachments", &
            res=len(error), expected=0)
        ti = ti + 1
        if (.not.allocated(first%project_copy)) error stop 'Attachment fixture was not staged'
        staged = first%path
        call ut%test(ti)%check(name="Attachment keeps its display name", group="studio_attachments", &
            res=first%name=='outline.csv', expected=.true.)
        ti = ti + 1
        call ut%test(ti)%check(name="Text attachment retains its bytes", group="studio_attachments", &
            res=first%text == contents, expected=.true.)
        ti = ti + 1
        call ut%test(ti)%check(name="Attachment uses a project-local staged copy", group="studio_attachments", &
            res=staged /= source .and. index(staged, output_dir)==1, expected=.true.)
        ti = ti + 1

        call prepare_studio_attachment(source, output_dir, second, error)
        distinct = .false.
        if (allocated(second%project_copy)) distinct = second%path /= staged
        call ut%test(ti)%check(name="Two pending attachments have independent storage", group="studio_attachments", &
            res=distinct, expected=.true.)
        ti = ti + 1
        call discard_attachment_copy(first)
        inquire(file=staged, exist=exists)
        call ut%test(ti)%check(name="Discard removes only the owned copy", group="studio_attachments", &
            res=exists, expected=.false.)
        ti = ti + 1
        inquire(file=source, exist=exists)
        call ut%test(ti)%check(name="Discard preserves the original user file", group="studio_attachments", &
            res=exists, expected=.true.)
        ti = ti + 1
        exists = .false.
        if (allocated(second%project_copy)) inquire(file=second%path, exist=exists)
        call ut%test(ti)%check(name="The other pending attachment remains readable", group="studio_attachments", &
            res=exists, expected=.true.)
        ti = ti + 1
        call discard_attachment_copy(second)
    end subroutine run_studio_attachments_tests

end module forcad_test_studio_attachments
