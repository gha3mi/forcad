module forcad_test_studio_attachments
    use forunittest, only: unit_tests
    use studio_storage_paths, only: studio_project_directory
    use studio_chat_attachment, only: studio_attachment, prepare_studio_attachment, discard_attachment_copy
    implicit none
    private
    public :: run_studio_attachments_tests, run_studio_composer_tests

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

    subroutine run_studio_composer_tests(ut, ti, output_dir)
        use qt, only: QPlainTextEdit, QListWidget, qt_string
        use studio_assistant_suggestions, only: populate_suggestions, insert_suggestion
        use studio_chat_attachment, only: prepare_studio_attachments
        use studio_state, only: studio_t, initialize_state
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        character(*), intent(in) :: output_dir
        type(studio_t) :: studio
        type(QPlainTextEdit) :: edit
        type(QListWidget) :: choices
        type(qt_string) :: paths(2)
        type(studio_attachment), allocatable :: files(:)
        character(:), allocatable :: error
        integer :: i, unit

        call initialize_state(studio)
        edit = QPlainTextEdit()
        choices = QListWidget()
        call edit%insertPlainText('/mes')
        call populate_suggestions(studio, edit, choices)
        call ut%test(ti)%check(name="Slash suggestions filter by command", group="studio_composer", &
            res=choices%count(), expected=1)
        ti = ti + 1
        call insert_suggestion(edit, choices%itemStringData(0))
        call ut%test(ti)%check(name="Command completion inserts an editable request", group="studio_composer", &
            res=index(edit%toPlainText(), 'Generate a conforming structured mesh')==1, expected=.true.)
        ti = ti + 1

        allocate(studio%document%meshes(70))
        do i = 1, 69
            studio%document%meshes(i)%name = 'Shell'
        end do
        studio%document%meshes(70)%name = 'λ Rotor'
        call edit%clear()
        call edit%insertPlainText('@')
        call populate_suggestions(studio, edit, choices)
        i = choices%count() - 1
        call ut%test(ti)%check(name="Large scenes show a page of objects", group="studio_composer", &
            res=i>0 .and. i<70 .and. choices%itemData(i)>0, expected=.true.)
        ti = ti + 1
        call populate_suggestions(studio, edit, choices, choices%itemData(i))
        call ut%test(ti)%check(name="More objects extends the original list", group="studio_composer", &
            res=choices%count()>i+1, expected=.true.)
        ti = ti + 1
        call edit%clear()
        call edit%insertPlainText('Inspect @λ')
        call populate_suggestions(studio, edit, choices)
        call ut%test(ti)%check(name="Scene suggestions filter Unicode names", group="studio_composer", &
            res=choices%count(), expected=1)
        ti = ti + 1
        call insert_suggestion(edit, choices%itemStringData(0))
        call ut%test(ti)%check(name="Mention keeps text, name and mesh identifier", group="studio_composer", &
            res=edit%toPlainText()=='Inspect @"λ Rotor" (Mesh 70)', expected=.true.)
        ti = ti + 1
        call edit%insertPlainText('contact@Shell')
        call populate_suggestions(studio, edit, choices)
        call ut%test(ti)%check(name="Embedded @ does not trigger object lookup", group="studio_composer", &
            res=choices%count(), expected=0)
        ti = ti + 1
        call choices%delete()
        call edit%delete()

        paths(1)%s = output_dir//'drawing.txt'
        paths(2)%s = output_dir//'dimensions.csv'
        do i = 1, size(paths)
            open(newunit=unit, file=paths(i)%s, status='replace', access='stream', form='unformatted')
            write(unit) 'Reference'
            close(unit)
        end do
        call prepare_studio_attachments(paths, output_dir, files, error)
        call ut%test(ti)%check(name="Multiple dropped files are prepared together", group="studio_composer", &
            res=size(files)==2 .and. len(error)==0, expected=.true.)
        ti = ti + 1
        if (size(files)/=2) error stop 'Missing attachment fixture'
        call ut%test(ti)%check(name="Dropped files keep their names and input order", group="studio_composer", &
            res=files(1)%name=='drawing.txt' .and. files(2)%name=='dimensions.csv', expected=.true.)
        ti = ti + 1
        call check_team_request(ut, ti, output_dir, files)
        do i = 1, size(files)
            call discard_attachment_copy(files(i))
        end do
    end subroutine run_studio_composer_tests

    subroutine check_team_request(ut, ti, output_dir, files)
        use studio_assistant_transport, only: assistant_request_t, assistant_worker_t, message_limit, worker_files, &
            read_agent_choice, write_agent_choice, write_chat_input, read_text, write_text
        use studio_assistant_worker, only: run_studio_assistant_worker
        use studio_platform_files, only: file_metadata, inspect_path, temporary_private_directory
        use studio_project_folder, only: canonical_project_folder
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        character(*), intent(in) :: output_dir
        type(studio_attachment), intent(in) :: files(:)
        character(20), parameter :: private_fields(*) = [character(20) :: 'history', 'context', 'project-directory', &
            'mcp-session', 'resume-session', 'attachment-count', 'attachments', 'attachment-mode', 'team-enabled']
        type(assistant_request_t) :: request
        type(assistant_worker_t) :: choice
        type(file_metadata) :: marker
        character(:), allocatable :: directory, reviewer, path
        integer :: i, j, status
        logical :: ok

        directory = temporary_private_directory(output_dir, 'team.')
        if (len(directory)==0) error stop 'Cannot create Team fixture'
        request%error = ''
        request%working_directory = canonical_project_folder(output_dir)
        request%model = 'test double'
        request%agent_model = 'lead-model'
        request%agent_effort = 'high'
        request%team_mode = .true.
        request%team_workers(1) = assistant_worker_t('', '', '')
        request%team_workers(2) = assistant_worker_t('review double', 'review-model', 'low')
        request%question = repeat('x', message_limit-len('λ'))//'λ'
        request%context = 'private-selection'
        request%history = 'private-question'//achar(0)//'private-answer'
        request%mcp_session = 'private-connection'
        request%attachments = files
        request%attachment_reference_only = .true.
        if (.not.write_chat_input(request, directory)) error stop 'Cannot stage Team fixture'
        ok = read_text(directory//'/history')==request%history
        if (ok) ok = read_text(directory//'/context')==request%context
        if (ok) ok = read_text(directory//'/mcp-session')==request%mcp_session
        if (ok) ok = read_text(directory//'/project-directory')==request%working_directory
        if (ok) ok = read_text(directory//'/attachments/1/path')==files(1)%path
        if (ok) ok = read_text(directory//'/attachments/1/text')==files(1)%text
        if (ok) ok = read_text(directory//'/attachment-mode')=='reference'
        call ut%test(ti)%check(name="Team lead retains the original chat, references and Studio connection", &
            group="studio_attachments", res=ok, expected=.true.)
        ti = ti + 1

        ok = .true.
        do i = 1, size(worker_files)
            reviewer = directory//'/'//trim(worker_files(i))
            if (read_text(reviewer//'/question')/=request%question) ok = .false.
            if (.not.read_agent_choice(reviewer//'/agent', choice)) error stop 'Missing reviewer settings'
            if (i==1) then
                ok = ok .and. choice%provider==request%model .and. choice%model==request%agent_model .and. &
                    choice%effort==request%agent_effort
            else
                ok = ok .and. choice%provider=='review double' .and. choice%model=='review-model' .and. choice%effort=='low'
            end if
            do j = 1, size(private_fields)
                if (inspect_path(reviewer//'/'//trim(private_fields(j)), marker)) ok = .false.
            end do
        end do
        call ut%test(ti)%check(name="Both reviewers receive the full current request and only their own agent choice", &
            group="studio_attachments", res=ok, expected=.true.)
        ti = ti + 1

        ok = .true.
        do i = 1, size(private_fields)
            path = temporary_private_directory(output_dir, 'reviewer.')
            if (len(path)==0) error stop 'Cannot create reviewer fixture'
            if (.not.write_agent_choice(path//'/agent', 'test double', '', '')) error stop 'Cannot stage reviewer settings'
            if (.not.write_text(path//'/question', 'Check the dimensions')) error stop 'Cannot stage reviewer request'
            if (.not.write_text(path//'/'//trim(private_fields(i)), 'private-marker')) error stop 'Cannot stage private field'
            status = run_studio_assistant_worker(path, 'Geometry reviewer')
            if (status==0) ok = .false.
            if (read_text(path//'/error')/='A reviewer can receive only the current request.') ok = .false.
            if (inspect_path(path//'/progress', marker)) ok = .false.
        end do
        call ut%test(ti)%check(name="Reviewers reject private fields before opening a provider", &
            group="studio_attachments", res=ok, expected=.true.)
        ti = ti + 1

        path = temporary_private_directory(output_dir, 'invalid-mode.')
        if (len(path)==0) error stop 'Cannot create lead fixture'
        if (.not.write_agent_choice(path//'/agent', 'test double', '', '')) error stop 'Cannot stage lead settings'
        if (.not.write_text(path//'/question', 'Check the dimensions')) error stop 'Cannot stage lead request'
        if (.not.write_text(path//'/project-directory', request%working_directory)) error stop 'Cannot stage lead folder'
        if (.not.write_text(path//'/history', '')) error stop 'Cannot stage lead history'
        if (.not.write_text(path//'/context', '')) error stop 'Cannot stage lead context'
        if (.not.write_text(path//'/attachment-mode', 'unexpected')) error stop 'Cannot stage invalid mode'
        status = run_studio_assistant_worker(path, '')
        ok = index(read_text(path//'/error'),'attachments')>0
        call ut%test(ti)%check(name="An unreadable attachment mode cannot enable inline sharing", &
            group="studio_attachments", res=ok .and. status/=0, expected=.true.)
        ti = ti + 1
    end subroutine check_team_request

end module forcad_test_studio_attachments
