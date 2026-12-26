module forcad_test_studio_chat_history
    use forunittest, only: unit_tests
    use qt, only: QSettings
    use studio_assistant_conversation, only: assistant_conversation_t
    use studio_assistant_session, only: assistant_session_t
    use studio_chat_history, only: chat_record_t, chat_summary_t, save_chat, load_chat, list_chats, delete_chat, project_chat_file
    implicit none
    private
    public :: run_studio_chat_history_tests

contains

    subroutine run_studio_chat_history_tests(ut, ti, output_dir)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        character(*), intent(in) :: output_dir

        type(chat_record_t) :: first, second, loaded
        type(assistant_conversation_t) :: conversation
        type(assistant_session_t) :: session
        type(chat_summary_t), allocatable :: chats(:)
        type(QSettings) :: settings
        character(:), allocatable :: path, error, payload
        character(*), parameter :: turns_a='private-a'//achar(0)//'reply-a', turns_b='private-b'//achar(0)//'reply-b'
        integer :: count

        call conversation%clear()
        call start_turn('provider-a', 'model-a', '', 'project-a')
        call session%remember_turn('private-a', 'reply-a')
        conversation%provider_session = 'local-session'
        call start_turn('provider-a', 'model-a', 'high', 'project-a')
        call ut%test(ti)%check(name="Follow-up resumes the same provider session", group="studio_chat_history", &
            res=session%request%resume_session=='local-session'.and.len(session%request%history)==0, expected=.true.)
        ti = ti + 1
        call start_turn('provider-a', 'model-b', '', 'project-a')
        call ut%test(ti)%check(name="Switching models retains only same-provider history", group="studio_chat_history", &
            res=len(session%request%resume_session)==0.and.session%request%history==turns_a, expected=.true.)
        ti = ti + 1
        conversation%provider_session = 'local-session'
        call start_turn('provider-b', 'model-b', '', 'project-a')
        call ut%test(ti)%check(name="Switching providers clears session and outbound history", group="studio_chat_history", &
            res=len(session%request%resume_session)==0.and.len(session%request%history)==0, expected=.true.)
        ti = ti + 1
        call session%remember_turn('private-b', 'reply-b')
        call start_turn('provider-b', 'model-b', '', 'project-a')
        call ut%test(ti)%check(name="Follow-up sees only the new provider’s turns", group="studio_chat_history", &
            res=session%request%history==turns_b, expected=.true.)
        ti = ti + 1
        conversation%provider_session = 'session-b'
        call start_turn('provider-a', 'model-b', '', 'project-a')
        call ut%test(ti)%check(name="Switching back cannot replay the other provider’s chat", group="studio_chat_history", &
            res=len(session%request%resume_session)==0.and.len(session%request%history)==0, expected=.true.)
        ti = ti + 1
        call session%remember_turn('private-a', 'reply-a')
        conversation%provider_session = 'local-session'
        call start_turn('provider-a', 'model-b', '', 'project-b')
        call ut%test(ti)%check(name="Switching projects clears session and outbound history", group="studio_chat_history", &
            res=len(session%request%resume_session)==0.and.len(session%request%history)==0, expected=.true.)
        ti = ti + 1
        call start_turn('OpenCode CLI', 'alpha/first', '', 'project-b')
        call session%remember_turn('private-a', 'reply-a')
        call start_turn('OpenCode CLI', 'alpha/second', '', 'project-b')
        call ut%test(ti)%check(name="OpenCode can change models within one service", group="studio_chat_history", &
            res=session%request%history==turns_a, expected=.true.)
        ti = ti + 1
        call start_turn('OpenCode CLI', 'bravo/second', '', 'project-b')
        call ut%test(ti)%check(name="OpenCode isolates different services", group="studio_chat_history", &
            res=len(session%request%history), expected=0)
        ti = ti + 1
        call session%remember_turn('private-b', 'reply-b')
        call start_turn('OpenCode CLI', '', '', 'project-b')
        call ut%test(ti)%check(name="OpenCode default cannot inherit explicit service history", group="studio_chat_history", &
            res=len(session%request%history), expected=0)
        ti = ti + 1

        path = project_chat_file(output_dir)
        first%title = 'Surface λ'
        first%transcript = 'First line'//new_line('a')//'Probe → surface'
        first%history = 'Question'//achar(0)//'Answer'
        first%model = 'Codex CLI'
        first%agent_model = 'test-model'
        first%agent_effort = 'high'
        call save_chat(first, error, path)
        call ut%test(ti)%check(name="Save a multiline conversation", group="studio_chat_history", &
            res=len(error), expected=0)
        ti = ti + 1
        if (.not.allocated(first%id)) error stop "Missing first saved chat ID"
        call load_chat(first%id, loaded, error, path)
        call ut%test(ti)%check(name="Reopen the same conversation", group="studio_chat_history", &
            res=len(error), expected=0)
        ti = ti + 1
        if (len(error)>0) error stop error
        call ut%test(ti)%check(name="Preserve Unicode and line breaks", group="studio_chat_history", &
            res=loaded%transcript == first%transcript, expected=.true.)
        ti = ti + 1
        call ut%test(ti)%check(name="Restore the follow-up context", group="studio_chat_history", &
            res=loaded%history == first%history, expected=.true.)
        ti = ti + 1
        call ut%test(ti)%check(name="Restore model and effort", group="studio_chat_history", &
            res=loaded%agent_model == first%agent_model .and. loaded%agent_effort=='high', expected=.true.)
        ti = ti + 1
        conversation%provider_session = 'previous-session'
        call conversation%restore(loaded, output_dir)
        call session%restore_turns(loaded%history)
        call start_turn(first%model, first%agent_model, first%agent_effort, output_dir)
        call ut%test(ti)%check(name="Saved chat resumes with scoped history and no session ID", group="studio_chat_history", &
            res=session%request%history==first%history.and.len(session%request%resume_session)==0, expected=.true.)
        ti = ti + 1
        call start_turn('Claude Code CLI', first%agent_model, '', output_dir)
        call ut%test(ti)%check(name="Replacement agent cannot read saved history", group="studio_chat_history", &
            res=len(session%request%history), expected=0)
        ti = ti + 1

        ! The v3 fields were identical, but the history could include other providers.
        settings=QSettings(path)
        call settings%beginGroup('chats-v1')
        payload=settings%stringValue(first%id)
        call settings%setValue(first%id,'v3:'//payload(4:))
        call settings%sync()
        call settings%delete()
        call load_chat(first%id, loaded, error, path)
        if (len(error)>0) error stop error
        call ut%test(ti)%check(name="Legacy chats stay readable without replaying unscoped turns", group="studio_chat_history", &
            res=loaded%transcript==first%transcript.and.len(loaded%history)==0, expected=.true.)
        ti = ti + 1
        second%title = 'Second conversation'
        second%transcript = 'Separate thread'
        second%history = 'Another question'//achar(0)//'Another answer'
        second%model = first%model
        call save_chat(second, error, path)
        call ut%test(ti)%check(name="Save an independent conversation", group="studio_chat_history", &
            res=len(error), expected=0)
        ti = ti + 1
        if (.not.allocated(second%id)) error stop "Missing saved chat ID"
        call ut%test(ti)%check(name="Conversations receive distinct IDs", group="studio_chat_history", &
            res=second%id /= first%id, expected=.true.)
        ti = ti + 1
        call delete_chat(first%id, error, path)
        call ut%test(ti)%check(name="Delete the selected conversation", group="studio_chat_history", &
            res=len(error), expected=0)
        ti = ti + 1
        call list_chats(chats, error, path)
        count = -1
        if (allocated(chats)) count = size(chats)
        call ut%test(ti)%check(name="Deletion retains the other conversation", group="studio_chat_history", &
            res=count, expected=1)
        ti = ti + 1
        call load_chat(second%id, loaded, error, path)
        if (len(error)>0) error stop error
        call ut%test(ti)%check(name="Remaining conversation can be continued", group="studio_chat_history", &
            res=loaded%transcript == second%transcript, expected=.true.)
        ti = ti + 1
        call check_agent_transport(ut, ti, output_dir)
    contains
        subroutine start_turn(provider,model,effort,project)
            character(*), intent(in) :: provider,model,effort,project

            session%request%question='Follow-up'
            session%request%model=provider
            session%request%agent_model=model
            session%request%agent_effort=effort
            session%request%working_directory=project
            call conversation%begin_turn(session)
        end subroutine start_turn
    end subroutine run_studio_chat_history_tests

    subroutine check_agent_transport(ut, ti, output_dir)
        use studio_assistant_transport, only: assistant_worker_t, write_agent_choice, read_agent_choice, write_text
        use studio_chat_history, only: agent_model_limit, agent_effort_limit
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        character(*), intent(in) :: output_dir
        type(assistant_worker_t) :: choice
        character(:), allocatable :: path, model, effort
        character, parameter :: lf = new_line('a')
        logical :: ok

        model = repeat('x', agent_model_limit-len('λ'))//'λ'
        effort = repeat('y', agent_effort_limit)
        path = output_dir//'long-choice'
        ok = write_agent_choice(path, 'test agent', model, effort)
        if (ok) ok = read_agent_choice(path, choice)
        if (ok) ok = choice%provider=='test agent' .and. choice%model==model .and. choice%effort==effort
        call ut%test(ti)%check(name="Model and effort survive transport at the saved chat byte limits", &
            group="studio_chat_history", res=ok, expected=.true.)
        ti = ti + 1
        ok = write_agent_choice(output_dir//'too-long', 'test agent', model//'x', '')
        call ut%test(ti)%check(name="An oversized model cannot become a provider default", &
            group="studio_chat_history", res=ok, expected=.false.)
        ti = ti + 1
        ok = write_agent_choice(output_dir//'split-choice', 'test agent', 'model'//lf//'other', '')
        call ut%test(ti)%check(name="A model ID cannot introduce extra settings", &
            group="studio_chat_history", res=ok, expected=.false.)
        ti = ti + 1
        path = output_dir//'incomplete-choice'
        if (.not.write_text(path, 'test agent'//lf//'model'//lf)) error stop 'Cannot stage partial agent settings'
        call ut%test(ti)%check(name="An incomplete agent record fails closed", &
            group="studio_chat_history", res=read_agent_choice(path, choice), expected=.false.)
        ti = ti + 1
    end subroutine check_agent_transport

end module forcad_test_studio_chat_history
