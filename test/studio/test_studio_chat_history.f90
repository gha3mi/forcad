module test_studio_chat_history
    use test_studio_checks, only: require_result, setup_failed
    use forunittest, only: unit_tests
    use qt, only: QSettings
    use forcad_studio_ai_conversation, only: assistant_conversation_t
    use forcad_studio_ai_session, only: assistant_session_t
    use forcad_studio_chat_history, only: chat_record_t, chat_summary_t, save_chat, load_chat, list_chats, delete_chat, &
        project_chat_file
    implicit none(type, external)
    private
    integer, parameter, public :: chat_history_checks = 45
    character(*), parameter :: check_group = 'studio_chat_history'
    public :: run_chat_history_tests

contains

    subroutine run_chat_history_tests(ut, ti, output_dir)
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
        if (.not. require_result(ut, ti, check_group, "Find first saved chat ID", &
            allocated(first%id))) return
        call load_chat(first%id, loaded, error, path)
        call ut%test(ti)%check(name="Reopen the same conversation", group="studio_chat_history", &
            res=len(error), expected=0)
        ti = ti + 1
        if (setup_failed(ut, ti, check_group, error)) return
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
        if (setup_failed(ut, ti, check_group, error)) return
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
        if (.not. require_result(ut, ti, check_group, "Find saved chat ID", &
            allocated(second%id))) return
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
        if (setup_failed(ut, ti, check_group, error)) return
        call ut%test(ti)%check(name="Remaining conversation can be continued", group="studio_chat_history", &
            res=loaded%transcript == second%transcript, expected=.true.)
        ti = ti + 1
        call check_agent_transport(ut, ti, output_dir)
        call check_assistant_budgets(ut, ti, output_dir)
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
    end subroutine run_chat_history_tests

    subroutine check_agent_transport(ut, ti, output_dir)
        use forcad_studio_ai_transport, only: assistant_worker_t, write_agent_choice, read_agent_choice, write_text
        use forcad_studio_chat_history, only: agent_model_limit, agent_effort_limit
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
        if (.not. require_result(ut, ti, check_group, 'Stage partial agent settings', &
            write_text(path, 'test agent'//lf//'model'//lf))) return
        call ut%test(ti)%check(name="An incomplete agent record fails closed", &
            group="studio_chat_history", res=read_agent_choice(path, choice), expected=.false.)
        ti = ti + 1
    end subroutine check_agent_transport

    subroutine check_assistant_budgets(ut, ti, output_dir)
        use forcad_studio_ai_transport, only: assistant_request_t, message_limit, history_limit, write_chat_input, &
            write_text, read_text
        use forcad_studio_ai_events, only: assistant_events_t, emit_assistant_reply, limit_notice, event_frame_limit
        use forcad_studio_platform_files, only: create_private_directory
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        character(*), intent(in) :: output_dir
        type(assistant_session_t) :: session
        type(assistant_request_t) :: request
        type(assistant_events_t) :: events
        character(:), allocatable :: path, text, restored
        character, parameter :: nul=achar(0)
        character(*), parameter :: tail=nul//'b'//nul//'c'//nul//'λ'
        logical :: ok, reduced
        integer :: i

        request%model='Synthetic'
        request%working_directory=output_dir
        do i=-1,1
            path=output_dir//'chat-budget-'//achar(iachar('1')+i)
            if (.not. require_result(ut, ti, check_group, 'Prepare message test', &
                create_private_directory(path))) return
            request%question=repeat('a',message_limit+i-len('λ'))//'λ'
            request%context=request%question
            ok=write_chat_input(request,path)
            if (ok) ok=read_text(path//'/question',message_limit)==request%question.and. &
                read_text(path//'/context',message_limit)==request%context
            call ut%test(ti)%check(name="UTF-8 message and selection at byte boundary "//achar(iachar('1')+i), &
                group="studio_chat_history", res=ok, expected=i<=0)
            ti=ti+1
        end do
        request%question='Valid'
        ok=write_chat_input(request,path)
        call ut%test(ti)%check(name="Oversized selection fails before dispatch", group="studio_chat_history", &
            res=.not.ok.and.index(request%error,'selection')>0, expected=.true.)
        ti=ti+1
        request%context=''
        request%question='One'//nul//'Two'
        call ut%test(ti)%check(name="Embedded NUL cannot split an Assistant request", group="studio_chat_history", &
            res=write_chat_input(request,path), expected=.false.)
        ti=ti+1
        ! Use slices of one allocation to avoid MiB-sized stack temporaries on Windows.
        allocate(character(history_limit+1) :: text)
        do i=1,len(text)-len(tail)
            text(i:i)='a'
        end do
        text(len(text)-len(tail)+1:)=tail
        call session%restore_turns(text(2:))
        restored=session%serialize_history()
        call ut%test(ti)%check(name="Replay keeps complete turns at the byte limit", group="studio_chat_history", &
            res=len(restored)==history_limit.and.restored==text(2:), expected=.true.)
        ti=ti+1
        call session%remember_turn('d','e',reduced)
        call ut%test(ti)%check(name="Replay discards only whole old pairs", group="studio_chat_history", &
            res=reduced.and.session%serialize_history()=='c'//nul//'λ'//nul//'d'//nul//'e', expected=.true.)
        ti=ti+1
        call session%restore_turns(text)
        call ut%test(ti)%check(name="Reopening a long chat restores the same bounded context", group="studio_chat_history", &
            res=session%serialize_history()=='c'//nul//'λ', expected=.true.)
        ti=ti+1

        events%exchange=path
        if (.not. require_result(ut, ti, check_group, 'Prepare progress', &
            write_text(path//'/progress',''))) return
        if (.not. require_result(ut, ti, check_group, 'Prepare reply', &
            write_text(path//'/reply',''))) return
        if (.not. require_result(ut, ti, check_group, 'Prepare events', &
            write_text(path//'/agent-events',''))) return
        events%remaining=4
        call emit_assistant_reply(events,'λaλ')
        call emit_assistant_reply(events,'ignored-chunk')
        text=read_text(path//'/reply')
        call ut%test(ti)%check(name="Short answers end on a complete character with a single notice", &
            group="studio_chat_history", res=text=='λa'//limit_notice, expected=.true.)
        ti=ti+1
        text=read_text(path//'/agent-events',event_frame_limit)
        call ut%test(ti)%check(name="Stream includes the complete shortened answer event", group="studio_chat_history", &
            res=index(text,'λa')>0.and.index(text,'Output shortened')>0.and.index(text,'ignored-chunk')==0, expected=.true.)
        ti=ti+1
    end subroutine check_assistant_budgets

end module test_studio_chat_history
