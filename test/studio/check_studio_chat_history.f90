module forcad_test_studio_chat_history
    use forunittest, only: unit_tests
    use studio_assistant_conversation, only: assistant_conversation_t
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
        type(chat_summary_t), allocatable :: chats(:)
        character(:), allocatable :: path, error
        integer :: count

        call conversation%clear()
        call conversation%begin_turn('First question', 'provider-a', 'model-a', '', 'project-a')
        conversation%provider_session = 'local-session'
        call conversation%begin_turn('Follow-up', 'provider-a', 'model-a', 'high', 'project-a')
        call ut%test(ti)%check(name="Follow-up resumes the same provider session", group="studio_chat_history", &
            res=conversation%provider_session=='local-session', expected=.true.)
        ti = ti + 1
        call conversation%begin_turn('Another model', 'provider-a', 'model-b', '', 'project-a')
        call ut%test(ti)%check(name="Switching models starts a new provider session", group="studio_chat_history", &
            res=len(conversation%provider_session), expected=0)
        ti = ti + 1
        conversation%provider_session = 'local-session'
        call conversation%begin_turn('Another provider', 'provider-b', 'model-b', '', 'project-a')
        call ut%test(ti)%check(name="Switching providers clears the previous session", group="studio_chat_history", &
            res=len(conversation%provider_session), expected=0)
        ti = ti + 1
        conversation%provider_session = 'local-session'
        call conversation%begin_turn('Another project', 'provider-b', 'model-b', '', 'project-b')
        call ut%test(ti)%check(name="Switching projects clears the previous session", group="studio_chat_history", &
            res=len(conversation%provider_session), expected=0)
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
    end subroutine run_studio_chat_history_tests

end module forcad_test_studio_chat_history
