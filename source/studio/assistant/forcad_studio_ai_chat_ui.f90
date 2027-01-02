submodule(forcad_studio_ai) forcad_studio_ai_chat_ui
    use qt, only: QMessageBox_Discard, QMessageBox_Save
    use forcad_studio_ai_panel, only: choose_saved_chat, confirm_chat_replacement
    use forcad_studio_chat_attachment, only: discard_attachment_copy, attachment_bytes
    use forcad_studio_chat_history, only: chat_record_t, chat_summary_t, project_chat_file, load_chat, list_chats
    implicit none(type, external)
contains

    module procedure on_new_chat
        select type(state=>data)
        type is(assistant_t)
            if (state%busy) return
            if (.not.can_replace_chat(state)) return
            call reset_chat(state)
            call show_assistant_status(state,'')
            call state%panel%prompt%setFocus()
        end select
    end procedure on_new_chat

    module procedure reset_chat
        state%team_mode=.false.
        call state%session%clear_turns()
        if (allocated(state%session%request%context)) deallocate(state%session%request%context)
        call clear_attachment(state)
        call clear_draft_selection(state)
        call state%panel%continue_scene%hide()
        call state%cursor_timer%stop()
        state%stop_requested=.false.
        call state%conversation%clear()
        if (associated(state%workspace)) call state%workspace%status%setAssistantActivity(elapsed='',approval=.false.)
        call clear_result_focus(state)
        call state%results%clear()
        call state%transcript%restore('')
        call state%panel%prompt%clear()
        call update_chat_status(state)
        call update_controls(state)
        if (associated(state%workspace)) call sync_studio_assistant(state%workspace)
    end procedure reset_chat

    module procedure update_chat_status
        if (.not.associated(state%workspace)) return
        if (state%conversation%dirty) then
            call state%workspace%status%setAssistantActivity(chat='Chat unsaved')
        else
            call state%workspace%status%setAssistantActivity(chat='')
        end if
    end procedure update_chat_status

    module procedure on_save_chat
        logical :: saved
        select type(state=>data)
        type is(assistant_t)
            saved=save_current_chat(state)
        end select
    end procedure on_save_chat

    module procedure on_chat_history
        type(chat_record_t) :: record
        type(chat_summary_t), allocatable :: items(:)
        character(len=:), allocatable :: id,error,project,path,active_id
        logical :: deleted_active,deleted
        select type(state=>data)
        type is(assistant_t)
            if (state%busy) return
            if(.not.ensure_project_folder(state))return
            project=assistant_project_folder(state)
            path=project_chat_file(project)
            call list_chats(items,error,path)
            if (len(error)>0) call show_assistant_status(state,error,warning=.true.)
            if (size(items)==0) then
                if (len(error)==0) call show_assistant_status(state,'No saved chats yet. Use Save chat to keep the current chat.')
                return
            end if
            active_id=''
            if(state%conversation%project==project)active_id=state%conversation%id
            id=choose_saved_chat(state%panel%dock,items,path,active_id,deleted_active,deleted)
            if(deleted_active.and.state%conversation%project==project.and.state%conversation%id==active_id)then
                state%conversation%id=''
                state%conversation%dirty=.true.
                call update_chat_status(state)
                call update_controls(state)
                call show_assistant_status(state,'Saved chat deleted. The open chat is now unsaved.')
            else if (deleted) then
                call show_assistant_status(state,'Saved chat deleted.')
            end if
            if (len(id)==0) return
            if(state%conversation%project==project.and.id==state%conversation%id)then
                call show_assistant_status(state,'This chat is already open.')
                return
            end if
            call load_chat(id,record,error,path)
            if (len(error)>0) then
                call show_assistant_status(state,error,warning=.true.)
                return
            end if
            if (.not.can_replace_chat(state)) return
            if(assistant_project_folder(state)/=project)then
                call show_assistant_status(state,'The project folder changed. Open Saved chats again.',warning=.true.)
                return
            end if
            call restore_chat(state,record,project)
        end select
    end procedure on_chat_history

    subroutine restore_chat(state,record,project)
        type(assistant_t), intent(inout) :: state
        type(chat_record_t), intent(in) :: record
        character(*), intent(in) :: project
        integer :: model_index
        call reset_chat(state)
        call state%conversation%restore(record,project)
        state%selected_model=state%conversation%provider
        call state%session%remember_agent_selection(state%selected_model, &
            agent_selection(state%conversation%agent_model,state%conversation%agent_effort))
        if (state%model_ready) then
            model_index=state%panel%model%findText(state%selected_model)
            if (model_index<0) then
                call require_replacement_model(state)
            else if(model_index==state%panel%model%currentIndex())then
                call populate_agent_options(state)
            else
                call state%panel%model%setCurrentIndex(model_index)
            end if
        end if
        call state%session%restore_turns(record%history)
        call state%transcript%restore(record%transcript)
        call update_chat_status(state)
        call update_controls(state)
        if(.not.state%model_ready.or.state%panel%agent_model%currentIndex()>=0)then
            if(len(record%history)==0)then
                call show_assistant_status(state,'Saved chat opened. Studio will not send earlier messages.')
            else if(len(record%history)>history_limit)then
                call show_assistant_status(state,'Saved chat opened. Only recent turns will be sent in follow-ups.')
            else
                call show_assistant_status(state,'Saved chat opened. The next message starts a new agent session.')
            end if
            if(state%model_ready)call check_saved_agent_selection(state)
        end if
        call state%panel%prompt%setFocus()
    end subroutine restore_chat

    module procedure append_draft_attachments
        type(studio_attachment),allocatable :: combined(:)
        logical :: keep(size(choices))
        integer :: i,j,count_before
        integer(int64) :: bytes

        keep=.true.
        do i=1,size(choices)
            if(allocated(state%attachments))then
                do j=1,size(state%attachments)
                    if(choices(i)%path/=state%attachments(j)%path)cycle
                    keep(i)=.false.
                    exit
                end do
            end if
            if(keep(i))then
                do j=1,i-1
                    if(.not.keep(j).or.choices(i)%path/=choices(j)%path)cycle
                    keep(i)=.false.
                    exit
                end do
            end if
            if(.not.keep(i))call discard_attachment_copy(choices(i))
        end do
        added=count(keep)
        if(added==0)return
        count_before=0
        bytes=sum(attachment_bytes(choices),mask=keep)
        if(allocated(state%attachments))then
            count_before=size(state%attachments)
            bytes=bytes+sum(attachment_bytes(state%attachments))
        end if
        if(bytes>attachment_budget)then
            do i=1,size(choices)
                if(keep(i))call discard_attachment_copy(choices(i))
            end do
            added=-1
            call show_assistant_status(state,attachment_budget_error,warning=.true.)
            return
        end if
        allocate(combined(count_before+added))
        if(count_before>0)combined(:count_before)=state%attachments
        j=count_before
        do i=1,size(choices)
            if(.not.keep(i))cycle
            j=j+1
            combined(j)=choices(i)
        end do
        call move_alloc(combined,state%attachments)
        state%attachment_folder=folder
    end procedure append_draft_attachments

    module procedure on_detach
        type(studio_attachment),allocatable :: remaining(:)
        integer :: row,count

        select type(state=>data)
        type is(assistant_t)
            if(.not.allocated(state%attachments))return
            row=state%panel%attachment_list%currentRow()+1
            if(row<1.or.row>size(state%attachments))return
            call discard_attachment_copy(state%attachments(row))
            count=size(state%attachments)
            if(count==1)then
                deallocate(state%attachments)
                deallocate(state%attachment_folder)
            else
                allocate(remaining(count-1))
                remaining(:row-1)=state%attachments(:row-1)
                remaining(row:)=state%attachments(row+1:)
                call move_alloc(remaining,state%attachments)
            end if
            call update_controls(state)
        end select
    end procedure on_detach

    module procedure clear_attachment
        integer :: i

        if(allocated(state%attachments))then
            do i=1,size(state%attachments)
                call discard_attachment_copy(state%attachments(i))
            end do
            deallocate(state%attachments)
        end if
        if(allocated(state%attachment_folder))deallocate(state%attachment_folder)
        if(.not.state%panel%attachment_list%isNull())call state%panel%attachment_list%clear()
        if(.not.state%panel%attachment_bar%isNull())call state%panel%attachment_bar%hide()
    end procedure clear_attachment

    logical function save_current_chat(state) result(saved)
        type(assistant_t), intent(inout) :: state
        character(len=:), allocatable :: error
        saved=.false.
        if (state%busy.or..not.state%conversation%dirty) return

        call state%conversation%save(state%transcript%serialized(),state%session%serialize_history(),error)
        if (len(error)>0) then
            call show_assistant_status(state,error,warning=.true.)
            return
        end if
        call update_chat_status(state)
        call update_controls(state)
        call show_assistant_status(state,'Chat saved to its project folder.')
        saved=.true.
    end function save_current_chat
    logical function can_replace_chat(state) result(replace)
        type(assistant_t), intent(inout) :: state
        logical :: unsent
        integer :: choice
        unsent=len_trim(state%panel%prompt%toPlainText())>0.or.allocated(state%attachments).or.allocated(state%attached_selection)
        replace=.not.state%conversation%dirty.and..not.unsent
        if (replace) return

        choice=confirm_chat_replacement(state%panel%dock,state%conversation%dirty,unsent)
        select case(choice)
        case(QMessageBox_Save)
            replace=save_current_chat(state)
        case(QMessageBox_Discard)
            replace=.true.
        case default
            replace=.false.
        end select
    end function can_replace_chat

end submodule forcad_studio_ai_chat_ui
