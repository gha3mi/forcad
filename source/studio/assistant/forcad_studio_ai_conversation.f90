module forcad_studio_ai_conversation
    use forcad_studio_ai_session, only: assistant_session_t
    use forcad_studio_chat_history, only: chat_record_t, save_chat, project_chat_file
    implicit none(type, external)
    private

    public :: assistant_conversation_t

    type :: assistant_conversation_t
        character(:), allocatable :: id, title, provider, agent_model, agent_effort, provider_session
        character(:),allocatable :: project
        logical :: dirty=.false.
    contains
        procedure :: clear
        procedure :: same_provider
        procedure :: begin_turn
        procedure :: save
        procedure :: restore
    end type assistant_conversation_t

contains

    subroutine clear(conversation)
        class(assistant_conversation_t), intent(inout) :: conversation

        conversation%id=''
        conversation%title=''
        conversation%provider=''
        conversation%agent_model=''
        conversation%agent_effort=''
        conversation%provider_session=''
        conversation%project=''
        conversation%dirty=.false.
    end subroutine clear

    logical function same_provider(conversation,provider,agent_model) result(same)
        class(assistant_conversation_t), intent(in) :: conversation
        character(*), intent(in) :: provider,agent_model
        integer :: slash

        same=conversation%provider==provider.and.len_trim(provider)>0
        if(.not.same.or.provider/='OpenCode CLI'.or.conversation%agent_model==agent_model)return

        ! OpenCode names models as provider/model. Its default has no known provider.
        slash=index(agent_model,'/')
        same=slash>1.and.index(conversation%agent_model,'/')==slash
        if(same)same=conversation%agent_model(:slash)==agent_model(:slash)
    end function same_provider

    subroutine begin_turn(conversation,session)
        class(assistant_conversation_t), intent(inout) :: conversation
        type(assistant_session_t), intent(inout) :: session

        associate(request=>session%request)
            ! The visible transcript spans agents. Only the current provider's turns are replayable.
            if(conversation%project/=request%working_directory.or. &
                .not.conversation%same_provider(request%model,request%agent_model))then
                call session%clear_turns()
                conversation%provider_session=''
            else if(conversation%agent_model/=request%agent_model)then
                conversation%provider_session=''
            end if
            request%resume_session=conversation%provider_session
            request%history=''
            if(len(request%resume_session)==0)request%history=session%serialize_history()
            conversation%project=request%working_directory
            conversation%dirty=.true.
            conversation%provider=request%model
            conversation%agent_model=request%agent_model
            conversation%agent_effort=request%agent_effort
            if(len(conversation%title)==0)conversation%title=title_from_prompt(request%question)
        end associate
    end subroutine begin_turn

    subroutine save(conversation,transcript,history,error)
        class(assistant_conversation_t), intent(inout) :: conversation
        character(*), intent(in) :: transcript,history
        character(:), allocatable, intent(out) :: error
        type(chat_record_t) :: record
        character(:),allocatable :: path

        error='Could not open the conversation’s project folder.'
        path=project_chat_file(conversation%project)
        if(len(path)==0)return
        record%id=conversation%id
        record%title=conversation%title
        record%transcript=transcript
        record%history=history
        record%model=conversation%provider
        record%agent_model=conversation%agent_model
        record%agent_effort=conversation%agent_effort
        call save_chat(record,error,path)
        if(len(error)>0)return
        conversation%id=record%id
        conversation%dirty=.false.
    end subroutine save

    subroutine restore(conversation,record,project)
        class(assistant_conversation_t), intent(inout) :: conversation
        type(chat_record_t), intent(in) :: record
        character(*),intent(in) :: project

        conversation%project=project
        conversation%id=record%id
        conversation%title=record%title
        conversation%provider=record%model
        conversation%agent_model=record%agent_model
        conversation%agent_effort=record%agent_effort
        conversation%provider_session=''
        conversation%dirty=.false.
    end subroutine restore

    function title_from_prompt(question) result(title)
        character(*), intent(in) :: question
        character(:), allocatable :: title
        integer, parameter :: limit=84
        integer :: i,cut,byte

        title=trim(adjustl(question))
        do i=1,len(title)
            if(index(achar(9)//achar(10)//achar(13),title(i:i))>0)title(i:i)=' '
        end do
        if(len_trim(title)==0)title='Conversation'
        if(len(title)<=limit)return
        cut=limit+1
        do while(cut>1)
            byte=iachar(title(cut:cut))
            if(byte<128.or.byte>191)exit
            cut=cut-1
        end do
        title=trim(title(:cut-1))//'…'
    end function title_from_prompt

end module forcad_studio_ai_conversation
