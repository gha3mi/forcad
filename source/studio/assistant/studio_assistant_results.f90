module studio_assistant_results
    use, intrinsic :: iso_fortran_env, only: int64
    use qt, only: QDesktopServices_openUrl,QUrl_fromLocalFile,QJsonObject
    use studio_mcp_bridge, only: studio_tool_effect,checked_export_path
    use studio_platform_files, only: last_path_separator
    use studio_state, only: studio_t,studio_mesh_count
    use studio_selection, only: selection_target_t,selection_patch,selection_assembly,selection_mesh
    use studio_edit_history, only: document_undo_stamp
    use studio_presentation_text, only: integer_text
    use studio_document, only: document_has_patch
    use studio_multipatch_collection, only: count_multipatches
    implicit none(type,external)
    private
    public :: result_link, result_history, result_command, tool_link, open_export

    abstract interface
        subroutine result_command(s,action,targets)
            import studio_t,selection_target_t
            implicit none(type,external)
            type(studio_t),intent(inout),target :: s
            character(*),intent(in) :: action
            type(selection_target_t),intent(in) :: targets(:)
        end subroutine
    end interface

    type :: result_link
        integer(int64) :: document=-1,stamp=-1
        character(16) :: labels(3)=''
        integer :: count=0
        type(selection_target_t),allocatable :: targets(:)
        character(:),allocatable :: summary,path,retry_action
    contains
        procedure :: current
        procedure :: allow_correction
        procedure,private :: add
    end type

    type :: result_history
        type(result_link),allocatable :: items(:)
        integer :: count=0
        integer(int64) :: last_stamp=-1,last_document=-1
    contains
        procedure :: append
        procedure :: undo_token
        procedure :: recovered
        procedure :: clear
    end type

contains

    subroutine add(self,label)
        class(result_link),intent(inout) :: self
        character(*),intent(in) :: label

        self%count=self%count+1
        self%labels(self%count)=label
    end subroutine

    function tool_link(name,effect,problem) result(link)
        character(*),intent(in) :: name
        type(studio_tool_effect),intent(in) :: effect
        logical,intent(in),optional :: problem
        type(result_link) :: link
        integer :: i
        logical :: issue

        issue=.false.
        if(present(problem))issue=problem
        link%document=effect%document_revision
        link%stamp=effect%stamp
        link%summary=effect%summary
        link%path=effect%path
        if(effect%mesh>0)then
            link%targets=[selection_target_t(selection_mesh,effect%mesh)]
        else if(effect%assembly>0)then
            link%targets=[selection_target_t(selection_assembly,effect%assembly)]
        else if(allocated(effect%targets))then
            allocate(link%targets(size(effect%targets,2)))
            do i=1,size(link%targets)
                link%targets(i)=selection_target_t(selection_patch,effect%targets(2,i),effect%targets(1,i))
            end do
        else if(effect%rank/=0.and.effect%id>0)then
            link%targets=[selection_target_t(selection_patch,effect%id,effect%rank)]
        else
            allocate(link%targets(0))
        end if

        if(issue)then
            if(size(link%targets)>0)call link%add('Locate')
            call link%add('Explain')
            call link%add('Fix')
            return
        end if
        if(len(link%path)>0)then
            call link%add('Open file')
            call link%add('Open folder')
            return
        end if
        select case(name)
        case('edit_patch','transform_selection','transform_scene','deform_selection','set_material')
            if(size(link%targets)>0)then
                call link%add('Highlight')
                call link%add('Select')
            end if
        case('measure','closest_point')
            if(size(link%targets)>0)call link%add('Highlight')
            call link%add('Copy value')
        case('mesh','inspect_mesh_quality')
            if(effect%mesh>0)then
                call link%add('Show mesh')
                call link%add('Inspect')
            end if
        case('preview_interfaces','inspect_assembly','assemble')
            if(size(link%targets)>0)call link%add('Locate')
            if(effect%assembly>0)call link%add('Show joins')
        case default
            if(size(link%targets)>0)then
                call link%add('Locate')
                call link%add('Select')
            end if
        end select
        if(effect%undoable)call link%add('Undo')
    end function

    ! Keep only the operation and targets, never a copy of the user's request.
    subroutine allow_correction(self,name,args)
        class(result_link),intent(inout) :: self
        character(*),intent(in) :: name
        type(QJsonObject),intent(in) :: args

        self%retry_action=edit_key(name,args)
    end subroutine

    function edit_key(name,args) result(key)
        character(*),intent(in) :: name
        type(QJsonObject),intent(in) :: args
        character(:),allocatable :: key

        key=name//'/'//args%stringValue('op')//'/'//args%stringValue('action')//'/'//args%stringValue('mode')
        if(args%boolValue('reset'))key=key//'/reset'
        if(name=='set_material'.or.name=='set_light_source')key=key//'/'//args%stringValue('name')
        if(name=='set_material')then
            key=key//'/'//integer_text(args%intValue('face'))//'/'//args%stringValue('channel')
            if(args%contains('rgb'))key=key//'/rgb'
            if(args%contains('opacity'))key=key//'/opacity'
            if(args%contains('metallic'))key=key//'/metallic'
            if(args%contains('roughness'))key=key//'/roughness'
        end if
    end function

    logical function recovered(self,token,start,name,args,before,link) result(matched)
        class(result_history),intent(inout) :: self
        integer,intent(in) :: token,start
        character(*),intent(in) :: name
        type(QJsonObject),intent(in) :: args
        integer(int64),intent(in) :: before
        type(result_link),intent(in) :: link
        integer :: i

        matched=.false.
        if(token<=max(0,start).or.token>self%count)return
        associate(old=>self%items(token))
            if(.not.allocated(old%retry_action))return
            if(old%document/=link%document.or.old%stamp/=before.or.link%stamp==before)return
            if(old%retry_action/=edit_key(name,args))return
            if(size(old%targets)>0)then
                if(size(old%targets)/=size(link%targets))return
                do i=1,size(old%targets)
                    associate(a=>old%targets(i),b=>link%targets(i))
                        if(a%category/=b%category.or.a%id/=b%id.or.a%rank/=b%rank)return
                    end associate
                end do
            end if
            deallocate(old%retry_action)
            matched=.true.
        end associate
    end function

    logical function current(self,s)
        class(result_link),intent(in) :: self
        type(studio_t),intent(in) :: s
        integer :: i

        current=.false.
        if(self%document/=s%document%document_revision)return
        if(self%stamp/=document_undo_stamp(s%document))return
        if(.not.allocated(self%targets))return
        do i=1,size(self%targets)
            associate(t=>self%targets(i))
                if(t%id<=0)return
                select case(t%category)
                case(selection_patch)
                    if(.not.document_has_patch(s%document,t%rank,t%id))return
                case(selection_assembly)
                    if(t%id>count_multipatches(s%document%multipatches))return
                case(selection_mesh)
                    if(t%id>studio_mesh_count(s))return
                case default
                    return
                end select
            end associate
        end do
        current=.true.
    end function

    logical function open_export(s,link,folder) result(opened)
        type(studio_t),intent(in) :: s
        type(result_link),intent(in) :: link
        logical,intent(in) :: folder
        character(:),allocatable :: path

        opened=.false.
        if(link%document/=s%document%document_revision)return
        path=checked_export_path(s,link%path)
        if(len(path)==0)return
        if(folder)path=path(:last_path_separator(path))
        opened=QDesktopServices_openUrl(QUrl_fromLocalFile(path))
    end function

    subroutine append(self,link)
        class(result_history),intent(inout) :: self
        type(result_link),intent(in) :: link
        type(result_link),allocatable :: larger(:)

        if(.not.allocated(self%items))allocate(self%items(16))
        if(self%count==size(self%items))then
            allocate(larger(2*self%count))
            larger(:self%count)=self%items
            call move_alloc(larger,self%items)
        end if
        self%count=self%count+1
        self%items(self%count)=link
        self%last_stamp=-1
    end subroutine

    integer function undo_token(self,s) result(token)
        class(result_history),intent(inout) :: self
        type(studio_t),intent(in) :: s
        integer :: i

        token=-1
        if(self%count==0)return
        if(self%last_stamp==document_undo_stamp(s%document).and.self%last_document==s%document%document_revision)return
        self%last_stamp=document_undo_stamp(s%document)
        self%last_document=s%document%document_revision
        token=0
        do i=self%count,1,-1
            if(.not.any(self%items(i)%labels=='Undo'))cycle
            if(self%items(i)%stamp/=self%last_stamp.or.self%items(i)%document/=self%last_document)cycle
            if(.not.self%items(i)%current(s))cycle
            token=i
            return
        end do
    end function

    subroutine clear(self)
        class(result_history),intent(inout) :: self
        if(allocated(self%items))deallocate(self%items)
        self%count=0
        self%last_stamp=-1
    end subroutine
end module studio_assistant_results
