module studio_diagnostics
    use fordebug, only: debug,debug_error
    use studio_presentation_text, only: integer_text, without_nul
    use studio_scene, only: project_patch_exists
    use studio_single_patch, only: active_patch_id
    use studio_state, only: studio_t, workspace_diagnostic_t, studio_mesh_valid
    use studio_workspace_selection, only: selected_group, selected_mesh, workspace_selection_key
    implicit none(type, external)
    private

    public :: studio_diagnostic_summary, record_studio_diagnostic, clear_studio_diagnostic
    public :: show_studio_diagnostic, record_workspace_issue

contains

    subroutine clear_studio_diagnostic(s,operation)
        type(studio_t),intent(inout) :: s
        character(*),optional,intent(in) :: operation

        if(s%diagnostic%cause%ok)return
        if(present(operation))then
            if(s%diagnostic%operation/=operation)return
        end if
        s%diagnostic=workspace_diagnostic_t()
    end subroutine

    subroutine record_studio_diagnostic(s,diagnostic,detail,repeated,operation)
        type(studio_t),intent(inout) :: s
        type(debug),intent(in) :: diagnostic
        character(*),optional,intent(in) :: detail,operation
        logical,optional,intent(out) :: repeated
        character(:),allocatable :: key
        character(128) :: action

        if(present(repeated))repeated=.false.
        if(diagnostic%ok)then
            call clear_studio_diagnostic(s,operation)
            return
        end if
        action=diagnostic%get_location()
        if(present(operation))action=operation
        key=workspace_selection_key(s)
        associate(previous=>s%diagnostic)
            if(present(repeated).and.allocated(previous%selection_key))then
                repeated=previous%operation==action.and.previous%document_revision==s%document%document_revision.and.previous%selection_key==key.and. &
                    previous%cause%get_code()==diagnostic%get_code().and.previous%cause%get_location()==diagnostic%get_location()
            end if
            previous%operation=action
            previous%cause=diagnostic
            call move_alloc(key,previous%selection_key)
            previous%document_revision=s%document%document_revision
            if(allocated(previous%detail))deallocate(previous%detail)
            if(present(detail))then
                if(detail/=diagnostic%get_message())previous%detail=detail
            end if
        end associate
    end subroutine

    ! Workspace operations can include extended text such as a list of failed interfaces.
    subroutine record_workspace_issue(s,code,location,message,suggestion)
        type(studio_t),intent(inout) :: s
        integer,intent(in) :: code
        character(*),intent(in) :: location,message,suggestion
        type(debug) :: diagnostic
        integer :: last
        character(:),allocatable :: summary

        if(len_trim(message)==0)then
            call clear_studio_diagnostic(s,location)
            return
        end if
        last=index(message,new_line('a'))-1
        if(last<0)last=len_trim(message)
        if(last==0.or.last>len(diagnostic%get_message()))then
            summary='See Messages for the full diagnostic.'
        else
            summary=message(:last)
        end if
        call diagnostic%set(code=code,category='workspace',location=location,message=summary,suggestion=suggestion,severity=debug_error)
        call record_studio_diagnostic(s,diagnostic,message)
    end subroutine

    subroutine show_studio_diagnostic(s,diagnostic,timeout,operation,detail)
        type(studio_t),intent(inout) :: s
        type(debug),intent(in) :: diagnostic
        integer,intent(in) :: timeout
        character(*),optional,intent(in) :: operation,detail
        character(:),allocatable :: message
        logical :: repeated

        call record_studio_diagnostic(s,diagnostic,detail,repeated,operation)
        if(diagnostic%ok)return
        message=trim(diagnostic%get_message())
        if(allocated(s%diagnostic%detail))message=s%diagnostic%detail
        call s%status%showMessage(message,timeout,warning=.not.diagnostic%has_info(), &
            detail=trim(diagnostic%get_suggestion()),record=.not.repeated)
    end subroutine

    function studio_diagnostic_summary(s) result(text)
        type(studio_t),intent(in) :: s
        character(:),allocatable :: text
        integer :: mesh,group,i

        text=''
        mesh=selected_mesh(s)
        group=selected_group(s)
        if(mesh>0)then
            if(.not.studio_mesh_valid(s,mesh)) then
                text='Check the mesh source, then choose Mesh → Update stale.'
            end if
        else if(group>0)then
            associate(validation=>s%document%multipatches%groups(group)%validation)
                if(.not.validation%valid.and.allocated(validation%message))text=validation%message
                if(allocated(validation%joins))then
                    do i=1,size(validation%joins)
                        if(validation%joins(i)%valid.or..not.allocated(validation%joins(i)%message))cycle
                        if(len(text)>650)exit
                        call add_issue('Interface '//integer_text(i)//' · '//validation%joins(i)%message)
                    end do
                end if
            end associate
        else if(s%live_scene%valid)then
            if(allocated(s%live_probe%diagnostic))then
                call add_issue(s%live_probe%diagnostic)
            else if(.not.s%live_probe%valid.and.allocated(s%live_probe%message))then
                call add_issue(s%live_probe%message)
            end if
        else if(allocated(s%live_scene%diagnostic))then
            if(project_patch_exists(s%document%show_templates,s%entity_kind,active_patch_id(s%entity_kind,catalog=s%document%patches),patches=s%document%patches)) then
                call add_issue(s%live_scene%diagnostic)
            end if
        end if
        associate(issue=>s%diagnostic)
            if(.not.issue%cause%ok.and.issue%document_revision==s%document%document_revision)then
                if(issue%selection_key==workspace_selection_key(s))then
                    if(allocated(issue%detail))then
                        call add_issue(issue%detail)
                    else
                        call add_issue(issue%cause%get_message())
                    end if
                    call add_issue(issue%cause%get_suggestion())
                end if
            end if
        end associate
        text=without_nul(text)
    contains
        subroutine add_issue(issue)
            character(*),intent(in) :: issue
            if(len_trim(issue)==0)return
            if(text==issue)return
            if(len(text)>0)text=text//new_line('a')
            text=text//trim(issue)
        end subroutine add_issue
    end function studio_diagnostic_summary

end module studio_diagnostics
