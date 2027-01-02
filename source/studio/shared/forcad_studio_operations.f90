module forcad_studio_operations
    use qt, only: QJsonArray,QJsonObject,QJsonValue
    use fordebug, only: debug,debug_error
    use forcad_studio_mcp_inspection, only: describe_diagnostic
    use forcad_studio_command_registry, only: commands,command_entry,command_index,command_available,direct_command, &
        operation_needs_approval,command_records_edit,command_requires_approval,local_only
    use forcad_studio_state, only: studio_t
    use forcad_studio_mcp_schema, only: studio_mcp_catalog,studio_mcp_tool_schema,studio_mcp_valid_arguments,command_input_schema
    use forcad_studio_commands, only: project_remove_command,remove_multipatch_command,inspector_section_command_base,export_mesh_command
    use forcad_studio_exchange, only: studio_exchange_suffix
    implicit none(type,external)
    private
    public :: validate_light_change
    public :: activate_command,execute_operation,prepare_operation,dispatch_operation,requires_approval,reject_request

    interface
        recursive module subroutine activate_command(s,id,arguments,result)
            implicit none(type,external)
            type(studio_t),intent(inout),target :: s
            integer,intent(in) :: id
            type(QJsonObject),intent(in),optional :: arguments
            type(QJsonObject),intent(out),optional :: result
        end subroutine activate_command

        module subroutine validate_light_change(s,args,error)
            implicit none(type,external)
            type(studio_t),intent(inout) :: s
            type(QJsonObject),intent(in) :: args
            character(:),allocatable,intent(out) :: error
        end subroutine

        module subroutine prepare_operation(s,name,args,error)
            implicit none(type,external)
            type(studio_t),intent(in) :: s
            character(:),allocatable,intent(inout) :: name
            type(QJsonObject),intent(inout) :: args
            character(:),allocatable,intent(out) :: error
        end subroutine prepare_operation

        recursive module subroutine dispatch_operation(s,tool,arguments,result)
            implicit none(type,external)
            type(studio_t),intent(inout),target :: s
            character(*),intent(in) :: tool
            type(QJsonObject),intent(in) :: arguments
            type(QJsonObject),intent(out) :: result
        end subroutine dispatch_operation
    end interface

contains

    recursive subroutine execute_operation(s,tool,arguments,result)
        type(studio_t),intent(inout),target :: s
        character(*),intent(in) :: tool
        type(QJsonObject),intent(in) :: arguments
        type(QJsonObject),intent(out) :: result
        type(QJsonObject) :: args
        character(:),allocatable :: name,error

        name=tool
        args=arguments%copy()
        call prepare_operation(s,name,args,error)
        if(len(error)>0)then
            result=QJsonObject()
            call reject_request(result,error)
        else
            call dispatch_operation(s,name,args,result)
        end if
        call args%delete()
    end subroutine execute_operation

    ! Keep protocol detail (including the argument path) separate from the
    ! bounded cause. Never copy a request payload or local path into the latter.
    subroutine reject_request(result,error,diagnostic,denied,stale)
        type(QJsonObject),intent(inout) :: result
        character(*),intent(in) :: error
        type(debug),optional,intent(in) :: diagnostic
        logical,optional,intent(in) :: denied,stale
        type(debug) :: issue
        logical :: refused,changed

        refused=.false.
        if(present(denied))refused=denied
        changed=.false.
        if(present(stale))changed=stale
        call result%insert('ok',.false.)
        if(changed)then
            call result%insert('approval_invalidated',.true.)
            call issue%set(code=2102,category='assistant',location='review_request',severity=debug_error, &
                message='The reviewed request is no longer current.', &
                suggestion='Inspect the current selection and document before requesting approval again.')
        else if(refused)then
            call result%insert('denied',.true.)
            call issue%set(code=2103,category='assistant',location='review_request',severity=debug_error, &
                message='The user declined the proposed change.',suggestion='Leave the document unchanged.')
        else if(present(diagnostic))then
            if(diagnostic%has_error())issue=diagnostic
        end if
        if(issue%ok)call issue%set(code=2101,category='assistant',location='prepare_operation',severity=debug_error, &
            message='The tool request is invalid or unavailable.', &
            suggestion='Check the reported field against the tool schema and inspect available commands.')
        call describe_diagnostic(result,issue)
        if(present(diagnostic).and..not.changed.and..not.refused)then
            if(diagnostic%has_error())then
                call result%insert('error',trim(issue%get_message()))
                return
            end if
        end if
        call result%insert('error',error)
    end subroutine

    logical function requires_approval(name,args) result(required)
        character(*),intent(in) :: name
        type(QJsonObject),intent(in) :: args

        if(name=='execute')then
            required=command_requires_approval(args%stringValue('command'))
        else
            required=operation_needs_approval(name,args%boolValue('preview',.false.))
        end if
    end function requires_approval

    logical function valid_input(args,schema,error) result(valid)
        type(QJsonObject),intent(in) :: args,schema
        character(:),allocatable,intent(out) :: error
        type(QJsonValue) :: value

        valid=.false.
        error='Unknown operation.'
        if(schema%isEmpty())return
        value=QJsonValue(args)
        valid=studio_mcp_valid_arguments(value,schema,error)
        call value%delete()
    end function valid_input

    subroutine resolve_inputs(s,entry,catalog,name,args,error)
        type(studio_t),intent(in) :: s
        type(command_entry),intent(in) :: entry
        type(QJsonArray),intent(in) :: catalog
        character(:),allocatable,intent(inout) :: name
        type(QJsonObject),intent(inout) :: args
        character(:),allocatable,intent(out) :: error
        type(QJsonObject) :: inputs,schema,inspector
        type(QJsonArray) :: steps
        character(:),allocatable :: suffix
        integer :: section
        logical :: valid,enabled

        inputs=args%objectValue('arguments')
        schema=command_input_schema(catalog,entry)
        valid=valid_input(inputs,schema,error)
        call schema%delete()
        if(.not.valid)then
            error=trim(entry%key)//' '//error//' Check list_commands with include_schema=true.'
            call inputs%delete()
            return
        end if
        if(direct_command(entry))then
            call inputs%delete()
            return
        end if
        if(len_trim(entry%extension)>0)then
            suffix=studio_exchange_suffix(inputs%stringValue('path'))
            if(suffix=='.igs')suffix='.iges'
            if(suffix/=entry%extension)then
                error='Choose a '//trim(entry%extension)//' file for '//trim(entry%label)//'.'
                call inputs%delete()
                return
            end if
        end if
        if(entry%extension=='.vtk')call inputs%insert('mesh',entry%id==export_mesh_command)
        if(len_trim(entry%op)>0)call inputs%insert(trim(entry%selector),trim(entry%op))
        select case(entry%id)
        case(project_remove_command)
            call inputs%insert('selection',.true.)
        case(remove_multipatch_command)
            call inputs%insert('kind','assembly')
            call inputs%insert('id',s%selected_multipatch)
        case(inspector_section_command_base+1:inspector_section_command_base+2)
            section=entry%id-inspector_section_command_base
            enabled=inputs%boolValue('enabled',.not.s%inspector%headers(section)%isChecked())
            call inputs%remove('enabled')
            inspector=QJsonObject()
            call inspector%insert(trim(entry%field),enabled)
            call inputs%insert('inspector',inspector)
            call inspector%delete()
        case default
            continue
        end select
        name=trim(entry%route)
        call args%delete()
        if(name=='build_model'.and.len_trim(entry%op)>0)then
            steps=QJsonArray()
            call steps%append(inputs)
            args=QJsonObject()
            call args%insert('steps',steps)
            call steps%delete()
        else
            args=inputs%copy()
        end if
        call inputs%delete()
        schema=studio_mcp_tool_schema(catalog,name)
        valid=valid_input(args,schema,error)
        call schema%delete()
    end subroutine resolve_inputs
end module forcad_studio_operations
