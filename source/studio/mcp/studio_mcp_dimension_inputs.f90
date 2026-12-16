module studio_mcp_dimension_inputs
    use qt, only: QJsonObject,QJsonValue_String
    use forcad, only: rk
    use studio_state, only: studio_t
    use studio_presentation_text, only: number_text
    use studio_dimensions, only: field_expression,studio_design_t
    use studio_parametric, only: dimension_ids
    use studio_mcp_arguments, only: bounded_integer,number_arg,read_geometry_identity
    use studio_mcp_inspection, only: design_revision,patch_kind
    implicit none(type,external)
    private
    public :: node_handle,check_revision,input_text,read_dimension_change
contains

    integer function node_handle(d,args,key) result(id)
        type(studio_design_t),allocatable,intent(in) :: d
        type(QJsonObject),intent(in) :: args
        character(*),intent(in) :: key
        id=0
        if(.not.allocated(d))return
        if(args%valueType(key)==QJsonValue_String)then
            id=d%model%id(args%stringValue(key))
        else
            id=d%local_handle(bounded_integer(args,key,1,huge(1)))
        end if
    end function

    subroutine check_revision(s,args,error)
        type(studio_t),intent(in) :: s
        type(QJsonObject),intent(in) :: args
        character(:),allocatable,intent(out) :: error
        error='Missing or stale design_revision. Run inspect_design and check the affected dimensions again.'
        if(args%stringValue('design_revision')/=design_revision(s))return
        if(allocated(s%document%patches%design))then
            associate(d=>s%document%patches%design)
                error='Restore the design model units before editing dimensions.'
                if(d%model%definition_count()>0.and.d%unit/=s%document%model_unit)return
            end associate
        end if
        error=''
    end subroutine

    ! Translate typed inputs to exactly the same fields used by the inline editor.
    subroutine input_text(d,input,creating,text,error)
        type(studio_design_t),allocatable,intent(in) :: d
        type(QJsonObject),intent(in) :: input
        logical,intent(in) :: creating
        character(:),allocatable,intent(out) :: text,error
        character(:),allocatable :: name
        real(rk) :: x
        integer :: id

        error='Supply exactly one value, expression or parameter per dimension.'
        if(count([input%contains('value'),input%contains('expression'),input%contains('parameter')])/=1)return
        if(input%contains('value'))then
            if(.not.number_arg(input,'value',x))return
            text=number_text(x)
        else if(input%contains('parameter'))then
            id=node_handle(d,input,'parameter')
            error='Reference an existing parameter by name or id from inspect_design.'
            if(id==0)return
            if(d%links(id)%kind/=0)return
            text=d%model%name(id)
        else
            text=trim(adjustl(input%stringValue('expression')))
            error='Supply a nonempty expression without an assignment.'
            if(len(text)==0.or.index(text,'=')/=0)return
        end if
        if(input%contains('name'))then
            name=trim(adjustl(input%stringValue('name')))
            error='Only new dimensions can have a name. Choose a valid identifier.'
            if(.not.creating.or.len(name)==0.or.index(name,'=')/=0)return
            text=name//'='//text
        end if
        error=''
    end subroutine

    subroutine read_dimension_change(s,args,id,text,error,approval)
        type(studio_t),intent(inout) :: s
        type(QJsonObject),intent(in) :: args
        integer,intent(out) :: id
        character(:),allocatable,intent(out) :: text,error
        character(:),allocatable,optional,intent(out) :: approval
        integer :: kind,variant
        integer,allocatable :: ids(:)
        character(:),allocatable :: name,kind_name,formula
        logical :: driving
        real(rk) :: value
        type(QJsonObject) :: input

        call check_revision(s,args,error)
        if(len(error)>0)return
        id=node_handle(s%document%patches%design,args,'parameter')
        error='Use a parameter name or id from inspect_design.'
        if(id==0)return
        associate(d=>s%document%patches%design)
            if(d%links(id)%kind/=0)return
            if(args%contains('target'))then
                error='The chosen parameter must be an input of the target patch.'
                if(.not.read_geometry_identity(args,kind_name,variant))return
                kind=patch_kind(kind_name)
                if(kind<1.or.kind>3)return
                call dimension_ids(s%document%patches,kind,variant,ids)
                if(.not.any(ids==id))return
            end if
            name=d%model%name(id)
            call d%model%get_parameter(name,value,formula,editable=driving)
            error='This dimension is linked. Edit its driver, or explicitly set replace_expression to true to replace the formula.'
            if(.not.driving.and..not.args%boolValue('replace_expression'))return
            input=args%objectValue('input')
            call input_text(s%document%patches%design,input,.false.,text,error)
            call input%delete()
            if(len(error)>0)return
        end associate
        if(present(approval))then
            approval='Change '//name//' from '//formula//' to '// &
                field_expression(text,s%document%model_unit,s%document%patches%design%links(id)%angle)//' and update dependent features?'
        end if
    end subroutine

end module studio_mcp_dimension_inputs
