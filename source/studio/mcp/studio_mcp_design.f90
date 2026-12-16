module studio_mcp_design
    use qt, only: QJsonArray,QJsonObject,QJsonValue_String,QJsonValue_Object,QJsonValue_Array
    use forcad, only: rk,coordinate_frame,design_definition
    use studio_dimensions, only: feature_action
    use studio_state, only: studio_t,repaint_all
    use studio_presentation_text, only: integer_text,number_text
    use studio_mcp_dimension_inputs, only: node_handle,check_revision,input_text,read_dimension_change
    use studio_dimensions, only: dimension_edit,resolve_fields,retired
    use studio_parametric, only: primitive_fields,profile_dimension_input,create_design_patch,edit_dimension,dimension_ids,manage_parameter
    use studio_forcad, only: primitive_actions,line_shape,rectangle_shape,cylinder_shape
    use studio_forcad_primitives, only: primitive_placement
    use studio_mcp_arguments, only: only_fields,bounded_integer,vector_arg,real_array_arg, &
        read_geometry_identity,frame_argument,unit_name
    use studio_mcp_inspection, only: design_revision,patch_kind,patch_identity,describe_selection,default_scene_page,max_scene_page
    use studio_ui, only: rebuild_project_tree,on_assistant_model_created,refresh_inspector,refresh_knot_table,sync_controls
    implicit none(type,external)
    private
    public :: inspect_design,change_dimension,linked_primitive,linked_profile
    integer,parameter :: summary_limit=8
contains

    subroutine describe_node(s,id,item)
        type(studio_t),intent(inout) :: s
        integer,intent(in) :: id
        type(QJsonObject),intent(out) :: item
        type(design_definition) :: info
        character(:),allocatable :: name,formula,op
        integer,allocatable :: inputs(:),users(:)
        integer :: kind,variant
        real(rk) :: x
        logical :: driving
        type(QJsonObject) :: target

        item=QJsonObject()
        associate(catalog=>s%document%patches)
            associate(d=>catalog%design)
                name=d%model%name(id)
                call item%insert('id',d%persistent_id(id))
                call item%insert('name',name)
                kind=d%links(id)%kind
                if(kind==0)then
                    call item%insert('type','parameter')
                    call d%model%get_parameter(name,x,formula,editable=driving)
                    call item%insert('project_parameter',d%links(id)%independent)
                    if(d%links(id)%number)then
                        call item%insert('unit','unitless')
                    else if(d%links(id)%angle)then
                        x=x*180/acos(-1.0_rk)
                        call item%insert('unit','deg')
                    else
                        call item%insert('unit',unit_name(d%unit))
                    end if
                    call item%insert('value',x)
                    call item%insert('expression',formula)
                    call item%insert('driving',driving)
                else if(kind<0)then
                    call item%insert('type','frame')
                else
                    call item%insert('type','feature')
                    call d%model%get_definition(id,info)
                    op=feature_action(info%op)
                    call item%insert('op',op)
                    call item%insert('frozen',d%links(id)%frozen.or.info%detached)
                    variant=d%links(id)%variant
                    if(variant>0)then
                        if(catalog%linked_feature(kind,variant)==id)then
                            target=patch_identity(s,kind,variant)
                            call item%insert('target',target)
                            call target%delete()
                        end if
                    end if
                end if
                call d%model%dependencies(name,inputs,users)
                call connections('inputs',inputs)
                call connections('users',users)
            end associate
        end associate
    contains
        subroutine connections(key,handles)
            character(*),intent(in) :: key
            integer,intent(in) :: handles(:)
            type(QJsonArray) :: refs
            integer :: i
            refs=QJsonArray()
            do i=1,min(summary_limit,size(handles))
                call refs%append(s%document%patches%design%persistent_id(handles(i)))
            end do
            call item%insert(key,refs)
            call item%insert(key//'_count',size(handles))
            call refs%delete()
        end subroutine
    end subroutine

    subroutine inspect_design(s,args,result,error)
        type(studio_t),intent(inout) :: s
        type(QJsonObject),intent(in) :: args
        type(QJsonObject),intent(inout) :: result
        character(:),allocatable,intent(out) :: error
        character(:),allocatable :: scope,kind_name
        type(QJsonArray) :: entries
        type(QJsonObject) :: entry
        integer,allocatable :: ids(:)
        integer :: id,kind,variant,offset,limit,total,n,i,first,last
        logical :: filtered

        scope=args%stringValue('scope')
        if(scope=='')scope='all'
        offset=bounded_integer(args,'offset',0,huge(1),0)
        limit=bounded_integer(args,'limit',1,max_scene_page,default_scene_page)
        error='Use a nonnegative offset and a valid page limit.'
        if(offset<0.or.limit<1)return
        id=0
        associate(catalog=>s%document%patches)
            if(args%contains('target'))then
                error='Choose a single linked patch by kind and id or a design node.'
                if(args%contains('node'))return
                if(.not.read_geometry_identity(args,kind_name,variant))return
                kind=patch_kind(kind_name)
                if(kind<1.or.kind>3)return
                id=catalog%linked_feature(kind,variant)
                if(id==0)return
                if(scope=='parameters')call dimension_ids(catalog,kind,variant,ids)
            else if(args%contains('node'))then
                id=node_handle(catalog%design,args,'node')
                error='Unknown design node. Use an id or name from inspect_design.'
                if(id==0)return
            end if
            n=0
            if(allocated(catalog%design))n=catalog%design%model%definition_count()
            select case(scope)
            case('inputs','users')
                error='Choose a node or target to inspect its direct inputs or users.'
                if(id==0)return
                associate(model=>catalog%design%model)
                    if(scope=='inputs')then
                        call model%dependencies(model%name(id),inputs=ids)
                    else
                        call model%dependencies(model%name(id),users=ids)
                    end if
                end associate
            case('all','parameters','features')
                if(id>0.and..not.allocated(ids))ids=[id]
            case default
                error='Choose all, parameters, features, inputs or users.'
                return
            end select
            if(allocated(ids))n=size(ids)
            entries=QJsonArray()
            ! Filter by the cheap binding metadata. Only expand nodes on this page.
            filtered=scope=='parameters'.or.scope=='features'
            if(allocated(catalog%design))filtered=filtered.or.catalog%design%removed>0
            if(filtered)then
                first=1
                last=n
                total=0
            else
                first=min(n,offset)+1
                last=first-1+min(limit,n-(first-1))
                total=n
            end if
            do i=first,last
                id=i
                if(allocated(ids))id=ids(i)
                if(filtered)then
                    kind=catalog%design%links(id)%kind
                    if(kind==retired)cycle
                    if(scope=='parameters'.and.kind/=0)cycle
                    if(scope=='features'.and.kind<=0)cycle
                    total=total+1
                    if(total<=offset.or.total-offset>limit)cycle
                end if
                call describe_node(s,id,entry)
                call entries%append(entry)
                call entry%delete()
            end do
        end associate
        call result%insert('design_revision',design_revision(s))
        call result%insert('unit',unit_name(s%document%model_unit))
        call result%insert('definitions',entries)
        call result%insert('total',total)
        call result%insert('has_more',total-offset>limit)
        if(total-offset>limit)call result%insert('next_offset',offset+limit)
        call entries%delete()
        error=''
    end subroutine

    subroutine change_dimension(s,args,result,error)
        type(studio_t),intent(inout) :: s
        type(QJsonObject),intent(in) :: args
        type(QJsonObject),intent(inout) :: result
        character(:),allocatable,intent(out) :: error
        integer :: id,i
        integer,allocatable :: outputs(:)
        character(:),allocatable :: text,action
        logical :: changed
        type(QJsonObject) :: item
        type(QJsonArray) :: patches

        call read_dimension_change(s,args,id,text,error)
        if(len(error)>0)return
        action=args%stringValue('action')
        if(len(action)==0.or.action=='set')then
            call edit_dimension(s%document,id,text,s%document%model_unit,changed,error,outputs)
        else
            call manage_parameter(s%document,action,id,args%stringValue('name'),text,args%stringValue('quantity'), &
                s%document%model_unit,changed,error)
            if(len(error)>0)return
            if(changed)then
                if(action=='rename')call rebuild_project_tree(s)
                call refresh_inspector(s)
                call sync_controls(s)
            end if
            call result%insert('changed',changed)
            call result%insert('design_revision',design_revision(s))
            call result%insert('updated_count',0)
            if(id>0)then
                call describe_node(s,id,item)
                call result%insert('parameter',item)
                call result%insert('summary',item%stringValue('name')//' = '//item%stringValue('expression'))
                call item%delete()
            else
                call result%insert('summary','Deleted unused parameter')
            end if
            return
        end if
        if(len(error)>0)return
        if(changed)then
            s%live_scene%valid=.false.
            call refresh_inspector(s)
            call refresh_knot_table(s)
            call sync_controls(s)
            call repaint_all(s)
        end if
        call result%insert('changed',changed)
        call result%insert('design_revision',design_revision(s))
        call describe_node(s,id,item)
        call result%insert('parameter',item)
        if(changed)then
            call result%insert('summary',item%stringValue('name')//' = '//number_text(item%doubleValue('value'))//' '// &
                item%stringValue('unit')//' · Updated patches '//integer_text(size(outputs)))
        else
            call result%insert('summary',item%stringValue('name')//' unchanged')
        end if
        call item%delete()
        patches=QJsonArray()
        do i=1,min(summary_limit,size(outputs))
            associate(link=>s%document%patches%design%links(outputs(i)))
                item=patch_identity(s,link%kind,link%variant)
                call patches%append(item)
                call item%delete()
            end associate
        end do
        call result%insert('updated_count',size(outputs))
        call result%insert('updated_truncated',size(outputs)>summary_limit)
        call result%insert('updated',patches)
        call patches%delete()
    end subroutine

    subroutine finish_linked(s,name,edit,result,error)
        type(studio_t),intent(inout) :: s
        character(*),intent(in) :: name
        type(dimension_edit),intent(inout) :: edit
        type(QJsonObject),intent(inout) :: result
        character(:),allocatable,intent(out) :: error
        type(QJsonObject) :: item
        type(QJsonArray) :: created
        integer :: id

        call create_design_patch(s%document%patches,edit,name,error)
        if(len(error)>0)return
        call on_assistant_model_created(s,0,edit%kind,edit%variant,0)
        id=s%document%patches%linked_feature(edit%kind,edit%variant)
        call describe_selection(s,result)
        call result%insert('design_revision',design_revision(s))
        call describe_node(s,id,item)
        call result%insert('feature',item)
        call result%insert('summary','Created '//name//' · Linked dimensions '//integer_text(size(edit%fields)))
        call item%delete()
        item=patch_identity(s,edit%kind,edit%variant)
        if(edit%source>0)then
            call result%insert('created',item)
        else
            created=QJsonArray()
            call created%append(item)
            call result%insert('created',created)
            call created%delete()
        end if
        call item%delete()
    end subroutine

    subroutine linked_profile(s,args,operation,kind,id,direction,origin,key,result,error)
        type(studio_t),intent(inout) :: s
        type(QJsonObject),intent(in) :: args
        integer,intent(in) :: operation,kind,id
        real(rk),intent(in) :: direction(3),origin(3)
        character(*),intent(in) :: key
        type(QJsonObject),intent(inout) :: result
        character(:),allocatable,intent(out) :: error
        type(dimension_edit) :: edit
        type(QJsonObject) :: input
        character(:),allocatable :: text
        real(rk) :: value

        call check_revision(s,args,error)
        if(len(error)>0)return
        input=args%objectValue(key)
        call input_text(s%document%patches%design,input,.true.,text,error)
        call input%delete()
        if(len(error)>0)return
        call profile_dimension_input(s%document,operation,kind,id,text,s%document%model_unit,direction,origin,edit,value,error)
        if(len(error)>0)return
        if(edit%source==0)then
            error='Linked construction requires a linked profile. Use inspect_design to check its dimensions.'
            return
        end if
        call finish_linked(s,args%stringValue('name'),edit,result,error)
    end subroutine

    subroutine linked_primitive(s,args,result,handled,error)
        type(studio_t),intent(inout) :: s
        type(QJsonObject),intent(in) :: args
        type(QJsonObject),intent(inout) :: result
        logical,intent(out) :: handled
        character(:),allocatable,intent(out) :: error
        type(QJsonArray) :: steps
        type(QJsonObject) :: step

        handled=.false.
        if(args%valueType('steps')/=QJsonValue_Array)return
        steps=args%arrayValue('steps')
        if(steps%size()==1)then
            step=steps%objectAt(0)
            handled=step%contains('dimensions').or.step%contains('design_revision')
            if(handled)then
                error='Create one linked feature per call without outputs or assembly.'
                if(only_fields(args,'|steps|'))call create_primitive(s,step,result,error)
            end if
            call step%delete()
        end if
        call steps%delete()
    end subroutine

    subroutine create_primitive(s,step,result,error)
        type(studio_t),intent(inout) :: s
        type(QJsonObject),intent(in) :: step
        type(QJsonObject),intent(inout) :: result
        character(:),allocatable,intent(out) :: error
        type(dimension_edit) :: edit
        type(coordinate_frame) :: base
        type(QJsonObject) :: input
        type(QJsonArray) :: fields
        character(10) :: labels(3),anchor
        character(:),allocatable :: text(:),field
        real(rk) :: values(3),origin(3)
        real(rk),allocatable :: normal(:)
        integer :: i,n,op

        call check_revision(s,step,error)
        if(len(error)>0)return
        op=findloc(primitive_actions,step%stringValue('op'),dim=1)
        error='Use a linked primitive with origin, dimensions and design_revision instead of values.'
        if(op<line_shape.or.step%valueType('dimensions')/=QJsonValue_Array)return
        if(.not.only_fields(step,'|op|name|origin|frame|normal|dimensions|design_revision|'))return
        if(len_trim(adjustl(step%stringValue('name')))==0.or.index(step%stringValue('name'),achar(0))/=0)then
            error='Give the linked feature a nonempty name.'
            return
        end if
        if(.not.vector_arg(step,'origin',origin))return
        edit%shape=op
        if(op==rectangle_shape.or.op==cylinder_shape)then
            edit%kind=2
        else
            edit%kind=merge(1,3,op<rectangle_shape)
        end if
        edit%variant=s%document%patches%patch_count(edit%kind)+1
        if(step%contains('frame'))then
            error='Choose a named or inline frame from inspect.'
            if(.not.frame_argument(step,'frame',s%document%frames,base))return
            if(step%valueType('frame')==QJsonValue_String)then
                edit%frame_index=s%document%frames%index_of(step%stringValue('frame'))
                edit%base=base
                base=coordinate_frame()
            end if
        end if
        if(step%contains('normal'))then
            error='Supply a normal as three components.'
            if(.not.real_array_arg(step,'normal',normal,3))return
        end if
        call primitive_placement(op,origin,edit%placement,error,normal,base)
        if(len(error)>0)return
        fields=step%arrayValue('dimensions')
        n=fields%size()
        call primitive_fields(op,n==3,labels,anchor,values)
        if(n/=count(labels/=''))then
            error='Check dimensions and order for this shape. Lines take endpoint XYZ or length and angle in degrees.'
        else
            if(op==line_shape)then
                if(n==3)then
                    edit%origin=origin
                else
                    edit%placement%origin=base%point_to_world(origin)
                end if
            end if
            allocate(character(1)::text(n))
            text(:)=''
            do i=1,n
                input=fields%objectAt(i-1)
                call input_text(s%document%patches%design,input,.true.,field,error)
                call input%delete()
                if(len(error)>0)exit
                if(len(field)>len(text))text=text//repeat(' ',len(field)-len(text))
                text(i)=field
            end do
        end if
        call fields%delete()
        if(len(error)>0)return
        associate(doc=>s%document)
            call resolve_fields(doc%patches%design,doc%model_unit,edit%kind,edit%variant,labels(:n),text, &
                doc%model_unit,edit%fields,values(:n),error)
        end associate
        if(len(error)>0)return
        call finish_linked(s,step%stringValue('name'),edit,result,error)
    end subroutine

end module studio_mcp_design
