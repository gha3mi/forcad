module forcad_studio_mcp_design
    use fordebug, only: debug
    use forcad_studio_mcp_inspection, only: describe_diagnostic, design_revision, patch_kind, patch_identity, describe_selection, &
        default_scene_page, max_scene_page
    use qt, only: QJsonArray,QJsonObject,QJsonValue_String,QJsonValue_Object,QJsonValue_Array
    use forcad_core, only: rk, frame_t => frame, world_frame, feature,sketch_constraint
    use forcad_studio_state, only: studio_t
    use forcad_studio_labels, only: integer_text,number_text
    use forcad_studio_mcp_dimensions, only: node_handle,check_revision,input_text,read_dimension_change
    use forcad_studio_dimensions, only: dimension_edit,resolve_fields,retired
    use forcad_studio_parametric, only: primitive_fields,profile_dimension_input,create_design_patch,dimension_ids
    use forcad_studio_core_primitives, only: primitive_actions, line_shape, rectangle_shape, cylinder_shape, primitive_placement
    use forcad_studio_mcp_arguments, only: number_rows,only_fields,bounded_integer,vector_arg,real_array_arg, &
        read_geometry_identity,frame_argument,unit_name
    use forcad_studio_ui, only: on_assistant_model_created,apply_parameter_edit
    implicit none(type,external)
    private
    public :: inspect_design,change_dimension,linked_primitive,linked_profile,linked_sketch
    integer,parameter :: summary_limit=8
contains

    subroutine describe_node(s,id,item)
        type(studio_t),intent(inout) :: s
        integer,intent(in) :: id
        type(QJsonObject),intent(out) :: item
        type(feature) :: info
        character(:),allocatable :: name,formula,op
        integer,allocatable :: inputs(:),users(:)
        integer :: kind,variant,nfree
        integer,allocatable :: redundant(:)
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
                    call d%model%parameter(name,x,formula,editable=driving)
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
                    call d%model%feature(id,info)
                    op=info%operation()
                    call item%insert('op',op)
                    if(op=='sketch')then
                        call d%model%sketch_data(name,free_dof=nfree,redundant=redundant)
                        call item%insert('vertices',info%selector())
                        call item%insert('free_dof',nfree)
                        call item%insert('redundant_count',size(redundant))
                    else if(op=='sketch_edge')then
                        call item%insert('segment',info%selector())
                        call item%insert('sketch',d%persistent_id(info%source()))
                    end if
                    call item%insert('frozen',d%links(id)%frozen.or.info%is_detached())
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

    subroutine inspect_study(s,args,id,scope,result,error)
        use forcad_studio_background, only: run_design_study,study_unit,study_page_size
        use forcad_studio_mcp_arguments, only: insert_numbers,number_arg
        type(studio_t),target,intent(inout) :: s
        type(QJsonObject),intent(in) :: args
        integer,intent(in) :: id
        character(*),intent(in) :: scope
        type(QJsonObject),intent(inout) :: result
        character(:),allocatable,intent(out) :: error
        type(QJsonArray) :: rows,row
        type(debug) :: issue
        integer,allocatable :: drivers(:),responses(:)
        integer :: i,n
        logical :: matrix
        real(rk),allocatable :: samples(:,:),values(:,:),steps(:),column(:)
        real(rk) :: step

        error='Choose driving parameters and responses by name or design node ID from inspect_design.'
        if(.not.allocated(s%document%patches%design))return
        matrix=args%contains('drivers').or.args%contains('responses')
        if(args%contains('drivers'))then
            if(args%contains('driver'))return
            if(.not.read_nodes('drivers',drivers))return
        else
            drivers=[node_handle(s%document%patches%design,args,'driver')]
            if(drivers(1)<=0)return
        end if
        if(args%contains('responses'))then
            if(id/=0)return
            if(.not.read_nodes('responses',responses))return
        else
            if(id<=0)return
            responses=[id]
        end if
        if(scope=='sweep')then
            error='Supply one sample row per trial with one finite value per driver in model units or radians.'
            if(.not.only_fields(args,'|scope|node|target|driver|drivers|responses|samples|'))return
            if(args%valueType('samples')/=QJsonValue_Array)return
            rows=args%arrayValue('samples')
            n=rows%size()
            call rows%delete()
            if(n<1.or.n>study_page_size)return
            if(matrix)then
                if(.not.number_rows(args,'samples',samples,size(drivers),n))return
            else
                if(.not.real_array_arg(args,'samples',column,n))return
                samples=reshape(column,[n,1])
            end if
            call run_design_study(s,drivers,responses,values,error,issue,samples=samples)
        else
            error='Supply one positive step per driver in model units or radians, or omit steps for automatic spacing.'
            if(.not.only_fields(args,'|scope|node|target|driver|drivers|responses|step|steps|'))return
            if(args%contains('steps'))then
                if(args%contains('step'))return
                if(.not.real_array_arg(args,'steps',steps,size(drivers)))return
                if(any(steps<=0))return
            else if(args%contains('step'))then
                if(size(drivers)/=1)return
                if(.not.number_arg(args,'step',step))return
                if(step<=0)return
                steps=[step]
            end if
            call run_design_study(s,drivers,responses,values,error,issue,steps=steps)
        end if
        if(.not.issue%ok)call describe_diagnostic(result,issue)
        if(len(error)>0)return
        call result%insert('design_revision',design_revision(s))
        call result%insert('scope',scope)
        if(matrix)then
            call describe_axis('driver',drivers)
            call describe_axis('response',responses)
            rows=QJsonArray()
            ! Reuse a contiguous row across the C boundary.
            allocate(column(size(values,2)))
            do i=1,size(values,1)
                row=QJsonArray()
                column(:)=values(i,:)
                call row%appendDoubles(column)
                call rows%append(row)
                call row%delete()
            end do
            call result%insert('values',rows)
            call rows%delete()
        else
            associate(d=>s%document%patches%design)
                call result%insert('driver',d%model%name(drivers(1)))
                call result%insert('driver_unit',study_unit(d,drivers(1)))
                call result%insert('response',d%model%name(id))
                call result%insert('response_unit',study_unit(d,id))
                call result%insert('unit',unit_name(s%document%model_unit))
                call result%insert('measure_power',d%links(id)%kind)
            end associate
            call insert_numbers(result,'values',values(:,1))
        end if
    contains
        logical function read_nodes(key,handles) result(ok)
            character(*),intent(in) :: key
            integer,allocatable,intent(out) :: handles(:)
            type(QJsonArray) :: nodes
            integer :: j,count

            ok=.false.
            if(args%valueType(key)/=QJsonValue_Array)return
            nodes=args%arrayValue(key)
            count=nodes%size()
            if(count>0.and.count<=study_page_size)then
                allocate(handles(count))
                associate(d=>s%document%patches%design)
                    do j=1,count
                        if(nodes%typeAt(j-1)==QJsonValue_String)then
                            handles(j)=d%model%id(nodes%stringAt(j-1))
                        else
                            handles(j)=d%local_handle(nodes%intAt(j-1))
                        end if
                        if(handles(j)<=0)exit
                    end do
                    ok=j>count
                end associate
            end if
            call nodes%delete()
        end function read_nodes

        subroutine describe_axis(key,handles)
            character(*),intent(in) :: key
            integer,intent(in) :: handles(:)
            type(QJsonArray) :: names,units
            integer :: j

            names=QJsonArray()
            units=QJsonArray()
            associate(d=>s%document%patches%design)
                do j=1,size(handles)
                    call names%append(d%model%name(handles(j)))
                    call units%append(study_unit(d,handles(j)))
                end do
            end associate
            call result%insert(key//'s',names)
            call result%insert(key//'_units',units)
            call names%delete()
            call units%delete()
        end subroutine describe_axis
    end subroutine inspect_study

    subroutine inspect_design(s,args,result,error)
        type(studio_t),intent(inout),target :: s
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
            if(allocated(catalog%design))n=catalog%design%model%feature_count()
            if(scope=='sweep'.or.scope=='sensitivity')then
                call inspect_study(s,args,id,scope,result,error)
                return
            end if
            error='Use study inputs only with the sweep or sensitivity scope.'
            if(args%contains('drivers').or.args%contains('responses').or.args%contains('steps'))return
            if(args%contains('driver').or.args%contains('samples').or.args%contains('step'))return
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
        type(studio_t),intent(inout),target :: s
        type(QJsonObject),intent(in) :: args
        type(QJsonObject),intent(inout) :: result
        character(:),allocatable,intent(out) :: error
        integer :: id,i
        integer,allocatable :: outputs(:)
        character(:),allocatable :: text,action
        logical :: changed
        type(QJsonObject) :: item
        type(QJsonArray) :: patches
        type(debug) :: issue

        call read_dimension_change(s,args,id,text,error)
        if(len(error)>0)return
        action=args%stringValue('action')
        if(len(action)==0)action='set'
        call apply_parameter_edit(s,action,id,args%stringValue('name'),text,args%stringValue('quantity'), &
            s%document%model_unit,changed,error,outputs,issue)
        if(.not.issue%ok)call describe_diagnostic(result,issue,error)
        if(len(error)>0)return
        if(action/='set')then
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
        type(studio_t),intent(inout),target :: s
        character(*),intent(in) :: name
        type(dimension_edit),intent(inout) :: edit
        type(QJsonObject),intent(inout) :: result
        character(:),allocatable,intent(out) :: error
        type(QJsonObject) :: item
        type(QJsonArray) :: created
        integer :: id
        type(debug) :: diagnostic

        call create_design_patch(s%document%patches,edit,name,error,diagnostic)
        if(.not.diagnostic%ok)call describe_diagnostic(result,diagnostic)
        if(len(error)>0)return
        call on_assistant_model_created(s,0,edit%kind,edit%variant,0)
        id=s%document%patches%linked_feature(edit%kind,edit%variant)
        call describe_selection(s,result)
        call result%insert('design_revision',design_revision(s))
        call describe_node(s,id,item)
        call result%insert('feature',item)
        if(item%contains('free_dof'))then
            call result%insert('summary','Created '//name//' · Free DOF '//integer_text(item%intValue('free_dof'))// &
                ' · Redundant constraints '//integer_text(item%intValue('redundant_count')))
        else
            call result%insert('summary','Created '//name//' · Linked dimensions '//integer_text(size(edit%fields)))
        end if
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
        type(studio_t),intent(inout),target :: s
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
        type(studio_t),intent(inout),target :: s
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

    subroutine dimension_strings(s,fields,text,error)
        type(studio_t),intent(in) :: s
        type(QJsonArray),intent(in) :: fields
        character(:),allocatable,intent(out) :: text(:),error
        type(QJsonObject) :: input
        character(:),allocatable :: field
        integer :: i,n

        error=''
        n=fields%size()
        allocate(character(1)::text(n))
        text(:)=''
        do i=1,n
            input=fields%objectAt(i-1)
            call input_text(s%document%patches%design,input,.true.,field,error)
            call input%delete()
            if(len(error)>0)return
            if(len(field)>len(text))text=text//repeat(' ',len(field)-len(text))
            text(i)=field
        end do
    end subroutine dimension_strings

    subroutine linked_sketch(s,args,result,error,source)
        use forcad_studio_parametric, only: sketch_input,sketch_edge_input
        type(studio_t),intent(inout),target :: s
        type(QJsonObject),intent(in) :: args
        type(QJsonObject),intent(inout) :: result
        character(:),allocatable,intent(out) :: error
        integer,optional,intent(in) :: source
        type(dimension_edit) :: edit
        type(sketch_constraint),allocatable :: rules(:)
        type(QJsonArray) :: fields
        type(QJsonObject) :: input
        character(:),allocatable :: text(:),name,frame
        real(rk),allocatable :: points(:,:)
        integer :: i,n

        call check_revision(s,args,error)
        if(len(error)>0)return
        name=trim(args%stringValue('name'))
        error='Choose a sketch or segment name.'
        if(len(name)==0.or.index(name,achar(0))>0)return
        if(present(source))then
            call sketch_edge_input(s%document,source,bounded_integer(args,'segment',1,huge(1)),edit,error)
        else
            error='Supply consistent XY or XYZ rows, a named working frame, and one or more sketch constraints.'
            if(.not.number_rows(args,'vertices',points,2))then
                if(.not.number_rows(args,'vertices',points,3))return
            end if
            frame='World'
            if(args%contains('frame'))frame=args%stringValue('frame')
            if(len_trim(frame)==0)return
            fields=args%arrayValue('constraints')
            n=fields%size()
            allocate(rules(n))
            do i=1,n
                input=fields%objectAt(i-1)
                associate(r=>rules(i))
                    if(len(input%stringValue('kind'))<=len(r%kind))r%kind=input%stringValue('kind')
                    r%a=bounded_integer(input,'a',1,huge(1))
                    r%b=bounded_integer(input,'b',1,huge(1),0)
                    r%c=bounded_integer(input,'c',1,huge(1),0)
                    r%d=bounded_integer(input,'d',1,huge(1),0)
                    r%driver=bounded_integer(input,'driver',1,huge(1),0)
                end associate
                call input%delete()
            end do
            call fields%delete()
            if(n<1)return
            if(args%contains('dimensions'))then
                fields=args%arrayValue('dimensions')
                call dimension_strings(s,fields,text,error)
                call fields%delete()
                if(len(error)>0)return
                call sketch_input(s%document,points,rules,edit,error,text,args%boolValue('closed'),frame)
            else
                call sketch_input(s%document,points,rules,edit,error,closed=args%boolValue('closed'),frame=frame)
            end if
        end if
        if(len(error)==0)call finish_linked(s,name,edit,result,error)
    end subroutine linked_sketch

    subroutine create_primitive(s,step,result,error)
        type(studio_t),intent(inout),target :: s
        type(QJsonObject),intent(in) :: step
        type(QJsonObject),intent(inout) :: result
        character(:),allocatable,intent(out) :: error
        type(dimension_edit) :: edit
        type(frame_t) :: base
        type(QJsonArray) :: fields
        character(10) :: labels(3),anchor
        character(:),allocatable :: text(:)
        real(rk) :: values(3),origin(3)
        real(rk),allocatable :: normal(:)
        integer :: n,op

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
                base=world_frame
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
            call dimension_strings(s,fields,text,error)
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

end module forcad_studio_mcp_design
