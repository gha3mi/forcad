module studio_mcp_construction
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use forcad_utils, only: valid_knot_vector
    use qt, only: QJsonValue_Double,QJsonValue_Bool, QJsonArray, QJsonObject, QJsonValue_Array, QJsonValue_Object
    use studio_construction_draft, only: construction_draft,prepare_draft
    use studio_mcp_interfaces, only: read_expected,interface_item
    use studio_edit_history, only: document_undo_stamp
    use studio_viewport_camera, only: fit_viewport_bounds
    use studio_mcp_inspection, only: revision_text,default_scene_page,max_scene_page
    use studio_state, only: repaint_all, studio_t, dp, studio_mesh_count, append_studio_mesh
    use studio_scene, only: project_patch_exists
    use studio_single_patch, only: studio_native_patch, single_patch_count, active_patch_id, publish_native_patches
    use studio_model_plan, only: model_step, build_model_plan, model_plan_max_steps
    use studio_construction, only: construction_actions, publish_construction
    use studio_curved_volume_plan, only: curved_volume_level, build_curved_volume_plan, &
        curved_volume_max_levels, curved_volume_sectors
    use studio_forcad, only: native_patch_kind,primitive_actions
    use studio_multipatch, only: multipatch_join
    use studio_multipatch_collection, only: publish_constructed_assembly
    use studio_mesh, only: studio_mesh_t
    use studio_ui, only: on_assistant_model_created
    use studio_mcp_arguments, only: only_fields, bounded_integer, number_arg, vector_arg, integer_array_arg,real_array_arg
    use studio_mcp_inspection, only: describe_selection, patch_identity, assembly_identity, mesh_identity, patch_kind
    use studio_presentation_text, only: integer_text
    implicit none(type, external)
    private

    public :: apply_preview_click,discard_preview_click
    public :: preview_model,build_model, construct_existing, build_curved_volume

contains

    subroutine build_model(s,args,result,error)
        type(studio_t),intent(inout),target :: s
        type(QJsonObject),intent(in) :: args
        type(QJsonObject),intent(inout) :: result
        character(:),allocatable,intent(out) :: error
        type(QJsonArray) :: created
        type(QJsonObject) :: item
        type(studio_native_patch),allocatable :: patches(:)
        character(96),allocatable :: names(:)
        integer :: i,kind,id,before(3),rank

        if(args%contains('preview_revision'))then
            call apply_construction(s,args,result,error)
            return
        end if
        if(allocated(s%construction))then
            error='A construction is on screen. Apply its preview_revision, revise the preview, or discard it before building different steps.'
            return
        end if
        error='Supply modeling steps or a preview revision.'
        if(.not.only_fields(args,'|steps|'))return
        call parse_construction(args,patches,names,error)
        if(len(error)>0)return
        before=[(single_patch_count(i,catalog=s%document%patches),i=1,3)]
        call publish_native_patches(patches,names,kind,id,error,operation='construction',catalog=s%document%patches)
        if(len(error)>0)return
        call on_assistant_model_created(s,0,kind,id,0)
        created=QJsonArray()
        do rank=1,3
            do i=before(rank)+1,single_patch_count(rank,catalog=s%document%patches)
                item=patch_identity(s,rank,i)
                call created%append(item)
                call item%delete()
            end do
        end do
        call result%insert('created',created)
        call created%delete()
        call describe_selection(s,result)
    end subroutine build_model

    subroutine parse_construction(args,patches,names,error)
        type(QJsonObject),intent(in) :: args
        type(studio_native_patch),allocatable,intent(out) :: patches(:)
        character(96),allocatable,intent(out) :: names(:)
        character(:),allocatable,intent(out) :: error
        type(QJsonArray) :: list
        type(QJsonObject) :: item
        type(model_step),allocatable :: steps(:)
        integer :: i
        logical :: valid
        error='Supply one or more ordered modeling steps.'
        if(args%valueType('steps')/=QJsonValue_Array)return
        list=args%arrayValue('steps')
        if(list%size()<1)then
            call list%delete()
            return
        end if
        allocate(steps(list%size()))
        do i=1,size(steps)
            valid=list%typeAt(i-1)==QJsonValue_Object
            if(.not.valid)error='Supply an object for step '//integer_text(i)//'.'
            if(valid)then
                item=list%objectAt(i-1)
                valid=parse_model_step(item,steps(i))
                if(.not.valid)then
                    error='Invalid arguments for step '//integer_text(i)//' ('//item%stringValue('op')//'). '
                    select case(item%stringValue('op'))
                    case('nurbs')
                        error=error//'Supply degrees and knots for each axis, one XYZ point per tensor control and, if present, one positive weight per point.'
                    case('boundary')
                        error=error//'Supply a previous surface or volume step as source and a numbered side.'
                    case('extrude','revolve')
                        error=error//'Supply the earlier source step and values as an XYZ vector. Revolve also requires origin and angle in degrees.'
                    case('loft','sweep')
                        error=error//'Use sections of earlier steps for loft, or source and spine for sweep.'
                    case default
                        error=error//'Use the op and name, an XYZ origin and a three-number values array for the primitive dimensions. A point needs only its origin.'
                    end select
                end if
                call item%delete()
            end if
            if(valid)cycle
            call list%delete()
            return
        end do
        call list%delete()
        call build_model_plan(steps,patches,names,error)
        if(len(error)>0)return
    end subroutine

    subroutine apply_preview_click(data)
        class(*),intent(inout),optional :: data
        type(QJsonObject) :: args,result
        character(:),allocatable :: error
        select type(s=>data)
        type is(studio_t)
            if(.not.allocated(s%construction))return
            if(s%dragging.or.s%control_dragging.or.s%updating.or.allocated(s%deformation%draft))return
            args=QJsonObject()
            result=QJsonObject()
            call args%insert('preview_revision',s%construction%ticket)
            call apply_construction(s,args,result,error)
            if(len(error)>0)call s%status%showMessage(error,5000)
            call args%delete()
            call result%delete()
        end select
    end subroutine

    subroutine discard_preview_click(data)
        class(*),intent(inout),optional :: data
        select type(s=>data)
        type is(studio_t)
            call discard_draft(s)
        end select
    end subroutine

    subroutine discard_draft(s)
        type(studio_t),intent(inout) :: s
        if(allocated(s%construction))deallocate(s%construction)
        if(.not.s%construction_bar%isNull())call s%construction_bar%hide()
        if(.not.s%surface%isNull())call s%surface%update()
    end subroutine

    subroutine preview_model(s,args,result,error)
        type(studio_t),intent(inout),target :: s
        type(QJsonObject),intent(in) :: args
        type(QJsonObject),intent(inout) :: result
        character(:),allocatable,intent(out) :: error
        type(construction_draft),allocatable :: draft
        type(studio_native_patch),allocatable :: patches(:)
        character(96),allocatable :: names(:)
        type(multipatch_join),allocatable :: expected(:)
        logical,allocatable :: oriented(:)
        integer,allocatable :: outputs(:)
        integer :: i,n,rank,offset,limit
        logical :: first
        if(args%contains('cancel'))then
            error='Supply the current preview revision to cancel.'
            if(.not.only_fields(args,'|cancel|preview_revision|').or..not.args%boolValue('cancel'))return
            if(.not.allocated(s%construction))return
            if(args%stringValue('preview_revision')/=s%construction%ticket)return
            call discard_draft(s)
            call result%insert('cancelled',.true.)
            error=''
            return
        end if
        offset=bounded_integer(args,'offset',0,huge(1),fallback=0)
        limit=bounded_integer(args,'limit',1,max_scene_page,fallback=default_scene_page)
        error='Supply a nonnegative offset and a valid interface page limit.'
        if(offset<0.or.limit<1)return
        if(args%contains('preview_revision'))then
            error='The construction preview changed. Preview the intended design again.'
            if(.not.only_fields(args,'|preview_revision|offset|limit|').or..not.allocated(s%construction))return
            if(s%construction%ticket/=args%stringValue('preview_revision').or.s%construction%stamp/=document_undo_stamp(s%document))return
            call describe_draft(s%construction,offset,limit,result)
            error=''
            return
        end if
        error='Supply steps, optional output step numbers, and an optional assembly name and intended joins.'
        if(.not.only_fields(args,'|steps|outputs|assembly|expected|offset|limit|'))return
        allocate(draft)
        draft%assembly=trim(args%stringValue('assembly'))
        if(args%contains('assembly').and.len(draft%assembly)==0)return
        if(args%contains('expected').and.len(draft%assembly)==0)return
        call parse_construction(args,patches,names,error)
        if(len(error)>0)return
        n=size(patches)
        if(args%contains('outputs'))then
            error='Choose distinct output step numbers from the plan.'
            if(.not.integer_array_arg(args,'outputs',outputs,1,n,n))return
        else
            outputs=[(i,i=1,n)]
        end if
        n=size(outputs)
        allocate(draft%patches(n))
        draft%names=names(outputs)
        do i=1,n
            if(any(outputs(:i-1)==outputs(i)))return
            call move_alloc(patches(outputs(i))%geometry,draft%patches(i)%geometry)
        end do
        rank=native_patch_kind(draft%patches(1)%geometry)
        error='Expected joins must identify distinct output boundaries.'
        if(.not.read_expected(args,rank,expected,oriented))return
        call prepare_draft(draft,expected,oriented,error)
        if(len(error)>0)return
        s%construction_serial=s%construction_serial+1
        draft%stamp=document_undo_stamp(s%document)
        draft%ticket=revision_text(s%document%document_revision)//'/'//revision_text(s%construction_serial)
        call describe_draft(draft,offset,limit,result)
        first=.not.allocated(s%construction)
        call move_alloc(draft,s%construction)
        if(first.and..not.s%document%scene%framed.and..not.s%surface%isNull())then
            call fit_viewport_bounds(s,s%construction%lower,s%construction%upper,.true.)
        end if
        if(.not.s%construction_bar%isNull())then
            call s%construction_apply%setEnabled(s%construction%ready)
            call s%construction_bar%show()
        end if
        if(.not.s%surface%isNull())call s%surface%update()
    end subroutine

    subroutine describe_draft(draft,offset,limit,result)
        type(construction_draft),intent(in) :: draft
        integer,intent(in) :: offset,limit
        type(QJsonObject),intent(inout) :: result
        type(QJsonArray) :: items
        type(QJsonObject) :: row
        integer,allocatable :: members(:)
        integer :: i,total,last
        call result%insert('preview_revision',draft%ticket)
        call result%insert('can_apply',draft%ready)
        call result%insert('summary',draft%summary)
        call result%insert('output_count',size(draft%patches))
        items=QJsonArray()
        members=[(i,i=1,size(draft%patches))]
        total=0
        do i=1,draft%interfaces%count
            if(draft%interfaces%rows(i)%b==0)cycle
            total=total+1
            if(total<=offset.or.total-offset>limit)cycle
            row=interface_item(draft%kind,members,draft%interfaces%rows(i),0)
            call items%append(row)
            call row%delete()
        end do
        last=min(offset,total)+items%size()
        call result%insert('interface_count',total)
        call result%insert('has_more',last<total)
        call result%insert('next_offset',last)
        call result%insert('interfaces',items)
        call items%delete()
    end subroutine

    subroutine apply_construction(s,args,result,error)
        type(studio_t),intent(inout),target :: s
        type(QJsonObject),intent(in) :: args
        type(QJsonObject),intent(inout) :: result
        character(:),allocatable,intent(out) :: error
        type(QJsonArray) :: list
        type(QJsonObject) :: item
        integer :: group,kind,id,i,before(3)
        error='The construction preview changed. Preview the intended design again before Apply.'
        if(.not.only_fields(args,'|preview_revision|').or..not.allocated(s%construction))return
        associate(d=>s%construction)
            if(args%stringValue('preview_revision')/=d%ticket.or.d%stamp/=document_undo_stamp(s%document))return
            error=d%summary
            if(.not.d%ready)return
            group=0
            before=[(single_patch_count(i,catalog=s%document%patches),i=1,3)]
            if(len(d%assembly)>0)then
                call publish_constructed_assembly(s%document%multipatches,d%assembly,d%patches,d%names,d%joins,group,error,catalog=s%document%patches)
                if(len(error)>0)return
                kind=d%kind
                id=0
                item=assembly_identity(s,group)
                call result%insert('assembly',item)
                call item%delete()
            else
                call publish_native_patches(d%patches,d%names,kind,id,error,operation='construction',catalog=s%document%patches)
                if(len(error)>0)return
            end if
        end associate
        call discard_draft(s)
        call on_assistant_model_created(s,group,kind,id,0)
        list=QJsonArray()
        do kind=1,3
            do i=before(kind)+1,single_patch_count(kind,catalog=s%document%patches)
                item=patch_identity(s,kind,i)
                call list%append(item)
                call item%delete()
            end do
        end do
        call result%insert('created',list)
        call list%delete()
    end subroutine

    subroutine construct_existing(s,args,result,error)
        type(studio_t),intent(inout),target :: s
        type(QJsonObject),intent(in) :: args
        type(QJsonObject),intent(inout) :: result
        character(:),allocatable,intent(out) :: error
        type(QJsonObject) :: item
        integer,allocatable :: profile_ids(:)
        integer :: operation,kind,i,created_kind,created_id,spine,degree,available
        real(dp) :: vector(3),center(3),angle
        character(:),allocatable :: name

        operation=findloc(construction_actions,args%stringValue('op'),dim=1)
        error='Choose extrude, revolve, sweep or loft.'
        if(operation==0)return
        name=trim(adjustl(args%stringValue('name')))
        error='Enter a name for the result.'
        if(len(name)==0.or.index(name,achar(0))/=0)return
        kind=patch_kind(args%stringValue('kind'))
        error='Choose existing curve or surface profiles by ID.'
        if(kind<1.or.kind>2)return
        available=single_patch_count(kind,catalog=s%document%patches)
        if(operation==4)then
            if(.not.integer_array_arg(args,'profiles',profile_ids,2,available,available))return
        else
            if(.not.integer_array_arg(args,'profiles',profile_ids,1,1,available))return
        end if
        if(.not.all([(project_patch_exists(s%document%show_templates,kind,profile_ids(i),patches=s%document%patches),i=1,size(profile_ids))]))return

        error='Supply the fields required for this construction.'
        select case(operation)
        case(1)
            if(.not.only_fields(args,'|op|kind|profiles|name|vector|'))return
            if(.not.vector_arg(args,'vector',vector))return
            call publish_construction(operation,kind,profile_ids,name,created_kind,error,vector=vector,catalog=s%document%patches)
        case(2)
            if(.not.only_fields(args,'|op|kind|profiles|name|vector|axis_point|angle_degrees|'))return
            if(.not.vector_arg(args,'vector',vector))return
            if(.not.vector_arg(args,'axis_point',center))return
            if(.not.number_arg(args,'angle_degrees',angle))return
            call publish_construction(operation,kind,profile_ids,name,created_kind,error, &
                vector=vector,axis_point=center,angle_degrees=angle,catalog=s%document%patches)
        case(3)
            if(.not.only_fields(args,'|op|kind|profiles|name|spine|'))return
            spine=bounded_integer(args,'spine',1,single_patch_count(1,catalog=s%document%patches))
            error='Choose an existing curve ID for the sweep path.'
            if(.not.project_patch_exists(s%document%show_templates,1,spine,patches=s%document%patches))return
            call publish_construction(operation,kind,profile_ids,name,created_kind,error,spine=spine,catalog=s%document%patches)
        case(4)
            if(.not.only_fields(args,'|op|kind|profiles|name|degree|'))return
            degree=bounded_integer(args,'degree',0,size(profile_ids)-1,fallback=0)
            error='Choose zero for automatic degree or a positive loft degree lower than the section count.'
            if(degree<0)return
            if(degree>0)then
                call publish_construction(operation,kind,profile_ids,name,created_kind,error,degree=degree,catalog=s%document%patches)
            else
                call publish_construction(operation,kind,profile_ids,name,created_kind,error,catalog=s%document%patches)
            end if
        case default
            return
        end select
        if(len(error)>0)return
        created_id=active_patch_id(created_kind,catalog=s%document%patches)
        call on_assistant_model_created(s,0,created_kind,created_id,0)
        item=patch_identity(s,created_kind,created_id)
        call result%insert('created',item)
        call item%delete()
        call describe_selection(s,result)
    end subroutine construct_existing

    subroutine build_curved_volume(s,args,result,error)
        type(studio_t),intent(inout),target :: s
        type(QJsonObject),intent(in) :: args
        type(QJsonObject),intent(inout) :: result
        character(:),allocatable,intent(out) :: error
        character(:),allocatable :: name
        type(curved_volume_level),allocatable :: levels(:)
        type(studio_native_patch),allocatable :: patches(:)
        character(96),allocatable :: names(:)
        type(multipatch_join),allocatable :: joins(:)
        type(studio_mesh_t) :: mesh
        type(QJsonArray) :: list
        type(QJsonObject) :: item
        integer,allocatable :: cells(:)
        integer :: i,group,mesh_id
        logical :: valid

        error='Supply a name, 2 to 12 axial levels, and optional mesh_cells.'
        if(.not.only_fields(args,'|name|levels|mesh_cells|'))return
        name=trim(args%stringValue('name'))
        if(len(name)==0.or.len(name)>96.or.index(name,achar(0))/=0)return
        if(args%valueType('levels')/=QJsonValue_Array)return
        if(args%contains('mesh_cells'))then
            error='Enter three positive integer mesh cell counts.'
            if(.not.integer_array_arg(args,'mesh_cells',cells,3,3,huge(1)-1))return
        end if
        list=args%arrayValue('levels')
        if(list%size()<2.or.list%size()>curved_volume_max_levels)then
            call list%delete()
            error='A curved volume requires 2 to 12 axial levels.'
            return
        end if
        allocate(levels(list%size()))
        do i=1,size(levels)
            valid=list%typeAt(i-1)==QJsonValue_Object
            if(valid)then
                item=list%objectAt(i-1)
                valid=parse_curved_level(item,levels(i),i==1)
                call item%delete()
            end if
            if(valid)cycle
            call list%delete()
            error='Invalid curved volume level '//integer_text(i)// &
                '. Supply z and radius, with control_radius or sectors only after the first level.'
            return
        end do
        call list%delete()
        call build_curved_volume_plan(levels,patches,names,joins,error)
        if(len(error)>0)return

        mesh_id=0
        if(allocated(cells))then
            call publish_constructed_assembly(s%document%multipatches,name,patches,names,joins,group,error,cells+1,mesh,catalog=s%document%patches)
            if(len(error)>0)return
            call append_studio_mesh(s,mesh)
            mesh_id=studio_mesh_count(s)
            item=mesh_identity(s,mesh_id)
            call result%insert('mesh',item)
            call item%delete()
        else
            call publish_constructed_assembly(s%document%multipatches,name,patches,names,joins,group,error,catalog=s%document%patches)
            if(len(error)>0)return
        end if
        call on_assistant_model_created(s,group,3,0,mesh_id)
        item=assembly_identity(s,group)
        call result%insert('assembly',item)
        call item%delete()
        call result%insert('patch_count',size(patches))
        call result%insert('interface_count',size(joins))
        call describe_selection(s,result)
    end subroutine build_curved_volume

    logical function parse_model_step(args,step) result(valid)
        type(QJsonObject),intent(in) :: args
        type(model_step),intent(out) :: step
        character(:),allocatable :: name,op
        real(dp) :: vector(3),angle

        valid=.false.
        op=args%stringValue('op')
        name=trim(args%stringValue('name'))
        if(len(name)==0.or.len(name)>len(step%name).or.index(name,achar(0))/=0)return
        step%name=name
        if(any(op==primitive_actions))then
            if(.not.only_fields(args,'|op|name|origin|values|'))return
            if(.not.vector_arg(args,'origin',vector))return
            step%origin=vector
            if(op/='point'.or.args%contains('values'))then
                if(.not.vector_arg(args,'values',vector))return
                step%values=vector
            end if
        else
            select case(op)
            case('nurbs')
                if(.not.read_spline(args,step))return
            case('boundary')
                if(.not.only_fields(args,'|op|name|source|side|'))return
                step%source=bounded_integer(args,'source',1,huge(1))
                step%side=bounded_integer(args,'side',1,6)
                if(min(step%source,step%side)<1)return
            case('extrude')
                if(.not.only_fields(args,'|op|name|source|values|'))return
                step%source=bounded_integer(args,'source',1,model_plan_max_steps)
                if(step%source<1.or..not.vector_arg(args,'values',vector))return
                step%values=vector
            case('revolve')
                if(.not.only_fields(args,'|op|name|source|origin|values|angle|'))return
                step%source=bounded_integer(args,'source',1,model_plan_max_steps)
                if(step%source<1.or..not.vector_arg(args,'origin',vector))return
                step%origin=vector
                if(.not.vector_arg(args,'values',vector))return
                step%values=vector
                if(.not.number_arg(args,'angle',angle))return
                step%angle=angle
            case('sweep')
                if(.not.only_fields(args,'|op|name|source|spine|'))return
                step%source=bounded_integer(args,'source',1,model_plan_max_steps)
                step%spine=bounded_integer(args,'spine',1,model_plan_max_steps)
                if(min(step%source,step%spine)<1)return
            case('loft')
                if(.not.only_fields(args,'|op|name|sections|degree|'))return
                step%degree=bounded_integer(args,'degree',0,model_plan_max_steps,fallback=0)
                if(step%degree<0)return
                if(.not.integer_array_arg(args,'sections',step%sections,2,model_plan_max_steps,model_plan_max_steps))return
            case default
                return
            end select
        end if
        step%op=op
        valid=.true.
    end function parse_model_step

    logical function read_spline(args,step) result(valid)
        type(QJsonObject),intent(in) :: args
        type(model_step),intent(inout) :: step
        type(QJsonArray) :: knots,points,row,wrap
        integer,allocatable :: degrees(:)
        real(dp),allocatable :: xyz(:)
        integer :: i,j,n,controls
        valid=.false.
        if(.not.only_fields(args,'|op|name|degrees|knots|points|weights|wrap|'))return
        if(.not.integer_array_arg(args,'degrees',degrees,1,3,huge(1)-1,minimum=0))return
        if(args%valueType('knots')/=QJsonValue_Array.or.args%valueType('points')/=QJsonValue_Array)return
        step%rank=size(degrees)
        allocate(step%spline)
        associate(data=>step%spline)
            data%degree(:step%rank)=degrees
            knots=args%arrayValue('knots')
            n=1
            valid=knots%size()==step%rank
            do i=1,step%rank
                if(.not.valid)exit
                valid=knots%typeAt(i-1)==QJsonValue_Array
                if(.not.valid)exit
                row=knots%arrayAt(i-1)
                controls=row%size()-degrees(i)-1
                valid=controls>degrees(i).and.all([(row%typeAt(j)==QJsonValue_Double,j=0,row%size()-1)])
                if(valid)then
                    data%axes(i)%knots=row%toDoubles()
                    valid=valid_knot_vector(data%axes(i)%knots,controls,degrees(i)).and.n<=huge(1)/controls
                end if
                call row%delete()
                if(.not.valid)exit
                data%counts(i)=controls
                n=n*controls
            end do
            call knots%delete()
            if(.not.valid)return
            points=args%arrayValue('points')
            valid=points%size()==n
            if(valid)allocate(data%points(n,3))
            do i=1,n
                if(.not.valid)exit
                valid=points%typeAt(i-1)==QJsonValue_Array
                if(.not.valid)exit
                row=points%arrayAt(i-1)
                valid=row%size()==3.and.all([(row%typeAt(j)==QJsonValue_Double,j=0,2)])
                if(valid)then
                    xyz=row%toDoubles()
                    valid=all(ieee_is_finite(xyz))
                    data%points(i,:)=xyz
                end if
                call row%delete()
            end do
            call points%delete()
            if(.not.valid)return
            if(args%contains('weights'))then
                valid=real_array_arg(args,'weights',xyz,n)
                if(.not.valid)return
                valid=all(xyz>0.0_dp)
                if(.not.valid)return
                data%weights=xyz
            end if
            if(args%contains('wrap'))then
                valid=args%valueType('wrap')==QJsonValue_Array
                if(.not.valid)return
                wrap=args%arrayValue('wrap')
                valid=wrap%size()==step%rank
                do i=1,step%rank
                    if(.not.valid)exit
                    valid=wrap%typeAt(i-1)==QJsonValue_Bool
                    data%wrap(i)=wrap%boolAt(i-1)
                end do
                call wrap%delete()
            end if
        end associate
    end function

    logical function parse_curved_level(args,level,first) result(valid)
        type(QJsonObject),intent(in) :: args
        type(curved_volume_level),intent(out) :: level
        logical,intent(in) :: first

        valid=.false.
        if(first)then
            if(.not.only_fields(args,'|z|radius|'))return
        else
            if(.not.only_fields(args,'|z|radius|control_radius|sectors|'))return
        end if
        if(.not.number_arg(args,'z',level%z))return
        if(.not.number_arg(args,'radius',level%radius))return
        if(args%contains('control_radius'))then
            if(.not.number_arg(args,'control_radius',level%control_radius))return
        end if
        if(args%contains('sectors'))then
            if(.not.integer_array_arg(args,'sectors',level%sectors,1,curved_volume_sectors,curved_volume_sectors))return
        end if
        valid=.true.
    end function parse_curved_level

end module studio_mcp_construction
