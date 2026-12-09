module studio_mcp_transforms
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use, intrinsic :: iso_fortran_env, only: int64
    use qt, only: QJsonArray, QJsonObject, QJsonValue_Array, QJsonValue_Double, QJsonValue_Object
    use studio_deformation_edit, only: deformation_edit,edit_lattice_structure,apply_deformation_edit,preview_deformation_edit,change_lattice_handles,pin_geometry_control
    use studio_forcad, only: affine_transform_t, rotation_matrix
    use studio_state, only: studio_t, dp
    use studio_scene, only: project_geometry_targets
    use studio_document, only: document_patch_in_assembly,studio_document_t
    use studio_deformation_edit, only: set_deformation_boundary_pin,preview_validated_deformation, &
        prepare_surface_grab,surface_pull_frame
    use studio_single_patch, only: scene_transform_step, scene_rotate, scene_translate, &
        active_patch_id, commit_scene_transforms
    use studio_edit_history, only: document_undo_stamp
    use studio_ui, only: apply_geometry_transform, refresh_rotated_scene
    use studio_mcp_arguments, only: only_fields, number_arg, vector_arg, axis_number,bounded_integer
    use studio_mcp_inspection, only: describe_selection, active_rank,default_scene_page,max_scene_page
    use studio_presentation_text, only: integer_text
    use studio_units, only: unitless, unit_ft, unit_symbol, model_length
    implicit none(type, external)
    private

    public :: pattern_selected
    public :: transform_scene, transform_selection, handle_deformation_request

contains

    subroutine pattern_selected(s,args,result,error)
        use studio_patterns, only: geometry_pattern,pattern_geometry,mirror_copy,linear_pattern,circular_pattern
        use studio_selection, only: selection_target_t,selection_assembly
        use studio_workspace_selection, only: primary_workspace_target
        use studio_ui, only: show_workspace_copies
        type(studio_t),intent(inout),target :: s
        type(QJsonObject),intent(in) :: args
        type(QJsonObject),intent(inout) :: result
        character(:),allocatable,intent(out) :: error
        type(geometry_pattern) :: pattern
        type(selection_target_t) :: target
        type(selection_target_t),allocatable :: added(:)
        type(QJsonArray) :: ids
        integer :: i
        error='Choose mirror, linear or circular, and supply the direction in world coordinates.'
        select case(args%stringValue('op'))
        case('mirror')
            pattern%mode=mirror_copy
            if(.not.only_fields(args,'|op|direction|origin|'))return
        case('linear')
            pattern%mode=linear_pattern
            if(.not.only_fields(args,'|op|direction|copies|'))return
        case('circular')
            pattern%mode=circular_pattern
            if(.not.only_fields(args,'|op|direction|origin|copies|angle|'))return
            if(.not.number_arg(args,'angle',pattern%angle))return
        case default
            return
        end select
        if(.not.vector_arg(args,'direction',pattern%direction))return
        if(args%contains('origin'))then
            if(.not.vector_arg(args,'origin',pattern%origin))return
        end if
        if(pattern%mode/=mirror_copy)pattern%copies=bounded_integer(args,'copies',1,huge(1)-1)
        error='Select one patch or assembly before creating copies.'
        if(s%selection%count()>1)return
        target=primary_workspace_target(s)
        call pattern_geometry(s%document,target,pattern,added,error)
        if(len(error)>0)return
        call show_workspace_copies(s,added)
        ids=QJsonArray()
        do i=1,size(added)
            call ids%append(added(i)%id)
        end do
        call result%insert('created_ids',ids)
        call ids%delete()
        call result%insert('assemblies',target%category==selection_assembly)
        call result%insert('copies',size(added))
    end subroutine

    subroutine handle_deformation_request(s,args,result,error,inspect)
        use studio_ui, only: prepare_workspace_deformation,active_length_unit
        use studio_viewport_deformation, only: open_deformation_controls,close_deformation_controls,sync_lattice_preview
        type(studio_t),intent(inout),target :: s
        type(QJsonObject),intent(in) :: args
        type(QJsonObject),intent(inout) :: result
        character(:),allocatable,intent(out) :: error
        logical,intent(in) :: inspect
        type(deformation_edit),allocatable :: edit
        type(QJsonArray) :: steps
        type(QJsonObject) :: item
        type(QJsonArray) :: focus
        real(dp),allocatable :: point(:)
        character(:),allocatable :: name,mode,operation
        integer :: i,offset,control_limit,handle_offset,handle_limit
        logical :: changed,opened,validated_trial

        error='Finish the active drag before editing the deformation from the Assistant.'
        if(s%deformation%drag)return
        opened=allocated(s%deformation%draft)
        validated_trial=.false.
        offset=-1
        mode='apply'
        if(inspect)then
            error='Use zero-based handle_offset and control_offset, with page limits from 1 to 128.'
            if(.not.only_fields(args,'|edits|control_offset|control_limit|handle_offset|handle_limit|'))return
            if(args%contains('control_offset').or.args%contains('control_limit'))then
                offset=bounded_integer(args,'control_offset',0,huge(1),fallback=0)
                if(offset<0)return
            end if
            handle_offset=-1
            if(offset<0.or.args%contains('handle_offset').or.args%contains('handle_limit'))then
                handle_offset=bounded_integer(args,'handle_offset',0,huge(1),fallback=0)
                if(handle_offset<0)return
            end if
            control_limit=bounded_integer(args,'control_limit',1,max_scene_page,fallback=max_scene_page)
            handle_limit=bounded_integer(args,'handle_limit',1,max_scene_page,fallback=default_scene_page)
            if(min(control_limit,handle_limit)<1)return
            if(opened.and..not.args%contains('edits'))then
                call result%insert('target',s%deformation%target)
                call result%insert('draft_open',.true.)
                call describe_lattice(s%deformation%draft,result,offset,control_limit,handle_offset,handle_limit)
                error=''
                return
            end if
        else
            error='Choose preview, apply or cancel and supply ordered lattice edits.'
            if(.not.only_fields(args,'|mode|edits|'))return
            if(args%contains('mode'))mode=args%stringValue('mode')
            select case(mode)
            case('cancel')
                if(args%contains('edits'))then
                    error='Remove edits when cancelling a lattice preview.'
                    return
                end if
                error='There is no open deformation preview to cancel.'
                if(.not.opened)return
                call result%insert('target',s%deformation%target)
                call close_deformation_controls(s)
                call result%insert('changed',.false.)
                call result%insert('draft_open',.false.)
                error=''
                return
            case('apply')
                error='Supply lattice edits or open a deformation preview before applying.'
                if(.not.opened.and..not.args%contains('edits'))return
            case('preview')
                continue
            case default
                return
            end select
            if(opened)then
                error='Finish the incomplete value in the viewport or cancel the deformation preview.'
                if(.not.s%deformation%apply%isEnabled())return
            end if
        end if
        if(args%contains('edits'))then
            error='Supply an ordered array of lattice edits.'
            if(args%valueType('edits')/=QJsonValue_Array)return
        end if
        allocate(edit)
        if(opened)then
            edit=s%deformation%draft
            name=s%deformation%target
            error=''
        else
            call prepare_workspace_deformation(s,edit,name,error)
            if(len(error)>0)return
        end if
        if(args%contains('edits'))then
            steps=args%arrayValue('edits')
            if(steps%size()==0)error='Supply at least one lattice edit.'
            do i=1,steps%size()
                if(steps%typeAt(i-1)/=QJsonValue_Object)then
                    error='Expected a lattice edit object.'
                else
                    item=steps%objectAt(i-1)
                    call apply_lattice_step(s%document,edit,item,error)
                    if(item%contains('op'))then
                        operation=item%stringValue('op')
                        validated_trial=validated_trial.or.operation=='pin_boundary'.or. &
                            operation=='unpin_boundary'.or.operation=='grab'.or.operation=='pull_face'
                    end if
                    if(.not.inspect.and.i==steps%size().and.len(error)==0.and.item%contains('handle'))then
                        point=edit%lattice%volume%get_Xc(item%intValue('handle'))
                        focus=QJsonArray()
                        call focus%append(point(1))
                        call focus%append(point(2))
                        call focus%append(point(3))
                        call result%insert('handle_position',focus)
                        call focus%delete()
                    end if
                    call item%delete()
                end if
                if(len(error)>0)then
                    error='arguments.edits['//integer_text(i-1)//']: '//error
                    exit
                end if
            end do
            call steps%delete()
            if(len(error)>0)return
        end if
        call result%insert('target',name)
        if(inspect.or.mode=='preview')then
            if(args%contains('edits'))then
                if(validated_trial)then
                    call preview_validated_deformation(s%document,edit,error)
                else
                    call preview_deformation_edit(edit,error)
                end if
                if(len(error)>0)return
            end if
            if(inspect)then
                call describe_lattice(edit,result,offset,control_limit,handle_offset,handle_limit)
            else
                call move_alloc(edit,s%deformation%draft)
                if(opened)then
                    call sync_lattice_preview(s)
                else
                    call open_deformation_controls(s,name,active_length_unit(s))
                end if
                call result%insert('changed',.false.)
            end if
        else
            call apply_deformation_edit(s%document,edit,changed,error)
            if(len(error)>0)return
            if(opened)call close_deformation_controls(s)
            if(changed)call refresh_rotated_scene(s)
            call result%insert('changed',changed)
            call describe_selection(s,result)
        end if
        call result%insert('draft_open',allocated(s%deformation%draft))
    end subroutine

    subroutine apply_lattice_step(document,edit,item,error)
        type(studio_document_t),intent(in) :: document
        type(deformation_edit),intent(inout) :: edit
        type(QJsonObject),intent(in) :: item
        character(:),allocatable,intent(out) :: error
        character(:),allocatable :: op
        real(dp) :: delta(3),weight,value,tol,upper,anchor(3),radius,point(3),normal(3),normalized(3),distance
        real(dp),allocatable :: handles(:,:),weights(:)
        integer :: id,axis,member,control,patch_id,side

        if(item%contains('op'))then
            op=item%stringValue('op')
            if(op=='pull_face')then
                error='Supply a patch, face (1 for a surface), and a signed pull distance in model units.'
                if(.not.only_fields(item,'|op|patch_id|side|distance|radius|'))return
                member=findloc(edit%ids,bounded_integer(item,'patch_id',1,huge(1)),dim=1)
                side=bounded_integer(item,'side',1,merge(6,1,edit%kind==3))
                if(min(member,side)<1.or.edit%kind<2)return
                if(.not.number_arg(item,'distance',distance))return
                handles=edit%lattice%volume%get_Xc()
                radius=0.7_dp*maxval(maxval(handles,dim=1)-minval(handles,dim=1))
                if(item%contains('radius'))then
                    if(.not.number_arg(item,'radius',radius))return
                    if(radius<=0.0_dp)return
                end if
                call surface_pull_frame(document,edit,member,side,anchor,normal,normalized,error)
                if(len(error)>0)return
                call prepare_surface_grab(document,edit,member,side,anchor,radius,point,weights,error,normalized)
                if(len(error)>0.and..not.item%contains('radius'))then
                    call prepare_surface_grab(document,edit,member,side,anchor,2.0_dp*radius,point,weights,error,normalized)
                end if
                if(len(error)>0)return
                call edit%lattice%move_grab(handles,weights,distance*normal,error)
                return
            end if
            if(op=='grab')then
                error='Supply a patch, face, surface anchor, positive radius and world offset using model units.'
                if(.not.only_fields(item,'|op|patch_id|side|anchor|radius|offset|'))return
                member=findloc(edit%ids,bounded_integer(item,'patch_id',1,huge(1)),dim=1)
                side=bounded_integer(item,'side',1,merge(6,1,edit%kind==3))
                if(min(member,side)<1)return
                if(.not.vector_arg(item,'anchor',anchor))return
                if(.not.vector_arg(item,'offset',delta))return
                if(.not.number_arg(item,'radius',radius))return
                call prepare_surface_grab(document,edit,member,side,anchor,radius,point,weights,error)
                if(len(error)>0)return
                handles=edit%lattice%volume%get_Xc()
                call edit%lattice%move_grab(handles,weights,delta,error)
                return
            end if
            if(op=='pin_boundary'.or.op=='unpin_boundary')then
                error='Use a patch in this lattice and a boundary from 1 through twice its dimension.'
                if(.not.only_fields(item,'|op|patch_id|side|'))return
                patch_id=bounded_integer(item,'patch_id',1,huge(1))
                side=bounded_integer(item,'side',1,2*edit%kind)
                if(min(patch_id,side)<1)return
                call set_deformation_boundary_pin(document,edit,patch_id,side,op=='pin_boundary',error)
                return
            end if
            if(op=='pin'.or.op=='unpin')then
                error='Use a movable geometry control from inspect_lattice with control_offset.'
                if(.not.only_fields(item,'|op|patch_id|control|'))return
                member=findloc(edit%ids,bounded_integer(item,'patch_id',1,huge(1)),dim=1)
                if(member==0)return
                associate(m=>edit%members(member))
                    control=bounded_integer(item,'control',1,m%last-m%first+1)
                    if(control<1)return
                    id=m%first+control-1
                end associate
                if(.not.edit%movable(id))return
                call pin_geometry_control(edit,id,op=='pin')
                error=''
                return
            end if
            error='Choose a U, V or W axis and supply the parameters for the operation.'
            axis=axis_number(item%stringValue('axis'),'uvw')
            if(axis==0)return
            tol=1.0e-10_dp
            value=0.0_dp
            upper=0.0_dp
            select case(op)
            case('insert','remove')
                if(.not.only_fields(item,'|op|axis|value|tolerance|'))return
                if(.not.number_arg(item,'value',value))return
            case('reduce','elevate')
                if(.not.only_fields(item,'|op|axis|tolerance|'))return
            case('move','domain')
                if(.not.only_fields(item,'|op|axis|value|to|'))return
                if(.not.number_arg(item,'value',value))return
                if(.not.number_arg(item,'to',upper))return
            case default
                return
            end select
            if(item%contains('tolerance'))then
                if(.not.number_arg(item,'tolerance',tol))return
                if(tol<0.0_dp)return
            end if
            call edit_lattice_structure(edit,op,axis,error,value,tol,upper)
            return
        end if
        error='Supply a current handle, a position or offset in model units, or a positive weight.'
        if(.not.only_fields(item,'|handle|offset|position|weight|row|'))return
        if(item%contains('offset').and.item%contains('position'))return
        if(.not.(item%contains('offset').or.item%contains('position').or.item%contains('weight')))return
        id=bounded_integer(item,'handle',1,product(edit%lattice%volume%get_nc()))
        if(id<=0)then
            error='Choose a handle between 1 and '//integer_text(product(edit%lattice%volume%get_nc()))//'. Use inspect_lattice for current IDs.'
            return
        end if
        axis=0
        if(item%contains('row'))then
            axis=axis_number(item%stringValue('row'),'uvw')
            if(axis==0)return
        end if
        handles=edit%lattice%volume%get_Xc()
        weights=edit%lattice%volume%get_Wc()
        delta=0.0_dp
        if(item%contains('offset'))then
            if(.not.vector_arg(item,'offset',delta))return
        else if(item%contains('position'))then
            if(.not.vector_arg(item,'position',delta))return
            delta=delta-handles(id,:)
        end if
        if(item%contains('weight'))then
            if(.not.number_arg(item,'weight',weight))return
            call change_lattice_handles(edit,handles,weights,id,axis,delta,error,weight)
        else
            call change_lattice_handles(edit,handles,weights,id,axis,delta,error)
        end if
    end subroutine

    subroutine describe_lattice(edit,result,offset,control_limit,handle_offset,handle_limit)
        type(deformation_edit),intent(in) :: edit
        type(QJsonObject),intent(inout) :: result
        integer,intent(in) :: offset,control_limit,handle_offset,handle_limit
        type(QJsonArray) :: handles,xyz,axes,values
        type(QJsonObject) :: item
        real(dp),allocatable :: knots(:)
        real(dp) :: weight
        integer :: i,j,first,last,n
        character(*),parameter :: uvw='uvw'

        n=product(edit%lattice%volume%get_nc())
        call result%insert('handle_count',n)
        if(handle_offset>=0)then
            first=min(handle_offset,n)
            last=first+min(handle_limit,n-first)
            handles=QJsonArray()
            do i=first+1,last
                item=QJsonObject()
                xyz=QJsonArray()
                do j=1,3
                    call xyz%append(edit%lattice%volume%get_Xc(i,j))
                end do
                call item%insert('id',i)
                call item%insert('position',xyz)
                weight=edit%lattice%volume%get_Wc(i)
                call item%insert('weight',merge(weight,1.0_dp,weight>0.0_dp))
                call handles%append(item)
                call xyz%delete()
                call item%delete()
            end do
            call result%insert('handles',handles)
            call handles%delete()
            if(last<n)call result%insert('next_handle_offset',last)
        end if
        axes=QJsonArray()
        do i=1,3
            item=QJsonObject()
            values=QJsonArray()
            knots=edit%lattice%volume%get_knot(i)
            do j=1,size(knots)
                call values%append(knots(j))
            end do
            call item%insert('axis',uvw(i:i))
            call item%insert('degree',edit%lattice%volume%get_degree(i))
            call item%insert('controls',edit%lattice%volume%get_nc(i))
            call item%insert('knots',values)
            call axes%append(item)
            call values%delete()
            call item%delete()
        end do
        call result%insert('axes',axes)
        call axes%delete()
        call result%insert('control_count',size(edit%pinned))
        if(allocated(edit%boundary_pins))then
            call result%insert('pinned_boundary_count',count(edit%boundary_pins))
        else
            call result%insert('pinned_boundary_count',0)
        end if
        if(offset>=0)call describe_geometry_controls(edit,offset,control_limit,result)
    end subroutine

    subroutine describe_geometry_controls(edit,offset,control_limit,result)
        type(deformation_edit),intent(in) :: edit
        integer,intent(in) :: offset,control_limit
        type(QJsonObject),intent(inout) :: result
        type(QJsonArray) :: controls,xyz
        type(QJsonObject) :: item
        integer :: i,j,m,first,last
        first=min(offset,size(edit%pinned))
        last=first+min(control_limit,size(edit%pinned)-first)
        controls=QJsonArray()
        do m=1,size(edit%ids)
            if(edit%members(m)%last<=first)cycle
            if(edit%members(m)%first>last)exit
            do i=max(first+1,edit%members(m)%first),min(last,edit%members(m)%last)
                item=QJsonObject()
                call item%insert('patch_id',edit%ids(m))
                call item%insert('control',i-edit%members(m)%first+1)
                call item%insert('movable',edit%movable(i))
                call item%insert('pinned',edit%pinned(i))
                xyz=QJsonArray()
                do j=1,3
                    call xyz%append(edit%mapped(i,j))
                end do
                call item%insert('position',xyz)
                call controls%append(item)
                call xyz%delete()
                call item%delete()
            end do
        end do
        call result%insert('geometry_controls',controls)
        if(last<size(edit%pinned))call result%insert('next_control_offset',last)
        call controls%delete()
    end subroutine

    subroutine transform_scene(s,args,result,error)
        type(studio_t),intent(inout),target :: s
        type(QJsonObject),intent(in) :: args
        type(QJsonObject),intent(inout) :: result
        character(:),allocatable,intent(out) :: error
        type(QJsonArray) :: list
        type(QJsonObject) :: item
        type(scene_transform_step),allocatable :: steps(:)
        integer :: i
        logical :: valid,changed

        error='Supply at least one rotate or move step.'
        if(.not.only_fields(args,'|steps|').or.args%valueType('steps')/=QJsonValue_Array)return
        list=args%arrayValue('steps')
        if(list%size()<1)then
            call list%delete()
            return
        end if
        allocate(steps(list%size()))
        do i=1,size(steps)
            valid=list%typeAt(i-1)==QJsonValue_Object
            if(valid)then
                item=list%objectAt(i-1)
                valid=parse_transform(item,steps(i))
                call item%delete()
            end if
            if(valid)cycle
            call list%delete()
            error='Transform step '//integer_text(i)//' needs an X, Y or Z axis and a valid rotate or move value.'
            return
        end do
        call list%delete()
        call commit_scene_transforms(project_geometry_targets(s%document%show_templates,patches=s%document%patches), &
            steps,s%document%model_unit,changed,error,catalog=s%document%patches)
        if(len(error)>0)return
        if(changed)call refresh_rotated_scene(s)
        call result%insert('changed',changed)
        call result%insert('steps',size(steps))
        call result%insert('undo_available',document_undo_stamp(s%document)>0_int64)
    end subroutine transform_scene

    subroutine transform_selection(s,args,result,error)
        type(studio_t),intent(inout),target :: s
        type(QJsonObject),intent(in) :: args
        type(QJsonObject),intent(inout) :: result
        character(:),allocatable,intent(out) :: error
        type(affine_transform_t) :: transform
        character(:),allocatable :: operation, units
        real(dp) :: values(3)
        integer :: unit,axis,kind,id
        logical :: changed

        error='Choose move, rotate, scale or affine and supply the requested vectors or matrix.'
        operation=args%stringValue('op')
        select case(operation)
        case('move')
            if(.not.only_fields(args,'|op|offset|unit|'))return
            if(.not.vector_arg(args,'offset',transform%offset))return
        case('rotate')
            if(.not.only_fields(args,'|op|angles|pivot|unit|'))return
            if(.not.vector_arg(args,'angles',values))return
            transform%linear=rotation_matrix(values)
        case('scale')
            if(.not.only_fields(args,'|op|factors|pivot|unit|'))return
            if(.not.vector_arg(args,'factors',values))return
            if(any(values==0.0_dp))then
                error='Scale factors must be nonzero.'
                return
            end if
            do axis=1,3
                transform%linear(axis,axis)=values(axis)
            end do
        case('affine')
            if(.not.only_fields(args,'|op|matrix|offset|pivot|unit|'))return
            if(.not.transform_matrix_arg(args,transform%linear))return
            if(args%contains('offset'))then
                if(.not.vector_arg(args,'offset',transform%offset))return
            end if
        case default
            return
        end select

        if(args%contains('pivot'))then
            if(.not.vector_arg(args,'pivot',transform%pivot))return
        end if
        if(args%contains('unit'))then
            units=args%stringValue('unit')
            do unit=unitless+1,unit_ft
                if(units==trim(unit_symbol(unit)))exit
            end do
            if(unit>unit_ft)then
                error='Use mm, cm, m, in or ft for the offset and pivot.'
                return
            end if
            transform%offset=model_length(transform%offset,s%document%model_unit,unit)
            transform%pivot=model_length(transform%pivot,s%document%model_unit,unit)
        end if

        ! Transform joined geometry as its assembly so native interface validation stays in effect.
        kind=active_rank(s)
        if(kind>0)then
            id=active_patch_id(kind,catalog=s%document%patches)
            if(document_patch_in_assembly(s%document,kind,id))then
                error='This patch belongs to a multipatch. Select that assembly before transforming it.'
                return
            end if
        end if

        call apply_geometry_transform(s,transform,fit_after=.false.,changed_out=changed,error_out=error,reveal=.false.)
        if(len(error)>0)return
        call result%insert('changed',changed)
        call result%insert('operation',operation)
        call result%insert('undo_available',document_undo_stamp(s%document)>0_int64)
        call describe_selection(s,result)
    end subroutine transform_selection

    logical function parse_transform(args,step) result(valid)
        type(QJsonObject),intent(in) :: args
        type(scene_transform_step),intent(out) :: step
        character(:),allocatable :: name
        integer :: unit

        valid=.false.
        if(.not.only_fields(args,'|op|axis|value|unit|'))return
        step%axis=axis_number(args%stringValue('axis'),'XYZ')
        if(step%axis==0)return
        if(.not.number_arg(args,'value',step%value))return
        name=args%stringValue('op')
        select case(name)
        case('rotate')
            if(args%contains('unit'))return
            step%op=scene_rotate
        case('move')
            if(args%contains('unit'))then
                name=args%stringValue('unit')
                do unit=unitless+1,unit_ft
                    if(name==trim(unit_symbol(unit)))exit
                end do
                if(unit>unit_ft)return
                step%unit=unit
            end if
            step%op=scene_translate
        case default
            return
        end select
        valid=.true.
    end function parse_transform

    logical function transform_matrix_arg(args,matrix) result(valid)
        type(QJsonObject),intent(in) :: args
        real(dp),intent(out) :: matrix(3,3)
        type(QJsonArray) :: rows,row
        real(dp) :: values(3)
        integer :: i,j

        valid=.false.
        matrix=0.0_dp
        if(args%valueType('matrix')/=QJsonValue_Array)return
        rows=args%arrayValue('matrix')
        if(rows%size()==3)then
            valid=.true.
            do i=1,3
                if(rows%typeAt(i-1)/=QJsonValue_Array)then
                    valid=.false.
                    exit
                end if
                row=rows%arrayAt(i-1)
                valid=row%size()==3
                if(valid)valid=all([(row%typeAt(j-1)==QJsonValue_Double,j=1,3)])
                if(valid)then
                    values=row%toDoubles()
                    valid=all(ieee_is_finite(values))
                    if(valid)matrix(i,:)=values
                end if
                call row%delete()
                if(.not.valid)exit
            end do
        end if
        call rows%delete()
    end function transform_matrix_arg

end module studio_mcp_transforms
