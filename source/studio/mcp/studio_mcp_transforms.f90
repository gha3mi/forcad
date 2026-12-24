module studio_mcp_transforms
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use, intrinsic :: iso_fortran_env, only: int64
    use qt, only: QJsonValue_String,QJsonArray, QJsonObject, QJsonValue_Array, QJsonValue_Double, QJsonValue_Object
    use studio_deformation_edit, only: deformation_edit,edit_lattice_structure,apply_deformation_edit,preview_deformation_edit,pin_geometry_control
    use forcad, only: coordinate_frame,align_frames,geometry_pattern,mirror_copy,linear_pattern,circular_pattern,pattern_step,pattern_extent,pattern_full
    use studio_forcad, only: affine_transform_t, rotation_matrix
    use studio_state, only: studio_t, dp
    use studio_scene, only: project_geometry_targets,geometry_center
    use studio_document, only: document_patch_in_assembly
    use studio_single_patch, only: scene_transform_step, scene_rotate, scene_translate,scene_scale, &
        active_patch_id, commit_scene_transforms
    use studio_edit_history, only: document_undo_stamp
    use studio_ui, only: alignment_available,selected_geometry,apply_geometry_transform, refresh_rotated_scene
    use studio_mcp_arguments, only: mcp_coordinates,read_coordinates,describe_coordinates,describe_point
    use studio_mcp_arguments, only: describe_frame,frame_argument,only_fields, number_arg, vector_arg, axis_number,bounded_integer
    use studio_mcp_inspection, only: describe_selection, active_rank,default_scene_page,max_scene_page,insert_numbers,unit_name
    use studio_presentation_text, only: integer_text
    use studio_units, only: unitless, unit_ft, unit_symbol, model_length,display_length
    implicit none(type, external)
    private

    public :: pattern_selected
    public :: transform_scene, transform_selection, handle_deformation_request


contains

    subroutine pattern_selected(s,args,result,error)
        use studio_patterns, only: pattern_geometry,prepare_pattern_draft
        use studio_selection, only: selection_target_t,selection_set_t,selection_assembly,selection_patch
        use studio_construction, only: selected_pattern_sources
        use studio_workspace_selection, only: primary_workspace_target
        use studio_ui, only: show_workspace_copies
        use studio_construction_draft, only: construction_draft
        use studio_mcp_construction, only: construction_targets,display_construction_draft,describe_draft
        use studio_mcp_inspection, only: append_selection_target,describe_diagnostic
        use fordebug, only: debug
        use studio_mcp_arguments, only: optional_boolean
        type(studio_t),intent(inout),target :: s
        type(QJsonObject),intent(in) :: args
        type(QJsonObject),intent(inout) :: result
        character(:),allocatable,intent(out) :: error
        character(:),allocatable :: parameter
        type(geometry_pattern) :: pattern
        type(selection_target_t),allocatable :: targets(:),added(:),refs(:)
        type(selection_set_t) :: sources
        type(construction_draft),allocatable :: draft
        type(QJsonArray) :: ids,objects
        type(debug) :: issue
        integer :: i,failed_copy
        logical :: preview

        error='arguments.preview: supply true or false.'
        if(.not.optional_boolean(args,'preview'))return
        preview=args%boolValue('preview',.false.)
        if(allocated(s%construction).and..not.preview)then
            error='An on-screen preview is pending. Apply its preview_revision, revise the preview, or discard it before creating copies.'
            return
        end if
        call read_pattern_placement(s,args,pattern,refs,error,parameter)
        if(len(error)>0)return
        if(args%contains('targets'))then
            if(.not.construction_targets(s,args,'targets',targets,error))return
        else
            error='Select the patches or assemblies to copy, or supply targets separately from the references.'
            if(allocated(s%selection%items))then
                if(any(s%selection%items%category/=selection_patch.and.s%selection%items%category/=selection_assembly))return
                call selected_pattern_sources(s%selection%items,refs,sources)
            else
                if(size(refs)>0)return
                call selected_pattern_sources([primary_workspace_target(s)],refs,sources)
            end if
            if(sources%count()==0)return
            call move_alloc(sources%items,targets)
        end if
        if(preview)then
            call prepare_pattern_draft(s%document,targets,pattern,draft,error,issue,failed_copy,parameter)
        else
            call pattern_geometry(s%document,targets,pattern,added,error,issue,failed_copy,parameter)
        end if
        if(len(error)>0)then
            if(.not.issue%ok)call describe_diagnostic(result,issue)
            if(failed_copy>0)call result%insert('copy_index',failed_copy)
            return
        end if
        if(preview)then
            call display_construction_draft(s,draft)
            call describe_draft(s%construction,0,default_scene_page,result)
            return
        end if
        call show_workspace_copies(s,added)
        ids=QJsonArray()
        objects=QJsonArray()
        do i=1,size(added)
            call ids%append(added(i)%id)
            call append_selection_target(objects,added(i))
        end do
        call result%insert('created_ids',ids)
        call result%insert('created_objects',objects)
        call result%insert('assemblies',all(added%category==selection_assembly))
        call result%insert('copies',pattern%copies)
        call result%insert('created_object_count',size(added))
        call ids%delete()
        call objects%delete()
    end subroutine pattern_selected

    subroutine read_pattern_placement(s,args,pattern,refs,error,parameter)
        use studio_patterns, only: pattern_parameter_value
        use forcad, only: pattern_displacement
        use studio_selection, only: selection_target_t
        use studio_construction, only: resolve_pattern_reference
        use studio_mcp_construction, only: construction_targets
        use studio_mcp_arguments, only: optional_boolean
        type(studio_t),intent(in) :: s
        type(QJsonObject),intent(in) :: args
        type(geometry_pattern),intent(out) :: pattern
        character(:),allocatable,intent(out) :: error
        character(:),allocatable,intent(out) :: parameter
        character(*),parameter :: common='|op|targets|references|direction|frame|working_frame|unit|preview|'
        type(coordinate_frame) :: frame
        type(selection_target_t),allocatable,intent(out) :: refs(:)
        character(:),allocatable :: units
        real(dp) :: distance
        integer :: axis,unit
        logical :: referenced

        parameter=''
        select case(args%stringValue('op'))
        case('mirror')
            pattern%mode=mirror_copy
            error='For mirror supply a plane, normal direction or planar references, and optionally a plane origin.'
            if(.not.only_fields(args,common//'plane|origin|'))return
        case('linear')
            pattern%mode=linear_pattern
            error='For linear supply copies and a displacement, or an axis or references with a signed distance.'
            if(.not.only_fields(args,common//'axis|distance|copies|spacing|'))return
        case('circular')
            pattern%mode=circular_pattern
            error='For circular supply copies and an axis. Use signed angle for step or extent, or full spacing with optional reverse.'
            if(.not.only_fields(args,common//'axis|origin|copies|spacing|angle|reverse|'))return
        case default
            error='arguments.op: choose mirror, linear or circular.'
            return
        end select
        if(pattern%mode/=mirror_copy)then
            error='arguments.copies: supply a positive integer counting additional copies.'
            pattern%copies=bounded_integer(args,'copies',1,huge(1)-1)
            if(pattern%copies<1)return
            error='arguments.spacing: choose step, extent, or full for a circular pattern.'
            select case(args%stringValue('spacing','step'))
            case('step'); pattern%spacing=pattern_step
            case('extent'); pattern%spacing=pattern_extent
            case('full')
                if(pattern%mode/=circular_pattern)return
                pattern%spacing=pattern_full
            case default; return
            end select
        end if
        if(pattern%mode==circular_pattern)then
            if(pattern%spacing==pattern_full)then
                error='Full-circle spacing sets the angle. Omit angle and use reverse:true to change winding.'
                if(args%contains('angle').or..not.optional_boolean(args,'reverse'))return
                pattern%angle=merge(-360.0_dp,360.0_dp,args%boolValue('reverse',.false.))
            else
                error='arguments.angle: supply a signed angle in degrees for step or extent, and omit reverse.'
                if(args%contains('reverse'))return
                if(args%valueType('angle')==QJsonValue_String)then
                    parameter=args%stringValue('angle')
                    call pattern_parameter_value(s%document,parameter,.true.,pattern%angle,error)
                    if(len(error)>0)return
                else if(.not.number_arg(args,'angle',pattern%angle))then
                    return
                end if
            end if
        end if
        error='Choose exactly one placement input: direction, plane, axis or references.'
        if(count([args%contains('direction'),args%contains('plane'),args%contains('axis'),args%contains('references')])/=1)return
        unit=s%document%model_unit
        if(args%contains('unit'))then
            units=args%stringValue('unit')
            do unit=unitless+1,unit_ft
                if(units==unit_symbol(unit))exit
            end do
            error='arguments.unit: use mm, cm, m, in or ft for distances and origin coordinates.'
            if(unit>unit_ft)return
        end if
        referenced=args%contains('references')
        if(referenced)then
            error='Picked references determine the placement in World. Omit origin, frame and working_frame.'
            if(args%contains('origin').or.args%contains('frame').or.args%contains('working_frame'))return
            if(.not.construction_targets(s,args,'references',refs,error))return
            call resolve_pattern_reference(s%document%patches,pattern%mode==mirror_copy,refs,pattern%origin,pattern%direction,error)
            if(len(error)>0)return
        else
            allocate(refs(0))
            if(args%contains('direction'))then
                error='arguments.direction: supply three finite vector components.'
                if(.not.vector_arg(args,'direction',pattern%direction))return
            else
                error='Choose axis X, Y or Z, or mirror plane XY, YZ or ZX.'
                if(args%contains('axis'))then
                    axis=axis_number(args%stringValue('axis'),'XYZ')
                    if(axis==0)return
                else
                    select case(args%stringValue('plane'))
                    case('XY'); axis=3
                    case('YZ'); axis=1
                    case('ZX'); axis=2
                    case default; return
                    end select
                end if
                pattern%direction=0
                pattern%direction(axis)=1
            end if
            if(args%contains('origin'))then
                error='arguments.origin: supply three finite coordinates.'
                if(.not.vector_arg(args,'origin',pattern%origin))return
                pattern%origin=model_length(pattern%origin,s%document%model_unit,unit)
            end if
            error='Use a named or temporary frame, or working_frame:true for the active frame.'
            if(.not.optional_boolean(args,'working_frame'))return
            if(args%contains('frame'))then
                if(args%contains('working_frame'))return
                if(.not.frame_argument(args,'frame',s%document%frames,frame))return
            else if(args%boolValue('working_frame',.false.))then
                frame=s%document%frames%current()
            end if
        end if
        if(pattern%mode==linear_pattern)then
            if(args%contains('distance').or.referenced.or.args%contains('axis'))then
                error='arguments.distance: supply a signed distance along the nonzero direction in project or specified units.'
                if(args%valueType('distance')==QJsonValue_String)then
                    parameter=args%stringValue('distance')
                    call pattern_parameter_value(s%document,parameter,.false.,distance,error)
                    if(len(error)>0)return
                else
                    if(.not.number_arg(args,'distance',distance))return
                    distance=model_length(distance,s%document%model_unit,unit)
                end if
                pattern%direction=pattern_displacement(pattern%direction,distance)
            else
                pattern%direction=model_length(pattern%direction,s%document%model_unit,unit)
            end if
        end if
        if(.not.referenced)then
            pattern%direction=frame%vector_to_world(pattern%direction)
            pattern%origin=frame%point_to_world(pattern%origin)
        end if
        error=''
    end subroutine read_pattern_placement

    subroutine link_lattice(s,args,result,error)
        use fordebug, only: debug
        use studio_deformation_edit, only: create_deformed_copy
        use studio_ui, only: prepare_workspace_deformation,show_workspace_copies
        use studio_mcp_inspection, only: describe_diagnostic
        use studio_selection, only: selection_target_t,selection_patch
        use studio_presentation_text, only: number_text
        type(studio_t),intent(inout),target :: s
        type(QJsonObject),intent(in) :: args
        type(QJsonObject),intent(inout) :: result
        character(:),allocatable,intent(out) :: error
        type(QJsonObject) :: request
        type(QJsonArray) :: offset
        type(mcp_coordinates) :: coordinates
        type(deformation_edit) :: edit
        type(debug) :: issue
        character(:),allocatable :: target,inputs(:)
        integer :: i,id,handle,row

        error='Use linked_copy with an optional unit on one linked patch. Close the current deformation first.'
        if(allocated(s%deformation%draft).or..not.only_fields(args,'|linked_copy|unit|'))return
        call read_coordinates(args,s%document%frames,s%document%model_unit,coordinates,error)
        if(len(error)>0)return
        request=args%objectValue('linked_copy')
        handle=bounded_integer(request,'handle',1,huge(1))
        row=0
        if(request%contains('row'))row=axis_number(request%stringValue('row'),'uvw')
        offset=request%arrayValue('offset')
        if(handle<1.or.offset%size()/=3.or.(row==0.and.request%contains('row')))then
            error='Give a one-based handle, XYZ offset and optional U, V or W row.'
        else
            allocate(character(256)::inputs(4))
            do i=1,3
                if(offset%typeAt(i-1)==QJsonValue_String)then
                    inputs(i)=offset%stringAt(i-1)
                else
                    inputs(i)=number_text(offset%doubleAt(i-1))
                end if
            end do
            inputs(4)='1'
            if(request%valueType('weight')==QJsonValue_String)then
                inputs(4)=request%stringValue('weight')
            else if(request%contains('weight'))then
                inputs(4)=number_text(request%doubleValue('weight'))
            end if
        end if
        call offset%delete()
        call request%delete()
        if(len(error)>0)return
        call prepare_workspace_deformation(s,edit,target,error,issue)
        if(len(error)==0)call create_deformed_copy(s%document,edit,handle,row,inputs,coordinates%unit,id,error,issue)
        if(.not.issue%ok)call describe_diagnostic(result,issue)
        if(len(error)>0)return
        call show_workspace_copies(s,[selection_target_t(selection_patch,id,rank=edit%kind)])
        call result%insert('changed',.true.)
        call result%insert('target',target)
        call result%insert('linked_copy',id)
        call result%insert('lattice_frame',edit%frame_name)
        call result%insert('draft_open',.false.)
        call describe_selection(s,result)
    end subroutine

    subroutine handle_deformation_request(s,args,result,error,inspect)
        use fordebug, only: debug
        use studio_mcp_inspection, only: describe_diagnostic
        use studio_ui, only: prepare_workspace_deformation,active_length_unit
        use studio_viewport_deformation, only: open_deformation_controls,close_deformation_controls,sync_lattice_preview
        type(studio_t),intent(inout),target :: s
        type(QJsonObject),intent(in) :: args
        type(QJsonObject),intent(inout) :: result
        character(:),allocatable,intent(out) :: error
        logical,intent(in) :: inspect
        type(deformation_edit),allocatable :: edit
        type(debug) :: issue
        type(QJsonArray) :: steps
        type(QJsonObject) :: item
        type(mcp_coordinates) :: coordinates
        real(dp) :: point(3)
        character(:),allocatable :: name,mode
        integer :: i,offset,control_limit,handle_offset,handle_limit
        logical :: changed,opened

        if(.not.inspect.and.args%contains('linked_copy'))then
            call link_lattice(s,args,result,error)
            return
        end if
        opened=allocated(s%deformation%draft)
        offset=-1
        mode='apply'
        if(inspect)then
            error='Use zero-based handle_offset and control_offset, with page limits from 1 to 128.'
            if(.not.only_fields(args,'|edits|frame|working_frame|unit|control_offset|control_limit|handle_offset|handle_limit|'))return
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
                call resolve_lattice_coordinates(s,args,s%deformation%draft,coordinates,result,error)
                if(len(error)>0)return
                call result%insert('target',s%deformation%target)
                call result%insert('draft_open',.true.)
                call describe_lattice(s%deformation%draft,coordinates,result,offset,control_limit,handle_offset,handle_limit)
                error=''
                return
            end if
        else
            error='Choose preview, apply or cancel and supply ordered lattice edits.'
            if(.not.only_fields(args,'|mode|edits|frame|working_frame|unit|'))return
            if(args%contains('mode'))mode=args%stringValue('mode')
            select case(mode)
            case('cancel')
                if(.not.only_fields(args,'|mode|'))then
                    error='Use only mode when cancelling a lattice preview.'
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
                if(.not.s%deformation%ready)return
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
            call prepare_workspace_deformation(s,edit,name,error,issue)
            if(.not.issue%ok)call describe_diagnostic(result,issue)
            if(len(error)>0)return
        end if
        call resolve_lattice_coordinates(s,args,edit,coordinates,result,error)
        if(len(error)>0)return
        if(args%contains('edits'))then
            steps=args%arrayValue('edits')
            if(steps%size()==0)error='Supply at least one lattice edit.'
            do i=1,steps%size()
                if(steps%typeAt(i-1)/=QJsonValue_Object)then
                    error='Expected a lattice edit object.'
                else
                    item=steps%objectAt(i-1)
                    call apply_lattice_step(edit,item,coordinates,error,issue)
                    ! Later handles depend on the requested topology. Keep a rejected step's failure even for a core warning.
                    if(.not.issue%ok)then
                        call describe_diagnostic(result,issue)
                        call result%insert('edit_index',i-1)
                        if(item%contains('handle'))call result%insert('handle',item%intValue('handle'))
                        if(item%contains('row'))call result%insert('row',item%stringValue('row'))
                    end if
                    if(.not.inspect.and.i==steps%size().and.len(error)==0.and.item%contains('handle'))then
                        point=edit%lattice%handle_position(item%intValue('handle'))
                        call insert_numbers(result,'handle_position',point)
                        call result%insert('handle_position_frame','World')
                        call insert_numbers(result,'handle_position_in_frame',display_length(coordinates%frame%point_to_local(point), &
                            coordinates%model_unit,coordinates%unit))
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
                call preview_deformation_edit(edit,error,issue)
                if(.not.issue%ok)call describe_diagnostic(result,issue)
                if(len(error)>0)return
            end if
            if(inspect)then
                call describe_lattice(edit,coordinates,result,offset,control_limit,handle_offset,handle_limit)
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
            call apply_deformation_edit(s%document,edit,changed,error,diagnostic=issue)
            if(.not.issue%ok)call describe_diagnostic(result,issue,error)
            if(len(error)>0)return
            if(opened)call close_deformation_controls(s)
            if(changed)call refresh_rotated_scene(s)
            call result%insert('changed',changed)
            call describe_selection(s,result)
        end if
        call result%insert('draft_open',allocated(s%deformation%draft))
    end subroutine

    subroutine resolve_lattice_coordinates(s,args,edit,coordinates,result,error)
        type(studio_t),intent(in) :: s
        type(QJsonObject),intent(in) :: args
        type(deformation_edit),intent(in) :: edit
        type(mcp_coordinates),intent(out) :: coordinates
        type(QJsonObject),intent(inout) :: result
        character(:),allocatable,intent(out) :: error
        call read_coordinates(args,s%document%frames,s%document%model_unit,coordinates,error,edit%lattice%get_frame())
        if(len(error)>0)return
        call describe_coordinates(args,coordinates,result)
        call result%insert('lattice_frame',edit%frame_name)
    end subroutine

    subroutine apply_lattice_step(edit,item,coordinates,error,issue)
        use fordebug, only: debug
        type(debug),intent(out) :: issue
        type(deformation_edit),intent(inout) :: edit
        type(QJsonObject),intent(in) :: item
        type(mcp_coordinates),intent(in) :: coordinates
        character(:),allocatable,intent(out) :: error
        character(:),allocatable :: op
        real(dp) :: xyz(3),value,tol,upper
        real(dp),allocatable :: offset(:),position(:),weight
        integer :: id,axis,member,control

        if(item%contains('op'))then
            op=item%stringValue('op')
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
                tol=model_length(tol,coordinates%model_unit,coordinates%unit)
            end if
            call edit_lattice_structure(edit,op,axis,error,value,tol,upper,issue)
            return
        end if
        error='Supply a current handle with a position, offset or positive weight.'
        if(.not.only_fields(item,'|handle|offset|position|weight|row|'))return
        if(item%contains('offset').and.item%contains('position'))return
        if(.not.(item%contains('offset').or.item%contains('position').or.item%contains('weight')))return
        id=bounded_integer(item,'handle',1,huge(1))
        if(id<=0)return
        axis=0
        if(item%contains('row'))then
            axis=axis_number(item%stringValue('row'),'uvw')
            if(axis==0)return
        end if
        if(item%contains('offset'))then
            if(.not.vector_arg(item,'offset',xyz))return
            offset=model_length(xyz,coordinates%model_unit,coordinates%unit)
        else if(item%contains('position'))then
            if(.not.vector_arg(item,'position',xyz))return
            position=model_length(xyz,coordinates%model_unit,coordinates%unit)
        end if
        if(item%contains('weight'))then
            if(.not.number_arg(item,'weight',value))return
            weight=value
        end if
        call edit%lattice%edit_handle(id,error,row=axis,offset=offset,position=position,weight=weight, &
            frame=coordinates%frame,diagnostic=issue)
    end subroutine

    subroutine describe_lattice(edit,coordinates,result,offset,control_limit,handle_offset,handle_limit)
        type(deformation_edit),intent(in) :: edit
        type(mcp_coordinates),intent(in) :: coordinates
        type(QJsonObject),intent(inout) :: result
        integer,intent(in) :: offset,control_limit,handle_offset,handle_limit
        type(QJsonArray) :: handles,axes,values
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
                call item%insert('id',i)
                call describe_point(item,edit%lattice%handle_position(i),coordinates)
                weight=edit%lattice%volume%get_Wc(i)
                call item%insert('weight',merge(weight,1.0_dp,weight>0.0_dp))
                call handles%append(item)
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
        if(offset>=0)call describe_geometry_controls(edit,coordinates,offset,control_limit,result)
    end subroutine


    subroutine describe_geometry_controls(edit,coordinates,offset,control_limit,result)
        type(deformation_edit),intent(in) :: edit
        type(mcp_coordinates),intent(in) :: coordinates
        integer,intent(in) :: offset,control_limit
        type(QJsonObject),intent(inout) :: result
        type(QJsonArray) :: controls
        type(QJsonObject) :: item
        integer :: i,m,first,last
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
                call describe_point(item,edit%mapped(i,:),coordinates)
                call controls%append(item)
                call item%delete()
            end do
        end do
        call result%insert('geometry_controls',controls)
        if(last<size(edit%pinned))call result%insert('next_control_offset',last)
        call controls%delete()
    end subroutine

    subroutine read_transform_pivot(args,coordinates,center_key,center,pivot,error)
        type(QJsonObject),intent(in) :: args
        type(mcp_coordinates),intent(in) :: coordinates
        character(*),intent(in) :: center_key
        real(dp),intent(in) :: center(3)
        real(dp),intent(out) :: pivot(3)
        character(:),allocatable,intent(out) :: error
        error=''
        pivot=coordinates%frame%origin
        if(.not.args%contains('pivot'))return
        if(args%stringValue('pivot')=='frame_origin')return
        if(args%stringValue('pivot')==center_key)then
            pivot=center
        else if(vector_arg(args,'pivot',pivot))then
            pivot=coordinates%frame%point_to_world(model_length(pivot,coordinates%model_unit,coordinates%unit))
        else
            error='arguments.pivot: choose frame_origin, '//center_key//' or three coordinates in the requested frame and unit.'
        end if
    end subroutine

    subroutine transform_scene(s,args,result,error)
        use studio_diagnostics, only: record_studio_diagnostic
        use fordebug, only: debug
        use studio_mcp_inspection, only: describe_diagnostic
        type(debug) :: issue
        type(studio_t),intent(inout),target :: s
        type(QJsonObject),intent(in) :: args
        type(QJsonObject),intent(inout) :: result
        character(:),allocatable,intent(out) :: error
        type(QJsonArray) :: list
        type(QJsonObject) :: item
        type(scene_transform_step),allocatable :: steps(:)
        type(mcp_coordinates) :: coordinates
        real(dp) :: center(3),pivot(3)
        integer,allocatable :: targets(:,:)
        integer :: i
        logical :: valid,changed

        error='Supply ordered move, rotate or scale steps, with optional frame and pivot.'
        if(.not.only_fields(args,'|steps|frame|working_frame|unit|pivot|').or.args%valueType('steps')/=QJsonValue_Array)return
        call read_coordinates(args,s%document%frames,s%document%model_unit,coordinates,error)
        if(len(error)>0)return
        targets=project_geometry_targets(s%document%show_templates,patches=s%document%patches)
        center=0.0_dp
        if(args%stringValue('pivot')=='scene_center')center=geometry_center(s%document%scene,s%document%patches,targets(1,:),targets(2,:))
        call read_transform_pivot(args,coordinates,'scene_center',center,pivot,error)
        if(len(error)>0)return
        error='Supply at least one move, rotate or scale step.'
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
                if(valid.and.steps(i)%op==scene_translate)then
                    if(.not.item%contains('unit'))steps(i)%unit=coordinates%unit
                    if(steps(i)%unit/=unitless.and.coordinates%model_unit==unitless)valid=.false.
                end if
                call item%delete()
            end if
            if(valid)cycle
            call list%delete()
            error='Transform step '//integer_text(i)//' needs an X, Y or Z axis and a valid move, rotation or nonzero scale. Physical distances require project units.'
            return
        end do
        call list%delete()
        call commit_scene_transforms(targets,steps,s%document%model_unit,changed,error,catalog=s%document%patches,frame=coordinates%frame,world_pivot=pivot,diagnostic=issue)
        call record_studio_diagnostic(s,issue,detail=error,operation='transform')
        if(.not.issue%ok)call describe_diagnostic(result,issue)
        if(len(error)>0)return
        if(changed)call refresh_rotated_scene(s)
        call result%insert('changed',changed)
        call describe_coordinates(args,coordinates,result)
        call insert_numbers(result,'world_pivot',pivot)
        call result%insert('steps',size(steps))
        call result%insert('undo_available',document_undo_stamp(s%document)>0_int64)
    end subroutine transform_scene

    subroutine transform_selection(s,args,result,error)
        use fordebug, only: debug
        use studio_mcp_inspection, only: describe_diagnostic
        type(debug) :: issue
        type(coordinate_frame) :: frame,destination
        type(studio_t),intent(inout),target :: s
        type(QJsonObject),intent(in) :: args
        type(QJsonObject),intent(inout) :: result
        character(:),allocatable,intent(out) :: error
        type(affine_transform_t) :: transform
        type(QJsonObject) :: placement
        character(:),allocatable :: operation,name,source_name,destination_name
        type(mcp_coordinates) :: coordinates
        real(dp) :: values(3),center(3),pivot(3)
        integer,allocatable :: ids(:)
        integer :: kind,id
        logical :: changed

        error='Select one patch or multipatch to transform.'
        if(s%selection%count()>1)return
        error='Choose move, rotate, scale, affine or align and supply its arguments.'
        operation=args%stringValue('op')
        select case(operation)
        case('align')
            error='Alignment accepts a destination and an optional source frame.'
            if(.not.only_fields(args,'|op|source|destination|'))return
            if(args%contains('source'))then
                error='Choose a known source frame or supply its origin, x_direction and z_direction.'
                if(.not.frame_argument(args,'source',s%document%frames,frame,source_name))return
            else
                frame=s%document%frames%current()
                source_name=s%document%frames%name_at(s%document%frames%active)
            end if
            error='Choose a known destination frame or supply its origin, x_direction and z_direction.'
            if(.not.frame_argument(args,'destination',s%document%frames,destination,destination_name))return
            error='Select one independent patch or a validated multipatch to align.'
            if(.not.alignment_available(s))return
            call align_frames(frame,destination,transform%linear,transform%offset)
        case('move')
            if(.not.only_fields(args,'|op|offset|unit|frame|working_frame|'))return
            if(.not.vector_arg(args,'offset',transform%offset))return
        case('rotate')
            if(.not.only_fields(args,'|op|angles|pivot|unit|frame|working_frame|'))return
            if(.not.vector_arg(args,'angles',values))return
            transform%linear=rotation_matrix(values)
        case('scale')
            if(.not.only_fields(args,'|op|factors|pivot|unit|frame|working_frame|'))return
            if(.not.vector_arg(args,'factors',values))return
            call transform%set_scale(values)
        case('affine')
            if(.not.only_fields(args,'|op|matrix|offset|pivot|unit|frame|working_frame|'))return
            if(.not.transform_matrix_arg(args,transform%linear))return
            if(args%contains('offset'))then
                if(.not.vector_arg(args,'offset',transform%offset))return
            end if
        case default
            return
        end select

        if(operation/='align')then
            call read_coordinates(args,s%document%frames,s%document%model_unit,coordinates,error)
            if(len(error)>0)return
            center=0.0_dp
            if(args%stringValue('pivot')=='selection_center')then
                call selected_geometry(s,kind,ids,name)
                center=geometry_center(s%document%scene,s%document%patches,spread(kind,1,size(ids)),ids)
            end if
            call read_transform_pivot(args,coordinates,'selection_center',center,pivot,error)
            if(len(error)>0)return
            transform%offset=model_length(transform%offset,coordinates%model_unit,coordinates%unit)
            call transform%resolve_frame(coordinates%frame)
            transform%pivot=pivot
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

        call apply_geometry_transform(s,transform,fit_after=.false.,changed_out=changed,error_out=error,reveal=.false.,diagnostic=issue)
        if(.not.issue%ok)call describe_diagnostic(result,issue)
        if(len(error)>0)return
        call result%insert('changed',changed)
        call result%insert('operation',operation)
        if(operation/='align')then
            call describe_coordinates(args,coordinates,result)
            call insert_numbers(result,'world_pivot',transform%pivot)
        else
            placement=QJsonObject()
            call describe_frame(placement,source_name,frame)
            call result%insert('source',placement)
            call placement%delete()
            placement=QJsonObject()
            call describe_frame(placement,destination_name,destination)
            call result%insert('destination',placement)
            call placement%delete()
            call result%insert('model_unit',unit_name(s%document%model_unit))
        end if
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
        case('scale')
            if(args%contains('unit'))return
            step%op=scene_scale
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
