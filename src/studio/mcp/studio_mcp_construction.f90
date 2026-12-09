module studio_mcp_construction
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use forcad_utils, only: valid_knot_vector
    use qt, only: QJsonValue_Double,QJsonValue_Bool, QJsonArray, QJsonObject, QJsonValue_Array, QJsonValue_Object
    use studio_construction_draft, only: construction_draft,prepare_draft,prepare_single_draft
    use studio_linked_construction, only: linked_recipe_t,capture_linked_recipe,stage_linked_result
    use studio_mcp_arguments, only: optional_boolean
    use studio_mcp_schema, only: construction_step_hint
    use studio_mcp_interfaces, only: read_expected,interface_item
    use studio_boundary_operations, only: boundary_action,boundary_input_count,boundary_input_rank,publish_boundary_feature
    use studio_edit_history, only: document_undo_stamp
    use studio_viewport_camera, only: fit_viewport_bounds
    use studio_mcp_inspection, only: revision_text,default_scene_page,max_scene_page
    use studio_state, only: callback_workspace, repaint_all, studio_t, dp, studio_mesh_count, append_studio_mesh,sync_canvas_actions
    use studio_scene, only: project_patch_exists
    use studio_single_patch, only: studio_native_patch,single_patch_count,active_patch_id,publish_native_patches, &
        single_patch_revision
    use studio_model_plan, only: model_step, build_model_plan, model_plan_max_steps
    use studio_construction, only: construction_actions, publish_selected_construction,construction_axis,profile_dimension,construction_normal
    use studio_selection, only: selection_target_t, selection_patch,pick_face
    use studio_mcp_selection, only: read_target
    use studio_curved_volume_plan, only: curved_volume_level, build_curved_volume_plan, &
        curved_volume_max_levels, curved_volume_sectors
    use studio_forcad, only: native_patch_kind,primitive_actions
    use studio_multipatch, only: multipatch_join
    use studio_multipatch_collection, only: publish_constructed_assembly,extend_assembly_face
    use studio_construction_transaction, only: publish_construction_draft,prepare_repair_draft, &
        prepare_curve_sketch,curve_sketch_max_sites,prepare_detach_draft,revise_canvas_loft, &
        prepare_canvas_profiles,prepare_canvas_join,prepare_canvas_revolve,prepare_canvas_section,prepare_canvas_boundary_join
    use studio_mesh, only: studio_mesh_t
    use studio_ui, only: on_assistant_model_created,on_assistant_geometry_changed
    use studio_mcp_arguments, only: only_fields, bounded_integer, number_arg, vector_arg, integer_array_arg,real_array_arg
    use studio_mcp_inspection, only: describe_selection, patch_identity, assembly_identity, mesh_identity, patch_kind
    use studio_presentation_text, only: integer_text
    implicit none(type, external)
    private

    public :: apply_preview_click,apply_linked_preview_click,discard_preview_click,display_construction_draft
    public :: preview_model,build_model, construct_existing, build_curved_volume,preview_link_repair,preview_curve_sketch
    public :: preview_detach_link,flip_canvas_loft_preview,preview_canvas_build,preview_canvas_section

contains

    subroutine preview_curve_sketch(s,args,result,error)
        use studio_canvas_workplane, only: drawing_frame_current
        use studio_workplane_frame, only: frame_world_point
        type(studio_t),intent(inout),target :: s
        type(QJsonObject),intent(in) :: args
        type(QJsonObject),intent(inout) :: result
        character(:),allocatable,intent(out) :: error
        type(QJsonArray) :: rows,row
        type(construction_draft),allocatable :: draft
        real(dp),allocatable :: points(:,:),first(:),last(:)
        integer :: n,i,j
        logical :: valid,local
        character(:),allocatable :: coordinates

        error='Finish the active canvas tool or preview before starting a sketch.'
        if(s%presenting.or.s%curve_sketch%active.or.allocated(s%construction).or.s%box_draw%phase>0.or.s%transform_mode>0)return
        if(allocated(s%mesh_plan).or.allocated(s%bow).or.allocated(s%deformation%draft).or.s%face_pull%group>0)return
        error='Supply two to 128 XYZ model-space points and optional XYZ handle positions.'
        if(.not.only_fields(args,'|points|start_handle|end_handle|coordinates|'))return
        local=.false.
        if(args%contains('coordinates'))then
            coordinates=args%stringValue('coordinates')
            if(coordinates/='world'.and.coordinates/='drawing_plane')return
            local=coordinates=='drawing_plane'
        end if
        if(args%valueType('points')/=QJsonValue_Array)return
        if(args%contains('start_handle'))then
            if(.not.real_array_arg(args,'start_handle',first,3))return
        end if
        if(args%contains('end_handle'))then
            if(.not.real_array_arg(args,'end_handle',last,3))return
        end if
        rows=args%arrayValue('points')
        n=rows%size()
        valid=n>=2.and.n<=curve_sketch_max_sites
        if(valid)then
            allocate(points(n,3))
            do i=1,n
                valid=rows%typeAt(i-1)==QJsonValue_Array
                if(.not.valid)exit
                row=rows%arrayAt(i-1)
                valid=row%size()==3.and.all([(row%typeAt(j)==QJsonValue_Double,j=0,2)])
                if(valid)points(i,:)=row%toDoubles()
                call row%delete()
                if(.not.valid)exit
            end do
        end if
        call rows%delete()
        if(.not.valid)return
        if(local)then
            error='Choose an active drawing plane before using its local coordinates.'
            if(.not.drawing_frame_current(s))return
            error='Drawing-plane points and handles must use zero as their third coordinate.'
            if(any(points(:,3)/=0.0_dp))return
            if(allocated(first))then
                if(first(3)/=0.0_dp)return
                first=frame_world_point(s%drawing_frame,first)
            end if
            if(allocated(last))then
                if(last(3)/=0.0_dp)return
                last=frame_world_point(s%drawing_frame,last)
            end if
            do i=1,n
                points(i,:)=frame_world_point(s%drawing_frame,points(i,:))
            end do
        end if
        call prepare_curve_sketch(s%document,points,draft,error,first,last)
        if(len(error)>0)return
        call display_construction_draft(s,draft)
        call describe_draft(s%construction,0,default_scene_page,result)
    end subroutine preview_curve_sketch

    subroutine preview_canvas_build(s,args,result,error)
        type(studio_t),intent(inout),target :: s
        type(QJsonObject),intent(in) :: args
        type(QJsonObject),intent(inout) :: result
        character(:),allocatable,intent(out) :: error
        type(selection_target_t),allocatable :: targets(:)
        type(construction_draft),allocatable :: draft
        character(:),allocatable :: operation
        real(dp) :: angle

        error='Finish the active canvas tool or preview before starting another construction.'
        if(s%presenting.or.s%curve_sketch%active.or.s%canvas_build%command/=0.or.allocated(s%construction))return
        if(allocated(s%mesh_plan).or.allocated(s%bow).or.allocated(s%deformation%draft).or.s%face_pull%group>0)return
        if(s%transform_mode>0.or.s%box_draw%phase>0)return
        error='Choose loft, sweep, revolve, join or join_boundaries and supply live targets in pick order.'
        if(.not.only_fields(args,'|operation|targets|angle_degrees|smooth|'))return
        operation=args%stringValue('operation')
        if(.not.construction_targets(s,args,'targets',targets,error))return
        if(size(targets)<2.or.size(targets)>24)return
        if(args%contains('angle_degrees').and.operation/='revolve')return
        if(args%contains('smooth').and.operation/='join_boundaries')return
        if(.not.optional_boolean(args,'smooth'))return
        select case(operation)
        case('revolve')
            if(.not.number_arg(args,'angle_degrees',angle))return
            call prepare_canvas_revolve(s%document,targets,angle,draft,error)
        case('loft','sweep')
            call prepare_canvas_profiles(s%document,targets,operation=='sweep',.false.,draft,error)
        case('join')
            call prepare_canvas_join(s%document,targets,draft,error)
        case('join_boundaries')
            call prepare_canvas_boundary_join(s%document,targets,args%boolValue('smooth',.false.),draft,error)
        case default
            return
        end select
        if(len(error)>0)return
        call display_construction_draft(s,draft)
        call describe_draft(s%construction,0,default_scene_page,result)
    end subroutine preview_canvas_build

    subroutine preview_canvas_section(s,args,result,error)
        type(studio_t),intent(inout),target :: s
        type(QJsonObject),intent(in) :: args
        type(QJsonObject),intent(inout) :: result
        character(:),allocatable,intent(out) :: error
        type(selection_target_t) :: target
        type(construction_draft),allocatable :: draft
        type(QJsonObject) :: item
        real(dp) :: fraction
        integer :: axis
        logical :: valid

        error='Finish the active tool or preview before starting another section.'
        if(s%presenting.or.s%curve_sketch%active.or.s%canvas_build%command/=0.or.s%canvas_nurbs%active)return
        if(allocated(s%construction).or.allocated(s%mesh_plan).or.allocated(s%bow).or.allocated(s%deformation%draft))return
        if(s%transform_mode>0.or.s%box_draw%phase>0.or.s%face_pull%group>0)return
        error='Supply a surface or volume target, axis number and normalized position from zero to one.'
        if(.not.only_fields(args,'|target|axis|fraction|linked|').or..not.optional_boolean(args,'linked'))return
        if(args%valueType('target')/=QJsonValue_Object)return
        item=args%objectValue('target')
        valid=read_target(s,item,target)
        call item%delete()
        if(.not.valid)return
        axis=bounded_integer(args,'axis',1,3)
        if(axis<1.or..not.number_arg(args,'fraction',fraction))return
        call prepare_canvas_section(s%document,target,axis,fraction,args%boolValue('linked',.false.),draft,error)
        if(len(error)>0)return
        call display_construction_draft(s,draft)
        call describe_draft(s%construction,0,default_scene_page,result)
    end subroutine preview_canvas_section

    subroutine preview_detach_link(s,args,result,error)
        type(studio_t),intent(inout),target :: s
        type(QJsonObject),intent(in) :: args
        type(QJsonObject),intent(inout) :: result
        character(:),allocatable,intent(out) :: error
        type(QJsonObject) :: item
        type(selection_target_t) :: target
        type(construction_draft),allocatable :: draft
        logical :: valid

        error='Finish the active tool or preview before making a patch independent.'
        if(s%presenting.or.s%curve_sketch%active.or.allocated(s%construction).or.s%box_draw%phase>0.or.s%transform_mode>0)return
        if(allocated(s%mesh_plan).or.allocated(s%bow).or.allocated(s%deformation%draft).or.s%face_pull%group>0)return
        error='Supply the inspected linked whole-patch target and its revision.'
        if(.not.only_fields(args,'|target|revision|').or.args%valueType('target')/=QJsonValue_Object)return
        item=args%objectValue('target')
        valid=read_target(s,item,target)
        call item%delete()
        if(.not.valid.or.target%category/=selection_patch.or.target%feature/=0.or.target%item/=0)return
        if(args%stringValue('revision')/= &
            revision_text(single_patch_revision(target%rank,target%id,catalog=s%document%patches)))return
        call prepare_detach_draft(s%document,target%rank,target%id,draft,error)
        if(len(error)>0)return
        call display_construction_draft(s,draft)
        call describe_draft(s%construction,0,default_scene_page,result)
        item=patch_identity(s,target%rank,target%id)
        call result%insert('target',item)
        call item%delete()
    end subroutine preview_detach_link

    subroutine preview_link_repair(s,args,result,error)
        type(studio_t),intent(inout),target :: s
        type(QJsonObject),intent(in) :: args
        type(QJsonObject),intent(inout) :: result
        character(:),allocatable,intent(out) :: error
        type(QJsonObject) :: item
        type(selection_target_t) :: target
        type(selection_target_t),allocatable :: replacements(:)
        type(construction_draft),allocatable :: draft
        integer,allocatable :: slots(:)
        logical :: valid

        error='Use a linked result ID, its inspected revision and exact whole profiles for the missing slots.'
        if(.not.only_fields(args,'|target|revision|slots|replacements|'))return
        if(allocated(s%construction))then
            error='Apply or discard the current construction preview before replacing a source.'
            return
        end if
        if(args%valueType('target')/=QJsonValue_Object)return
        item=args%objectValue('target')
        valid=read_target(s,item,target)
        call item%delete()
        if(.not.valid.or.target%category/=selection_patch.or.target%feature/=0.or.target%item/=0)return
        if(.not.integer_array_arg(args,'slots',slots,1,128,huge(1)))return
        if(args%stringValue('revision')/= &
            revision_text(single_patch_revision(target%rank,target%id,catalog=s%document%patches)))then
            error='The linked result changed. Inspect it again before previewing replacement profiles.'
            return
        end if
        if(.not.construction_targets(s,args,'replacements',replacements,error))return
        if(any(replacements%category/=selection_patch).or.any(replacements%feature/=0).or.any(replacements%item/=0))return
        call prepare_repair_draft(s%document,target%rank,target%id,slots,replacements,draft,error)
        if(len(error)>0)return
        call display_construction_draft(s,draft)
        call describe_draft(s%construction,0,default_scene_page,result)
        item=patch_identity(s,target%rank,target%id)
        call result%insert('target',item)
        call item%delete()
    end subroutine preview_link_repair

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
        call parse_construction(s,args,patches,names,error)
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

    subroutine parse_construction(s,args,patches,names,error)
        type(studio_t),intent(in) :: s
        type(QJsonObject),intent(in) :: args
        type(studio_native_patch),allocatable,intent(out) :: patches(:)
        character(96),allocatable,intent(out) :: names(:)
        character(:),allocatable,intent(out) :: error
        type(QJsonArray) :: list
        type(QJsonObject) :: item
        type(model_step),allocatable :: steps(:)
        type(studio_native_patch),allocatable :: candidates(:)
        character(96),allocatable :: labels(:)
        integer,allocatable :: outputs(:)
        integer :: i,n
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
                valid=parse_model_step(s,item,steps(i))
                if(.not.valid)then
                    error='Invalid arguments.steps['//integer_text(i-1)//'] ('//item%stringValue('op')//'). '// &
                        construction_step_hint(item%stringValue('op'))
                end if
                call item%delete()
            end if
            if(valid)cycle
            call list%delete()
            return
        end do
        call list%delete()
        n=size(steps)
        error='Choose distinct generated outputs from the plan.'
        if(args%contains('outputs'))then
            if(.not.integer_array_arg(args,'outputs',outputs,1,n,n))return
        else
            outputs=pack([(i,i=1,n)],steps%op/='existing')
        end if
        if(size(outputs)==0)return
        do i=1,size(outputs)
            if(steps(outputs(i))%op=='existing'.or.any(outputs(:i-1)==outputs(i)))return
        end do
        call build_model_plan(steps,candidates,labels,error,s%document%patches)
        if(len(error)>0)return
        allocate(patches(size(outputs)))
        names=labels(outputs)
        do i=1,size(outputs)
            call move_alloc(candidates(outputs(i))%geometry,patches(i)%geometry)
        end do
    end subroutine

    subroutine apply_preview_click(data)
        class(*),intent(inout),optional :: data
        type(QJsonObject) :: args,result
        character(:),allocatable :: error
        type(studio_t),pointer :: s

        s=>callback_workspace(data)
        if(.not.associated(s))return
        if(.not.allocated(s%construction))return
        if(s%dragging.or.s%control_dragging.or.s%updating.or.allocated(s%deformation%draft))return
        args=QJsonObject()
        result=QJsonObject()
        call args%insert('preview_revision',s%construction%ticket)
        call apply_construction(s,args,result,error)
        if(len(error)>0)call s%status%showMessage(error,5000)
        call args%delete()
        call result%delete()
    end subroutine

    subroutine apply_linked_preview_click(data)
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s

        s=>callback_workspace(data)
        if(.not.associated(s))return
        if(.not.allocated(s%construction))return
        if(.not.allocated(s%construction%extension_link_option%profiles))return
        s%construction%link=s%construction%extension_link_option
        call apply_preview_click(data)
        if(allocated(s%construction))s%construction%link=linked_recipe_t()
    end subroutine apply_linked_preview_click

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
        call sync_canvas_actions(s)
        if(.not.s%surface%isNull())call s%surface%update()
    end subroutine

    subroutine flip_canvas_loft_preview(s,error)
        type(studio_t),intent(inout) :: s
        character(:),allocatable,intent(out) :: error
        type(construction_draft),allocatable :: draft

        error='Open a canvas loft preview before flipping its last section.'
        if(.not.allocated(s%construction))return
        call revise_canvas_loft(s%document,s%construction,draft,error)
        if(len(error)>0)return
        call display_construction_draft(s,draft)
    end subroutine flip_canvas_loft_preview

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
        integer :: rank,offset,limit
        if(args%contains('flip_last_section'))then
            error='Supply flip_last_section:true and the current canvas loft preview_revision.'
            if(.not.only_fields(args,'|flip_last_section|preview_revision|'))return
            if(.not.args%boolValue('flip_last_section').or..not.allocated(s%construction))return
            if(args%stringValue('preview_revision')/=s%construction%ticket)return
            call flip_canvas_loft_preview(s,error)
            if(len(error)==0)call describe_draft(s%construction,0,default_scene_page,result)
            return
        end if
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
        call parse_construction(s,args,patches,names,error)
        if(len(error)>0)return
        call move_alloc(patches,draft%patches)
        call move_alloc(names,draft%names)
        rank=native_patch_kind(draft%patches(1)%geometry)
        error='Expected joins must identify distinct output boundaries.'
        if(.not.read_expected(args,rank,expected,oriented,error))return
        call prepare_draft(draft,expected,oriented,error)
        if(len(error)>0)return
        call display_construction_draft(s,draft)
        call describe_draft(s%construction,offset,limit,result)
    end subroutine

    subroutine display_construction_draft(s,draft)
        type(studio_t),intent(inout) :: s
        type(construction_draft),allocatable,intent(inout) :: draft
        logical :: first
        s%construction_serial=s%construction_serial+1
        draft%stamp=document_undo_stamp(s%document)
        draft%ticket=revision_text(s%document%document_revision)//'/'//revision_text(s%construction_serial)
        first=.not.allocated(s%construction)
        call move_alloc(draft,s%construction)
        if(first.and.s%construction%detached_id==0.and..not.s%document%scene%framed.and..not.s%surface%isNull())then
            call fit_viewport_bounds(s,s%construction%lower,s%construction%upper,.true.)
        end if
        call sync_canvas_actions(s)
        if(.not.s%construction_bar%isNull())then
            if(.not.s%construction_summary%isNull())call s%construction_summary%setText(s%construction%summary)
            call s%construction_apply%setEnabled(s%construction%ready)
            if(s%construction%detached_id>0)then
                call s%construction_apply%setText('Make independent')
            else
                call s%construction_apply%setText('Apply preview')
            end if
            if(.not.s%construction_flip%isNull())then
                call s%construction_flip%setVisible(allocated(s%construction%loft_targets))
                call s%construction_flip%setText('Flip last section')
                if(s%construction%loft_flipped)call s%construction_flip%setText('Restore last direction')
            end if
            if(allocated(s%construction%existing_members))call s%construction_apply%setText('Join patches')
            if(.not.s%construction_apply_linked%isNull())then
                call s%construction_apply_linked%setEnabled(s%construction%ready)
                call s%construction_apply_linked%setVisible(allocated(s%construction%extension_link_option%profiles))
            end if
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
        items=QJsonArray()
        if(allocated(draft%existing_members))then
            members=draft%existing_members
            call result%insert('output_count',0)
            call result%insert('existing_member_count',size(members))
        else
            members=[(i,i=1,size(draft%patches))]
            call result%insert('output_count',size(draft%patches))
        end if
        total=0
        do i=1,draft%interfaces%count
            if(draft%interfaces%rows(i)%b==0)cycle
            total=total+1
            if(total<=offset.or.total-offset>limit)cycle
            row=interface_item(draft%kind,members,draft%interfaces%rows(i),0,draft%interfaces%intended)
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
        logical :: repair,detach
        error='The construction preview changed. Preview the intended design again before Apply.'
        if(.not.only_fields(args,'|preview_revision|').or..not.allocated(s%construction))return
        if(args%stringValue('preview_revision')/=s%construction%ticket)return
        before=[(single_patch_count(i,catalog=s%document%patches),i=1,3)]
        repair=allocated(s%construction%repair)
        detach=s%construction%detached_id>0
        call publish_construction_draft(s%document,s%construction,group,kind,id,error)
        if(len(error)>0)return
        if(group>0)then
            item=assembly_identity(s,group)
            call result%insert('assembly',item)
            call item%delete()
        end if
        call discard_draft(s)
        if(repair.or.detach)then
            if(.not.s%surface%isNull())call on_assistant_geometry_changed(s,kind,id)
            item=patch_identity(s,kind,id)
            call result%insert('updated',item)
            call item%delete()
            if(.not.s%surface%isNull())then
                if(detach)then
                    call s%status%showMessage('Patch is independent · Shape, mesh and joins kept · Undo with Ctrl+Z',6000)
                else
                    call s%status%showMessage('Linked sources replaced · Undo with Ctrl+Z',5000)
                end if
            end if
        else
            call on_assistant_model_created(s,group,kind,id,0)
        end if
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

    subroutine build_existing_boundary(s,args,mode,result,error)
        type(studio_t),intent(inout),target :: s
        type(QJsonObject),intent(in) :: args
        integer,intent(in) :: mode
        type(QJsonObject),intent(inout) :: result
        character(:),allocatable,intent(out) :: error
        type(QJsonObject) :: item
        integer,allocatable :: ids(:)
        type(selection_target_t),allocatable :: targets(:)
        integer :: i,n,rank,kind,id,corner
        real(dp) :: distance
        error='Supply source profiles or picked boundaries in parameter-side order and a result name.'
        n=boundary_input_count(mode)
        rank=boundary_input_rank(mode)
        if(args%contains('targets'))then
            if(mode>=3.or.args%contains('profiles').or.args%contains('kind'))return
            if(.not.construction_targets(s,args,'targets',targets,error))return
            if(size(targets)/=n)return
        else
            if(patch_kind(args%stringValue('kind'))/=rank)return
            if(.not.integer_array_arg(args,'profiles',ids,n,n,single_patch_count(rank,catalog=s%document%patches)))return
            if(any([(.not.project_patch_exists(s%document%show_templates,rank,ids(i),patches=s%document%patches),i=1,n)]))return
            targets=[(selection_target_t(selection_patch,ids(i),rank),i=1,n)]
        end if
        corner=0
        distance=0
        if(mode>=3)then
            if(.not.only_fields(args,'|op|name|kind|profiles|corner|size|'))return
            error='Supply the interior vertex index and a positive radius or setback in model units.'
            corner=bounded_integer(args,'corner',2,huge(1)-1)
            if(corner<2.or..not.number_arg(args,'size',distance))return
        else
            if(.not.only_fields(args,'|op|name|kind|profiles|targets|'))return
        end if
        call publish_boundary_feature(s%document%patches,mode,targets,corner,distance,args%stringValue('name'),kind,id,error)
        if(len(error)>0)return
        call on_assistant_model_created(s,0,kind,id,0)
        item=patch_identity(s,kind,id)
        call result%insert('created',item)
        call item%delete()
    end subroutine

    subroutine construct_existing(s,args,result,error)
        type(studio_t),intent(inout),target :: s
        type(QJsonObject),intent(in) :: args
        type(QJsonObject),intent(inout) :: result
        character(:),allocatable,intent(out) :: error
        type(studio_native_patch),allocatable :: candidate
        type(construction_draft),allocatable :: draft
        type(multipatch_join) :: new_join
        type(QJsonObject) :: item
        integer,allocatable :: profile_ids(:)
        type(selection_target_t),allocatable :: profiles(:),axes(:)
        type(selection_target_t) :: path
        type(linked_recipe_t) :: recipe
        integer :: operation,kind,i,created_kind,created_id,spine,degree,available,group
        real(dp) :: vector(3),center(3),angle,length
        real(dp),allocatable :: attachment(:),reference(:),tolerance
        integer,allocatable :: loft_degree,orientations(:,:)
        logical :: matched,linked
        character(:),allocatable :: name

        operation=findloc(boundary_action,args%stringValue('op'),dim=1)
        if(operation>0)then
            call build_existing_boundary(s,args,operation,result,error)
            return
        end if
        operation=findloc(construction_actions,args%stringValue('op'),dim=1)
        error='Choose extrude, revolve, sweep or loft.'
        if(operation==0)return
        error='The linked flag must be a boolean.'
        if(.not.optional_boolean(args,'linked'))return
        linked=args%boolValue('linked',.false.)
        if(linked)then
            error='Linked extrusion or loft requires preview:true. Then call build_model with the preview revision.'
            if((operation/=1.and.operation/=4).or..not.args%boolValue('preview',.false.))return
        end if
        name=trim(adjustl(args%stringValue('name')))
        error='Enter a name for the result.'
        if(len(name)==0.or.index(name,achar(0))/=0)return
        if(args%contains('targets'))then
            error='Use targets or the kind and profiles fields.'
            if(args%contains('kind').or.args%contains('profiles'))return
            if(.not.construction_targets(s,args,'targets',profiles,error))return
        else
            kind=patch_kind(args%stringValue('kind'))
            error='arguments.profiles: use current curve or surface IDs from inspect, with their matching kind.'
            if(kind<1.or.kind>2)return
            available=single_patch_count(kind,catalog=s%document%patches)
            if(.not.integer_array_arg(args,'profiles',profile_ids,1,available,available))return
            if(.not.all([(project_patch_exists(s%document%show_templates,kind,profile_ids(i),patches=s%document%patches),i=1,size(profile_ids))]))return
            profiles=[(selection_target_t(selection_patch,profile_ids(i),kind),i=1,size(profile_ids))]
        end if

        error='Supply the fields required for this construction.'
        vector=0.0_dp
        center=0.0_dp
        angle=0.0_dp
        matched=.false.
        select case(operation)
        case(1,2)
            if(operation==1)then
                if(.not.only_fields(args, &
                    '|preview|op|kind|profiles|targets|name|vector|axis_targets|distance|assembly|linked|'))return
            else
                if(.not.only_fields(args,'|preview|op|kind|profiles|targets|name|vector|axis_point|axis_targets|angle_degrees|'))return
                if(.not.number_arg(args,'angle_degrees',angle))return
            end if
            if(args%contains('axis_targets'))then
                error='Choose one straight edge or two vertices for the axis.'
                if(args%contains('vector').or.args%contains('axis_point'))return
                if(.not.construction_targets(s,args,'axis_targets',axes,error))return
                call construction_axis(axes,center,vector,error,s%document%patches)
                if(len(error)>0)return
                if(operation==1)then
                    error='Enter a finite signed extrusion distance.'
                    if(.not.number_arg(args,'distance',length))return
                    vector=vector*length
                end if
            else if(operation==1.and.args%contains('distance'))then
                if(size(profiles)/=1.or.args%contains('vector'))return
                if(.not.number_arg(args,'distance',length))return
                call construction_normal(profiles(1),vector,error,s%document%patches)
                if(len(error)>0)return
                vector=vector*length
            else
                if(.not.vector_arg(args,'vector',vector))return
                if(operation==2)then
                    if(.not.vector_arg(args,'axis_point',center))return
                end if
            end if
        case(3)
            if(.not.only_fields(args,'|preview|op|kind|profiles|targets|name|spine|path|attachment|follow_tolerance|reference|'))return
            if(args%contains('path'))then
                if(args%contains('spine'))return
                item=args%objectValue('path')
                if(.not.read_target(s,item,path))then
                    call item%delete()
                    return
                end if
                call item%delete()
                if(profile_dimension(path)/=1)return
            else
                spine=bounded_integer(args,'spine',1,single_patch_count(1,catalog=s%document%patches))
                error='Choose an existing curve or edge as the sweep path.'
                if(.not.project_patch_exists(s%document%show_templates,1,spine,patches=s%document%patches))return
                path=selection_target_t(selection_patch,spine,1)
            end if
            if(args%contains('attachment'))then
                if(.not.real_array_arg(args,'attachment',attachment,3))return
            end if
            if(args%contains('follow_tolerance'))then
                allocate(tolerance)
                if(.not.number_arg(args,'follow_tolerance',tolerance))return
                if(tolerance<=0.0_dp)return
            end if
            if(args%contains('reference'))then
                if(.not.allocated(tolerance))return
                if(.not.real_array_arg(args,'reference',reference,3))return
            end if
        case(4)
            if(.not.only_fields(args,'|preview|op|kind|profiles|targets|name|degree|match_sections|orientations|linked|'))return
            degree=bounded_integer(args,'degree',0,size(profiles)-1,fallback=0)
            error='Choose zero for automatic degree or a positive loft degree lower than the section count.'
            if(degree<0)return
            if(degree>0)loft_degree=degree
            matched=args%boolValue('match_sections',args%contains('orientations'))
            if(args%contains('orientations'))then
                error='Supply one signed axis map per matched section.'
                if(.not.matched)then
                    error='arguments.match_sections: set true or omit it when supplying orientations.'
                    return
                end if
                if(.not.read_loft_axes(args,orientations))return
            end if
        case default
            return
        end select
        group=0
        if(args%boolValue('preview',.false.))allocate(candidate)
        if(args%contains('assembly'))then
            error='An assembly extension requires one exterior volume face and its assembly ID.'
            group=bounded_integer(args,'assembly',1,huge(1))
            if(group<1.or.size(profiles)/=1)return
            if(profiles(1)%rank/=3.or.profiles(1)%feature/=pick_face)return
            call extend_assembly_face(s%document%multipatches,group,profiles(1)%id,profiles(1)%item,vector,name,created_id, &
                error,s%document%patches,s%document%meshes,candidate,new_join,linked=linked,preview_link=recipe)
            if(len(error)>0)return
            created_kind=3
        else if(linked)then
            error='Link whole profiles or an exact joined volume face, not automatically matched sections.'
            if(matched)return
            if(operation==1)then
                call capture_linked_recipe(s%document%patches,operation,profiles,recipe,error,vector=vector)
            else
                if(degree==0)degree=max(1,min(3,size(profiles)-1))
                call capture_linked_recipe(s%document%patches,operation,profiles,recipe,error,degree=degree)
            end if
            if(len(error)>0)return
            call stage_linked_result(s%document%patches,recipe,name,candidate,created_kind,error)
            if(len(error)>0)return
        else
            call publish_selected_construction(operation,profiles,name,created_kind,error,vector,center,angle,path,loft_degree, &
                s%document%patches,attachment,tolerance,matched,reference,orientations,candidate)
            if(len(error)>0)return
            created_id=active_patch_id(created_kind,catalog=s%document%patches)
        end if
        if(allocated(candidate))then
            call prepare_single_draft(draft,candidate,name,group,new_join,error)
            if(len(error)>0)return
            if(linked)then
                draft%link=recipe
                if(group>0)then
                    draft%summary=draft%summary//' · Keeps the original linked assembly seam'
                else
                    draft%summary=draft%summary//' · Linked to its source profiles'
                end if
                if(operation==1)draft%summary=draft%summary//' · Extrusion direction and distance stay fixed'
            end if
            call display_construction_draft(s,draft)
            call describe_draft(s%construction,0,default_scene_page,result)
            return
        end if
        call on_assistant_model_created(s,group,created_kind,created_id,0)
        if(group>0)then
            item=assembly_identity(s,group)
            call result%insert('assembly',item)
            call item%delete()
        end if
        item=patch_identity(s,created_kind,created_id)
        call result%insert('created',item)
        call item%delete()
        call describe_selection(s,result)
    end subroutine construct_existing

    logical function construction_targets(s,args,field,targets,error) result(valid)
        type(studio_t),intent(in) :: s
        type(QJsonObject),intent(in) :: args
        character(*),intent(in) :: field
        type(selection_target_t),allocatable,intent(out) :: targets(:)
        character(:),allocatable,intent(inout) :: error
        type(QJsonArray) :: array
        type(QJsonObject) :: item
        integer :: i
        valid=.false.
        if(args%valueType(field)/=QJsonValue_Array)then
            error='arguments.'//field//': supply an array of live geometry targets.'
            return
        end if
        array=args%arrayValue(field)
        allocate(targets(array%size()))
        valid=size(targets)>0
        do i=1,size(targets)
            if(array%typeAt(i-1)/=QJsonValue_Object)then
                valid=.false.
                exit
            end if
            item=array%objectAt(i-1)
            valid=read_target(s,item,targets(i))
            call item%delete()
            if(.not.valid)exit
        end do
        if(.not.valid)then
            error='arguments.'//field//': supply at least one live target.'
            if(size(targets)>0)error='arguments.'//field//'['//integer_text(i-1)//']: check the kind, ID and picked feature index against the current scene.'
        end if
        call array%delete()
    end function construction_targets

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

    logical function parse_model_step(s,args,step) result(valid)
        type(studio_t),intent(in) :: s
        type(QJsonObject) :: target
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
            case('fill_surface','fill_volume','fillet','chamfer')
                if(op=='fillet'.or.op=='chamfer')then
                    if(.not.only_fields(args,'|op|name|source|corner|size|'))return
                    step%source=bounded_integer(args,'source',1,huge(1))
                    step%corner=bounded_integer(args,'corner',2,huge(1)-1)
                    if(step%source<1.or.step%corner<2.or..not.number_arg(args,'size',step%corner_size))return
                    step%sections=[step%source]
                else
                    if(.not.only_fields(args,'|op|name|sections|'))return
                    if(.not.integer_array_arg(args,'sections',step%sections,merge(4,6,op=='fill_surface'), &
                        merge(4,6,op=='fill_surface'),huge(1)))return
                end if
            case('existing')
                if(.not.only_fields(args,'|op|name|target|').or.args%valueType('target')/=QJsonValue_Object)return
                target=args%objectValue('target')
                valid=read_target(s,target,step%target)
                call target%delete()
                if(.not.valid)return
                valid=.false.
                if(profile_dimension(step%target)<1)return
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
                if(.not.only_fields(args,'|op|name|source|spine|attachment|follow_tolerance|reference|'))return
                if(args%contains('attachment'))then
                    if(.not.real_array_arg(args,'attachment',step%attachment,3))return
                end if
                if(args%contains('follow_tolerance'))then
                    allocate(step%follow_tolerance)
                    if(.not.number_arg(args,'follow_tolerance',step%follow_tolerance))return
                    if(step%follow_tolerance<=0.0_dp)return
                end if
                if(args%contains('reference'))then
                    if(.not.allocated(step%follow_tolerance))return
                    if(.not.real_array_arg(args,'reference',step%reference,3))return
                end if
                step%source=bounded_integer(args,'source',1,model_plan_max_steps)
                step%spine=bounded_integer(args,'spine',1,model_plan_max_steps)
                if(min(step%source,step%spine)<1)return
            case('loft')
                if(.not.only_fields(args,'|op|name|sections|degree|match_sections|orientations|'))return
                step%match_sections=args%boolValue('match_sections',args%contains('orientations'))
                if(args%contains('orientations'))then
                    if(.not.step%match_sections.or..not.read_loft_axes(args,step%orientations))return
                end if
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

    logical function read_loft_axes(args,orientations) result(valid)
        type(QJsonObject),intent(in) :: args
        integer,allocatable,intent(out) :: orientations(:,:)
        type(QJsonArray) :: maps,row
        real(dp),allocatable :: values(:)
        integer :: i,j,n
        valid=.false.
        if(args%valueType('orientations')/=QJsonValue_Array)return
        maps=args%arrayValue('orientations')
        n=maps%size()
        do i=1,n
            valid=.false.
            if(maps%typeAt(i-1)/=QJsonValue_Array)exit
            row=maps%arrayAt(i-1)
            if(i==1.and.row%size()>=1.and.row%size()<=2)allocate(orientations(row%size(),n))
            if(allocated(orientations))then
                if(row%size()==size(orientations,1).and.all([(row%typeAt(j-1)==QJsonValue_Double,j=1,row%size())]))then
                    values=row%toDoubles()
                    valid=all(abs(values)==1.0_dp.or.abs(values)==2.0_dp)
                    if(valid)orientations(:,i)=int(values)
                end if
            end if
            call row%delete()
            if(.not.valid)exit
        end do
        call maps%delete()
    end function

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
