module studio_mcp_construction
    use qt, only: QJsonValue_Double,QJsonValue_Bool, QJsonArray, QJsonObject, QJsonValue_Array, QJsonValue_Object
    use studio_construction_draft, only: construction_draft,boundary_result,prepare_draft,prepare_single_draft,section_preview,section_preview_spec
    use studio_mcp_design, only: linked_primitive,linked_profile
    use studio_mcp_schema, only: construction_step_hint
    use studio_mcp_interfaces, only: read_expected,interface_item
    use studio_boundary_operations, only: boundary_action,boundary_input_count,boundary_input_rank,publish_boundary_feature,annotate_boundary_draft
    use studio_edit_history, only: document_undo_stamp
    use studio_viewport_camera, only: fit_viewport_bounds
    use fordebug, only: debug
    use studio_mcp_inspection, only: revision_text,default_scene_page,max_scene_page,describe_diagnostic
    use studio_state, only: repaint_all, studio_t, dp, studio_mesh_count, append_studio_mesh
    use studio_scene, only: project_patch_exists
    use studio_single_patch, only: studio_native_patch, single_patch_count, active_patch_id, publish_native_patches
    use studio_model_plan, only: model_step, build_model_plan, model_plan_max_steps
    use studio_construction, only: construction_actions, publish_selected_construction,construction_axis,profile_dimension,construction_normal
    use studio_selection, only: selection_target_t, selection_patch,pick_face
    use studio_mcp_selection, only: read_target
    use studio_forcad, only: radial_volume_station, stage_radial_volume, &
        radial_sector_count
    use studio_forcad, only: native_patch_kind,primitive_actions,multipatch_side_label
    use studio_multipatch, only: multipatch_join
    use studio_multipatch_collection, only: publish_constructed_assembly,extend_assembly_face,publish_assembly_extension
    use studio_mesh, only: studio_mesh_t
    use studio_ui, only: on_assistant_model_created,show_workspace_copies
    use studio_patterns, only: publish_pattern_draft,stale_pattern,linear_pattern,circular_pattern,pattern_extent,pattern_full
    use studio_mcp_arguments, only: frame_argument,only_fields, bounded_integer, number_arg, vector_arg, integer_array_arg,real_array_arg,optional_boolean
    use studio_mcp_inspection, only: describe_selection, describe_copies, patch_identity, assembly_identity, mesh_identity, patch_kind
    use studio_presentation_text, only: integer_text
    implicit none(type, external)
    private

    public :: display_construction_draft,finish_gui_construction
    public :: describe_draft,construction_targets
    public :: preview_model,build_model, construct_existing, build_curved_volume

contains

    subroutine build_model(s,args,result,error)
        type(studio_t),intent(inout),target :: s
        type(QJsonObject),intent(in) :: args
        type(QJsonObject),intent(inout) :: result
        character(:),allocatable,intent(out) :: error
        type(construction_draft),allocatable :: draft
        logical :: handled
        type(boundary_result),allocatable :: outputs(:)

        if(args%contains('preview_revision'))then
            call apply_construction(s,args,result,error)
            return
        end if
        error='A construction is on screen. Finish or cancel it before starting a new one.'
        if(allocated(s%construction))return
        error='Supply steps and optionally outputs, assembly and expected joins.'
        if(.not.only_fields(args,'|steps|outputs|assembly|expected|'))return
        call linked_primitive(s,args,result,handled,error)
        if(handled)return
        if(args%contains('assembly').or.args%contains('expected'))then
            call prepare_model_draft(s,args,draft,error,result)
            if(len(error)>0)return
        else
            allocate(draft)
            draft%assembly=''
            call parse_construction(s,args,draft%patches,draft%names,error,result,boundaries=outputs)
            if(len(error)>0)return
            draft%ready=.true.
            draft%summary=''
        end if
        call publish_construction(s,draft,result,error)
        if(len(error)>0)return
        if(allocated(outputs))then
            call describe_boundary_outputs(outputs,result)
        else if(allocated(draft%outlines))then
            call describe_boundary_outputs(draft%outlines,result)
        end if
        call describe_selection(s,result)
    end subroutine build_model

    subroutine parse_construction(s,args,patches,names,error,result,specs,boundaries)
        type(QJsonObject),intent(inout) :: result
        type(debug) :: issue
        type(boundary_result),allocatable,optional,intent(out) :: boundaries(:)
        type(boundary_result),allocatable :: all_boundaries(:)
        type(section_preview_spec),allocatable,optional,intent(out) :: specs(:)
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
        character(:),allocatable :: field_error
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
                valid=parse_model_step(s,item,steps(i),field_error)
                if(.not.valid)then
                    error='Invalid arguments.steps['//integer_text(i-1)//'] ('//item%stringValue('op')//'). '// &
                        construction_step_hint(item%stringValue('op'))
                    if(len(field_error)>0)error=error//new_line('a')//field_error
                    if(item%contains('frame'))error=error//' Use a frame name from inspect or a World origin, X direction and nonparallel Z normal.'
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
        if(present(boundaries).and.any([(any(steps(i)%op==boundary_action),i=1,n)]))then
            call build_model_plan(steps,candidates,labels,error,s%document%patches,all_boundaries,issue)
            if(len(error)==0)then
                allocate(boundaries(size(outputs)))
                do i=1,size(outputs)
                    associate(b=>all_boundaries(outputs(i)),o=>boundaries(i))
                        o%mode=b%mode
                        o%side_sources=b%side_sources
                        o%side_axes=b%side_axes
                        call move_alloc(b%corner_ids,o%corner_ids)
                        call move_alloc(b%trim_points,o%trim_points)
                    end associate
                end do
            end if
        else
            if(present(boundaries))allocate(boundaries(0))
            call build_model_plan(steps,candidates,labels,error,s%document%patches,diagnostic=issue)
        end if
        if(.not.issue%ok)call describe_diagnostic(result,issue)
        if(len(error)>0)return
        allocate(patches(size(outputs)))
        names=labels(outputs)
        if(present(specs))allocate(specs(size(outputs)))
        do i=1,size(outputs)
            if(present(specs))then
                associate(step=>steps(outputs(i)))
                    n=0
                    if(allocated(step%sections))n=size(step%sections)
                    specs(i)=section_preview(step%op,n,step%parameters)
                end associate
            end if
            call move_alloc(candidates(outputs(i))%geometry,patches(i)%geometry)
        end do
    end subroutine

    subroutine discard_draft(s)
        type(studio_t),intent(inout) :: s
        if(allocated(s%construction))deallocate(s%construction)
        if(.not.s%surface%isNull())call s%surface%update()
    end subroutine

    subroutine preview_model(s,args,result,error)
        type(studio_t),intent(inout),target :: s
        type(QJsonObject),intent(in) :: args
        type(QJsonObject),intent(inout) :: result
        character(:),allocatable,intent(out) :: error
        type(construction_draft),allocatable :: draft
        integer :: offset,limit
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
        call prepare_model_draft(s,args,draft,error,result)
        if(len(error)>0)return
        call display_construction_draft(s,draft)
        call describe_draft(s%construction,offset,limit,result)
    end subroutine

    subroutine prepare_model_draft(s,args,draft,error,result)
        type(QJsonObject),intent(inout) :: result
        type(studio_t),intent(in) :: s
        type(QJsonObject),intent(in) :: args
        character(:),allocatable,intent(out) :: error
        type(section_preview_spec),allocatable :: specs(:)
        type(boundary_result),allocatable :: boundaries(:)
        type(construction_draft),allocatable,intent(out) :: draft
        type(studio_native_patch),allocatable :: patches(:)
        character(96),allocatable :: names(:)
        type(multipatch_join),allocatable :: expected(:)
        logical,allocatable :: oriented(:)
        integer :: rank,i
        error='Supply a nonempty assembly name when specifying expected joins.'
        allocate(draft)
        draft%assembly=trim(args%stringValue('assembly'))
        if(args%contains('assembly').and.len(draft%assembly)==0)return
        if(args%contains('expected').and.len(draft%assembly)==0)return
        call parse_construction(s,args,patches,names,error,result,specs,boundaries)
        if(len(error)>0)return
        call move_alloc(patches,draft%patches)
        call move_alloc(names,draft%names)
        rank=native_patch_kind(draft%patches(1)%geometry)
        error='Expected joins must identify distinct output boundaries.'
        if(.not.read_expected(args,rank,expected,oriented,error))return
        call prepare_draft(draft,expected,oriented,error,specs)
        if(len(error)>0)return
        do i=1,size(boundaries)
            associate(b=>boundaries(i))
                if(b%mode>0)call annotate_boundary_draft(draft,b%mode,b%side_sources,b%side_axes,b%trim_points,i,b%corner_ids)
            end associate
        end do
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
        if(first.and..not.s%document%scene%framed.and..not.s%surface%isNull())then
            call fit_viewport_bounds(s,s%construction%lower,s%construction%upper,.true.)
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
        if(allocated(draft%pattern))call describe_pattern(draft,result)
        call describe_boundary_outputs(draft%outlines,result)
        items=QJsonArray()
        members=[(i,i=1,size(draft%patches))]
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

    subroutine describe_pattern(draft,result)
        type(construction_draft),intent(in) :: draft
        type(QJsonObject),intent(inout) :: result
        type(QJsonArray) :: values
        associate(batch=>draft%pattern)
            call result%insert('copies',batch%request%copies)
            call result%insert('instance_count',batch%request%copies+1)
            call result%insert('source_count',batch%source_count)
            call result%insert('created_object_count',size(batch%added))
            select case(batch%request%spacing)
            case default
                call result%insert('spacing','step')
            case(pattern_extent)
                call result%insert('spacing','extent')
            case(pattern_full)
                call result%insert('spacing','full')
            end select
            call result%insert('resolved_frame','world')
            values=QJsonArray()
            call values%appendDoubles(real(batch%request%direction,dp))
            call result%insert('direction',values)
            call values%delete()
            values=QJsonArray()
            if(batch%request%mode==linear_pattern)then
                call values%appendDoubles(real(batch%step,dp))
                call result%insert('step',values)
            else
                call values%appendDoubles(real(batch%request%origin,dp))
                call result%insert('origin',values)
            end if
            call values%delete()
            if(batch%request%mode==circular_pattern)call result%insert('angle',real(batch%step_angle,dp))
        end associate
    end subroutine

    subroutine describe_boundary_outputs(outputs,result)
        class(boundary_result),intent(in) :: outputs(:)
        type(QJsonObject),intent(inout) :: result
        type(QJsonObject) :: row
        type(QJsonArray) :: sides,trims,vector
        integer :: i,j,rank
        real(dp) :: xyz(3)
        if(all(outputs%mode==0))return
        sides=QJsonArray()
        trims=QJsonArray()
        do i=1,size(outputs)
            associate(o=>outputs(i))
                if(o%mode==0)cycle
                rank=0
                if(o%mode<=2)rank=boundary_input_rank(o%mode)+1
                do j=1,2*rank
                    if(o%side_sources(j)==0)cycle
                    row=QJsonObject()
                    call row%insert('output',i)
                    call row%insert('side',multipatch_side_label(rank,j))
                    call row%insert('input',o%side_sources(j))
                    vector=QJsonArray()
                    call vector%appendInts(o%side_axes(:rank-1,j))
                    call row%insert('axes',vector)
                    call vector%delete()
                    call sides%append(row)
                    call row%delete()
                end do
                if(.not.allocated(o%trim_points))cycle
                xyz=0.0_dp
                do j=1,size(o%trim_points,3)
                    row=QJsonObject()
                    call row%insert('output',i)
                    vector=QJsonArray()
                    if(allocated(o%corner_ids))call row%insert('corner',o%corner_ids(j))
                    xyz(:size(o%trim_points,1))=o%trim_points(:,1,j)
                    call vector%appendDoubles(xyz)
                    call row%insert('incoming',vector)
                    call vector%delete()
                    vector=QJsonArray()
                    xyz(:size(o%trim_points,1))=o%trim_points(:,2,j)
                    call vector%appendDoubles(xyz)
                    call row%insert('outgoing',vector)
                    call vector%delete()
                    call trims%append(row)
                    call row%delete()
                end do
            end associate
        end do
        if(sides%size()>0)call result%insert('boundary_sides',sides)
        if(trims%size()>0)call result%insert('corner_trims',trims)
        call sides%delete()
        call trims%delete()
    end subroutine

    subroutine apply_construction(s,args,result,error)
        type(studio_t),intent(inout),target :: s
        type(QJsonObject),intent(in) :: args
        type(QJsonObject),intent(inout) :: result
        character(:),allocatable,intent(out) :: error
        type(construction_draft),allocatable :: draft
        type(debug) :: issue
        error='The construction preview changed. Check the current design before continuing.'
        if(.not.only_fields(args,'|preview_revision|').or..not.allocated(s%construction))return
        if(args%stringValue('preview_revision')/=s%construction%ticket.or.s%construction%stamp/=document_undo_stamp(s%document))then
            if(allocated(s%construction%pattern))then
                call stale_pattern(error,issue)
                call describe_diagnostic(result,issue)
            end if
            return
        end if
        call move_alloc(s%construction,draft)
        call publish_construction(s,draft,result,error)
        if(len(error)>0)then
            call move_alloc(draft,s%construction)
        else
            if(allocated(draft%outlines))call describe_boundary_outputs(draft%outlines,result)
            call discard_draft(s)
        end if
    end subroutine

    subroutine finish_gui_construction(s,d,error)
        type(studio_t),intent(inout),target :: s
        type(construction_draft),intent(inout) :: d
        character(:),allocatable,intent(out) :: error
        type(QJsonObject) :: result
        result=QJsonObject()
        call publish_construction(s,d,result,error)
        call result%delete()
    end subroutine

    subroutine publish_construction(s,d,result,error)
        type(studio_t),intent(inout),target :: s
        type(construction_draft),intent(inout) :: d
        type(QJsonObject),intent(inout) :: result
        character(:),allocatable,intent(out) :: error
        type(QJsonArray) :: list
        type(QJsonObject) :: item
        type(selection_target_t),allocatable :: added(:)
        type(debug) :: diagnostic
        integer :: group,kind,id,i,before(3),after
        error=d%summary
        if(.not.d%ready)return
        group=0
        before=[(single_patch_count(i,catalog=s%document%patches),i=1,3)]
        if(allocated(d%pattern))then
            call publish_pattern_draft(s%document,d,added,error,diagnostic)
            if(.not.diagnostic%ok)call describe_diagnostic(result,diagnostic)
            if(len(error)>0)return
        else if(d%extension_group>0)then
            group=d%extension_group
            call publish_assembly_extension(s%document%multipatches,group,d%patches,d%names,d%extension_join,id,diagnostic, &
                s%document%patches,s%document%meshes)
            call describe_diagnostic(result,diagnostic,error)
            if(len(error)>0)return
            kind=3
            item=assembly_identity(s,group)
            call result%insert('assembly',item)
            call item%delete()
        else if(len(d%assembly)>0)then
            call publish_constructed_assembly(s%document%multipatches,d%assembly,d%patches,d%names,d%joins,group,error, &
                catalog=s%document%patches,diagnostic=diagnostic)
            if(.not.diagnostic%ok)call describe_diagnostic(result,diagnostic)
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
        if(allocated(added))then
            call show_workspace_copies(s,added)
            call describe_copies(added,result)
            return
        end if
        call on_assistant_model_created(s,group,kind,id,0)
        list=QJsonArray()
        do kind=1,3
            after=single_patch_count(kind,catalog=s%document%patches)
            do i=before(kind)+1,after
                if(list%size()>=default_scene_page)exit
                item=patch_identity(s,kind,i)
                call list%append(item)
                call item%delete()
            end do
            before(kind)=after-before(kind)
        end do
        call result%insert('created_patch_count',sum(before))
        call result%insert('created_truncated',sum(before)>list%size())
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
        type(studio_native_patch),allocatable :: candidate
        type(construction_draft),allocatable :: draft
        type(model_step) :: step
        type(boundary_result) :: boundary(1)
        type(debug) :: issue
        integer,allocatable :: ids(:)
        type(selection_target_t),allocatable :: targets(:)
        integer :: i,n,rank,kind,id
        character(:),allocatable :: name
        n=boundary_input_count(mode)
        rank=boundary_input_rank(mode)
        name=trim(adjustl(args%stringValue('name')))
        error='arguments.name: enter a name for the result.'
        if(len(name)==0.or.index(name,achar(0))/=0)return
        error='arguments.preview: use true or false.'
        if(.not.optional_boolean(args,'preview'))return
        error='Supply targets, or kind and profiles, with the input count required for this operation.'
        if(args%contains('targets'))then
            if(args%contains('profiles').or.args%contains('kind'))return
            if(.not.construction_targets(s,args,'targets',targets,error))return
            if(size(targets)/=n)return
        else
            if(patch_kind(args%stringValue('kind'))/=rank)return
            if(.not.integer_array_arg(args,'profiles',ids,n,n,single_patch_count(rank,catalog=s%document%patches)))return
            if(any([(.not.project_patch_exists(s%document%show_templates,rank,ids(i),patches=s%document%patches),i=1,n)]))return
            targets=[(selection_target_t(selection_patch,ids(i),rank),i=1,n)]
        end if
        if(.not.boundary_options(args,mode,step,.true.,error))return
        if(args%boolValue('preview',.false.))allocate(candidate)
        boundary(1)%mode=mode
        call publish_boundary_feature(s%document%patches,mode,targets,step%corner,step%corner_size,name,kind,id,error, &
            corners=step%corners,second_distance=step%second_distance,auto_arrange=step%auto_arrange,anchor=step%anchor, &
            side_sources=boundary(1)%side_sources,side_axes=boundary(1)%side_axes,trim_points=boundary(1)%trim_points, &
            candidate=candidate,diagnostic=issue)
        if(allocated(step%corners))call move_alloc(step%corners,boundary(1)%corner_ids)
        if(.not.allocated(candidate).or.len(error)>0)call describe_boundary_outputs(boundary,result)
        if(.not.issue%ok)call describe_diagnostic(result,issue)
        if(len(error)>0)return
        if(allocated(candidate))then
            call prepare_single_draft(draft,candidate,name,0,multipatch_join(),error)
            if(len(error)>0)return
            associate(b=>boundary(1))
                call annotate_boundary_draft(draft,mode,b%side_sources,b%side_axes,b%trim_points,corner_ids=b%corner_ids)
            end associate
            call display_construction_draft(s,draft)
            call describe_draft(s%construction,0,default_scene_page,result)
            return
        end if
        call on_assistant_model_created(s,0,kind,id,0)
        item=patch_identity(s,kind,id)
        call result%insert('created',item)
        call item%delete()
    end subroutine

    logical function boundary_options(args,mode,step,direct,error) result(valid)
        type(QJsonObject),intent(in) :: args
        integer,intent(in) :: mode
        type(model_step),intent(inout) :: step
        logical,intent(in) :: direct
        character(:),allocatable,intent(out) :: error
        character(:),allocatable :: fields
        valid=.false.
        fields='|op|name|'
        if(direct)then
            fields=fields//'kind|profiles|targets|preview|'
        else if(mode<=2)then
            fields=fields//'sections|'
        else
            fields=fields//'source|'
        end if
        error='Use only the fields supported by this boundary operation.'
        if(mode<=2)then
            if(.not.only_fields(args,fields//'auto_arrange|anchor|'))return
            error='arguments.auto_arrange: use true or false.'
            if(.not.optional_boolean(args,'auto_arrange'))return
            step%auto_arrange=args%boolValue('auto_arrange',.true.)
            error='arguments.anchor: use a one-based input position in automatic arrangement mode.'
            if(.not.step%auto_arrange.and.args%contains('anchor'))return
            step%anchor=bounded_integer(args,'anchor',1,boundary_input_count(mode),fallback=1)
            if(step%anchor<1)return
        else
            fields=fields//'corner|corners|size|'
            if(mode==4)fields=fields//'second_distance|'
            if(.not.only_fields(args,fields))return
            error='Supply one interior control index in corner, or a list of distinct interior indices in corners.'
            if(args%contains('corner').eqv.args%contains('corners'))return
            if(args%contains('corners'))then
                if(.not.integer_array_arg(args,'corners',step%corners,1,huge(1),huge(1),minimum=2))return
            else
                step%corner=bounded_integer(args,'corner',2,huge(1))
                if(step%corner<2)return
                step%corners=[step%corner]
            end if
            error='arguments.size: supply a positive radius or incoming setback in model units.'
            if(.not.number_arg(args,'size',step%corner_size))return
            if(args%contains('second_distance'))then
                error='arguments.second_distance: supply a positive outgoing setback in model units.'
                allocate(step%second_distance)
                if(.not.number_arg(args,'second_distance',step%second_distance))return
            end if
        end if
        error=''
        valid=.true.
    end function

    subroutine construct_existing(s,args,result,error)
        use forcad, only: coordinate_frame
        type(coordinate_frame) :: placement
        type(coordinate_frame),allocatable :: profile_frame
        type(studio_t),intent(inout),target :: s
        type(QJsonObject),intent(in) :: args
        type(QJsonObject),intent(inout) :: result
        character(:),allocatable,intent(out) :: error
        type(studio_native_patch),allocatable :: candidate
        type(construction_draft),allocatable :: draft
        type(multipatch_join) :: new_join
        type(debug) :: diagnostic
        type(QJsonObject) :: item
        integer,allocatable :: profile_ids(:)
        type(selection_target_t),allocatable :: profiles(:),axes(:)
        type(selection_target_t) :: path
        integer :: operation,kind,i,created_kind,created_id,spine,degree,available,group
        real(dp) :: vector(3),center(3),angle,length
        real(dp),allocatable :: attachment(:),reference(:),tolerance,parameters(:)
        integer,allocatable :: loft_degree,orientations(:,:)
        logical :: matched,linked
        character(:),allocatable :: name,field

        operation=findloc(boundary_action,args%stringValue('op'),dim=1)
        if(operation>0)then
            call build_existing_boundary(s,args,operation,result,error)
            return
        end if
        operation=findloc(construction_actions,args%stringValue('op'),dim=1)
        error='Choose extrude, revolve, sweep or loft.'
        if(operation==0)return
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
        if(args%contains('frame'))then
            if(.not.frame_argument(args,'frame',s%document%frames,placement))then
                error='Supply a named frame from inspect or a valid temporary frame definition.'
                return
            end if
        end if
        if(args%contains('profile_frame'))then
            allocate(profile_frame)
            error='Choose a named or inline frame for the planar XY profile.'
            if(.not.frame_argument(args,'profile_frame',s%document%frames,profile_frame))return
        end if
        select case(operation)
        case(1,2)
            field='distance'
            if(operation==2)field='angle_degrees'
            linked=args%valueType(field)==QJsonValue_Object
            if(linked.or.args%contains('design_revision'))then
                error='Link one whole profile with a typed '//field//' and design_revision. Omit preview, assembly and profile_frame.'
                if(.not.linked.or.size(profiles)/=1.or.args%boolValue('preview'))return
                if(profiles(1)%feature/=0.or.profiles(1)%rank>2.or.args%contains('assembly').or.allocated(profile_frame))return
                length=1
            end if
            if(operation==1)then
                if(.not.only_fields(args,'|preview|op|kind|profiles|targets|name|vector|axis_targets|distance|assembly|frame|profile_frame|design_revision|'))return
            else
                if(.not.only_fields(args,'|preview|op|kind|profiles|targets|name|vector|axis_point|axis_targets|angle_degrees|frame|profile_frame|design_revision|'))return
                if(.not.linked)then
                    if(.not.number_arg(args,'angle_degrees',angle))return
                end if
            end if
            if(args%contains('axis_targets'))then
                error='Choose one straight edge or two vertices for the axis.'
                if(args%contains('vector').or.args%contains('axis_point'))return
                if(.not.construction_targets(s,args,'axis_targets',axes,error))return
                call construction_axis(axes,center,vector,error,s%document%patches)
                if(len(error)>0)return
                if(operation==1)then
                    error='Enter a finite signed extrusion distance.'
                    if(.not.linked)then
                        if(.not.number_arg(args,'distance',length))return
                    end if
                    vector=vector*length
                end if
            else if(operation==1.and.args%contains('distance'))then
                if(size(profiles)/=1.or.args%contains('vector'))return
                if(.not.linked)then
                    if(.not.number_arg(args,'distance',length))return
                end if
                call construction_normal(profiles(1),vector,error,s%document%patches)
                if(len(error)>0)return
                if(allocated(profile_frame))vector=profile_frame%vector_to_world(vector)
                vector=vector*length
            else
                if(.not.vector_arg(args,'vector',vector))return
                vector=placement%vector_to_world(vector)
                if(operation==2)then
                    if(.not.vector_arg(args,'axis_point',center))return
                    center=placement%point_to_world(center)
                end if
            end if
            if(linked)then
                call linked_profile(s,args,operation,profiles(1)%rank,profiles(1)%id,vector,center,field,result,error)
                return
            end if
        case(3)
            if(.not.only_fields(args,'|preview|op|kind|profiles|targets|name|spine|path|attachment|follow_tolerance|reference|frame|profile_frame|'))return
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
                attachment=placement%point_to_world(attachment)
            end if
            if(args%contains('follow_tolerance'))then
                allocate(tolerance)
                if(.not.number_arg(args,'follow_tolerance',tolerance))return
            end if
            if(args%contains('reference'))then
                if(.not.allocated(tolerance))return
                if(.not.real_array_arg(args,'reference',reference,3))return
                reference=placement%vector_to_world(reference)
            end if
        case(4)
            if(.not.only_fields(args,'|preview|op|kind|profiles|targets|name|degree|match_sections|orientations|parameters|profile_frame|'))return
            if(args%contains('parameters'))then
                error='Supply a numeric loft parameter for each section, in increasing order.'
                if(.not.real_array_arg(args,'parameters',parameters,size(profiles)))return
            end if
            degree=bounded_integer(args,'degree',0,huge(1),fallback=0)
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
            if(allocated(profile_frame))then
                error='An assembly extension uses the existing face in place. Omit profile_frame.'
                return
            end if
            group=bounded_integer(args,'assembly',1,huge(1))
            if(group<1.or.size(profiles)/=1)return
            if(profiles(1)%rank/=3.or.profiles(1)%feature/=pick_face)return
            call extend_assembly_face(s%document%multipatches,group,profiles(1)%id,profiles(1)%item,vector,name,created_id, &
                diagnostic,s%document%patches,s%document%meshes,candidate,new_join)
            call describe_diagnostic(result,diagnostic,error)
            if(len(error)>0)return
            created_kind=3
        else
            call publish_selected_construction(operation,profiles,name,created_kind,error,vector,center,angle,path,loft_degree, &
                s%document%patches,attachment,tolerance,matched,reference,orientations,candidate,parameters,profile_frame,diagnostic)
            if(.not.diagnostic%ok)call describe_diagnostic(result,diagnostic)
            if(len(error)>0)return
            created_id=active_patch_id(created_kind,catalog=s%document%patches)
        end if
        if(allocated(candidate))then
            call prepare_single_draft(draft,candidate,name,group,new_join,error, &
                section_preview(construction_actions(operation),size(profiles),parameters))
            if(len(error)>0)return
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
        use forcad, only: coordinate_frame
        type(coordinate_frame) :: frame
        type(studio_t),intent(inout),target :: s
        type(QJsonObject),intent(in) :: args
        type(QJsonObject),intent(inout) :: result
        character(:),allocatable,intent(out) :: error
        character(:),allocatable :: name
        type(radial_volume_station),allocatable :: levels(:)
        type(debug) :: issue
        type(studio_native_patch),allocatable :: patches(:)
        character(96),allocatable :: names(:)
        type(multipatch_join),allocatable :: joins(:)
        type(studio_mesh_t) :: mesh
        type(QJsonArray) :: list
        type(QJsonObject) :: item
        integer,allocatable :: cells(:)
        integer :: i,group,mesh_id
        logical :: valid

        if(args%contains('frame'))then
            error='Use a known frame name or a valid frame definition.'
            if(.not.frame_argument(args,'frame',s%document%frames,frame))return
        end if
        error='Supply a name, at least two axial levels, and optional mesh_cells.'
        if(.not.only_fields(args,'|name|levels|mesh_cells|frame|'))return
        name=trim(args%stringValue('name'))
        if(len(name)==0.or.len(name)>96.or.index(name,achar(0))/=0)return
        if(args%valueType('levels')/=QJsonValue_Array)return
        if(args%contains('mesh_cells'))then
            error='Enter three positive integer mesh cell counts.'
            if(.not.integer_array_arg(args,'mesh_cells',cells,3,3,huge(1)-1))return
        end if
        list=args%arrayValue('levels')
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
        call stage_radial_volume(levels,patches,names,joins,error,frame,issue)
        if(.not.issue%ok)call describe_diagnostic(result,issue)
        if(len(error)>0)return

        mesh_id=0
        if(allocated(cells))then
            call publish_constructed_assembly(s%document%multipatches,name,patches,names,joins,group,error,cells+1,mesh, &
                catalog=s%document%patches,diagnostic=issue)
            if(.not.issue%ok)call describe_diagnostic(result,issue)
            if(len(error)>0)return
            call append_studio_mesh(s,mesh)
            mesh_id=studio_mesh_count(s)
            item=mesh_identity(s,mesh_id)
            call result%insert('mesh',item)
            call item%delete()
        else
            call publish_constructed_assembly(s%document%multipatches,name,patches,names,joins,group,error, &
                catalog=s%document%patches,diagnostic=issue)
            if(.not.issue%ok)call describe_diagnostic(result,issue)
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

    logical function parse_model_step(s,args,step,field_error) result(valid)
        character(:),allocatable,intent(out) :: field_error
        type(studio_t),intent(in) :: s
        type(QJsonObject) :: target
        type(QJsonObject),intent(in) :: args
        type(model_step),intent(out) :: step
        character(:),allocatable :: name,op
        real(dp) :: vector(3),angle

        valid=.false.
        field_error=''
        op=args%stringValue('op')
        name=trim(args%stringValue('name'))
        if(len(name)==0.or.len(name)>len(step%name).or.index(name,achar(0))/=0)return
        step%name=name
        if(args%contains('frame'))then
            allocate(step%frame)
            if(.not.frame_argument(args,'frame',s%document%frames,step%frame))return
            step%frame_name=args%stringValue('frame')
            if(len(step%frame_name)==0)step%frame_name='Temporary'
        end if
        if(args%contains('profile_frame'))then
            allocate(step%profile_frame)
            if(.not.frame_argument(args,'profile_frame',s%document%frames,step%profile_frame))return
        end if
        if(any(op==primitive_actions))then
            if(.not.only_fields(args,'|op|name|origin|values|normal|frame|'))return
            if(args%contains('normal'))then
                if(op=='point'.or.op=='line')return
                if(.not.real_array_arg(args,'normal',step%normal,3))return
            end if
            if(.not.vector_arg(args,'origin',vector))return
            step%origin=vector
            if(op/='point'.or.args%contains('values'))then
                if(.not.vector_arg(args,'values',vector))return
                step%values=vector
            end if
        else
            select case(op)
            case('fill_surface','fill_volume','fillet','chamfer')
                if(.not.boundary_options(args,findloc(boundary_action,op,dim=1),step,.false.,field_error))return
                if(op=='fillet'.or.op=='chamfer')then
                    step%source=bounded_integer(args,'source',1,huge(1))
                    if(step%source<1)return
                    step%sections=[step%source]
                else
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
                if(.not.only_fields(args,'|op|name|source|values|frame|profile_frame|'))return
                step%source=bounded_integer(args,'source',1,model_plan_max_steps)
                if(step%source<1.or..not.vector_arg(args,'values',vector))return
                step%values=vector
            case('revolve')
                if(.not.only_fields(args,'|op|name|source|origin|values|angle|frame|profile_frame|'))return
                step%source=bounded_integer(args,'source',1,model_plan_max_steps)
                if(step%source<1.or..not.vector_arg(args,'origin',vector))return
                step%origin=vector
                if(.not.vector_arg(args,'values',vector))return
                step%values=vector
                if(.not.number_arg(args,'angle',angle))return
                step%angle=angle
            case('sweep')
                if(.not.only_fields(args,'|op|name|source|spine|attachment|follow_tolerance|reference|frame|profile_frame|'))return
                if(args%contains('attachment'))then
                    if(.not.real_array_arg(args,'attachment',step%attachment,3))return
                end if
                if(args%contains('follow_tolerance'))then
                    allocate(step%follow_tolerance)
                    if(.not.number_arg(args,'follow_tolerance',step%follow_tolerance))return
                end if
                if(args%contains('reference'))then
                    if(.not.allocated(step%follow_tolerance))return
                    if(.not.real_array_arg(args,'reference',step%reference,3))return
                end if
                step%source=bounded_integer(args,'source',1,model_plan_max_steps)
                step%spine=bounded_integer(args,'spine',1,model_plan_max_steps)
                if(min(step%source,step%spine)<1)return
            case('loft')
                if(.not.only_fields(args,'|op|name|sections|degree|match_sections|orientations|parameters|profile_frame|'))return
                step%match_sections=args%boolValue('match_sections',args%contains('orientations'))
                if(args%contains('orientations'))then
                    if(.not.step%match_sections.or..not.read_loft_axes(args,step%orientations))return
                end if
                step%degree=bounded_integer(args,'degree',0,huge(1),fallback=0)
                if(step%degree<0)return
                if(.not.integer_array_arg(args,'sections',step%sections,2,model_plan_max_steps,model_plan_max_steps))return
                if(args%contains('parameters'))then
                    if(.not.real_array_arg(args,'parameters',step%parameters,size(step%sections)))return
                end if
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
        integer :: i,j,n
        valid=.false.
        if(.not.only_fields(args,'|op|name|degrees|knots|points|weights|wrap|frame|'))return
        if(args%valueType('knots')/=QJsonValue_Array.or.args%valueType('points')/=QJsonValue_Array)return
        if(args%contains('degrees'))then
            if(.not.integer_array_arg(args,'degrees',degrees,1,3,huge(1)-1,minimum=0))return
        end if
        knots=args%arrayValue('knots')
        step%rank=knots%size()
        valid=step%rank>=1.and.step%rank<=3
        if(allocated(degrees))valid=valid.and.size(degrees)==step%rank
        if(.not.valid)then
            call knots%delete()
            return
        end if
        allocate(step%spline)
        associate(data=>step%spline)
            data%infer_degrees=.not.allocated(degrees)
            if(allocated(degrees))data%degree(:step%rank)=degrees
            do i=1,step%rank
                valid=knots%typeAt(i-1)==QJsonValue_Array
                if(.not.valid)exit
                row=knots%arrayAt(i-1)
                valid=row%size()>=2.and.all([(row%typeAt(j)==QJsonValue_Double,j=0,row%size()-1)])
                if(valid)data%axes(i)%knots=row%toDoubles()
                call row%delete()
                if(.not.valid)exit
            end do
            call knots%delete()
            if(.not.valid)return
            points=args%arrayValue('points')
            n=points%size()
            valid=n>0
            if(valid)allocate(data%points(n,3),source=0.0_dp)
            do i=1,n
                if(.not.valid)exit
                valid=points%typeAt(i-1)==QJsonValue_Array
                if(.not.valid)exit
                row=points%arrayAt(i-1)
                valid=row%size()>=1.and.row%size()<=3
                if(valid)valid=all([(row%typeAt(j)==QJsonValue_Double,j=0,row%size()-1)])
                if(valid)then
                    xyz=row%toDoubles()
                    data%points(i,:size(xyz))=xyz
                end if
                call row%delete()
            end do
            call points%delete()
            if(.not.valid)return
            if(args%contains('weights'))then
                valid=real_array_arg(args,'weights',data%weights)
                if(.not.valid)return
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
        type(radial_volume_station),intent(out) :: level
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
            if(.not.integer_array_arg(args,'sectors',level%sectors,1,radial_sector_count,radial_sector_count))return
        end if
        valid=.true.
    end function parse_curved_level

end module studio_mcp_construction
