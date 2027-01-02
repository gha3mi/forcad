module forcad_studio_mcp_inspection
    use forcad_studio_units, only: display_degrees, display_length, unitless
    use fordebug, only: debug,debug_error
    use, intrinsic :: iso_fortran_env, only: int64
    use qt, only: QJsonObject, QJsonArray, QJsonValue_Array, QJsonValue_Object
    use forcad_studio_diagnostics, only: current_studio_diagnostic
    use forcad_studio_edit_history, only: document_undo_stamp, document_can_redo
    use forcad_studio_mcp_arguments, only: only_fields, bounded_integer, vector_arg,mcp_coordinates,read_coordinates,describe_coordinates,describe_point,describe_frame,insert_numbers,unit_name
    use forcad_studio_patch_groups, only: count_multipatches,refresh_multipatch
    use forcad_studio_multipatch_tools, only: multipatch_controls_t, read_document_multipatch_controls
    use forcad_studio_geometry_ops, only: read_geometry_target
    use forcad_studio_measurements, only: closest_in_frame, probe_in_frame, vertex_pair, measure_vertices, measure_document_selection, measurement_t, measurement_label, measurement_unit, measurement_warning, measurement_issue
    use forcad_render, only: projection_uv, projection_uvw, default_mapping
    use forcad_studio_materials, only: material_slots, material_channels,linked_channels
    use forcad_studio_scene, only: scene_has_entry, project_patch_exists, project_geometry_targets, studio_scene_is_visible, get_studio_material
    use forcad_studio_selection, only: selection_target_t, selection_patch, selection_assembly, selection_control, selection_mesh
    use forcad_studio_patch, only: patch_inspection, patch_projection
    use forcad_studio_state, only: studio_t, dp
    use forcad_studio_viewport_scene, only: pick_face, pick_edge, pick_vertex
    use forcad_studio_workspace_select, only: selected_targets, selection_measurement_targets

    implicit none(type, external)
    private

    public :: inspect_scene, inspect_patch, inspect_assembly, measure_geometry, describe_selection, describe_probe, query_closest_point
    public :: append_selection_target,describe_copies,insert_numbers,unit_name,describe_diagnostic
    public :: design_revision,material_identity,patch_identity, assembly_identity, mesh_identity, active_rank, patch_kind, revision_text

    integer, parameter, public :: default_scene_page=64, max_scene_page=128
    integer, parameter :: inline_member_count=16
    character(8), parameter :: rank_names(3)=[character(8)::'curve','surface','volume']

contains

    subroutine describe_diagnostic(result,diagnostic,error)
        type(QJsonObject),intent(inout) :: result
        type(debug),intent(in) :: diagnostic
        character(:),allocatable,optional,intent(out) :: error
        type(QJsonObject) :: item

        if(present(error))error=''
        if(diagnostic%ok)return
        item=QJsonObject()
        call item%insert('code',diagnostic%get_code())
        call item%insert('category',trim(diagnostic%get_category()))
        call item%insert('location',trim(diagnostic%get_location()))
        call item%insert('message',trim(diagnostic%get_message()))
        call item%insert('suggestion',trim(diagnostic%get_suggestion()))
        if(diagnostic%has_error())then
            call item%insert('severity','error')
            if(present(error))error=trim(diagnostic%get_message())
        else if(diagnostic%has_warning())then
            call item%insert('severity','warning')
        else
            call item%insert('severity','info')
        end if
        call result%insert('diagnostic',item)
        call item%delete()
    end subroutine

    function design_revision(s) result(text)
        type(studio_t),intent(in) :: s
        character(:),allocatable :: text
        integer(int64) :: state
        state=0
        if(allocated(s%document%patches%design))state=s%document%patches%design%state
        text=revision_text(s%document%document_revision)//'/'//revision_text(document_undo_stamp(s%document))//'/'// &
            revision_text(state)//'/'//unit_name(s%document%model_unit)
    end function

    subroutine inspect_scene(s,result,offset,limit,scope,mesh_id)
        type(studio_t),intent(in) :: s
        type(QJsonObject),intent(inout) :: result
        integer,intent(in) :: offset,limit
        character(*),intent(in) :: scope
        integer,optional,intent(in) :: mesh_id
        type(QJsonObject) :: item
        type(QJsonArray) :: objects,assemblies,meshes,frames,materials
        integer,allocatable :: targets(:,:)
        integer :: i,kind,id,total,count,last,page
        logical :: compact,overview

        total=0
        compact=scope=='summary'
        overview=scope=='all'.or.compact
        page=merge(0,limit,compact)
        call result%insert('project_open',.not.s%home_active)
        call result%insert('unit',unit_name(s%document%model_unit))
        call result%insert('working_frame',s%document%frames%name_at(s%document%frames%active))
        if(overview.or.scope=='frames')then
            frames=QJsonArray()
            count=s%document%frames%count()
            total=count
            call result%insert('frame_count',count)
            do i=min(count,offset)+1,page_end(offset,page,count)
                associate(entry=>s%document%frames%entries(i))
                    item=QJsonObject()
                    call describe_frame(item,entry%name,entry%placement)
                    call frames%append(item)
                    call item%delete()
                end associate
            end do
            if(.not.compact)call result%insert('frames',frames)
            call frames%delete()
        end if
        call result%insert('document_revision',revision_text(s%document%document_revision))
        call result%insert('design_revision',design_revision(s))
        if(overview.or.scope=='materials')then
            materials=QJsonArray()
            count=0
            if(.not.s%home_active)then
                do id=1,material_slots(s%document%scene%library)
                    if(len_trim(s%document%scene%library%items(id)%name)==0)cycle
                    count=count+1
                    if(count<=offset.or.count-offset>page)cycle
                    item=material_identity(s,id)
                    call materials%append(item)
                    call item%delete()
                end do
            end if
            if(.not.compact)call result%insert('materials',materials)
            call materials%delete()
            call result%insert('material_count',count)
            total=max(total,count)
        end if
        if(overview.or.scope=='objects')then
            objects=QJsonArray()
            count=0
            if(.not.s%home_active)then
                targets=project_geometry_targets(s%document%show_templates,s%document%patches,offset,page,count)
                do i=1,size(targets,2)
                    item=patch_identity(s,targets(1,i),targets(2,i))
                    call objects%append(item)
                    call item%delete()
                end do
            end if
            if(.not.compact)call result%insert('objects',objects)
            call objects%delete()
            call result%insert('object_count',count)
            total=max(total,count)
        end if
        if(overview.or.scope=='assemblies')then
            assemblies=QJsonArray()
            count=0
            if(.not.s%home_active)count=count_multipatches(s%document%multipatches)
            do id=min(offset,count)+1,page_end(offset,page,count)
                item=assembly_identity(s,id)
                call assemblies%append(item)
                call item%delete()
            end do
            if(.not.compact)call result%insert('assemblies',assemblies)
            call assemblies%delete()
            call result%insert('assembly_count',count)
            total=max(total,count)
        end if
        if(overview.or.scope=='meshes')then
            meshes=QJsonArray()
            count=0
            if(.not.s%home_active)count=s%document%mesh_count()
            do id=min(offset,count)+1,page_end(offset,page,count)
                item=mesh_identity(s,id)
                call meshes%append(item)
                call item%delete()
            end do
            if(.not.compact)call result%insert('meshes',meshes)
            call meshes%delete()
            call result%insert('mesh_count',count)
            total=max(total,count)
        end if
        if(scope=='mesh_parts'.and.present(mesh_id))then
            item=mesh_identity(s,mesh_id,offset,page)
            call result%insert('mesh',item)
            total=item%intValue('patch_cell_count')
            call item%delete()
        end if
        if(overview.or.scope=='selection')then
            call describe_selection(s,result,offset=offset,limit=page)
            total=max(total,result%intValue('selected_count'))
        end if
        if(compact)return
        last=page_end(offset,limit,total)
        call result%insert('offset',offset)
        call result%insert('next_offset',last)
        call result%insert('has_more',last<total)
        if(scope=='all'.and..not.s%home_active)then
            kind=active_rank(s)
            if(kind>0)call describe_probe(s,kind,result)
            call result%insert('undo_available',document_undo_stamp(s%document)>0_int64)
            call result%insert('redo_available',document_can_redo(s%document))
            ! Do not attach local Messages text, filenames or the parameter dependency chain.
            if(current_studio_diagnostic(s))call describe_diagnostic(result,s%diagnostic%cause)
        end if
    end subroutine inspect_scene

    integer function page_end(offset,limit,total) result(last)
        integer,intent(in) :: offset,limit,total
        integer :: first

        first=min(offset,total)
        last=first+min(limit,total-first)
    end function page_end

    subroutine describe_selection(s,result,offset,limit)
        type(studio_t),intent(in) :: s
        type(QJsonObject),intent(inout) :: result
        integer,optional,intent(in) :: offset,limit
        type(QJsonObject) :: selection
        type(QJsonArray) :: selected
        type(selection_target_t),allocatable :: targets(:)
        integer :: i,page,total

        page=default_scene_page
        if(present(limit))page=limit
        call selected_targets(s,targets,offset,page,total)
        selected=QJsonArray()
        do i=1,size(targets)
            call append_selection_target(selected,targets(i),s)
        end do
        call result%insert('selected_count',total)
        if(page>0)call result%insert('selected_items',selected)
        call selected%delete()
        if(page==0)return
        if(.not.present(limit).and.total>page)then
            call result%insert('next_selected_offset',page)
            call result%insert('selection_has_more',.true.)
        end if
        if(s%home_active)then
            call result%insertNull('selection')
            return
        end if
        if(s%selected_mesh>0)then
            selection=mesh_identity(s,s%selected_mesh)
        else if(s%selected_multipatch>0)then
            selection=assembly_identity(s,s%selected_multipatch)
        else if(s%live_scene%valid)then
            selection=patch_identity(s,s%entity_kind,s%live_scene%variant)
        else
            call result%insertNull('selection')
            return
        end if
        call result%insert('selection',selection)
        call selection%delete()
    end subroutine describe_selection

    subroutine describe_copies(added,result)
        type(selection_target_t),intent(in) :: added(:)
        type(QJsonObject),intent(inout) :: result
        type(QJsonArray) :: ids,objects
        integer :: i

        ! Both pattern paths select the complete set. Only serialize the first
        ! page here. The remaining identifiers are available through inspect.
        ids=QJsonArray()
        objects=QJsonArray()
        do i=1,min(size(added),default_scene_page)
            call ids%append(added(i)%id)
            call append_selection_target(objects,added(i))
        end do
        call result%insert('created_ids',ids)
        call result%insert('created_objects',objects)
        call result%insert('created_object_count',size(added))
        call result%insert('assemblies',all(added%category==selection_assembly))
        if(size(added)>default_scene_page)then
            call result%insert('selection_has_more',.true.)
            call result%insert('next_selected_offset',default_scene_page)
        end if
        call ids%delete()
        call objects%delete()
    end subroutine describe_copies

    subroutine append_selection_target(items,target,s)
        type(studio_t), optional, intent(in) :: s
        type(QJsonArray), intent(inout) :: items
        type(selection_target_t), intent(in) :: target
        type(QJsonObject) :: item
        character(:), allocatable :: kind,feature

        feature=''
        select case(target%category)
        case(selection_assembly)
            kind='assembly'
            if(target%item>0)feature='control'
        case(selection_mesh)
            kind='mesh'
            if(target%item>0)feature='cell'
        case(selection_patch,selection_control)
            if(target%rank<1.or.target%rank>size(rank_names))return
            kind=trim(rank_names(target%rank))
            if(target%category==selection_control)then
                feature='control'
            else
                select case(target%feature)
                case(pick_face); feature='face'
                case(pick_edge); feature='edge'
                case(pick_vertex); feature='vertex'
                case default; continue
                end select
            end if
        case default; return
        end select
        item=QJsonObject()
        call item%insert('kind',kind)
        call item%insert('id',target%id)
        if(len(feature)>0)then
            call item%insert('feature',feature)
            call item%insert('index',target%item)
            if(target%part>0)call item%insert('part',target%part)
            if(target%is_cell())then
                if(target%feature>0)call item%insert('face',target%feature)
                if(present(s))then
                    if(target%id<=s%document%mesh_count())call item%insert('mesh_revision', &
                        revision_text(s%document%meshes(target%id)%content_revision))
                end if
            end if
        end if
        call items%append(item)
        call item%delete()
    end subroutine append_selection_target

    subroutine describe_finish(item,rgb,opacity,metallic,roughness)
        type(QJsonObject),intent(inout) :: item
        integer,intent(in) :: rgb(3),opacity,metallic,roughness
        type(QJsonArray) :: color

        if(all(rgb>=0))then
            color=QJsonArray()
            call color%appendInts(rgb)
            call item%insert('rgb',color)
            call color%delete()
        end if
        call item%insert('opacity',opacity)
        if(metallic>=0)call item%insert('metallic',metallic)
        if(roughness>=0)call item%insert('roughness',roughness)
    end subroutine describe_finish

    function material_identity(s,id) result(item)
        use forcad_studio_document, only: texture_placement_warning
        use forcad_render, only: detail_fields, channel_names
        use forcad_studio_materials, only: detail_values
        type(studio_t),intent(in) :: s
        integer,intent(in) :: id
        type(QJsonObject) :: item,bindings,texture
        real(dp) :: values(size(material_channels)-3)
        character(:),allocatable :: warning
        logical :: valid
        integer :: i

        item=QJsonObject()
        call item%insert('id',id)
        associate(definition=>s%document%scene%library%items(id))
            call item%insert('name',trim(definition%name))
            associate(value=>definition%value)
                call describe_finish(item,value%rgb,value%opacity,value%metallic,value%roughness)
            end associate
            values=detail_values(definition%detail)
            do i=1,size(values)
                call item%insert(trim(material_channels(i+3)),values(i))
            end do
            call item%insert('albedo',definition%detail%albedo)
            call item%insert('boundary',trim(merge('closed','thin  ',definition%detail%boundary==1)))
            call item%insert('ray_depth',definition%detail%ray_depth)
            do i=1,size(detail_fields)
                call item%insert(trim(detail_fields(i))//'_channel',trim(channel_names(definition%detail%channel(i))))
            end do
            if(definition%texture>0)then
                texture=QJsonObject()
                call texture%insert('id',definition%texture)
                warning=texture_placement_warning(s%document,id,valid)
                if(len(warning)>0)call texture%insert('seam_warning',warning)
                if(definition%field/='')call texture%insert('field',trim(definition%field))
                if(definition%encoded_field)call texture%insert('baked_field',.true.)
                if(allocated(definition%inputs))then
                    bindings=QJsonObject()
                    do i=1,size(definition%inputs)
                        associate(link=>definition%inputs(i))
                            call bindings%insert(trim(link%name),link%parameter)
                        end associate
                    end do
                    call texture%insert('parameters',bindings)
                    call bindings%delete()
                end if
                associate(image=>s%document%scene%textures%items(definition%texture),m=>definition%mapping)
                    call texture%insert('width',size(image%pixels,1))
                    call texture%insert('height',size(image%pixels,2))
                    if(definition%field/='')call texture%insert('field_resolution',size(image%pixels,2))
                    call texture%insert('projection',trim(default_mapping%projection_name(m%projection)))
                    if(m%projection/=projection_uvw)then
                        call texture%insert('repeat',m%repeat)
                        call insert_numbers(texture,'scale',m%scale)
                        call insert_numbers(texture,'offset',m%offset)
                        call texture%insert('rotation',display_degrees(m%angle))
                        if(m%projection/=projection_uv)then
                            if(definition%anchor(1)>0)then
                                call texture%insert('anchor_kind',trim(rank_names(definition%anchor(1))))
                                call texture%insert('anchor_patch',definition%anchor(2))
                                call texture%insert('anchor_valid',valid)
                            else
                                call texture%insert('patch_local',m%patch_local)
                            end if
                            if(.not.m%patch_local)then
                                call insert_numbers(texture,'origin',m%origin)
                                call insert_numbers(texture,'x_direction',m%x)
                                call insert_numbers(texture,'y_direction',m%y)
                            end if
                        end if
                    end if
                end associate
                call item%insert('texture',texture)
                call texture%delete()
            end if
            if(any(definition%bindings>0))then
                bindings=QJsonObject()
                do i=1,size(linked_channels)
                    if(definition%bindings(i)>0)call bindings%insert(trim(linked_channels(i)),definition%bindings(i))
                end do
                call item%insert('bindings',bindings)
                call bindings%delete()
            end if
        end associate
    end function material_identity

    function patch_identity(s,kind,id) result(item)
        type(studio_t),intent(in) :: s
        integer,intent(in) :: kind,id
        type(QJsonObject) :: item
        type(QJsonArray) :: faces
        integer :: rgb(3),opacity,metallic,roughness

        item=QJsonObject()
        call item%insert('kind',trim(rank_names(kind)))
        call item%insert('id',id)
        call item%insert('name',s%document%patches%patch_name(kind,id))
        call item%insert('visible',studio_scene_is_visible(s%document%scene,kind,id,catalog=s%document%patches))
        call get_studio_material(s%document%scene,kind,id,rgb,opacity,metallic,roughness)
        call describe_finish(item,rgb,opacity,metallic,roughness)
        if(scene_has_entry(s%document%scene,kind,id))then
            associate(entry=>s%document%scene%catalog(kind)%entries(id))
                if(entry%material_id>0)call item%insert('material_id',entry%material_id)
                if(kind==3.and.any(entry%face_ids>0))then
                    faces=QJsonArray()
                    call faces%appendInts(entry%face_ids)
                    call item%insert('face_material_ids',faces)
                    call faces%delete()
                end if
            end associate
        end if
        call item%insert('revision',revision_text(s%document%patches%patch_revision(kind,id)))
    end function patch_identity

    function assembly_identity(s,id,member_offset,member_limit) result(item)
        type(studio_t),intent(in) :: s
        integer,intent(in) :: id
        integer,optional,intent(in) :: member_offset,member_limit
        type(QJsonObject) :: item
        type(QJsonArray) :: members
        type(debug) :: issue
        integer :: i,j,visible,count_members,first,last

        item=QJsonObject()
        associate(group=>s%document%multipatches%groups(id))
            call item%insert('kind','assembly')
            call item%insert('id',id)
            call item%insert('name',group%definition%name)
            call item%insert('patch_kind',trim(rank_names(group%definition%kind)))
            call item%insert('valid',group%validation%valid)
            count_members=size(group%definition%members)
            visible=0
            do i=1,count_members
                j=group%definition%members(i)
                if(studio_scene_is_visible(s%document%scene,group%definition%kind,j,catalog=s%document%patches))visible=visible+1
            end do
            call item%insert('visible',visible>0)
            call item%insert('all_members_visible',visible==count_members)
            call item%insert('member_count',count_members)
            if(present(member_offset).or.count_members<=inline_member_count)then
                first=0
                last=count_members
                if(present(member_offset))first=min(member_offset,count_members)
                if(present(member_limit))last=page_end(first,member_limit,count_members)
                members=QJsonArray()
                if(first<last)call members%appendInts(group%definition%members(first+1:last))
                call item%insert('members',members)
                call members%delete()
            else
                call item%insert('members_in_inspect_assembly',.true.)
            end if
            if(group%validation%valid.and.allocated(group%revisions))then
                do i=1,size(group%definition%members)
                    j=group%definition%members(i)
                    if(s%document%patches%patch_revision(group%definition%kind,j)==group%revisions(i))cycle
                    call item%insert('valid',.false.)
                    call issue%set(code=2056,category='workspace',location='assembly_identity',severity=debug_error, &
                        message='A member changed since assembly validation.',suggestion='Recheck the assembly interfaces.')
                    call describe_diagnostic(item,issue)
                    return
                end do
            end if
            if(.not.group%validation%diagnostic%ok)call describe_diagnostic(item,group%validation%diagnostic)
        end associate
    end function assembly_identity

    subroutine inspect_assembly(s,args,result,error)
        type(studio_t),intent(inout) :: s
        type(QJsonObject),intent(in) :: args
        type(QJsonObject),intent(inout) :: result
        character(:),allocatable,intent(out) :: error
        type(mcp_coordinates) :: coordinates
        type(QJsonObject) :: item,join
        type(QJsonArray) :: joins,flip,derivatives
        integer :: id,offset,limit,total,last,i,control_offset,control_limit,member_offset,member_limit

        character(:),allocatable :: detail,diagnostic_text
        logical :: list_members,list_joins,list_controls

        error='Supply an assembly ID with summary, members, joins, controls or full detail.'
        if(.not.only_fields(args,'|id|detail|join_offset|join_limit|control_offset|control_limit|member_offset|member_limit|frame|working_frame|unit|'))return
        id=bounded_integer(args,'id',1,count_multipatches(s%document%multipatches))
        offset=bounded_integer(args,'join_offset',0,huge(1),fallback=0)
        limit=bounded_integer(args,'join_limit',1,max_scene_page,fallback=default_scene_page)
        control_offset=bounded_integer(args,'control_offset',0,huge(1),fallback=0)
        control_limit=bounded_integer(args,'control_limit',1,max_scene_page,fallback=default_scene_page)
        member_offset=bounded_integer(args,'member_offset',0,huge(1),fallback=0)
        member_limit=bounded_integer(args,'member_limit',1,max_scene_page,fallback=default_scene_page)
        if(id<1.or.min(offset,control_offset,member_offset)<0.or.min(limit,control_limit,member_limit)<1)return
        list_members=args%contains('member_offset').or.args%contains('member_limit')
        list_joins=args%contains('join_offset').or.args%contains('join_limit')
        list_controls=args%contains('control_offset').or.args%contains('control_limit')
        if(args%contains('detail'))then
            detail=args%stringValue('detail')
            select case(detail)
            case('summary','members','joins','controls','full')
                if(list_members.and.detail/='members'.and.detail/='full')return
                if(list_joins.and.detail/='joins'.and.detail/='full')return
                if(list_controls.and.detail/='controls'.and.detail/='full')return
                list_members=detail=='members'.or.detail=='full'
                list_joins=detail=='joins'.or.detail=='full'
                list_controls=detail=='controls'.or.detail=='full'
            case default
                return
            end select
        end if
        call read_coordinates(args,s%document%frames,s%document%model_unit,coordinates,error)
        if(len(error)>0)return
        call describe_coordinates(args,coordinates,result)
        if(list_joins)call refresh_multipatch(s%document%multipatches,id,.false.,s%document%patches)
        if(list_members)then
            item=assembly_identity(s,id,member_offset,member_limit)
            total=item%intValue('member_count')
            last=page_end(member_offset,member_limit,total)
            call result%insert('next_member_offset',last)
            call result%insert('members_have_more',last<total)
        else
            item=assembly_identity(s,id)
        end if
        call result%insert('assembly',item)
        call item%delete()
        total=0
        if(allocated(s%document%multipatches%groups(id)%definition%joins))total=size(s%document%multipatches%groups(id)%definition%joins)
        call result%insert('join_count',total)
        error=''
        if(list_controls)call describe_assembly_controls(s,coordinates,id,control_offset,control_limit,result,error)
        if(.not.list_joins.or.len(error)>0)return
        joins=QJsonArray()
        associate(definition=>s%document%multipatches%groups(id)%definition)
            last=page_end(offset,limit,total)
            do i=min(offset,total)+1,last
                associate(spec=>definition%joins(i))
                    join=QJsonObject()
                    flip=QJsonArray()
                    call flip%append(spec%flip(1))
                    call flip%append(spec%flip(2))
                    call join%insert('patch_a',spec%patch_a)
                    call join%insert('side_a',spec%side_a)
                    call join%insert('patch_b',spec%patch_b)
                    call join%insert('side_b',spec%side_b)
                    call join%insert('continuity',spec%continuity)
                    call join%insert('geometric',spec%geometric)
                    call join%insert('reverse',spec%reverse)
                    call join%insert('swap',spec%swap)
                    call join%insert('flip',flip)
                    if(spec%continuity>0.and.allocated(spec%reparameterization))then
                        derivatives=QJsonArray()
                        call derivatives%appendDoubles(spec%reparameterization)
                        call join%insert('reparameterization',derivatives)
                        call derivatives%delete()
                    end if
                    associate(check=>s%document%multipatches%groups(id)%validation%joins(i))
                        call join%insert('valid',check%valid)
                        call join%insert('recorded',check%recorded)
                        if(allocated(check%diagnostic))call describe_diagnostic(join,check%diagnostic,diagnostic_text)
                    end associate
                    call joins%append(join)
                    call flip%delete()
                    call join%delete()
                end associate
            end do
        end associate
        call result%insert('joins',joins)
        call result%insert('next_join_offset',last)
        call result%insert('joins_have_more',last<total)
        call joins%delete()
    end subroutine inspect_assembly

    subroutine describe_assembly_controls(s,coordinates,id,offset,limit,result,error)
        type(studio_t),intent(in) :: s
        integer,intent(in) :: id,offset,limit
        type(QJsonObject),intent(inout) :: result
        character(:),allocatable,intent(out) :: error
        type(mcp_coordinates),intent(in) :: coordinates
        type(multipatch_controls_t) :: controls
        type(QJsonArray) :: items
        type(QJsonObject) :: item
        integer :: first,last,count,i

        call read_document_multipatch_controls(s%document,id,controls)
        error=controls%message
        if(.not.controls%valid)return
        count=size(controls%weights)
        first=min(offset,count)
        last=first+min(limit,count-first)
        items=QJsonArray()
        do i=first+1,last
            item=QJsonObject()
            call item%insert('point',i)
            call describe_point(item,controls%points(:,i),coordinates)
            call item%insert('weight',controls%weights(i))
            call item%insert('copies',controls%copies(i))
            call items%append(item)
            call item%delete()
        end do
        call result%insert('controls',items)
        call result%insert('control_count',count)
        call result%insert('control_offset',first)
        call result%insert('next_control_offset',last)
        call result%insert('controls_have_more',last<count)
        call items%delete()
    end subroutine describe_assembly_controls

    subroutine measure_geometry(s,args,result,error)
        type(studio_t),intent(inout) :: s
        type(mcp_coordinates) :: coordinates
        type(debug) :: diagnostic
        real(dp) :: delta(3),distance
        type(QJsonArray) :: vertices
        type(QJsonObject) :: vertex
        type(QJsonObject),intent(in) :: args
        type(QJsonObject),intent(inout) :: result
        character(:),allocatable,intent(out) :: error
        type(selection_target_t),allocatable :: targets(:)
        character(:),allocatable :: kind_name,name
        integer,allocatable :: members(:)
        integer :: kind,rank,patch,assembly,id,i

        error='Open a project before measuring geometry.'
        if(s%home_active)return
        error='Measure the selection, or supply an available patch or assembly kind and ID.'
        if(.not.only_fields(args,'|kind|id|vertices|frame|working_frame|unit|'))return
        call read_coordinates(args,s%document%frames,s%document%model_unit,coordinates,error)
        if(len(error)>0)return
        if(.not.args%contains('unit').and.s%document%display_unit/=unitless)coordinates%unit=s%document%display_unit
        name='Selection'
        error='Choose two ordered vertices, a patch or assembly kind and ID, or the current selection.'
        if(args%contains('vertices'))then
            if(args%contains('kind').or.args%contains('id').or.args%valueType('vertices')/=QJsonValue_Array)return
            vertices=args%arrayValue('vertices')
            allocate(targets(2))
            if(vertices%size()==2)then
                do i=1,2
                    if(vertices%typeAt(i-1)/=QJsonValue_Object)exit
                    vertex=vertices%objectAt(i-1)
                    kind=patch_kind(vertex%stringValue('kind'))
                    id=bounded_integer(vertex,'id',1,huge(1))
                    patch=bounded_integer(vertex,'vertex',1,2**max(0,kind))
                    if(.not.only_fields(vertex,'|kind|id|vertex|'))kind=0
                    call vertex%delete()
                    if(min(kind,id,patch)<1)exit
                    targets(i)=selection_target_t(selection_patch,id,kind,item=patch,feature=pick_vertex)
                end do
            end if
            call vertices%delete()
            if(.not.vertex_pair(targets))return
        else if(.not.args%contains('kind').and..not.args%contains('id'))then
            targets=selection_measurement_targets(s)
            if(size(targets)==1)name=s%document%patches%patch_name(targets(1)%rank,targets(1)%id)
        else
            kind_name=args%stringValue('kind')
            id=bounded_integer(args,'id',1,huge(1))
            if(id<1)return
            kind=0
            patch=0
            assembly=0
            if(kind_name=='assembly')then
                assembly=id
            else
                kind=patch_kind(kind_name)
                if(kind==0)return
                if(.not.project_patch_exists(s%document%show_templates,kind,id,patches=s%document%patches))return
                patch=id
            end if
            call read_geometry_target(s%document,kind,patch,assembly,rank,members,name)
            targets=[(selection_target_t(selection_patch,members(i),rank),i=1,size(members))]
        end if
        if(vertex_pair(targets))then
            call measure_vertices(s%document,targets,coordinates%frame,coordinates%unit,delta,distance,error,diagnostic=diagnostic)
            if(.not.diagnostic%ok)call describe_diagnostic(result,diagnostic,error)
            if(len(error)>0)return
            call describe_coordinates(args,coordinates,result)
            call result%insert('quantity','Distance')
            call result%insert('value',distance)
            call insert_numbers(result,'displacement',delta)
        else
            call measure_items(s,targets,name,coordinates%unit,result,error)
        end if
    end subroutine measure_geometry

    subroutine measure_items(s,targets,name,unit,result,error)
        integer,intent(in) :: unit
        type(studio_t), intent(in) :: s
        type(selection_target_t), intent(in) :: targets(:)
        character(*), intent(in) :: name
        type(QJsonObject), intent(inout) :: result
        character(:), allocatable, intent(out) :: error
        type(QJsonArray) :: measurements
        type(QJsonObject) :: item
        type(measurement_t) :: values(3)
        integer :: rank

        error='Select a curve, edge, surface, face, volume, or assembly to measure.'
        if(size(targets)==0)return
        call measure_document_selection(s%document,targets,values,unit)
        if(all(values%count==0))return
        call describe_diagnostic(result,measurement_issue(values),error)
        if(len(error)>0)return
        measurements=QJsonArray()
        do rank=1,3
            if(values(rank)%count==0)cycle
            item=QJsonObject()
            call write_measurement(s,rank,unit,values(rank),item)
            call measurements%append(item)
            call item%delete()
        end do
        call result%insert('name',name)
        call result%insert('measurements',measurements)
        call measurements%delete()
        if(count(values%count>0)==1)then
            rank=findloc(values%count>0,.true.,dim=1)
            call write_measurement(s,rank,unit,values(rank),result)
        end if
    end subroutine measure_items

    subroutine write_measurement(s,rank,unit,value,result)
        integer,intent(in) :: unit
        type(studio_t), intent(in) :: s
        integer, intent(in) :: rank
        type(measurement_t), intent(in) :: value
        type(QJsonObject), intent(inout) :: result
        character(:),allocatable :: warning

        call result%insert('quantity',measurement_label(rank))
        call result%insert('value',value%value)
        call result%insert('unit',measurement_unit(s%document,rank,unit))
        warning=measurement_warning(value)
        if(len(warning)>0)call result%insert('warning',warning)
    end subroutine write_measurement

    function mesh_identity(s,id,offset,limit) result(item)
        type(studio_t),intent(in) :: s
        integer,intent(in) :: id
        integer,optional,intent(in) :: offset,limit
        type(QJsonObject) :: item
        type(QJsonArray) :: counts,parts
        type(QJsonObject) :: patch
        integer :: part,first,last
        logical :: include_parts

        item=QJsonObject()
        associate(mesh=>s%document%meshes(id))
            call item%insert('kind','mesh')
            call item%insert('id',id)
            call item%insert('name',mesh%name)
            call item%insert('mesh_revision',revision_text(mesh%content_revision))
            if(s%selected_mesh==id.and.mesh%global_cell(s%mesh_cell(1),s%mesh_cell(2))>0)then
                call item%insert('cell',mesh%global_cell(s%mesh_cell(1),s%mesh_cell(2)))
                call item%insert('part',s%mesh_cell(1))
                call item%insert('part_cell',s%mesh_cell(2))
                call item%insert('patch_id',mesh%parts(s%mesh_cell(1))%variant)
                if(s%mesh_cell(3)>0)call item%insert('face',s%mesh_cell(3))
            end if
            call item%insert('visible',mesh%visible)
            call item%insert('valid',s%document%mesh_valid(id))
            call item%insert('conforming',allocated(mesh%connected_cells))
            call item%insert('nodes',mesh%nodes)
            call item%insert('elements',mesh%elements)
            call item%insert('source_patch',mesh%variant)
            call item%insert('source_assembly',s%document%mesh_source(id))
            call item%insert('source_kind',trim(rank_names(mesh%kind)))
            counts=QJsonArray()
            call counts%appendInts(mesh%samples(:mesh%kind)-1)
            call item%insert('cells',counts)
            call counts%delete()
            call item%insert('per_patch_sizing',mesh%per_patch_sizing)
            call item%insert('synchronize',mesh%synchronize)
            if(mesh%target_size>0.0_dp)call item%insert('target_size',real(mesh%target_size,dp))
            include_parts=present(offset).or.mesh%per_patch_sizing.or.allocated(mesh%requested)
            if(.not.include_parts)then
                do part=1,size(mesh%parts)
                    if(all(mesh%parts(part)%samples(:mesh%kind)==mesh%samples(:mesh%kind)))cycle
                    include_parts=.true.
                    exit
                end do
            end if
            if(include_parts)then
                call item%insert('cells_summary','axis_maxima')
                first=0
                last=size(mesh%parts)
                call item%insert('patch_cell_count',last)
                if(.not.present(offset).and.last>8)then
                    call item%insert('patch_cells_in_inspect',.true.)
                    return
                end if
                if(present(offset))first=min(offset,last)
                if(present(limit))last=page_end(first,limit,last)
                parts=QJsonArray()
                do part=first+1,last
                    patch=QJsonObject()
                    counts=QJsonArray()
                    call counts%appendInts(mesh%parts(part)%samples(:mesh%kind)-1)
                    call patch%insert('patch_id',mesh%parts(part)%variant)
                    call patch%insert('cells',counts)
                    if(allocated(mesh%requested))then
                        call counts%delete()
                        counts=QJsonArray()
                        call counts%appendInts(mesh%requested(:,part))
                    end if
                    call patch%insert('requested',counts)
                    call parts%append(patch)
                    call counts%delete()
                    call patch%delete()
                end do
                call item%insert('patch_cells',parts)
                call parts%delete()
            end if
        end associate
    end function mesh_identity

    subroutine inspect_patch(s,args,result,error)
        use forcad_studio_boundary_ops,only: boundary_corners
        integer,allocatable :: corners(:)
        type(studio_t),intent(in) :: s
        type(QJsonObject),intent(in) :: args
        type(QJsonObject),intent(inout) :: result
        character(:),allocatable,intent(out) :: error
        type(QJsonObject) :: item,control
        type(QJsonArray) :: axes,knots,points,degree
        type(mcp_coordinates) :: coordinates
        type(patch_inspection) :: data
        character(:),allocatable :: detail
        logical :: list_knots,list_controls
        integer :: kind,id,offset,limit,i,upper,knot_offset,knot_limit,knot_count,lo,hi

        error='Use a patch ID with summary, knots, controls or full detail, or request corners on a curve.'
        if(.not.only_fields(args, '|kind|id|detail|offset|limit|knot_offset|knot_limit|frame|working_frame|unit|'))return
        if(s%home_active)return
        kind=patch_kind(args%stringValue('kind'))
        id=bounded_integer(args,'id',1,huge(1))
        offset=bounded_integer(args,'offset',0,huge(1),fallback=0)
        limit=bounded_integer(args,'limit',1,max_scene_page,fallback=default_scene_page)
        knot_offset=bounded_integer(args,'knot_offset',0,huge(1),fallback=0)
        knot_limit=bounded_integer(args,'knot_limit',1,max_scene_page,fallback=max_scene_page)
        if(min(kind,id,limit,knot_limit)<1.or.min(offset,knot_offset)<0)return
        detail='summary'
        if(args%contains('offset').or.args%contains('limit'))detail='controls'
        if(args%contains('knot_offset').or.args%contains('knot_limit'))detail=merge('full ','knots',detail=='controls')
        if(args%contains('detail'))detail=args%stringValue('detail')
        select case(detail)
        case('summary','knots','controls','full')
        case('corners')
            error='Corner inspection requires a curve. Use kind curve and a live curve ID.'
            if(kind/=1)return
        case default
            return
        end select
        list_knots=detail=='knots'.or.detail=='full'
        list_controls=detail=='controls'.or.detail=='full'
        error='That patch is unavailable in this project.'
        if(.not.project_patch_exists(s%document%show_templates,kind,id,patches=s%document%patches))return
        call s%document%patches%inspect(kind,id,data,knot_offset,merge(knot_limit,0,list_knots),offset,merge(limit,0,list_controls))
        if(.not.data%valid)return
        call read_coordinates(args,s%document%frames,s%document%model_unit,coordinates,error)
        if(len(error)>0)return
        item=patch_identity(s,kind,id)
        call result%insert('patch',item)
        call item%delete()
        call describe_coordinates(args,coordinates,result)
        degree=QJsonArray()
        call result%insert('coordinate_count',data%coordinate_count)
        call degree%appendInts(data%degree(:kind))
        call result%insert('degree',degree)
        call degree%delete()
        axes=QJsonArray()
        do i=1,kind
            item=QJsonObject()
            call item%insert('min',data%bounds(1,i))
            call item%insert('max',data%bounds(2,i))
            call item%insert('order',data%degree(i)+1)
            call item%insert('wrap',data%wrap(i))
            call item%insert('control_count',data%control_counts(i))
            knot_count=data%knot_counts(i)
            call item%insert('knot_count',knot_count)
            if(list_knots)then
                lo=min(knot_offset,knot_count)
                hi=lo+min(knot_limit,knot_count-lo)
                call item%insert('knot_offset',lo)
                call item%insert('next_knot_offset',hi)
                call item%insert('knots_have_more',hi<knot_count)
                knots=QJsonArray()
                call knots%appendDoubles(data%axes(i)%knots)
                call item%insert('knots',knots)
                call knots%delete()
            end if
            call axes%append(item)
            call item%delete()
        end do
        call result%insert('axes',axes)
        call axes%delete()
        call result%insert('control_count',real(data%control_count,dp))
        error=''
        if(detail=='corners')then
            corners=boundary_corners(s%document%patches,selection_target_t(selection_patch,id,kind))
            lo=min(offset,size(corners))
            hi=page_end(lo,limit,size(corners))
            points=QJsonArray()
            call points%appendInts(corners(lo+1:hi))
            call result%insert('corners',points)
            call points%delete()
            call result%insert('corner_count',size(corners))
            call result%insert('offset',lo)
            call result%insert('next_offset',hi)
            call result%insert('has_more',hi<size(corners))
            return
        end if
        if(.not.list_controls)return
        points=QJsonArray()
        lo=int(min(int(offset,int64),data%control_count))
        upper=lo+size(data%weights)
        do i=1,size(data%weights)
            control=QJsonObject()
            call control%insert('point',lo+i)
            call describe_point(control,real(data%points(:,i),dp),coordinates)
            call control%insert('weight',real(data%weights(i),dp))
            call points%append(control)
            call control%delete()
        end do
        call result%insert('controls',points)
        call result%insert('offset',offset)
        call result%insert('next_offset',upper)
        call result%insert('has_more',upper<data%control_count)
        call points%delete()
        error=''
    end subroutine inspect_patch

    subroutine query_closest_point(s,args,result,error)
        type(mcp_coordinates) :: coordinates
        type(studio_t),intent(inout) :: s
        type(QJsonObject),intent(in) :: args
        type(QJsonObject),intent(inout) :: result
        character(:),allocatable,intent(out) :: error
        type(patch_projection) :: hit
        type(debug) :: diagnostic
        real(dp) :: query(3),position(3),delta(3)
        integer :: kind,id,face,edge
        character(:),allocatable :: search

        error='Supply a patch kind, its ID and a point [x,y,z] in the requested frame and unit.'
        if(.not.only_fields(args,'|kind|id|point|face|edge|search|frame|working_frame|unit|'))return
        if(.not.vector_arg(args,'point',query))return
        kind=patch_kind(args%stringValue('kind'))
        id=bounded_integer(args,'id',1,huge(1))
        if(kind<1.or.id<1)return
        error='That patch is unavailable in this project.'
        if(s%home_active)return
        if(.not.project_patch_exists(s%document%show_templates,kind,id,s%document%patches))return
        edge=bounded_integer(args,'edge',1,12,fallback=0)
        if(edge<0)then
            error='Choose an existing patch edge.'
            return
        end if
        face=bounded_integer(args,'face',1,6,fallback=0)
        if(face<0.or.(args%contains('face').and.kind/=3))then
            error='arguments.face: choose a face from 1 to 6 on a volume.'
            return
        end if
        call read_coordinates(args,s%document%frames,s%document%model_unit,coordinates,error)
        if(len(error)>0)return
        search='exterior'
        if(args%contains('search'))then
            search=args%stringValue('search')
            error='arguments.search: use exterior or include_interior on a volume. A face requires an exterior search.'
            if(kind/=3.or.(search/='exterior'.and.search/='include_interior'))return
            if(search=='include_interior'.and.face/=0)return
        end if
        call closest_in_frame(s%document,kind,id,face,search=='include_interior',coordinates%frame,coordinates%unit,query, &
            hit,position,delta,error,diagnostic,edge)
        if(.not.diagnostic%ok)call describe_diagnostic(result,diagnostic,error)
        if(len(error)>0)return
        call result%insert('kind',trim(rank_names(kind)))
        call result%insert('id',id)
        if(kind==3)call result%insert('search',search)
        if(edge>0)call result%insert('edge',edge)
        if(hit%face>0)call result%insert('face',hit%face)
        call describe_coordinates(args,coordinates,result)
        call result%insert('distance',display_length(hit%distance,coordinates%model_unit,coordinates%unit))
        call insert_numbers(result,'position',position)
        call insert_numbers(result,'world_position',hit%position)
        call insert_numbers(result,'displacement',delta)
        call insert_numbers(result,'parameters',hit%parameters(:kind))
    end subroutine query_closest_point

    subroutine describe_probe(s,kind,result,args,coordinates)
        type(QJsonObject),intent(in),optional :: args
        type(mcp_coordinates),intent(in),optional :: coordinates
        type(mcp_coordinates) :: space
        real(dp) :: point(3),partials(3,3)
        type(studio_t),intent(in) :: s
        integer,intent(in) :: kind
        type(QJsonObject),intent(inout) :: result
        type(QJsonObject) :: item,derivatives,spans,support
        real(dp) :: normalized(3)
        character(*),parameter :: axes='UVW'
        integer :: i

        item=QJsonObject()
        space%name='World'
        space%model_unit=s%document%model_unit
        space%unit=space%model_unit
        if(present(coordinates))space=coordinates
        if(present(args))then
            call describe_coordinates(args,space,item)
        else
            call item%insert('frame',space%name)
            call item%insert('unit',unit_name(space%unit))
            call item%insert('model_unit',unit_name(space%model_unit))
        end if
        call item%insert('valid',s%live_probe%valid)
        normalized=[s%u,s%v,s%w]
        call insert_numbers(item,'normalized',normalized(:kind))
        associate(probe=>s%live_probe)
            if(probe%valid)then
                call insert_numbers(item,'parameters',probe%parameters(:kind))
                call probe_in_frame(probe,space%frame,space%model_unit,space%unit,point,partials)
                call insert_numbers(item,'position',point)
                call insert_numbers(item,'world_position',probe%point)
                derivatives=QJsonObject()
                spans=QJsonObject()
                support=QJsonObject()
                do i=1,kind
                    call insert_numbers(derivatives,axes(i:i),partials(:,i))
                    call insert_numbers(spans,axes(i:i),probe%cell(:,i))
                    call insert_numbers(support,axes(i:i),probe%support(:,i))
                end do
                call item%insert('derivatives',derivatives)
                call item%insert('knot_spans',spans)
                call item%insert('basis_support',support)
                call derivatives%delete()
                call spans%delete()
                call support%delete()
            end if
            if(allocated(probe%diagnostic))call describe_diagnostic(item,probe%diagnostic)
        end associate
        call result%insert('probe',item)
        call item%delete()
    end subroutine describe_probe

    integer function active_rank(s) result(kind)
        type(studio_t),intent(in) :: s

        kind=0
        if(s%selected_multipatch==0.and.s%selected_mesh==0.and.s%live_scene%valid)kind=s%entity_kind
    end function active_rank

    integer function patch_kind(name) result(kind)
        character(*),intent(in) :: name
        kind=findloc(rank_names,name,dim=1)
    end function patch_kind

    function revision_text(revision) result(text)
        integer(int64),intent(in) :: revision
        character(:),allocatable :: text
        character(24) :: buffer

        write(buffer,'(i0)')revision
        text=trim(buffer)
    end function revision_text

end module forcad_studio_mcp_inspection
