module forcad_studio_mcp_effects
    use, intrinsic :: iso_fortran_env, only: int64
    use qt, only: QJsonObject,QJsonArray,QJsonValue_Array,QJsonValue_Object,QJsonValue_String,QJsonValue_Double,QJsonValue_Bool
    use forcad_studio_state, only: studio_t
    use forcad_studio_patch_groups, only: count_multipatches
    use forcad_studio_materials, only: material_id,material_channels,material_parameter,linked_channels,material_quantity
    use forcad_studio_scene, only: project_geometry_targets,project_patch_exists,get_studio_material,material_targets,project_material_action
    use forcad_studio_selection, only: selection_target_t,selection_patch,selection_assembly,selection_mesh,selection_control
    use forcad_studio_workspace_select, only: primary_workspace_target
    use forcad_studio_edit_history, only: document_undo_stamp
    use forcad_studio_mcp_inspection, only: patch_kind
    use forcad_studio_mcp_arguments, only: unit_name
    use forcad_studio_labels, only: integer_text,number_text
    use forcad_studio_command_registry, only: deformation_action_label,command_index,commands,operation_records_edit
    implicit none(type,external)
    private
    public :: studio_tool_effect,studio_tool_result_effect,review_studio_change

    character,parameter :: line=new_line('a')
    character(*),parameter :: sep=' · ',arrow=' → '

    type :: studio_tool_effect
        integer(int64) :: document_revision=-1,stamp=0
        integer :: rank=0,id=0,assembly=0,mesh=0
        integer,allocatable :: targets(:,:)
        logical :: undoable=.false.
        character(:),allocatable :: summary,path
    end type

contains

    subroutine review_studio_change(s,name,args,summary,effect)
        type(studio_t),intent(in) :: s
        character(*),intent(in) :: name,summary
        type(QJsonObject),intent(in) :: args
        type(studio_tool_effect),intent(out) :: effect

        effect%document_revision=s%document%document_revision
        effect%stamp=document_undo_stamp(s%document)
        effect%path=''
        call request_targets(s,name,args,effect)
        effect%summary=summary
        if(len(summary)==0)effect%summary=change_description(s,name,args,effect)
    end subroutine

    function studio_tool_result_effect(s,name,args,result,committed) result(effect)
        type(studio_t),intent(in) :: s
        character(*),intent(in) :: name
        type(QJsonObject),intent(in) :: args,result
        logical,intent(in) :: committed
        type(studio_tool_effect) :: effect
        type(QJsonObject) :: item
        character(:),allocatable :: target

        effect%document_revision=s%document%document_revision
        effect%stamp=document_undo_stamp(s%document)
        effect%path=''
        effect%summary=''
        if(.not.result%boolValue('ok'))then
            effect%summary=result%stringValue('error')
            if(.not.s%home_active.and..not.result%boolValue('approval_invalidated'))call request_targets(s,name,args,effect)
            return
        end if
        effect%undoable=committed.and.effect%stamp>0.and.operation_records_edit(name)
        if(name=='set_material')then
            ! Selection summaries can be paged and may name just the primary patch.
            call request_targets(s,name,args,effect)
        else if(result%contains('created_objects').and.result%boolValue('selection_has_more').and. &
            result%intValue('created_object_count')==s%selection%count())then
            call assign_targets(s,s%selection%items(),effect)
        else if(result%valueType('updated')==QJsonValue_Array)then
            call list_targets(s,result,'updated',effect)
        else if(result%valueType('created')==QJsonValue_Array)then
            ! A page is not the complete target set for Locate. An assembly,
            ! when present, still provides a single link to the entire result.
            if(result%boolValue('created_truncated'))then
                effect%summary='Created '//integer_text(result%intValue('created_patch_count'))//' patches'
            else
                call list_targets(s,result,'created',effect)
            end if
        else if(result%contains('created_objects'))then
            call list_targets(s,result,'created_objects',effect)
        else if(result%valueType('created')==QJsonValue_Object)then
            call object_target(s,result,'created',effect)
        else if(result%valueType('target')==QJsonValue_Object)then
            call object_target(s,result,'target',effect)
        else if(result%valueType('patch')==QJsonValue_Object)then
            call object_target(s,result,'patch',effect)
        else if(result%contains('selected_id'))then
            call identify(s,result%stringValue('selected_kind'),result%intValue('selected_id'),effect)
        else if(name=='preview_interfaces')then
            call join_targets(s,result,effect)
        else if(name/='delete'.and..not.result%contains('mesh').and..not.result%contains('assembly'))then
            call request_targets(s,name,args,effect)
        end if
        if(result%valueType('assembly')==QJsonValue_Object.and.name/='set_material')call object_target(s,result,'assembly',effect)
        if(result%valueType('mesh')==QJsonValue_Object.and.name/='set_material')then
            item=result%objectValue('mesh')
            effect%mesh=item%intValue('id')
            effect%summary=item%stringValue('name')//sep//integer_text(item%intValue('elements'))//' cells'
            if(item%boolValue('conforming'))effect%summary=effect%summary//sep//'Conforming'
            call item%delete()
        else if(result%contains('mesh_id').and.name/='set_material')then
            effect%mesh=result%intValue('mesh_id')
        end if
        target=target_label(s,effect)
        if(result%contains('summary'))effect%summary=result%stringValue('summary')
        select case(name)
        case('set_simulation','inspect_simulation')
            effect%summary=result%stringValue('status')
            if(len(target)>0)effect%summary=effect%summary//sep//target
        case('measure')
            effect%summary=measurement_summary(result)
        case('closest_point')
            effect%summary='Distance'//sep//number_text(result%doubleValue('distance'))//' '//result%stringValue('unit')
        case('delete')
            effect%summary='Deleted objects'//sep//integer_text(result%intValue('deleted_count'))
        case('export_file')
            effect%path=result%stringValue('path')
            effect%summary='Exported '//effect%path
            if(result%stringValue('format')=='frames')then
                effect%summary='Started frame export to '//effect%path
                effect%path=''
            end if
        case('save_project')
            effect%summary='Saved '//result%stringValue('path')
        case('import_file')
            effect%summary='Imported '//result%stringValue('path')//sep//integer_text(result%intValue('imported'))//' patches'
        case('build_model','build_curved_volume','construct','pattern_selection','copy_patch')
            if(len(effect%summary)==0.and.len(target)>0)effect%summary='Created '//target
        case('assemble')
            effect%summary='Assembled '//target
        case('rename_patch')
            effect%summary='Renamed to '//target
        case('set_working_frame')
            effect%summary='Working frame'//sep//result%stringValue('working_frame')
        case('set_project_units')
            effect%summary='Model'//sep//result%stringValue('model_unit')//'   Display'//sep//result%stringValue('display_unit')
        case('execute')
            effect%summary=result%stringValue('description')
        case('edit_patch','transform_selection','transform_scene','set_visibility','deform_selection')
            if(name=='edit_patch'.and.args%stringValue('op')=='dimension')return
            if(result%contains('updates'))then
                effect%summary=control_result(result,target)
            else if(result%contains('created'))then
                effect%summary='Created '//target
            else
                effect%summary=change_description(s,name,args,effect)
            end if
            if(result%contains('changed').and..not.result%boolValue('changed').and.name/='deform_selection')then
                effect%summary='Unchanged'//sep//target
            end if
        case('set_light_source')
            if(args%stringValue('action')=='environment')then
                effect%summary='Updated project environment'
                if(.not.result%boolValue('changed'))effect%summary='Unchanged project environment'
                return
            end if
            effect%summary=words(args%stringValue('action'))//' light'//sep//result%stringValue('name')
            if(.not.result%boolValue('changed'))effect%summary='Unchanged'//sep//result%stringValue('name')
        case('set_material')
            effect%summary=material_summary(s,args,effect,target,review=.false.)
            if(.not.result%boolValue('changed',.true.))effect%summary='Unchanged'//sep//target
        case('inspect_patch','inspect_assembly')
            effect%summary=target//field(result,'control_count','Controls')//field(result,'join_count','Joins')
        case default
            return
        end select
    end function

    subroutine request_targets(s,name,args,effect)
        type(studio_t),intent(in) :: s
        character(*),intent(in) :: name
        type(QJsonObject),intent(in) :: args
        type(studio_tool_effect),intent(inout) :: effect
        type(selection_target_t) :: target
        integer :: id

        if(name=='set_light_source'.or.name=='inspect_simulation'.or.name=='set_simulation')return
        if(name=='set_material')then
            if(project_material_action(args%stringValue('action')))then
                id=material_id(s%document%scene%library,args%stringValue('name'))
                if(id>0)effect%targets=material_targets(s%document%scene,id,s%document%patches)
                return
            end if
        end if
        if(args%contains('target'))then
            call object_target(s,args,'target',effect)
        else if(args%contains('targets'))then
            call list_targets(s,args,'targets',effect)
        else if(args%contains('profiles'))then
            call list_targets(s,args,'profiles',effect)
        else if(args%contains('vertices'))then
            call list_targets(s,args,'vertices',effect)
        else if(args%contains('members'))then
            call list_targets(s,args,'members',effect)
        else if(name=='assemble'.and.allocated(s%interfaces).and.args%contains('preview_revision'))then
            if(.not.allocated(s%interfaces%members))return
            allocate(effect%targets(2,size(s%interfaces%members)))
            effect%targets(1,:)=s%interfaces%kind
            effect%targets(2,:)=s%interfaces%members
        else if(args%contains('id'))then
            select case(name)
            case('inspect_assembly','preview_interfaces','assemble')
                call identify(s,'assembly',args%intValue('id'),effect)
            case('inspect_mesh_quality','pick_mesh_cell')
                call identify(s,'mesh',args%intValue('id'),effect)
            case default
                call identify(s,args%stringValue('kind'),args%intValue('id'),effect)
            end select
        else if(name=='transform_scene')then
            effect%targets=project_geometry_targets(s%document%show_templates,patches=s%document%patches)
        else
            select case(name)
            case('edit_patch','preview_controls','preview_refinement','preview_mesh','mesh','set_material','deform_selection', &
                 'inspect_lattice','transform_selection','pattern_selection','measure','delete','set_selection','select_region')
                if(name=='edit_patch'.and.args%stringValue('op')=='dimension')return
                if(s%selection%count()>1)then
                    call assign_targets(s,s%selection%items(),effect)
                else
                    target=primary_workspace_target(s)
                    call assign_targets(s,[target],effect)
                end if
            case default
                return
            end select
        end if
    end subroutine

    subroutine object_target(s,obj,key,effect)
        type(studio_t),intent(in) :: s
        type(QJsonObject),intent(in) :: obj
        character(*),intent(in) :: key
        type(studio_tool_effect),intent(inout) :: effect
        type(QJsonObject) :: target

        if(obj%valueType(key)/=QJsonValue_Object)return
        target=obj%objectValue(key)
        call identify(s,target%stringValue('kind'),target%intValue('id'),effect)
        call target%delete()
    end subroutine

    subroutine identify(s,kind,id,effect)
        type(studio_t),intent(in) :: s
        character(*),intent(in) :: kind
        integer,intent(in) :: id
        type(studio_tool_effect),intent(inout) :: effect

        call assign_targets(s,[to_target(kind,id)],effect)
    end subroutine

    function to_target(kind,id) result(target)
        character(*),intent(in) :: kind
        integer,intent(in) :: id
        type(selection_target_t) :: target

        select case(kind)
        case('mesh')
            target=selection_target_t(selection_mesh,id)
        case('assembly','multipatch')
            target=selection_target_t(selection_assembly,id)
        case default
            target=selection_target_t(selection_patch,id,patch_kind(kind))
        end select
    end function

    subroutine list_targets(s,obj,key,effect)
        type(studio_t),intent(in) :: s
        type(QJsonObject),intent(in) :: obj
        character(*),intent(in) :: key
        type(studio_tool_effect),intent(inout) :: effect
        type(selection_target_t),allocatable :: targets(:)
        type(QJsonArray) :: items
        type(QJsonObject) :: item
        integer :: i

        if(obj%valueType(key)/=QJsonValue_Array)return
        items=obj%arrayValue(key)
        allocate(targets(items%size()))
        do i=1,size(targets)
            if(items%typeAt(i-1)==QJsonValue_Object)then
                item=items%objectAt(i-1)
                targets(i)=to_target(item%stringValue('kind'),item%intValue('id'))
                call item%delete()
            else
                targets(i)=to_target(obj%stringValue('kind'),items%intAt(i-1))
            end if
        end do
        call items%delete()
        call assign_targets(s,targets,effect)
    end subroutine

    subroutine assign_targets(s,items,effect)
        type(studio_t),intent(in) :: s
        type(selection_target_t),intent(in) :: items(:)
        type(studio_tool_effect),intent(inout) :: effect
        type(selection_target_t),allocatable :: parents(:)

        if(size(items)==1)then
            associate(t=>items(1))
                if(t%id<=0)return
                select case(t%category)
                case(selection_assembly)
                    if(t%id<=count_multipatches(s%document%multipatches))effect%assembly=t%id
                case(selection_mesh)
                    if(t%id<=s%document%mesh_count())effect%mesh=t%id
                case default
                    if(t%rank<1.or.t%rank>3)return
                    if(.not.project_patch_exists(s%document%show_templates,t%rank,t%id,s%document%patches))return
                    effect%rank=t%rank
                    effect%id=t%id
                end select
            end associate
            return
        end if
        ! Result links for controls locate their parent geometry. The edit
        ! itself still uses the original, unmodified selection.
        if(any(items%is_control().or.items%is_patch_feature().or.items%is_shared_control()))then
            parents=items
            where(parents%category==selection_control)parents%category=selection_patch
            parents%item=0
            parents%feature=0
            call s%document%selection_patch_list(parents,effect%targets)
        else
            call s%document%selection_patch_list(items,effect%targets)
        end if
    end subroutine

    subroutine join_targets(s,result,effect)
        type(studio_t),intent(in) :: s
        type(QJsonObject),intent(in) :: result
        type(studio_tool_effect),intent(inout) :: effect
        type(QJsonArray) :: items
        type(QJsonObject) :: row,pair
        integer :: i

        if(.not.allocated(s%interfaces))return
        items=result%arrayValue('items')
        do i=0,items%size()-1
            row=items%objectAt(i)
            if(row%contains('join').or.row%contains('expected'))then
                if(row%contains('join'))then
                    pair=row%objectValue('join')
                else
                    pair=row%objectValue('expected')
                end if
                allocate(effect%targets(2,2))
                effect%targets(1,:)=s%interfaces%kind
                effect%targets(2,:)=[pair%intValue('patch_a'),pair%intValue('patch_b')]
                call pair%delete()
                call row%delete()
                exit
            end if
            call row%delete()
        end do
        call items%delete()
        if(.not.allocated(effect%targets))effect%assembly=result%intValue('assembly_id')
    end subroutine

    function target_label(s,effect) result(label)
        type(studio_t),intent(in) :: s
        type(studio_tool_effect),intent(in) :: effect
        character(:),allocatable :: label

        label=''
        if(effect%mesh>0.and.effect%mesh<=s%document%mesh_count())then
            label=s%document%meshes(effect%mesh)%name
        else if(effect%assembly>0)then
            label=s%document%multipatches%groups(effect%assembly)%definition%name
        else if(effect%id>0)then
            label=s%document%patches%patch_name(effect%rank,effect%id)
        else if(allocated(effect%targets))then
            label=integer_text(size(effect%targets,2))//' patches'
            if(size(effect%targets,2)==1)label='1 patch'
        end if
    end function

    function control_result(result,target) result(text)
        type(QJsonObject),intent(in) :: result
        character(*),intent(in) :: target
        character(:),allocatable :: text
        type(QJsonArray) :: values
        type(QJsonObject) :: row

        values=result%arrayValue('updates')
        text=target//sep//'Controls updated'//sep//integer_text(values%size())
        if(values%size()==1)then
            row=values%objectAt(0)
            text=target//sep//'Point #'//integer_text(row%intValue('control_id'))//sep//result%stringValue('frame','Temporary frame')
            if(value_text(row,'before_position')/=value_text(row,'after_position'))then
                text=text//line//'XYZ '//value_text(row,'before_position')//arrow//value_text(row,'after_position')//' '//result%stringValue('unit')
            end if
            if(row%doubleValue('before_weight')/=row%doubleValue('after_weight'))then
                text=text//line//'Weight '//value_text(row,'before_weight')//arrow//value_text(row,'after_weight')
            end if
            call row%delete()
        end if
        call values%delete()
    end function

    function measurement_summary(result) result(text)
        type(QJsonObject),intent(in) :: result
        character(:),allocatable :: text
        type(QJsonArray) :: values
        type(QJsonObject) :: value
        integer :: i

        if(result%contains('quantity'))then
            text=measurement_value(result)
            return
        end if
        text=''
        values=result%arrayValue('measurements')
        do i=0,values%size()-1
            value=values%objectAt(i)
            if(i>0)text=text//line
            text=text//measurement_value(value)
            call value%delete()
        end do
        call values%delete()
    end function

    function measurement_value(item) result(text)
        type(QJsonObject),intent(in) :: item
        character(:),allocatable :: text

        text=trim(item%stringValue('quantity')//sep//number_text(item%doubleValue('value'))//' '//item%stringValue('unit'))
        if(item%contains('warning'))text=text//line//item%stringValue('warning')
    end function

    function source_summary(s,args) result(text)
        use forcad_studio_lights,only: light_fields,light_slots,environment_fields
        type(studio_t),intent(in) :: s
        type(QJsonObject),intent(in) :: args
        character(:),allocatable :: text
        integer :: i,id

        if(args%stringValue('action')=='environment')then
            text='Project environment'//field(args,'image')//field(args,'enabled')//field(args,'background')// &
                field(args,'diffuse')//field(args,'specular')//field(args,'sun')//field(args,'external_sun')
            do i=1,size(environment_fields)
                if(args%contains(trim(environment_fields(i))))text=text//field(args,trim(environment_fields(i)))
            end do
            return
        end if
        text=words(args%stringValue('action'))//' light'
        id=args%intValue('id')
        if(id>0.and.id<=light_slots(s%document%scene%lights))then
            text=text//sep//trim(s%document%scene%lights%items(id)%name)
        end if
        text=text//field(args,'name')//field(args,'kind')//field(args,'visible')// &
            field(args,'frame')//field(args,'camera_relative')//field(args,'shadows')//field(args,'samples')// &
            field(args,'casters')//field(args,'receivers')
        do i=1,size(light_fields)
            if(args%contains(trim(light_fields(i))))text=text//field(args,trim(light_fields(i)))
        end do
    end function

    function material_summary(s,args,effect,target,review) result(text)
        use forcad_render, only: detail_fields, channel_names, material_t => material
        use forcad_studio_materials, only: detail_values
        use forcad_studio_state, only: dp
        type(studio_t),intent(in) :: s
        type(QJsonObject),intent(in) :: args
        type(studio_tool_effect),intent(in) :: effect
        character(*),intent(in) :: target
        logical,intent(in) :: review
        character(:),allocatable :: text,prior,action,label,scope,key
        type(material_t) :: detail
        real(dp) :: values(size(material_channels)-3)
        integer :: rgb(3),opacity,metallic,roughness,id,i,channel,projection,slot
        logical :: show_previous

        action=args%stringValue('action')
        label=args%stringValue('name')
        if(action=='lighting')then
            text='Project lighting'
            if(args%boolValue('reset'))text='Reset project lighting'
            text=text//field(args,'hdr','HDR')//field(args,'white_balance','RGB gains')// &
                field(args,'compression','Highlight compression')//field(args,'transfer','Output transfer')
            if(args%contains('exposure'))text=text//field(args,'exposure')//' stops'
            text=text//field(args,'intensity','Key intensity')//field(args,'direction','Camera direction')// &
                field(args,'light_type')//field(args,'position')//field(args,'range','Half intensity at')// &
                field(args,'frame')//field(args,'working_frame')//field(args,'unit')
            return
        end if
        scope=target//field(args,'face')
        if(args%boolValue('reset'))then
            text='Reset appearance'//sep//scope//sep//'Clear all material links and local overrides'
            if(args%contains('face'))text='Remove face override'//sep//scope
            return
        end if
        show_previous=.false.
        select case(action)
        case('create')
            text='Create and assign '//label//sep//scope
        case('assign')
            text='Assign '//label//sep//scope
            return
        case('texture')
            text='Texture on '//label//sep//target//field(args,'field','Field')
            if(args%contains('texture_id'))then
                if(args%intValue('texture_id')==0)then
                    text='Clear '//text//line//'Disable material maps and restore texture color'
                    return
                end if
                text=text//field(args,'texture_id','Project image')
            end if
            text=text//field(args,'field_resolution','Field pixels per side')
            text=text//field(args,'projection')//field(args,'patch_local')//field(args,'frame')//field(args,'working_frame')// &
                field(args,'multipatch_id','Multipatch')//field(args,'anchor_patch','Anchor patch')// &
                field(args,'scale','Tile size')//field(args,'offset','Offset in tiles')//field(args,'rotation','Degrees')//field(args,'repeat')
            return
        case('detach')
            text='Detach material'//sep//target//sep//'Keep local color and finish without texture, maps or optics'
            return
        case('rename')
            text='Rename shared material'//sep//label//arrow//args%stringValue('new_name')//line//'Keep all assignments and bindings'
            return
        case('remove')
            text='Remove unused material'//sep//label
            return
        case('bind')
            id=args%intValue('parameter')
            key=args%stringValue('channel')
            if(id==0)then
                text='Unbind '//key//' and keep its value'
            else
                text='Bind '//key//' to parameter #'//integer_text(id)
                slot=material_id(s%document%scene%library,label)
                projection=0
                if(slot>0)projection=s%document%scene%library%items(slot)%mapping%projection
                channel=findloc(linked_channels,key,dim=1)
                if(allocated(s%document%patches%design))then
                    associate(design=>s%document%patches%design)
                        i=design%local_handle(id)
                        if(material_parameter(design,i,channel,projection))text=text//' '//design%model%name(i)
                    end associate
                end if
                if(material_quantity(channel,projection)=='Length')then
                    text=text//' (Length in '//unit_name(s%document%model_unit)//')'
                else if(key=='rotation')then
                    text=text//' (angle)'
                else if(channel>size(material_channels))then
                    text=text//' (tiles)'
                else if(key=='ior')then
                    text=text//' (index of refraction)'
                else if(index(key,'_scale')>0)then
                    text=text//' (multiplier)'
                else
                    text=text//' (%)'
                end if
            end if
            text=text//sep//'Shared material '//label//sep//target
            return
        case('edit')
            text='Edit shared material '//label//sep//target
            id=0
            if(review)id=material_id(s%document%scene%library,label)
            if(id>0)then
                associate(definition=>s%document%scene%library%items(id))
                    rgb=definition%value%rgb
                    opacity=definition%value%opacity
                    metallic=definition%value%metallic
                    roughness=definition%value%roughness
                    detail=definition%detail
                    do i=1,size(material_channels)
                        if(definition%bindings(i)==0)cycle
                        if(args%contains(trim(material_channels(i))))text=text//line//'Unbind '//trim(material_channels(i))
                    end do
                end associate
                show_previous=.true.
            end if
        case default
            text='Appearance'//sep//target
            if(review.and.effect%id>0)then
                call get_studio_material(s%document%scene,effect%rank,effect%id,rgb,opacity,metallic,roughness)
                show_previous=.true.
            end if
        end select
        if(show_previous)then
            if(args%contains('rgb'))then
                prior=integer_text(rgb(1))//', '//integer_text(rgb(2))//', '//integer_text(rgb(3))
                text=text//line//'RGB '//prior//arrow//value_text(args,'rgb')
            end if
            if(args%contains('opacity'))text=text//line//'Opacity '//integer_text(opacity)//arrow//value_text(args,'opacity')
            text=text//percentage('metallic',metallic)//percentage('roughness',roughness)
        else
            text=text//field(args,'rgb','RGB')//field(args,'opacity')//percentage('metallic')//percentage('roughness')
        end if

        if(action=='create'.or.action=='edit')then
            call detail_change('albedo',trim(merge('Yes','No ',detail%albedo)),'')
            call detail_change('boundary',trim(merge('closed','thin  ',detail%boundary==1)),'')
            call detail_change('ray_depth',integer_text(detail%ray_depth),'')
            do i=1,size(detail_fields)
                call detail_change(trim(detail_fields(i))//'_channel',trim(channel_names(detail%channel(i))),'')
            end do
            values=detail_values(detail)
            do i=1,size(values)
                key=trim(material_channels(i+3))
                if(.not.args%contains(key))cycle
                if(key=='absorption_distance')then
                    call detail_change(key,number_text(values(i)),' '//unit_name(s%document%model_unit))
                else if(key=='ior')then
                    call detail_change(key,number_text(values(i)),'')
                else if(index(key,'_scale')>0)then
                    call detail_change(key,number_text(values(i)),'×')
                else
                    call detail_change(key,number_text(values(i)),'%')
                end if
            end do
        end if

    contains
        subroutine detail_change(key,previous,unit)
            character(*),intent(in) :: key,previous,unit

            if(.not.args%contains(key))return
            text=text//line//words(key)//' '
            if(show_previous)text=text//previous//unit//arrow
            text=text//value_text(args,key)//unit
        end subroutine

        function percentage(key,previous) result(change)
            character(*),intent(in) :: key
            integer,optional,intent(in) :: previous
            character(:),allocatable :: change

            change=''
            if(.not.args%contains(key))return
            if(present(previous))then
                change=line//words(key)//' '
                if(previous<0)then
                    change=change//'Unassigned'
                else
                    change=change//integer_text(previous)//'%'
                end if
                change=change//arrow//integer_text(args%intValue(key))//'%'
            else
                change=field(args,key)//'%'
            end if
        end function percentage
    end function material_summary

    function change_description(s,name,args,effect) result(text)
        type(studio_t),intent(in) :: s
        character(*),intent(in) :: name
        type(QJsonObject),intent(in) :: args
        type(studio_tool_effect),intent(in) :: effect
        character(:),allocatable :: text,target,op,frame,unit,requested,prior
        integer :: command

        target=target_label(s,effect)
        op=words(args%stringValue('op'))
        unit=args%stringValue('unit',unit_name(s%document%model_unit))
        frame='World'
        if(args%boolValue('working_frame'))frame=s%document%frames%name_at(s%document%frames%active)
        if(args%contains('frame'))frame=args%stringValue('frame','Temporary frame')
        requested=args%stringValue('name')
        select case(name)
        case('set_simulation')
            select case(args%stringValue('action'))
            case('accept')
                text='Store the completed solver results in this project as one undoable edit.'
            case('run')
                text='Run the host application’s connected solver on the current inputs.'
            case('stop')
                text='Stop the connected solver and discard its unfinished results.'
            case('automatic')
                text='Run the connected solver automatically after input changes.'
            case('deferred')
                text='Run the connected solver automatically after a pause in editing.'
            case('manual')
                text='Run the connected solver only on request.'
            case default
                text='Unknown solver request.'
            end select
        case('transform_scene')
            text='Entire scene'//sep//target//sep//frame//field(args,'pivot')//step_values(args,'steps',unit)
        case('transform_selection')
            text=op//' '//target
            if(op=='Align')then
                prior=s%document%frames%name_at(s%document%frames%active)
                if(args%contains('source'))prior=args%stringValue('source','Temporary frame')
                text=text//line//prior//arrow//args%stringValue('destination','Temporary frame')
            else
                text=text//sep//frame//sep//unit//field(args,'angles','Rotation XYZ (°)')// &
                    field(args,'factors','Scale XYZ')//field(args,'matrix')//field(args,'offset','Offset XYZ')//field(args,'pivot')
            end if
        case('pattern_selection')
            text=op
            if(op/='Mirror')text=text//' pattern'
            text=text//sep//target//sep//frame//sep//unit//field(args,'copies')//field(args,'spacing')//field(args,'axis')// &
                field(args,'plane')//field(args,'direction')//field(args,'distance')//field(args,'angle','Angle (°)')//field(args,'origin')
        case('build_model')
            text='Build geometry'//sep//unit//field(args,'assembly','Multipatch')//step_values(args,'steps',unit)
        case('build_curved_volume')
            text='Build curved volume'//sep//requested//sep//frame//sep//unit//field(args,'levels')//field(args,'mesh_cells')
        case('construct')
            text=op//sep//requested//sep//frame//sep//unit
            if(len(target)>0)text=text//line//'From '//target
            text=text//field(args,'vector')//field(args,'distance')//field(args,'angle_degrees','Angle (°)')// &
                field(args,'size')//field(args,'second_distance')//field(args,'degree')
        case('deform_selection')
            if(args%contains('linked_copy'))then
                text='Create linked deformation'//sep//target//sep//s%document%frames%name_at(s%document%frames%active)//sep//unit// &
                    field(args,'linked_copy','Lattice')
            else
                text=deformation_action_label(name,args%stringValue('mode'))//sep//target//sep//frame//sep//unit//step_values(args,'edits',unit)
            end if
        case('assemble')
            text='Create multipatch'
            if(args%contains('id'))text='Update multipatch #'//integer_text(args%intValue('id'))
            text=text//sep//requested//line//target//field(args,'joins')
        case('delete')
            if(len(target)==0.or.allocated(effect%targets))then
                if(args%contains('targets'))then
                    target=value_text(args,'targets')//' objects'
                else if(args%boolValue('selection'))then
                    target=integer_text(s%selection%count())//' selected objects'
                else
                    target=args%stringValue('kind')//' #'//integer_text(args%intValue('id'))
                end if
            end if
            text='Delete '//target
        case('edit_set')
            text=words(args%stringValue('action'))//' set '//requested//sep//target//field(args,'location')// &
                field(args,'ids','Members')//field(args,'sides','Local sides')//field(args,'new_name')
        case('rename_patch')
            text='Rename '//target//arrow//requested
        case('copy_patch')
            text='Copy '//target//arrow//requested//field(args,'offset','Offset XYZ ('//unit//')')
        case('set_visibility')
            text=merge('Show ','Hide ',args%boolValue('visible'))//target
        case('set_light_source')
            text=source_summary(s,args)
        case('set_material')
            text=material_summary(s,args,effect,target,review=.true.)
        case('edit_patch')
            text=op//sep//target//field(args,'axis')//field(args,'face')//field(args,'value')//field(args,'to')// &
                field(args,'lower')//field(args,'upper')//field(args,'count')//field(args,'values','Knots')// &
                field(args,'degree_steps')//field(args,'divisions')
        case('set_working_frame')
            text='Working frame'//sep//s%document%frames%name_at(s%document%frames%active)//arrow//requested
            if(args%contains('definition'))text=text//line//'Create a new coordinate frame'
        case('set_project_units')
            text='Units'
            if(args%contains('model'))text=text//line//'Model '//unit//arrow//args%stringValue('model')
            if(args%contains('display'))then
                prior=unit_name(s%document%display_unit)
                if(prior=='unitless')prior='same'
                text=text//line//'Display '//prior//arrow//args%stringValue('display')
            end if
        case('save_project')
            text='Save project'//sep//args%stringValue('path',s%document%name())//line//'File writes cannot be undone.'
        case('export_file')
            text='Export '//args%stringValue('path')//field(args,'mesh')//field(args,'frames')//field(args,'fps')// &
                field(args,'fps_denominator')//field(args,'rotation_degrees')//field(args,'include_endpoint')// &
                field(args,'axis')//field(args,'pivot')//field(args,'translation')//field(args,'filter')//line//'File writes cannot be undone.'
        case('import_file')
            text='Import '//args%stringValue('path')//field(args,'source_unit')
        case('open_project','new_project')
            text=words(name)
            if(args%contains('path'))text=text//sep//args%stringValue('path')
            if(args%boolValue('new_tab'))text=text//sep//'New tab'
        case('switch_project_tab','close_project_tab')
            text=words(name)//' #'//integer_text(args%intValue('tab'))
        case('execute')
            command=command_index(args%stringValue('command'))
            text=words(args%stringValue('command'))
            if(command>0)text=trim(commands(command)%label)
        case('undo')
            text='Undo the latest project edit'
        case('redo')
            text='Restore the previously undone edit'
        case default
            text=words(name)
        end select
    end function

    function step_values(args,key,unit) result(text)
        type(QJsonObject),intent(in) :: args
        character(*),intent(in) :: key,unit
        character(:),allocatable :: text,op,suffix
        type(QJsonArray) :: steps
        type(QJsonObject) :: item
        integer :: i

        text=''
        if(args%valueType(key)/=QJsonValue_Array)return
        steps=args%arrayValue(key)
        do i=0,min(steps%size(),4)-1
            item=steps%objectAt(i)
            op=words(item%stringValue('op','Handle'))
            text=text//line//op
            if(item%contains('name'))text=text//' '//item%stringValue('name')
            if(item%contains('axis'))text=text//' '//item%stringValue('axis')
            if(item%contains('value'))then
                suffix=''
                if(key=='steps'.and.op=='Move')suffix=' '//item%stringValue('unit',unit)
                if(op=='Rotate')suffix='°'
                if(op=='Scale')suffix='×'
                text=text//' '//value_text(item,'value')//suffix
            end if
            text=text//field(item,'handle','ID')//field(item,'offset')//field(item,'position')//field(item,'weight')// &
                field(item,'to')//field(item,'row')//field(item,'frame')//field(item,'dimensions')
            select case(op)
            case('Box','Rectangle')
                text=text//field(item,'values','Size')//field(item,'origin')
            case('Circle')
                text=text//field(item,'values','Radius')//field(item,'origin','Center')
            case('Extrude')
                text=text//field(item,'values','Vector')
            case default
                text=text//field(item,'values')
            end select
            call item%delete()
        end do
        if(steps%size()>4)text=text//line//'+'//integer_text(steps%size()-4)//' more steps'
        call steps%delete()
    end function

    function words(key) result(label)
        character(*),intent(in) :: key
        character(:),allocatable :: label
        integer :: i

        label=key
        if(key=='ior')label='IOR'
        if(len(key)==0)return
        do i=1,len(label)
            if(index('_.-',label(i:i))/=0)label(i:i)=' '
        end do
        i=index('abcdefghijklmnopqrstuvwxyz',label(1:1))
        if(i>0)label(1:1)=achar(64+i)
    end function

    function field(args,key,title) result(text)
        type(QJsonObject),intent(in) :: args
        character(*),intent(in) :: key
        character(*),optional,intent(in) :: title
        character(:),allocatable :: text

        text=''
        if(.not.args%contains(key))return
        text=words(key)
        if(present(title))text=title
        text=sep//text//' '//value_text(args,key)
    end function

    function dimension_text(input) result(text)
        type(QJsonObject),intent(in) :: input
        character(:),allocatable :: text
        if(input%contains('value'))then
            text=number_text(input%doubleValue('value'))
        else if(input%contains('expression'))then
            text=input%stringValue('expression')
        else if(input%valueType('parameter')==QJsonValue_String)then
            text=input%stringValue('parameter')
        else
            text='Parameter #'//integer_text(input%intValue('parameter'))
        end if
        if(input%contains('name'))text=input%stringValue('name')//' = '//text
    end function

    function value_text(args,key) result(text)
        type(QJsonObject),intent(in) :: args
        character(*),intent(in) :: key
        character(:),allocatable :: text
        type(QJsonArray) :: values
        type(QJsonObject) :: input
        integer :: i

        select case(args%valueType(key))
        case(QJsonValue_Object)
            text='Custom'
            if(key=='distance'.or.key=='angle_degrees')then
                input=args%objectValue(key)
                text=dimension_text(input)
                call input%delete()
            end if
        case(QJsonValue_String)
            text=args%stringValue(key)
        case(QJsonValue_Double)
            text=number_text(args%doubleValue(key))
        case(QJsonValue_Bool)
            text=trim(merge('Yes','No ',args%boolValue(key)))
        case(QJsonValue_Array)
            values=args%arrayValue(key)
            text=integer_text(values%size())
            if(key=='matrix')text='(custom)'
            if(key=='values'.and.values%size()>6)text=text//' entries'
            if(key=='dimensions')then
                text=''
                do i=0,values%size()-1
                    if(i>0)text=text//', '
                    input=values%objectAt(i)
                    text=text//dimension_text(input)
                    call input%delete()
                end do
            else if(values%size()>0.and.values%size()<=6)then
                if(all([(values%typeAt(i)==QJsonValue_Double,i=0,values%size()-1)]))then
                    text=''
                    do i=0,values%size()-1
                        if(i>0)text=text//', '
                        text=text//number_text(values%doubleAt(i))
                    end do
                end if
            end if
            call values%delete()
        case default
            text='Custom'
        end select
    end function
end module forcad_studio_mcp_effects
