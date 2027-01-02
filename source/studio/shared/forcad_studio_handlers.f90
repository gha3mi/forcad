submodule(forcad_studio_operations) forcad_studio_handlers
    use, intrinsic :: iso_fortran_env, only: int64
    use qt, only: QApplication_activeModalWidget, QJsonValue_String, QWidget
    use forcad_studio_scene,only: project_material_action
    use forcad_studio_edit_history, only: document_undo_stamp, document_can_redo
    use forcad_studio_ui, only: invoke_command, workspace_command_context, set_workspace_units, copy_project_selection, paste_project_selection
    use forcad_studio_units, only: unitless, valid_unit_id,model_units,display_units
    use forcad_studio_mcp_arguments, only: only_fields, bounded_integer, mcp_coordinates,read_coordinates
    use forcad_studio_mcp_interfaces, only: preview_interfaces
    use forcad_studio_mcp_refinement, only: preview_refinement
    use forcad_studio_mcp_controls, only: preview_mcp_controls
    use forcad_studio_mcp_design, only: inspect_design
    use forcad_studio_mcp_inspection, only: describe_probe,inspect_scene, query_closest_point, inspect_patch, inspect_assembly, measure_geometry, describe_selection, active_rank, &
        design_revision, &
        default_scene_page, max_scene_page
    use forcad_studio_mcp_construction, only: preview_model,build_model, construct_existing, build_curved_volume
    use forcad_studio_mcp_transforms, only: pattern_selected, transform_scene, transform_selection, handle_deformation_request
    use forcad_studio_mcp_edits, only: edit_patch, copy_patch, rename_patch, delete_existing, assemble_patches, mesh_selection
    use forcad_studio_mcp_fields, only: inspect_analysis, edit_set, set_field_view, probe_field, &
        inspect_simulation, validate_simulation, set_simulation
    use forcad_studio_mcp_mesh, only: preview_mesh,inspect_mesh_quality
    use forcad_studio_mcp_view, only: select_object, set_material, set_light_source, set_visibility, set_probe, select_mesh_cell, inspect_view, set_camera, set_parameter_view, set_mesh_view, set_workspace
    use forcad_studio_mcp_exchange, only: import_mcp_file, export_mcp_file, open_mcp_project, save_mcp_project, new_mcp_project, &
        list_mcp_project_tabs, switch_mcp_project_tab, close_mcp_project_tab
    use forcad_studio_mcp_selection, only: set_selection, select_region
    use forcad_studio_command_registry, only: command_context,search_commands,operation_records_edit,explicit_target_field
    use forcad_studio_ai_guidance, only: studio_skill_index,studio_skill_text
    use forcad_studio_commands, only: deform_command,undo_patch_command, redo_patch_command, copy_geometry_command, paste_geometry_command
    use forcad_studio_knot_interaction, only: knot_edit_in_progress
    use forcad_studio_live_viewport, only: transform_dragging
    implicit none(type, external)
contains

    module procedure validate_light_change
        ! Use the same command without a result to validate before approval.
        call set_light_source(s,args,error)
    end procedure

    module procedure prepare_operation
        type(QJsonObject) :: schema
        type(QJsonArray) :: catalog
        character(:),allocatable :: expected,actual
        integer :: i
        logical :: valid

        ! Both direct and reviewed requests pass here immediately before execution.
        ! Consume the envelope field before validating the operation's own arguments.
        if(args%contains('retry_of'))then
            error='Use only a positive retry_of returned by an earlier failed edit.'
            if(name/='execute'.and..not.operation_records_edit(name))return
            if(bounded_integer(args,'retry_of',1,huge(1))<1)return
            call args%remove('retry_of')
        end if
        ! A fresh view snapshot can report a revision change. Continuation
        ! pages still require exactly the same design as the first page.
        if(args%contains('if_revision').and.name/='inspect_view')then
            expected=args%stringValue('if_revision')
            actual=design_revision(s)
            error='The design revision is stale. Inspect the active design and verify the target IDs before editing.'
            if(len(expected)/=len(actual).or.expected/=actual)return
            call args%remove('if_revision')
        end if
        catalog=studio_mcp_catalog()
        schema=studio_mcp_tool_schema(catalog,name)
        valid=valid_input(args,schema,error)
        call schema%delete()
        if(valid.and.name=='execute')then
            i=command_index(args%stringValue('command'))
            error='Unknown Studio operation. Use list_commands to find an available action.'
            if(i>0)then
                associate(entry=>commands(i))
                    if(allowed(s,entry,args))then
                        call resolve_inputs(s,entry,catalog,name,args,error)
                    else
                        error='This operation is unavailable in the current workspace.'
                    end if
                end associate
            end if
        end if
        call catalog%delete()
        if(name=='set_simulation'.and.len(error)==0)call validate_simulation(s,args,error)
    end procedure prepare_operation

    logical function allowed(s,entry,args) result(available)
        type(studio_t),intent(in) :: s
        type(command_entry),intent(in) :: entry
        type(QJsonObject),intent(in) :: args
        type(QJsonObject) :: inputs
        type(command_context) :: context

        available=.false.
        if(entry%route==local_only)return
        if(s%home_active)then
            available=entry%route=='new_project'.or.entry%route=='open_project'
        else
            ! A named request with its own target uses the same schema and target
            ! checks as the underlying tool. The current selection is unrelated.
            inputs=args%objectValue('arguments')
            if(len_trim(explicit_target_field(entry))>0)available=inputs%contains(trim(explicit_target_field(entry)))
            if(entry%route=='measure'.and.inputs%contains('vertices'))available=.true.
            if(.not.available)then
                context=workspace_command_context(s)
                if(entry%route=='set_material')context%project_appearance=project_material_action(inputs%stringValue('action'))
                available=command_available(entry,context)
            end if
            call inputs%delete()
        end if
    end function allowed

    module procedure activate_command
        type(QJsonObject) :: request,response
        integer :: i

        i=command_index(id)
        if(present(arguments).or.present(result))then
            request=QJsonObject()
            if(i>0)call request%insert('command',trim(commands(i)%key))
            if(present(arguments))call request%insert('arguments',arguments)
            call execute_operation(s,'execute',request,response)
            call request%delete()
            if(present(result))then
                result=response
            else
                if(.not.response%boolValue('ok'))call s%status%showMessage(response%stringValue('error'),5000,warning=.true.)
                call response%delete()
            end if
            return
        end if
        if(i>0.and..not.s%home_active)then
            if(.not.command_available(commands(i),workspace_command_context(s)))then
                call s%status%showMessage('Unavailable for the current selection · '//trim(commands(i)%label),3500)
                return
            end if
        end if
        call invoke_command(s,id)
    end procedure activate_command

    logical function switch_enabled(s,id) result(enabled)
        use forcad_studio_interface_display,only: show_continuity,show_issues
        use forcad_studio_ai,only: studio_assistant_is_visible
        use forcad_studio_commands,only: geometry_edges_command,auto_fps_command,direct_nurbs_command,world_grid_command,physical_knots_command, &
            shaded_layer_command,wireframe_layer_command,control_net_layer_command,viewport_layer_base,viewport_layer_count, &
            mesh_shaded_command,geometry_display_command,meshes_display_command,render_display_command,mesh_pick_command,interface_guides_command,interface_issues_command, &
            patch_colors_command,parameter_grid_command,basis_support_command,basis_legend_command,basis_probe_command, &
            canvas_command,fullscreen_command,toggle_panel_command_base,toggle_assistant_command
        type(studio_t),intent(in) :: s
        integer,intent(in) :: id

        select case(id)
        case(geometry_edges_command)
            enabled=s%geometry_edges
        case(direct_nurbs_command)
            enabled=s%options%nurbs()
        case(auto_fps_command)
            enabled=s%viewport_quality%auto_fps
        case(world_grid_command)
            enabled=s%world_grid
        case(physical_knots_command)
            enabled=s%physical_knots
        case(shaded_layer_command,wireframe_layer_command)
            enabled=s%layers(id-shaded_layer_command+1)
        case(control_net_layer_command)
            enabled=s%layers(3)
        case(viewport_layer_base:viewport_layer_base+viewport_layer_count-1)
            enabled=s%layers(id-viewport_layer_base+1)
        case(mesh_shaded_command)
            enabled=s%mesh_shaded
        case(geometry_display_command)
            enabled=s%display%geometry
        case(meshes_display_command)
            enabled=s%display%meshes
        case(render_display_command)
            enabled=s%display%render
        case(mesh_pick_command)
            enabled=s%mesh_pick
        case(interface_guides_command)
            enabled=s%join_view%mode==show_continuity
        case(interface_issues_command)
            enabled=s%join_view%mode==show_issues
        case(patch_colors_command)
            enabled=s%join_view%colors
        case(parameter_grid_command)
            enabled=s%domain_layers(1)
        case(basis_support_command)
            enabled=s%domain_layers(4)
        case(basis_legend_command)
            enabled=s%basis_legend
        case(basis_probe_command)
            enabled=s%basis_probe_guide
        case(canvas_command)
            enabled=s%canvas_only
        case(fullscreen_command)
            enabled=s%window%boolProperty('fullScreen')
        case(toggle_panel_command_base+1:toggle_panel_command_base+8)
            enabled=s%panels(id-toggle_panel_command_base)%isVisible()
        case(inspector_section_command_base+1:inspector_section_command_base+2)
            enabled=s%inspector%headers(id-inspector_section_command_base)%isChecked()
        case(toggle_assistant_command)
            enabled=studio_assistant_is_visible(s).and..not.s%canvas_only
        case default
            enabled=.false.
        end select
    end function switch_enabled

    module procedure dispatch_operation
        type(QWidget) :: modal
        character(:),allocatable :: error
        character(:),allocatable :: scope
        integer :: offset,limit,kind,mesh_id
        type(mcp_coordinates) :: coordinates

        result=QJsonObject()
        error=''
        select case(tool)
        case('inspect')
            offset=bounded_integer(arguments,'offset',0,huge(0),fallback=0)
            limit=bounded_integer(arguments,'limit',1,max_scene_page,fallback=default_scene_page)
            scope='all'
            if(arguments%contains('scope'))scope=arguments%stringValue('scope')
            if(scope=='probe')then
                kind=active_rank(s)
                error='Select a patch before inspecting its probe.'
                if(kind>0)then
                    error='Probe inspection accepts frame, working_frame and unit.'
                    if(only_fields(arguments,'|scope|frame|working_frame|unit|'))then
                        call read_coordinates(arguments,s%document%frames,s%document%model_unit,coordinates,error)
                        if(len(error)==0)call describe_probe(s,kind,result,arguments,coordinates)
                    end if
                end if
            else if(scope=='mesh_parts')then
                mesh_id=bounded_integer(arguments,'mesh_id',1,s%document%mesh_count())
                error='Supply a valid mesh_id and an optional offset and limit to read mesh parts.'
                if(.not.s%home_active.and.mesh_id>0.and.offset>=0.and.limit>0.and. &
                    only_fields(arguments,'|offset|limit|scope|mesh_id|'))then
                    call inspect_scene(s,result,offset,limit,scope,mesh_id)
                    error=''
                end if
            else if(scope=='summary'.and.arguments%size()/=1)then
                error='Summary only returns counts. Choose a collection before paging.'
            else if(.not.only_fields(arguments,'|offset|limit|scope|').or.offset<0.or.limit<1)then
                error='Supply a nonnegative offset and a page limit from 1 to 128.'
            else
                select case(scope)
                case('summary','all','objects','assemblies','meshes','selection','frames','materials')
                    call inspect_scene(s,result,offset,limit,scope)
                case default
                    error='Choose summary, all, objects, assemblies, meshes, mesh_parts, selection, frames, materials or probe for scope.'
                end select
            end if
        case('inspect_design')
            call inspect_design(s,arguments,result,error)
        case('closest_point')
            call query_closest_point(s,arguments,result,error)
        case('inspect_patch')
            call inspect_patch(s,arguments,result,error)
        case('preview_interfaces')
            call preview_interfaces(s,arguments,result,error)
        case('inspect_assembly')
            call inspect_assembly(s,arguments,result,error)
        case('inspect_view')
            call inspect_view(s,arguments,result,error)
        case('list_project_tabs')
            call list_mcp_project_tabs(s,arguments,result,error)
        case('preview_refinement')
            call preview_refinement(s,arguments,result,error)
        case('preview_controls')
            call preview_mcp_controls(s,arguments,result,error)
        case('inspect_lattice')
            call handle_deformation_request(s,arguments,result,error,.true.)
        case('inspect_simulation')
            call inspect_simulation(s,result)
        case('inspect_sets','inspect_fields')
            call inspect_analysis(s,tool,arguments,result,error)
        case('probe_field')
            call probe_field(s,arguments,result,error)
        case('inspect_mesh_quality')
            call inspect_mesh_quality(s,arguments,result,error)
        case('preview_mesh')
            call preview_mesh(s,arguments,result,error)
        case('measure')
            call measure_geometry(s,arguments,result,error)
        case('list_commands')
            call list_commands(s,arguments,result)
        case('studio_skill')
            call read_studio_skill(arguments,result,error)
        case default
            modal=QApplication_activeModalWidget()
            if(.not.modal%isNull().or.s%updating.or.s%dragging.or.s%control_dragging.or. &
                s%deformation%drag.or.transform_dragging(s).or.knot_edit_in_progress(s))then
                error='ForCAD Studio is handling an active edit or dialog. Finish it before issuing a command.'
            else if(allocated(s%deformation%draft).and.tool/='set_camera'.and.tool/='deform_selection')then
                error='Apply or cancel the lattice edit in the viewport before starting another edit.'
            else if(s%home_active.and.tool/='new_project'.and.tool/='open_project'.and.tool/='save_project'.and. &
                tool/='switch_project_tab'.and.tool/='close_project_tab')then
                error='Open or create a ForCAD Studio project before issuing a command.'
            else
                select case(tool)
                case('execute')
                    call execute_command(s,arguments,result,error)
                case('select')
                    call select_object(s,arguments,result,error)
                case('set_selection')
                    call set_selection(s,arguments,result,error)
                case('select_region')
                    call select_region(s,arguments,result,error)
                case('transform_scene')
                    call transform_scene(s,arguments,result,error)
                case('deform_selection')
                    call handle_deformation_request(s,arguments,result,error,.false.)
                case('pattern_selection')
                    call pattern_selected(s,arguments,result,error)
                case('transform_selection')
                    call transform_selection(s,arguments,result,error)
                case('preview_model')
                    call preview_model(s,arguments,result,error)
                case('build_model')
                    call build_model(s,arguments,result,error)
                case('construct')
                    call construct_existing(s,arguments,result,error)
                case('delete')
                    call delete_existing(s,arguments,result,error)
                case('build_curved_volume')
                    call build_curved_volume(s,arguments,result,error)
                case('mesh')
                    call mesh_selection(s,arguments,result,error)
                case('set_light_source')
                    call set_light_source(s,arguments,error,result)
                case('set_material')
                    call set_material(s,arguments,result,error)
                case('set_visibility')
                    call set_visibility(s,arguments,result,error)
                case('rename_patch')
                    call rename_patch(s,arguments,result,error)
                case('set_probe')
                    call set_probe(s,arguments,result,error)
                case('set_camera')
                    call set_camera(s,arguments,result,error)
                case('set_parameter_view')
                    call set_parameter_view(s,arguments,result,error)
                case('set_workspace')
                    call set_workspace(s,arguments,result,error)
                case('set_working_frame')
                    call set_working_frame(s,arguments,result,error)
                case('set_project_units')
                    call set_project_units(s,arguments,result,error)
                case('edit_set')
                    call edit_set(s,arguments,result,error)
                case('set_simulation')
                    call set_simulation(s,arguments,result,error)
                case('set_field_view')
                    call set_field_view(s,arguments,result,error)
                case('set_mesh_view')
                    call set_mesh_view(s,arguments,result,error)
                case('pick_mesh_cell')
                    call select_mesh_cell(s,arguments,result,error)
                case('import_file')
                    call import_mcp_file(s,arguments,result,error)
                case('new_project')
                    call new_mcp_project(s,arguments,result,error)
                case('save_project')
                    call save_mcp_project(s,arguments,result,error)
                case('open_project')
                    call open_mcp_project(s,arguments,result,error)
                case('switch_project_tab')
                    call switch_mcp_project_tab(s,arguments,result,error)
                case('close_project_tab')
                    call close_mcp_project_tab(s,arguments,result,error)
                case('export_file')
                    call export_mcp_file(s,arguments,result,error)
                case('copy_patch')
                    call copy_patch(s,arguments,result,error)
                case('edit_patch')
                    call edit_patch(s,arguments,result,error)
                case('assemble')
                    call assemble_patches(s,arguments,result,error)
                case('undo')
                    call undo(s,arguments,result,error)
                case('redo')
                    call redo(s,arguments,result,error)
                case default
                    error='Unknown ForCAD Studio tool.'
                end select
            end if
        end select
        if(len(error)==0.and..not.result%contains('design_revision'))call result%insert('design_revision',design_revision(s))
        call result%insert('ok',len(error)==0)
        if(len(error)>0)call result%insert('error',error)
    end procedure dispatch_operation

    subroutine read_studio_skill(args,result,error)
        type(QJsonObject),intent(in) :: args
        type(QJsonObject),intent(inout) :: result
        character(:),allocatable,intent(out) :: error
        type(QJsonArray) :: skills
        character(:),allocatable :: id,markdown

        error=''
        if(args%isEmpty())then
            skills=studio_skill_index()
            call result%insert('skills',skills)
            call skills%delete()
            return
        end if
        error='Supply a nonempty skill id, or an empty object to list packaged skills.'
        if(.not.only_fields(args,'|id|').or.args%valueType('id')/=QJsonValue_String)return
        id=args%stringValue('id')
        if(len(id)==0.or.len_trim(id)/=len(id))return
        markdown=studio_skill_text(id)
        error='Unknown or unavailable ForCAD Studio skill ID. Call studio_skill with no arguments to list skills.'
        if(len(markdown)==0)return
        error=''
        call result%insert('id',id)
        call result%insert('markdown',markdown)
    end subroutine read_studio_skill

    subroutine list_commands(s,args,result)
        type(studio_t),intent(in) :: s
        type(QJsonObject),intent(in) :: args
        type(QJsonObject),intent(inout) :: result
        type(command_context) :: context
        type(QJsonArray) :: list,catalog
        type(QJsonObject) :: item,schema
        integer,allocatable :: indices(:)
        integer :: i
        logical :: details

        list=QJsonArray()
        details=args%boolValue('include_schema',.false.)
        if(details)catalog=studio_mcp_catalog()
        if(.not.s%home_active)then
            context=workspace_command_context(s)
            context%project_appearance=.true.
        end if
        indices=search_commands(context,args%stringValue('query'),assistant=.true.)
        do i=1,size(indices)
            associate(entry=>commands(indices(i)))
                if(s%home_active.and.entry%route/='new_project'.and.entry%route/='open_project')cycle
                item=QJsonObject()
                call item%insert('name',trim(entry%key))
                call item%insert('description',trim(entry%label))
                if(len_trim(explicit_target_field(entry))>0)then
                    call item%insert('target_field',trim(explicit_target_field(entry)))
                    call item%insert('requires_explicit_target',.not.command_available(entry,context))
                end if
                if(entry%switch)call item%insert('enabled',switch_enabled(s,entry%id))
                if(details)then
                    schema=command_input_schema(catalog,entry,require_target=.not.command_available(entry,context))
                    call item%insert('inputSchema',schema)
                    call schema%delete()
                    call item%insert('requires_review',operation_needs_approval(entry%route))
                    call item%insert('undoable',command_records_edit(entry))
                end if
                call list%append(item)
                call item%delete()
            end associate
        end do
        call result%insert('commands',list)
        call list%delete()
        if(details)call catalog%delete()
    end subroutine list_commands

    subroutine execute_command(s,args,result,error)
        type(studio_t),intent(inout),target :: s
        type(QJsonObject),intent(in) :: args
        type(QJsonObject),intent(inout) :: result
        character(:),allocatable,intent(out) :: error
        type(QJsonObject) :: preview,inputs
        integer :: command,i
        integer(int64) :: before
        logical :: previous,enabled,current,records

        error='Use an available action from list_commands.'
        i=command_index(args%stringValue('command'))
        if(i==0)return
        if(.not.direct_command(commands(i)))return
        command=commands(i)%id
        error=''
        if(commands(i)%switch)then
            inputs=args%objectValue('arguments')
            previous=switch_enabled(s,command)
            enabled=inputs%boolValue('enabled',.not.previous)
            call inputs%delete()
            if(enabled.neqv.previous)call invoke_command(s,command)
            current=switch_enabled(s,command)
            call result%insert('enabled',current)
            call result%insert('changed',previous.neqv.current)
            if(current.neqv.enabled)error='Could not set the requested state in this workspace.'
        else
            records=command_records_edit(commands(i))
            if(records)before=document_undo_stamp(s%document)
            select case(command)
            case(deform_command)
                preview=QJsonObject()
                call preview%insert('mode','preview')
                call handle_deformation_request(s,preview,result,error,.false.)
                call preview%delete()
            case(copy_geometry_command)
                call copy_project_selection(s,error)
            case(paste_geometry_command)
                call paste_project_selection(s,error,same_folder=.true.)
            case default
                call invoke_command(s,command,error)
            end select
            if(records)call result%insert('changed',document_undo_stamp(s%document)/=before)
        end if
        if(len(error)>0)return
        call result%insert('command',trim(commands(i)%key))
        call result%insert('description',trim(commands(i)%label))
        call describe_selection(s,result)
    end subroutine execute_command

    subroutine set_working_frame(s,args,result,error)
        use forcad_core, only: frame_t => frame
        use forcad_studio_coordinate_frames, only: frame_collection
        use forcad_studio_mcp_arguments, only: frame_argument
        use forcad_studio_ui, only: sync_controls,refresh_probe_coordinates,reset_transform_values
        type(studio_t),intent(inout) :: s
        type(QJsonObject),intent(in) :: args
        type(QJsonObject),intent(inout) :: result
        character(:),allocatable,intent(out) :: error
        character(:),allocatable :: name
        type(frame_t) :: placement
        type(frame_collection) :: next
        integer :: index
        error='Supply an existing frame name, or a new name and frame definition.'
        if(.not.only_fields(args,'|name|definition|').or.args%valueType('name')/=QJsonValue_String)return
        name=args%stringValue('name')
        next=s%document%frames
        if(args%contains('definition'))then
            if(.not.frame_argument(args,'definition',next,placement))return
            error='Choose a unique frame name and two nonparallel directions.'
            if(.not.next%append(name,placement))return
        else
            index=next%index_of(name)
            if(index<0)return
            next%active=index
        end if
        if(.not.next%equivalent(s%document%frames))then
            error='Could not save frame Undo history.'
            if(args%contains('definition'))then
                if(.not.s%document%commit_frames(next,'Set working frame'))return
            else
                if(.not.s%document%activate_frame(next%active))return
            end if
            call refresh_probe_coordinates(s)
            call sync_controls(s)
            call reset_transform_values(s)
            call s%surface%update()
        end if
        call result%insert('working_frame',next%name_at(next%active))
        error=''
    end subroutine set_working_frame

    subroutine set_project_units(s,args,result,error)
        type(studio_t),intent(inout) :: s
        type(QJsonObject),intent(in) :: args
        type(QJsonObject),intent(inout) :: result
        character(:),allocatable,intent(out) :: error
        integer :: model,display

        error='Set model units, display units, or both.'
        if(args%isEmpty().or..not.only_fields(args,'|model|display|'))return
        model=s%document%model_unit
        display=s%document%display_unit
        if(args%contains('model'))then
            error='Choose unitless, mm, cm, m, in or ft for the model unit.'
            if(args%valueType('model')/=QJsonValue_String)return
            model=findloc(model_units,args%stringValue('model'),dim=1)-1
            if(.not.valid_unit_id(model))return
        end if
        if(args%contains('display'))then
            error='Choose same, mm, cm, m, in or ft for the display unit.'
            if(args%valueType('display')/=QJsonValue_String)return
            display=findloc(display_units,args%stringValue('display'),dim=1)-1
            if(.not.valid_unit_id(display))return
            if(model==unitless.and.display/=unitless)then
                error='A unitless project uses the model unit for display.'
                return
            end if
        end if
        if(model==unitless)display=unitless
        call set_workspace_units(s,model,display,error)
        if(len(error)>0)return
        call result%insert('model_unit',trim(model_units(model)))
        call result%insert('display_unit',trim(display_units(display)))
        error=''
    end subroutine set_project_units

    subroutine undo(s,args,result,error)
        type(studio_t),intent(inout),target :: s
        type(QJsonObject),intent(in) :: args
        type(QJsonObject),intent(inout) :: result
        character(:),allocatable,intent(out) :: error
        integer(int64) :: previous

        error='Undo takes an empty object.'
        if(.not.args%isEmpty())return
        previous=document_undo_stamp(s%document)
        error='There is no undoable edit.'
        if(previous==0_int64)return
        call invoke_command(s,undo_patch_command)
        error='ForCAD Studio could not undo the latest edit.'
        if(document_undo_stamp(s%document)==previous)return
        call result%insert('undo_available',document_undo_stamp(s%document)>0_int64)
        call result%insert('redo_available',document_can_redo(s%document))
        call describe_selection(s,result)
        error=''
    end subroutine undo

    subroutine redo(s,args,result,error)
        type(studio_t),intent(inout),target :: s
        type(QJsonObject),intent(in) :: args
        type(QJsonObject),intent(inout) :: result
        character(:),allocatable,intent(out) :: error
        integer(int64) :: previous

        error='Redo takes an empty object.'
        if(.not.args%isEmpty())return
        error='There is no redoable edit.'
        if(.not.document_can_redo(s%document))return
        previous=document_undo_stamp(s%document)
        call invoke_command(s,redo_patch_command)
        error='ForCAD Studio could not redo the latest edit.'
        if(document_undo_stamp(s%document)==previous)return
        call result%insert('undo_available',document_undo_stamp(s%document)>0_int64)
        call result%insert('redo_available',document_can_redo(s%document))
        call describe_selection(s,result)
        error=''
    end subroutine redo

end submodule forcad_studio_handlers
