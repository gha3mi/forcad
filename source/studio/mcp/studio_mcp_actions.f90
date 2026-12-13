! Typed editor actions shared by the local MCP bridge and the ForCAD Studio Assistant.
module studio_mcp_actions
    use, intrinsic :: iso_fortran_env, only: int64
    use qt, only: QApplication_activeModalWidget, QJsonArray, QJsonObject, QJsonValue_String, QWidget
    use studio_state, only: studio_t
    use studio_edit_history, only: document_undo_stamp, document_can_redo
    use studio_ui, only: invoke_command, workspace_command_context, set_workspace_units, copy_project_selection, paste_project_selection
    use studio_units, only: unitless, valid_unit_id
    use studio_mcp_arguments, only: only_fields, bounded_integer, mcp_coordinates,read_coordinates
    use studio_mcp_interfaces, only: preview_interfaces
    use studio_mcp_refinement, only: preview_refinement
    use studio_mcp_controls, only: preview_mcp_controls
    use studio_mcp_inspection, only: describe_probe,inspect_scene, query_closest_point, inspect_patch, inspect_assembly, measure_geometry, describe_selection, active_rank, &
        default_scene_page, max_scene_page
    use studio_mcp_construction, only: preview_model,build_model, construct_existing, build_curved_volume
    use studio_mcp_transforms, only: pattern_selected
    use studio_mcp_transforms, only: transform_scene, transform_selection,handle_deformation_request
    use studio_mcp_geometry_edits, only: edit_patch, copy_patch, rename_patch, delete_existing, assemble_patches, mesh_selection
    use studio_mcp_mesh, only: preview_mesh,inspect_mesh_quality
    use studio_mcp_view, only: select_object, set_material, set_visibility, set_probe, select_mesh_cell, inspect_view, set_camera, set_parameter_view, set_mesh_view, set_workspace
    use studio_mcp_exchange, only: import_mcp_file, export_mcp_file, open_mcp_project, save_mcp_project, new_mcp_project, &
        list_mcp_project_tabs, switch_mcp_project_tab, close_mcp_project_tab
    use studio_mcp_selection, only: set_selection, select_region
    use studio_command_registry, only: command_available, command_entry, direct_command, command_context, commands, command_index, search_commands, command_route_error, local_only
    use studio_assistant_guidance, only: studio_skill_index,studio_skill_text
    use studio_commands, only: deform_command,undo_patch_command, redo_patch_command, copy_geometry_command, paste_geometry_command
    use studio_knot_interaction, only: knot_edit_in_progress
    use studio_live_viewport, only: transform_dragging
    implicit none(type, external)
    private
    public :: execute_studio_mcp

contains

    subroutine execute_studio_mcp(s,tool,arguments,result)
        type(studio_t),intent(inout),target :: s
        character(*),intent(in) :: tool
        type(QJsonObject),intent(in) :: arguments
        type(QJsonObject),intent(out) :: result
        type(QWidget) :: modal
        character(:),allocatable :: error
        character(:),allocatable :: scope
        integer :: offset,limit,kind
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
            else if(.not.only_fields(arguments,'|offset|limit|scope|').or.offset<0.or.limit<1)then
                error='Supply a nonnegative offset and a page limit from 1 to 128.'
            else
                select case(scope)
                case('all','objects','assemblies','meshes','frames')
                    call inspect_scene(s,result,offset,limit,scope)
                case default
                    error='Choose all, objects, assemblies, meshes, frames or probe for scope.'
                end select
            end if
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
        case('inspect_mesh_quality')
            call inspect_mesh_quality(s,arguments,result,error)
        case('preview_mesh')
            call preview_mesh(s,arguments,result,error)
        case('measure')
            call measure_geometry(s,arguments,result,error)
        case('list_commands')
            if(only_fields(arguments,'|query|'))then
                call list_commands(s,arguments%stringValue('query'),result)
            else
                error='List commands accepts an optional search query.'
            end if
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
        call result%insert('ok',len(error)==0)
        if(len(error)>0)call result%insert('error',error)
    end subroutine execute_studio_mcp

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

    subroutine list_commands(s,query,result)
        type(studio_t),intent(in) :: s
        character(*),intent(in) :: query
        type(QJsonObject),intent(inout) :: result
        type(command_context) :: context
        type(QJsonArray) :: direct,operations
        type(QJsonObject) :: item
        type(command_entry) :: entry
        integer,allocatable :: indices(:)
        integer :: i

        direct=QJsonArray()
        operations=QJsonArray()
        if(.not.s%home_active)context=workspace_command_context(s)
        indices=search_commands(context,query)
        do i=1,size(indices)
            entry=commands(indices(i))
            if(entry%route==local_only)cycle
            if(s%home_active.and.entry%route/='new_project'.and.entry%route/='open_project')cycle
            item=QJsonObject()
            call item%insert('name',trim(entry%key))
            call item%insert('description',trim(entry%label))
            if(direct_command(entry))then
                call direct%append(item)
            else
                call item%insert('tool',trim(entry%route))
                if(len_trim(entry%op)>0)then
                    if(entry%route=='build_model')then
                        call item%insert('step_op',trim(entry%op))
                    else
                        call item%insert('op',trim(entry%op))
                    end if
                end if
                call operations%append(item)
            end if
            call item%delete()
        end do
        call result%insert('commands',direct)
        call result%insert('operations',operations)
        call direct%delete()
        call operations%delete()
    end subroutine list_commands

    subroutine execute_command(s,args,result,error)
        type(studio_t),intent(inout),target :: s
        type(QJsonObject),intent(in) :: args
        type(QJsonObject),intent(inout) :: result
        character(:),allocatable,intent(out) :: error
        type(QJsonObject) :: preview
        character(:),allocatable :: key
        integer :: command,i

        error='Execute requires a command listed by list_commands.'
        if(.not.only_fields(args,'|command|'))return
        key=args%stringValue('command')
        error=command_route_error(key)
        if(len(error)>0)return
        i=command_index(key)
        if(.not.command_available(commands(i),workspace_command_context(s)))then
            error='This command is unavailable for the current selection.'
            return
        end if
        command=commands(i)%id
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
            call invoke_command(s,command)
            error=''
        end select
        if(len(error)>0)return
        call result%insert('command',key)
        call result%insert('description',trim(commands(i)%label))
        call describe_selection(s,result)
        error=''
    end subroutine execute_command

    subroutine set_working_frame(s,args,result,error)
        use forcad, only: coordinate_frame
        use studio_coordinate_frames, only: frame_collection
        use studio_document, only: commit_working_frames
        use studio_mcp_arguments, only: frame_argument
        use studio_ui, only: sync_controls,refresh_probe_coordinates
        type(studio_t),intent(inout) :: s
        type(QJsonObject),intent(in) :: args
        type(QJsonObject),intent(inout) :: result
        character(:),allocatable,intent(out) :: error
        character(:),allocatable :: name
        type(coordinate_frame) :: placement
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
            if(.not.commit_working_frames(s%document,next,'Set working frame'))return
            call refresh_probe_coordinates(s)
            call sync_controls(s)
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
        character(8),parameter :: model_units(0:5)=[character(8)::'unitless','mm','cm','m','in','ft']
        character(4),parameter :: display_units(0:5)=[character(4)::'same','mm','cm','m','in','ft']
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

end module studio_mcp_actions
