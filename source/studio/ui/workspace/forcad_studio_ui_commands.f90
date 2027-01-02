submodule(forcad_studio_ui) forcad_studio_ui_commands
    use forcad_studio_view_controls, only: open_view_options,set_direct_nurbs
    use forcad_studio_quality_controls, only: open_sampling
    use forcad_studio_project_view, only: viewport_settings
    use forcad_studio_commands, only: interaction_options_command, appearance_options_command, snap_options_command, &
        lighting_output_command, sampling_command, direct_nurbs_command, &
        camera_lens_command, frame_choice_command, frame_create_command, frame_align_command, frame_normal_command, &
        fill_surface_command, fillet_command, chamfer_command, mirror_command, circular_pattern_command, fill_volume_command, &
        about_command, studio_samples, inspect_design_command, edit_dimension_command, deform_command
    use, intrinsic :: iso_c_binding, only: c_int
    use forcad_studio_camera_controls, only: toggle_camera_bar
    use forcad_studio_viewport_deform, only: close_deformation_controls
    use forcad_studio_ruler_extract,only: start_ruler_extract,cancel_ruler_extract
    use forcad_studio_parameter_editor, only: focus_exact_input
    use forcad_studio_knot_interaction, only: focus_knot_inputs
    use forcad_studio_canvas_create, only: start_canvas_construction,cancel_canvas_construction
    use qt, only: QTemporaryDir
    use forcad_studio_platform_files, only: last_path_separator,open_directory,current_directory, &
        publish_file,close_file
    use forcad_studio_storage_paths, only: studio_project_directory, studio_sample_path
    use forcad_studio_selection, only: selection_set_t
    use forcad_studio_viewport_camera, only: look_normal_to_frame,camera_projection,grid_plane_names,clear_fit_bounds
    use forcad_studio_boundary_controls, only: begin_boundary_fill
    use forcad_studio_theme, only: confirm_dialog
    use forcad_studio_help_dialog, only: show_interaction_guide, show_about_dialog
    implicit none(type, external)
contains

    subroutine assistant_result_action(s,action,targets)
        type(studio_t),intent(inout),target :: s
        character(*),intent(in) :: action
        type(selection_target_t),intent(in) :: targets(:)
        logical :: changed

        if(s%control_dragging.or.s%tool%command/=0.or.s%mesh_tool%active.or.allocated(s%deformation%draft))then
            call s%status%showMessage('Finish the active tool first.',3500)
            return
        end if
        if(action=='Undo')then
            call invoke_command(s,undo_patch_command)
            return
        end if
        if(size(targets)==0)return
        if(action=='Show mesh'.or.action=='Inspect')then
            if(targets(1)%category/=selection_mesh)return
            if(.not.s%document%mesh_valid(targets(1)%id))return
            if(.not.s%display%meshes)call invoke_command(s,meshes_display_command)
            if(.not.s%document%meshes(targets(1)%id)%visible)then
                call set_mesh_visibility(s,targets(1)%id,.true.,changed)
                if(.not.changed)return
            end if
        end if
        call apply_workspace_selection_batch(s,targets,selection_replace)
        select case(action)
        case('Show joins')
            if(.not.s%display%geometry)call invoke_command(s,geometry_display_command)
            if(s%join_view%mode/=show_continuity)call invoke_command(s,interface_guides_command)
        case('Inspect')
            if(.not.s%mesh_pick)call invoke_command(s,mesh_pick_command)
        case default
            return
        end select
    end subroutine assistant_result_action

    module procedure open_studio_sample
        character(:),allocatable :: path
        integer :: i

        i=findloc(studio_samples%command,command,dim=1)
        if(i==0)then
            error='Unknown Studio sample.'
            return
        end if
        associate(sample=>studio_samples(i))
            path=studio_sample_path(trim(sample%key)//'.fcad')
            if(len(path)==0)then
                error=trim(sample%title)//' sample is unavailable.'
                return
            end if
            call open_project_tab(s,path,error,sample_title=trim(sample%title))
        end associate
    end procedure open_studio_sample

    subroutine save_workspace_screenshot(s)
        use forcad_studio_progressive, only: output_active,save_output
        type(studio_t),intent(inout) :: s
        character(*),parameter :: staging_prefix='.capture-'
        type(QTemporaryDir) :: staging
        character(:),allocatable :: folder,path,leaf,staging_path
        character(8) :: date
        character(4) :: extension
        character(10) :: time
        integer(c_int) :: parent,closed
        logical :: saved

        if(.not.allocated(s%document%project_directory))then
            folder=choose_project_folder(s%window)
            if(len(folder)==0)return
            call s%document%set_directory(folder)
            call sync_studio_assistant(s)
        end if
        folder=studio_project_directory(s%document%project_directory,'screenshots')
        if(len(folder)==0)then
            call s%status%showMessage('Could not open the project screenshot folder',6500,warning=.true.)
            return
        end if
        parent=open_directory(current_directory,folder)
        if(parent<0)then
            call s%status%showMessage('Could not open the project screenshot folder',6500,warning=.true.,detail=folder)
            return
        end if
        staging=QTemporaryDir(folder//'/'//staging_prefix//'XXXXXX')
        saved=.false.
        if(staging%isValid())then
            extension='.png'
            if(output_active(s))then
                if(s%widgets%ribbon%trace_hdr%isChecked())extension='.hdr'
            end if
            path=staging%filePath('Screenshot'//extension)
            staging_path=staging%path()
            call date_and_time(date,time)
            leaf='Screenshot-'//date//'-'//time(:6)//'-'//staging_path(last_path_separator(staging_path)+len(staging_prefix)+1:)//extension
            if(extension=='.hdr')then
                saved=save_output(s,path,linear=.true.)
            else
                saved=capture_workspace(s,path)
            end if
            if(saved)saved=publish_file(path,parent,leaf,0_c_int)==0
        end if
        call staging%delete()
        closed=close_file(parent)
        if(saved)then
            call s%status%showMessage('Screenshot saved · '//leaf,5000,detail=folder//'/'//leaf)
        else
            call s%status%showMessage('Could not save screenshot',6500,warning=.true.,detail=folder)
        end if
    end subroutine save_workspace_screenshot

    module procedure invoke_command
        use forcad_studio_operations,only: activate_command
        use forcad_studio_command_registry,only: commands,command_index
        use forcad_studio_commands,only: simulation_run_command,simulation_status_command,simulation_accept_command
        use forcad_studio_simulation,only: simulation_action,simulation_status
        use forcad_studio_diagnostics,only: show_studio_diagnostic
        use fordebug,only: debug
        character(len=:),allocatable::text
        integer::i,result,axis
        integer(int64) :: selected_multipatch_stamp
        type(debug) :: issue
        type(selection_target_t) :: focused
        type(selection_set_t) :: saved_selection
        logical::visible,changed,was_updating

        if(present(failure))failure=''
        if(associated(s%study_worker))then
            if(present(failure))failure='Wait for the parameter study to finish.'
            return
        end if
        ! Solver commands use the registered source, independent of selection and active field view.
        if(command>=simulation_run_command.and.command<=simulation_status_command)then
            if(command/=simulation_status_command)then
                i=command_index(command)
                call simulation_action(s,trim(commands(i)%op),issue)
                if(.not.issue%ok)then
                    if(present(failure))failure=trim(issue%get_message())
                    call show_studio_diagnostic(s,issue,5000)
                    return
                end if
            end if
            if(command==simulation_accept_command)call refresh_inspector(s)
            call s%status%showMessage(simulation_status(s),3500)
            return
        end if
        if(command/=grid_spacing_command.and..not.s%widgets%grid_input%isNull())then
            if(s%widgets%grid_input%isVisible())call hide_grid_input(s)
        end if
        if(s%tool%command/=0.or.s%strip%editing())then
            select case(command)
            case(isometric_view_command,front_view_command,top_view_command,back_view_command,bottom_view_command,left_view_command,right_view_command, &
                 frame_normal_command,fit_scene_command,fit_around_panels_command,fit_selection_command,zoom_in_command,zoom_out_command, &
                 snap_command,snap_off_command:snap_closest_command,snap_grid_command,grid_spacing_command,world_grid_command, &
                 geometry_display_command,meshes_display_command,render_display_command,geometry_edges_command,direct_nurbs_command, &
                 shaded_layer_command,wireframe_layer_command,control_net_layer_command,physical_knots_command,mesh_shaded_command, &
                 viewport_layer_base:viewport_layer_base+viewport_layer_count-1)
                continue
            case default
                if(s%tool%command/=0)call cancel_canvas_construction(s)
                ! The material bar edits immediately and tracks the selected target through history.
                if(.not.(s%material%active.and.any(command==[undo_patch_command,redo_patch_command])))call s%strip%dismiss_editor()
            end select
        end if
        if(any(studio_samples%command==command))then
            call open_studio_sample(s,command,text)
            if(len(text)>0)call s%status%showMessage(text,6500,warning=.true.)
            return
        end if
        if(s%selection%is_set())then
            if(s%selection%count()/=1)then
                select case(command)
                case(edit_controls_command,insert_knot_command,remove_knot_command,edit_knot_values_command, &
                    edit_interval_command,edit_interval_axis_base+1:edit_interval_axis_base+3,apply_interval_command, &
                    elevate_degree_command,reduce_degree_command, &
                    refine_command,bezier_command,fit_bspline_command,fit_nurbs_command,sketch_edge_command, &
                    split_patch_command,extract_patch_command,reverse_patch_command,extract_section_command,extract_face_command,extract_edge_command, &
                    project_rename_command, &
                    project_duplicate_command,edit_multipatch_command,validate_multipatch_command,interface_guides_command,patch_colors_command,interface_issues_command, &
                    remove_multipatch_command,insert_assembly_knot_command,elevate_assembly_degree_command, &
                    export_iges_command,export_vtk_command)
                    text='Select one active item for this edit'
                    if(present(failure))failure=text
                    call s%status%showMessage(text,3500)
                    return
                case default
                    continue
                end select
            end if
        end if
        select case(command)
        case(translate_geometry_command:affine_geometry_command,transform_command,transform_exact_base+1:transform_exact_base+3)
            if(.not.transform_gizmo_available(s,numeric=.true.))then
                text='Choose independent patches of one dimension or one validated multipatch.'
                if(present(failure))failure=text
                call s%status%showMessage(text,3500)
                return
            end if
        case default
            continue
        end select
        ! A contextual editor takes the place of the previous live tool.
        select case(command)
        case(interaction_options_command,appearance_options_command,snap_options_command,sampling_command,lighting_output_command, &
             mesh_sets_command,field_view_command,field_probe_command, &
             camera_lens_command,lighting_command,add_patch_command,frame_align_command,frame_create_command,affine_geometry_command,units_command,color_command,fill_surface_command:fill_volume_command, &
             elevate_degree_command,reduce_degree_command,refine_command,insert_assembly_knot_command,elevate_assembly_degree_command)
            if(s%canvas_only)call toggle_canvas(s)
            if(s%mesh_tool%active)call close_mesh_sizing(s)
            if(s%transform_mode>0)call on_transform_exit(s)
            if(allocated(s%deformation%draft))call close_deformation_controls(s)
        case default
            continue
        end select
        if(s%canvas_only)then
            select case(command)
            case(restore_layout_command,show_knots_command,show_basis_command,show_inspector_command, &
                 inspect_design_command,edit_dimension_command, &
                 toggle_parameter_panels_command,toggle_patch_inspection_command,show_assistant_command,inspect_patch_command, &
                 domain_details_command,domain_probe_command,edit_interval_command,edit_interval_axis_base+1:edit_interval_axis_base+3, &
                 insert_knot_command,remove_knot_command,split_patch_command,extract_patch_command,extract_section_command, &
                 translate_geometry_command:affine_geometry_command-1,transform_command,transform_exact_base+1:transform_exact_base+3,grid_spacing_command)
                call toggle_canvas(s)
                if(command==toggle_parameter_panels_command.and..not.s%focused_surface)return
            case default
                continue
            end select
        end if
        if(s%selected_multipatch>0)then
            select case(command)
            case(22,25,27,30:42,50:51,show_knots_command,show_basis_command, &
                 toggle_panel_command_base+5:toggle_panel_command_base+6, &
                 toggle_patch_inspection_command, &
                 domain_details_command,domain_probe_command,domain_reset_command,basis_functions_command,basis_derivative_command, &
                 elevate_degree_command,reduce_degree_command,edit_knot_values_command,edit_interval_command, &
                 refine_command,apply_interval_command,domain_zoom_out_command,domain_zoom_in_command, &
                 split_patch_command,extract_patch_command,reverse_patch_command,extract_section_command,extract_face_command,extract_edge_command, &
                 domain_select_command:domain_split_command, &
                 200:202,inspect_patch_command,basis_legend_command,basis_probe_command)
                call s%status%showMessage('Select a member to inspect or edit its parameters',3500)
                return
            case default
                continue
            end select
        end if
        select case(command)
        case(reset_controls_command,reset_presentation_command)
            axis=s%entity_kind
            if(s%selection%is_set())then
                saved_selection=s%selection
            else
                call saved_selection%replace(primary_workspace_target(s))
            end if
            call cancel_area_drag(s)
            call reset_domain_view(s)
            if (command == reset_presentation_command) then
                ! Reset personal controls too. Opening a document preserves these fields.
                block
                    type(viewport_settings) :: defaults
                    s%viewport_settings = defaults
                end block
            end if
            call initialize_state(s)
            s%entity_kind=axis
            s%selected_multipatch=0
            do i=1,size(s%inspector%headers)
                call s%inspector%headers(i)%setChecked(i==1)
                call update_inspector_section(s%inspector,i)
            end do
            if(saved_selection%is_set())call apply_workspace_selection_batch(s,saved_selection%items(),selection_replace)
            if(command==reset_presentation_command)then
                if(s%remember_workspace)call clear_preferences()
                call restore_workspace_layout(s)
                call s%status%showMessage('Workspace reset to presentation defaults',4000)
            else
                call s%status%showMessage('Workspace controls reset',3000)
            end if
        case(screenshot_command)
            call save_workspace_screenshot(s)
        case(home_command)
            call show_home(s)
            return
        case(resume_project_command)
            call enter_workspace(s,.false.)
            if(s%resume_assistant)call invoke_command(s,show_assistant_command)
            call s%surface%setFocus()
            call show_ready(s)
            return
        case(new_project_command)
            text=choose_project_folder(s%window)
            if(len(text)==0)return
            call start_project_tab(s)
            call new_studio_project(s,text)
            return
        case(open_project_command)
            call choose_project(s)
            return
        case(close_project_tab_command)
            call close_active_project_tab(s)
            return
        case(import_project_command)
            call run_project_import(s)
            return
        case(copy_geometry_command)
            call copy_project_selection(s)
            return
        case(paste_geometry_command)
            call paste_project_selection(s)
            return
        case(save_project_command,save_as_command)
            visible=write_project(s,command==save_as_command)
            return
        case(project_folder_command)
            if(allocated(s%document%project_directory))then
                text=choose_project_folder(s%window,s%document%project_directory)
            else
                text=choose_project_folder(s%window)
            end if
            if(len(text)>0)then
                call s%document%set_directory(text)
                call sync_studio_assistant(s)
                call s%status%showMessage('Project folder · '//text,6000)
            end if
            return
        case(measure_geometry_command)
            call measure_selection(s)
            return
        case(mesh_sets_command,field_view_command,field_probe_command)
            if(.not.s%home_active)call open_field_tool(s,command)
            return
        case(units_command)
            if(.not.s%home_active)call open_unit_tool(s)
            return
        case(import_iges_command)
            call run_geometry_import(s)
            return
        case(export_iges_command,export_vtk_command)
            call run_geometry_export(s,command==export_vtk_command)
            return
        case(export_fortran_command)
            call run_fortran_export(s)
            return
        case(mesh_patch_counts_command,mesh_target_size_command)
            call begin_mesh_sizing(s,command==mesh_target_size_command)
            return
        case(mesh_sizing_command)
            call begin_mesh_sizing(s,.false.,generate=.true.)
            return
        case(generate_mesh_command)
            call generate_workspace_mesh(s)
            return
        case(mesh_edges_command)
            call toggle_selected_mesh_visibility(s,text)
            if(present(failure))failure=text
            return
        case(mesh_shaded_command)
            if(.not.has_visible_meshes(s,2))return
            s%mesh_shaded=.not.s%mesh_shaded
            call s%widgets%ribbon%mesh_shaded_action%setChecked(s%mesh_shaded)
            call s%surface%update()
            return
        case(physical_knots_command)
            if(.not.s%display%geometry)return
            s%physical_knots=.not.s%physical_knots
            call s%widgets%ribbon%physical_knot_action%setChecked(s%physical_knots)
            call repaint_interaction(s)
            return
        case(geometry_display_command,meshes_display_command,render_display_command)
            select case(command)
            case(geometry_display_command)
                s%display%geometry=.not.s%display%geometry
                if(.not.s%display%geometry)then
                    if(s%transform_mode>0)call on_transform_exit(s)
                    call cancel_transform_drag(s)
                    s%control_dragging=.false.
                    s%control_snapped=.false.
                    s%viewport_feature=0
                end if
            case(meshes_display_command)
                s%display%meshes=.not.s%display%meshes
                if(.not.s%display%meshes)s%mesh_pick=.false.
            case default
                s%display%render=.not.s%display%render
            end select
            if(command/=render_display_command)then
                call clear_viewport_hover(s)
                call cancel_area_drag(s)
                call sync_patch_visibility_button(s)
                call refresh_workspace_status(s)
            end if
            call refresh_edit_actions(s)
            call s%surface%update()
            return
        case(mesh_pick_command)
            if(.not.has_visible_meshes(s))return
            s%mesh_pick=.not.s%mesh_pick
            if(s%mesh_pick)then
                call cancel_area_drag(s)
                s%area_selection_tool=area_click
                s%surface_tool=1
                if(s%transform_mode>0)call on_transform_exit(s)
                call cancel_transform_drag(s)
                s%viewport_feature=0
                s%control_dragging=.false.
                s%control_snapped=.false.
                call s%status%showMessage('Click a visible mesh cell',3500)
            else
                call s%status%showMessage('Cell picking off',2500)
            end if
            call update_mesh_ribbon(s)
            call repaint_all(s)
            return
        case(export_mesh_command)
            call save_selected_mesh(s)
            return
        case(deform_command)
            if(s%transform_mode>0)call on_transform_exit(s)
            if(s%mesh_tool%active)call close_mesh_sizing(s)
            call run_deformation_editor(s)
            return
        case(translate_geometry_command:affine_geometry_command-1)
            call activate_transform(s,command-translate_geometry_command+1)
            return
        case(affine_geometry_command)
            call open_coordinate_bar(s,affine=.true.,edit_active=.false.)
            return
        case(transform_command,transform_exact_base+1:transform_exact_base+3)
            axis=command-transform_exact_base
            if(command==transform_command)axis=max(1,s%transform_mode)
            if(s%transform_mode/=axis)call activate_transform(s,axis)
            if(s%transform_mode==axis)call s%widgets%transform_inputs(1)%setFocus()
            return
        case(transform_apply_command)
            call apply_transform_values(s)
            return
        case(transform_done_command)
            call on_transform_exit(s)
            return
        case(color_command,translucent_command,lighting_command,lighting_output_command)
            call change_material(s,command,text)
            if(present(failure))failure=text
            return
        case(snap_command,snap_off_command:snap_closest_command,snap_grid_command,grid_spacing_command,control_drag_base:control_drag_base+4)
            call change_snap_mode(s,command)
            return
        case(canvas_command,restore_layout_command,show_basis_command,show_inspector_command, &
             inspect_patch_command,toggle_patch_inspection_command,toggle_parameter_panels_command, &
             close_panel_command_base+1:close_panel_command_base+8,toggle_panel_command_base+1:toggle_panel_command_base+7)
            call change_panel_layout(s,command)
            return
        case(inspect_design_command,edit_dimension_command)
            call change_panel_layout(s,toggle_inspector_command)
            if(command==edit_dimension_command.and.s%live_scene%valid.and.s%selected_mesh==0.and.s%selected_multipatch==0)then
                call show_parameters(s,.true.,s%document%patches%linked_feature(s%entity_kind,s%live_scene%variant))
            else
                call show_parameters(s,.true.,0)
            end if
            return
        case(clear_selection_command)
            call clear_workspace_selection(s)
            return
        case(pick_mode_base:pick_mode_base+3,pick_controls_command,pick_multipatch_command)
            if(s%transform_mode>0)call on_transform_exit(s)
            call cancel_transform_drag(s)
            s%surface_tool=1
            s%feature_pick_mode=pick_action_index(command)-1
            if(command==pick_controls_command)then
                if(.not.s%layers(4))s%temporary_points=.true.
                s%layers(4)=.true.
            else if(s%temporary_points)then
                s%layers(4)=.false.
                s%temporary_points=.false.
            end if
            if(command/=pick_controls_command.and.s%selected_multipatch>0)then
                s%selected_control=0
                s%canvas_gesture%viewport_shared_hover=0
                if(allocated(s%selected_shared_controls))deallocate(s%selected_shared_controls)
            end if
            call refresh_shared_controls(s)
            s%viewport_feature=0
            s%mesh_pick=.false.
            s%mesh_cell=0
            call on_control_selection(s)
            text=s%widgets%pick_actions(s%feature_pick_mode+1)%text()//' · Ctrl toggles · Shift adds · Esc clears'
            if(command==pick_multipatch_command)text='Click a member to select its multipatch · Ctrl toggles · Shift adds'
            if(command==pick_controls_command.and.s%selected_multipatch>0)then
                text='Drag points · Shift adds · Ctrl toggles · Ctrl+E opens exact values'
                if(.not.s%shared_controls%valid)text='Resolve the multipatch interfaces before editing controls'
            end if
            call s%status%showMessage(text,4000)
            call sync_controls(s)
            call repaint_interaction(s)
            return
        case(isometric_view_command,front_view_command,top_view_command,back_view_command,bottom_view_command,left_view_command,right_view_command)
            i=findloc(camera_commands,command,dim=1)
            call set_viewport_orientation(s,i)
            call s%status%showMessage(trim(camera_names(i)),2500)
        case(sampling_command)
            call open_sampling(s,.true.)
            return
        case(direct_nurbs_command)
            call set_direct_nurbs(s,.not.s%options%nurbs())
            return
        case(interaction_options_command)
            call open_view_options(s,1)
            return
        case(appearance_options_command)
            call open_view_options(s,4)
            return
        case(snap_options_command)
            call open_view_options(s,2)
            return
        case(camera_lens_command)
            call toggle_camera_bar(s)
            return
        case(frame_normal_command)
            call look_normal_to_frame(s)
            call s%surface%update()
            call s%status%showMessage('Normal to '//grid_plane_names(s%grid_plane)//' · '//s%document%frames%name_at(s%document%frames%active),2500)
            return
        case(fit_scene_command)
            s%zoom=1.0_dp; s%pan_x=0.0_dp; s%pan_y=0.0_dp
            call frame_workspace_scene(s)
            call s%status%showMessage('Scene fitted',2500)
        case(fit_around_panels_command)
            call fit_around_panels(s)
            call s%status%showMessage('Scene fitted around panels',2500)
        case(fit_selection_command)
            if(s%isolation%count()>0.or..not.s%display%geometry.or.s%lens%perspective.or.s%lens%distance>0)then
                focused=primary_workspace_target(s)
                if(s%selection%is_set())then
                    changed=fit_workspace_selection(s)
                else
                    changed=fit_workspace_selection(s,[focused])
                end if
                if(changed)then
                    call s%status%showMessage('Selection fitted',2500)
                    call repaint_all(s)
                else
                    call s%status%showMessage('Select a visible scene item to fit',3500)
                end if
                return
            end if
            if(s%selection%is_set())then
                changed=s%selection%count()/=1
                if(s%selection%count()==1)then
                    associate(target=>s%selection%at(1))
                        changed=target%category==selection_control.or.(target%category==selection_mesh.and.target%item>0)
                    end associate
                end if
                if(changed)then
                    if(fit_workspace_selection(s))then
                        call s%status%showMessage('Selection fitted',2500)
                        call repaint_all(s)
                    else
                        call s%status%showMessage('Select visible geometry, controls, or mesh cells to fit',3500)
                    end if
                    return
                end if
            end if
            if(s%selected_mesh>0)then
                if(fit_mesh_selection(s,s%selected_mesh))then
                    call s%status%showMessage('Mesh fitted',2500)
                    call repaint_all(s)
                else
                    call s%status%showMessage('Show a current mesh before framing it',3500)
                end if
                return
            end if
            if(s%selected_multipatch>0)then
                associate(definition=>s%document%multipatches%groups(s%selected_multipatch)%definition)
                    if(.not.any([(studio_scene_is_visible(s%document%scene,definition%kind,definition%members(i),catalog=s%document%patches), &
                        i=1,size(definition%members))]))then
                        call s%status%showMessage('Show the multipatch members before framing them',3500)
                        return
                    end if
                    call frame_studio_scene(s%document%scene,camera_projection(s),kind=definition%kind,members=definition%members, &
                        include_controls=any(s%layers(3:4)))
                end associate
                call fit_framed_scene_in_clear_area(s)
                call s%status%showMessage('Multipatch fitted',2500)
                call repaint_all(s)
                return
            end if
            i=s%document%patches%active_id(s%entity_kind)
            if(.not.s%live_scene%valid.or..not.studio_scene_is_visible(s%document%scene,s%entity_kind,i,catalog=s%document%patches))then
                call s%status%showMessage('Show the selected object before framing it',3500)
                return
            end if
            call frame_studio_scene(s%document%scene,camera_projection(s),s%entity_kind,i,include_controls=any(s%layers(3:4)))
            call fit_framed_scene_in_clear_area(s)
            call s%status%showMessage('Selection fitted',2500)
        case(zoom_in_command)
            call zoom_live_viewport(s,1.0_dp)
        case(zoom_out_command)
            call zoom_live_viewport(s,-1.0_dp)
        case(select_tool_command,orbit_tool_command)
            call cancel_area_drag(s)
            if(s%transform_mode>0)call on_transform_exit(s)
            s%surface_tool=command-15
            s%area_selection_tool=area_click
            s%mesh_pick=.false.
            s%mesh_cell=0
            if(command==select_tool_command)then
                call s%status%showMessage('Click to select · Drag to move a control point',3500)
            else
                call s%status%showMessage('Orbit · Drag to rotate the scene',3500)
            end if
        case(box_selection_command,lasso_selection_command)
            call cancel_area_drag(s)
            if(s%transform_mode>0)call on_transform_exit(s)
            s%surface_tool=1
            s%area_selection_tool=merge(area_box,area_lasso,command==box_selection_command)
            call s%status%clearMessage()
        case(shaded_layer_command,wireframe_layer_command)
            call invoke_command(s,viewport_layer_base+(command-shaded_layer_command))
            return
        case(reset_probe_command)
            s%u=0.35_dp; s%v=0.70_dp; s%w=0.45_dp
            call s%status%showMessage('Selection coordinates reset',2500)
        case(control_net_layer_command)
            call invoke_command(s,viewport_layer_base+2)
            return
        case(parameter_grid_command,basis_support_command)
            i=merge(1,4,command==parameter_grid_command)
            s%domain_layers(i)=.not.s%domain_layers(i)
            call sync_controls(s)
            call s%domain%update()
            return
        case(basis_functions_command,basis_derivative_command, &
             basis_u_command:basis_dw_command,knots_u_command:knots_w_command)
            i=s%knot_axis
            if(command==basis_functions_command.or.command==basis_derivative_command)then
                s%basis_derivative=command==basis_derivative_command
            else if(command<=basis_dw_command)then
                i=mod(command-basis_u_command,3)+1
                if(i>s%entity_kind)return
                s%basis_derivative=command>=basis_du_command
            else
                i=command-knots_u_command+1
                if(i>s%entity_kind)return
            end if
            if(s%knot_axis/=i)then
                s%knot_axis=i
                call refresh_knot_table(s)
            end if
            call sync_controls(s)
            call refresh_inspector(s)
            call s%domain%update()
            call s%basis%update()
            return
        case(extract_patch_command,extract_section_command)
            call invoke_command(s,domain_probe_command)
            call start_ruler_extract(s,command==extract_section_command)
            return
        case(reverse_patch_command)
            call reverse_patch(s)
            return
        case(bezier_command,fit_bspline_command,fit_nurbs_command,nurbs_command,radial_command,sketch_command,sketch_edge_command)
            call run_geometry_input(s,command)
            return
        case(extract_edge_command)
            call run_extract_edge(s)
            return
        case(extract_face_command)
            call run_extract_face(s)
            return
        case(elevate_degree_command,reduce_degree_command,refine_command,insert_assembly_knot_command,elevate_assembly_degree_command)
            call run_refinement(s,command)
            return
        case(frame_choice_command)
            if(s%home_active.or.s%widgets%viewport_frame%isNull())return
            if(s%canvas_only)call toggle_canvas(s)
            ! Closing a tool can reveal another selected item before the frame row.
            do while(s%strip%active>0)
                i=s%strip%active
                call s%strip%dismiss(i)%click()
                if(s%strip%active==i)return
            end do
            call s%strip%scroll%setValue(0)
            if(s%widgets%viewport_frame%isEnabled())then
                call s%widgets%viewport_frame%setFocus()
                call s%status%showMessage('Choose a working frame with the arrow keys.',3500)
            else
                call s%status%showMessage('World is the only frame. Use New frame to create another.',4500)
            end if
            return
        case(frame_align_command)
            if(.not.s%home_active)call open_alignment(s)
            return
        case(frame_create_command)
            call open_coordinate_bar(s,affine=.false.,edit_active=.false.)
            return
        case(primitive_command:primitive_command+size(primitive_names),construction_command:construction_command+size(construction_names)-1, &
             mirror_command:circular_pattern_command,fillet_command:chamfer_command)
            if(s%mesh_tool%active)call close_mesh_sizing(s)
            if(s%transform_mode>0)call on_transform_exit(s)
            call close_deformation_controls(s)
            call start_canvas_construction(s,command,active_length_unit(s))
            return
        case(fill_surface_command:fill_volume_command)
            call begin_boundary_fill(s,command-fill_surface_command+1)
            return
        case(add_patch_command,project_duplicate_command,project_rename_command)
            call run_project_edit(s,command,text)
            if(present(failure))failure=text
            return
        case(project_remove_command)
            call run_project_delete(s)
            return
        case(project_hide_selection_command,toggle_patch_visibility_command,project_isolate_command,project_show_all_command)
            call update_project_visibility(s,command,text)
            if(present(failure))failure=text
            return
        case(scene_exit_isolation_command)
            call exit_scene_isolation(s)
            return
        case(scene_reveal_command)
            call reveal_scene_selection(s)
            return
        case(scene_select_mesh_source_command)
            call select_scene_mesh_source(s)
            return
        case(project_expand_command)
            was_updating=s%updating
            s%updating=.true.
            call s%widgets%project_browser%tree%expandAll()
            s%updating=was_updating
            if(.not.was_updating.and.s%selection%count()>1)call sync_selection_rows(s)
            return
        case(project_collapse_command)
            call s%widgets%project_browser%tree%collapseAll()
            return
        case(new_multipatch_command)
            call run_multipatch_editor(s,0)
            return
        case(edit_multipatch_command)
            if(s%selected_multipatch>0)call run_multipatch_editor(s,s%selected_multipatch)
            return
        case(interface_guides_command,patch_colors_command,interface_issues_command)
            if(s%selected_multipatch==0.or..not.s%display%geometry)return
            associate(view=>s%join_view)
                if(command==patch_colors_command)then
                    view%colors=.not.view%colors
                else
                    i=merge(show_continuity,show_issues,command==interface_guides_command)
                    view%mode=merge(0,i,view%mode==i)
                    view%group=0
                end if
                call sync_interface_display(s,.true.)
                if(view%mode==show_issues)then
                    if(len(view%issue_error)>0)then
                        call s%status%showMessage(view%issue_error,5000,warning=.true.)
                    else if(sum(view%totals)==0)then
                        call s%status%showMessage('No interface issues found',3000)
                    end if
                else if(view%mode==show_continuity.and.view%stored==0)then
                    call s%status%showMessage('No joins defined · Use Issues to look for matching boundaries',4000)
                end if
            end associate
            call s%surface%update()
            return
        case(validate_multipatch_command)
            i=s%selected_multipatch
            if(i==0)return
            call refresh_multipatch(s%document%multipatches,i,.true.,catalog=s%document%patches)
            s%join_view%group=0
            call sync_interface_display(s,s%display%geometry)
            call refresh_multipatch_card(s)
            call refresh_workspace_status(s)
            call sync_studio_assistant(s)
            call s%status%showMessage(s%document%multipatches%groups(i)%validation%message,4500)
            call s%surface%update()
            return
        case(remove_multipatch_command)
            i=s%selected_multipatch
            if(i<1.or.i>count_multipatches(s%document%multipatches))return
            selected_multipatch_stamp=multipatch_undo_stamp(s%document%multipatches,catalog=s%document%patches)
            if(.not.confirm_dialog(s%window,'Dissolve multipatch','Dissolve '// &
                s%document%multipatches%groups(i)%definition%name//'?', &
                'Member patches stay in the scene. You can undo this change.','Dissolve'))return
            if(i/=s%selected_multipatch)return
            if(selected_multipatch_stamp/=multipatch_undo_stamp(s%document%multipatches,catalog=s%document%patches))return
            call delete_project_assembly(s,i,text)
            if(len(text)>0)call s%status%showMessage(text,5000)
            return
        case(edit_knot_values_command)
            call run_knot_values_editor(s)
            return
        case(edit_interval_command,edit_interval_axis_base+1:edit_interval_axis_base+3)
            i=s%knot_axis
            if(command/=edit_interval_command)i=command-edit_interval_axis_base
            if(.not.s%live_scene%valid.or.s%selected_multipatch>0.or.s%selected_mesh>0)return
            if(i<1.or.i>s%entity_kind)return
            call invoke_command(s,domain_probe_command)
            if(s%knot_axis/=i)call invoke_command(s,knots_u_command+i-1)
            call refresh_inline_interval(s)
            call focus_exact_input(s%widgets%interval_lower)
            return
        case(apply_interval_command)
            call apply_inline_interval(s)
            return
        case(about_command)
            call show_about_dialog(s%window)
        case(interaction_guide_command)
            call show_interaction_guide(s%window)
        case(show_knots_command,domain_probe_command,domain_details_command)
            call cancel_ruler_extract(s)
            visible=s%panels(5)%isVisible().and.s%domain_edit_knots.and.s%domain_knot_details
            call change_analysis_panel(s,5,.true.)
            s%domain_edit_knots=command/=domain_probe_command
            if(.not.s%domain_edit_knots)s%domain_knot_tool=knot_select_tool
            if(command==domain_details_command)s%domain_knot_details=.not.visible
            call sync_assistant_layout(s)
            call sync_controls(s)
            call refresh_domain_readout(s)
            call s%domain%setFocus()
            call s%domain%update()
            return
        case(domain_select_command:domain_split_command,insert_knot_command,remove_knot_command,split_patch_command)
            if(.not.s%live_scene%valid.or.s%selected_mesh>0.or.s%selected_multipatch>0.or.s%selection%count()>1)return
            call cancel_ruler_extract(s)
            select case(command)
            case(insert_knot_command)
                i=knot_insert_tool
            case(remove_knot_command)
                if(.not.can_remove_knot(s))then
                    if(.not.can_remove_knot(s,any_direction=.true.,direction=axis))return
                    call invoke_command(s,knots_u_command+axis-1)
                end if
                i=knot_remove_tool
            case(split_patch_command)
                i=knot_split_tool
            case default
                i=command-domain_select_command
            end select
            s%domain_knot_tool=i
            s%domain_edit_knots=.true.
            call change_analysis_panel(s,5,.true.)
            call sync_assistant_layout(s)
            call sync_controls(s)
            call refresh_domain_readout(s)
            if(command==insert_knot_command.or.command==remove_knot_command.or.command==split_patch_command)then
                call focus_knot_inputs(s)
            else
                call s%domain%setFocus()
            end if
            call s%domain%update()
            return
        case(domain_reset_command)
            call reset_domain_view(s)
            return
        case(domain_zoom_out_command,domain_zoom_in_command)
            call zoom_domain_view(s,merge(1.2_dp,1.0_dp/1.2_dp,command==domain_zoom_in_command))
            return
        case(toggle_inspector_command)
            if(s%canvas_only.or..not.s%panels(8)%isVisible())then
                if(s%canvas_only)call toggle_canvas(s)
                call change_panel_layout(s,toggle_inspector_command)
            else
                call invoke_command(s,close_panel_command_base+8)
            end if
            return
        case(select_curve_command:select_volume_command)
            i=command-select_curve_command+1
            call select_patch(s,i,s%document%patches%active_id(i),reveal=.false.)
            return
        case(inspector_section_command_base+1:inspector_section_command_base+2)
            call update_inspector_section(s%inspector,command-inspector_section_command_base)
            return
        case(clean_display_command,control_structure_command)
            i=command-clean_display_command+1
            s%layers=display_layer_presets(:,i)
            s%temporary_points=.false.
            if(.not.s%layers(4).and.s%feature_pick_mode==pick_control_points)call invoke_command(s,pick_mode_base)
            s%viewport_style=viewport_shaded
            s%geometry_edges=.true.
            call sync_controls(s)
            call s%status%showMessage('Display preset · '//s%viewport_presets(i)%text(),2500)
            call s%surface%update()
            return
        case(geometry_edges_command)
            s%geometry_edges=.not.s%geometry_edges
            call sync_controls(s)
            if(s%viewport_style==viewport_shaded)call s%surface%update()
            return
        case(shaded_display_command,shaded_edges_display_command,wireframe_display_command)
            s%viewport_style=merge(viewport_wireframe,viewport_shaded,command==wireframe_display_command)
            if(command==shaded_edges_display_command)s%geometry_edges=.true.
            if(s%viewport_style/=viewport_wireframe)s%layers(1)=.true.
            call sync_controls(s)
            call s%status%showMessage('3D display · '//trim(viewport_style_names(s%viewport_style)),2500)
            call s%surface%update()
            return
        case(viewport_layer_base:viewport_layer_base+viewport_layer_count-1)
            i=command-viewport_layer_base+1
            s%layers(i)=.not.s%layers(i)
            if(i==4)then
                s%temporary_points=.false.
                if(.not.s%layers(4).and.s%feature_pick_mode==pick_control_points)call invoke_command(s,pick_mode_base)
                call refresh_shared_controls(s)
            end if
            call sync_controls(s)
            if(i==1)then
                call s%surface%update()
            else
                call repaint_interaction(s)
            end if
            return
        case(auto_fps_command)
            call toggle_auto_fps(s)
            return
        case(world_grid_command)
            s%world_grid=.not.s%world_grid
            call sync_controls(s)
            if(s%display_cache%transparent_base)then
                call repaint_interaction(s)
            else
                call s%surface%update()
            end if
            return
        case(basis_legend_command,basis_probe_command)
            if(command==basis_legend_command)s%basis_legend=.not.s%basis_legend
            if(command==basis_probe_command)s%basis_probe_guide=.not.s%basis_probe_guide
            call sync_controls(s)
            call s%basis%update()
            return
        case(find_command)
            if(s%home_active)return
            result=find_studio_command(s%window,workspace_command_context(s))
            if(result>inspector_section_command_base.and.result<=inspector_section_command_base+size(s%inspector%headers))then
                call s%inspector%headers(result-inspector_section_command_base)%click()
            else if(result>0)then
                call activate_command(s,result)
            end if
            return
        case(toggle_assistant_command)
            if(s%canvas_only.or..not.studio_assistant_is_visible(s))then
                call invoke_command(s,show_assistant_command)
            else
                call hide_studio_assistant(s)
                call s%surface%setFocus()
            end if
            return
        case(show_assistant_command,diagnose_with_ai_command)
            s%widgets%prefer_scene=.false.
            s%widgets%prefer_inspector=.false.
            s%widgets%prefer_domain=.false.
            if(s%widgets%chat_covered)call sync_assistant_layout(s)
            call show_studio_assistant(s,sync_assistant_layout,assistant_result_action)
            if(command==diagnose_with_ai_command)call ask_studio_diagnostic(s)
            call sync_assistant_layout(s)
            return
        case(edit_controls_command)
            call edit_workspace_controls(s)
            return
        case(undo_patch_command)
            call undo_project_edit(s)
            return
        case(redo_patch_command)
            call redo_project_edit(s)
            return
        case(close_window_command)
            call s%window%close(); return
        case(minimize_window_command)
            call s%window%showMinimized(); return
        case(fullscreen_command)
            call toggle_fullscreen(s)
            return
        case(maximize_window_command)
            if(s%window%boolProperty('fullScreen'))then
                call toggle_fullscreen(s)
            else
                if(s%window%isMaximized())then
                    call s%window%showNormal()
                else
                    call s%window%showMaximized()
                end if
                call sync_window_controls(s)
            end if
            return
        case default
            return
        end select
        call sync_assistant_layout(s)
        call sync_controls(s)
        call refresh_inspector(s); call repaint_all(s)
    end procedure invoke_command

    subroutine change_analysis_panel(s,panel,visible)
        type(studio_t),intent(inout),target :: s
        integer,intent(in) :: panel
        logical,intent(in) :: visible
        real(dp) :: view(5)

        if(panel==1.and.visible)s%widgets%prefer_scene=.true.
        if(panel/=5.and.panel/=6)then
            call set_panel_visibility(s,panel,visible)
            return
        end if
        if(visible.eqv.s%panels(panel)%isVisible())return
        associate(w=>s%widgets)
            view=[s%yaw,s%pitch,s%zoom,s%pan_x,s%pan_y]
            if((w%before_panel_bounds(3)==0.or.any(w%before_panel_view/=view)).and.s%viewport_aperture%isVisible())then
                w%before_panel_bounds=clear_fit_bounds(s)
                w%before_panel_view=view
            end if
            if(panel==5.and.visible)then
                w%prefer_scene=.false.
                w%prefer_domain=s%viewport_aperture%width()<760
            end if
            call set_panel_visibility(s,panel,visible)
            if(w%before_panel_bounds(3)>0)call w%panel_layout_timer%start(0)
        end associate
    end subroutine change_analysis_panel

    recursive subroutine change_panel_layout(s,command)
        type(studio_t),intent(inout),target :: s
        integer,intent(in) :: command
        logical :: visible
        integer :: i,axis

        select case(command)
        case(canvas_command)
            if(s%home_active)return
            call toggle_canvas(s)
        case(restore_layout_command)
            call restore_workspace_layout(s)
        case(show_basis_command)
            call change_analysis_panel(s,6,.true.)
            call s%basis_buttons(merge(2,1,s%basis_derivative))%setFocus()
        case(show_inspector_command,toggle_inspector_command)
            if(command==show_inspector_command)call show_parameters(s,.false.)
            s%widgets%prefer_inspector=.true.
            s%focused_surface=.false.
            call set_panel_visibility(s,8,.true.)
            if(s%parameters%active)then
                call s%parameters%search%setFocus()
            else
                call s%parameters%inspect%setFocus()
            end if
        case(inspect_patch_command,toggle_patch_inspection_command)
            if(.not.s%live_scene%valid.or.s%selected_mesh>0.or.s%selection%count()>1)return
            visible=command==inspect_patch_command.or..not.(s%panels(5)%isVisible().and.s%panels(6)%isVisible())
            call change_analysis_panel(s,5,visible)
            call change_analysis_panel(s,6,visible)
            if(visible)call s%domain%setFocus()
        case(close_panel_command_base+1:close_panel_command_base+8)
            i=command-close_panel_command_base
            if(i==4.or..not.any(workspace_panels==i))return
            call change_analysis_panel(s,i,.false.)
            call s%status%showMessage('Panel closed · Reopen it from the View ribbon',3500)
        case(toggle_panel_command_base+1:toggle_panel_command_base+7)
            i=command-toggle_panel_command_base
            if(i==4.or..not.any(workspace_panels==i))return
            visible=.not.s%panels(i)%isVisible()
            if(visible.and.s%canvas_only)call toggle_canvas(s)
            call change_analysis_panel(s,i,visible)
        case(toggle_parameter_panels_command)
            s%focused_surface=.not.s%focused_surface
            if(s%focused_surface)then
                s%normal_columns=s%columns%sizes(); s%normal_center=s%center_rows%sizes()
                do axis=1,size(workspace_panels)
                    i=workspace_panels(axis)
                    s%saved_panels(i)=s%panels(i)%isVisible()
                end do
                s%saved_panels(1)=s%widgets%scene_requested
                s%saved_panels(5)=s%widgets%domain_requested
                s%saved_panels(8)=s%widgets%inspector_requested
                call set_panel_visibility(s,5,.false.)
                call set_panel_visibility(s,6,.false.)
                call set_panel_visibility(s,8,.false.)
            else
                call leave_viewport_focus(s)
            end if
        case default
            return
        end select
        call sync_assistant_layout(s)
        call sync_controls(s)
        call s%workspace%update()
    end subroutine change_panel_layout

    subroutine toggle_fullscreen(s)
        type(studio_t),intent(inout) :: s

        if(s%window%boolProperty('fullScreen'))then
            if(s%widgets%restore_maximized)then
                call s%window%showMaximized()
            else
                call s%window%showNormal()
            end if
        else
            s%widgets%restore_maximized=s%window%isMaximized()
            call s%window%showFullScreen()
        end if
        call sync_window_controls(s)
    end subroutine toggle_fullscreen

    subroutine measure_selection(s)
        use forcad_studio_workspace_select, only: selection_measurement_targets
        use forcad_studio_diagnostics, only: record_studio_diagnostic
        use forcad_studio_measurements, only: measurement_t, measure_document_selection, measurement_issue
        use forcad_studio_viewport_scene, only: viewport_feature_text
        type(studio_t), intent(inout), target :: s
        type(selection_target_t), allocatable :: targets(:)
        type(measurement_t) :: measures(3)
        character(:), allocatable :: title,feature

        targets=selection_measurement_targets(s)
        title='Selection'
        if(size(targets)==1)then
            title=s%document%patches%patch_name(targets(1)%rank,targets(1)%id)
            if(targets(1)%feature>0)then
                feature=viewport_feature_text(s)
                if(len(feature)>0)title=feature//' · '//title
            end if
        end if
        call measure_document_selection(s%document,targets,measures)
        call record_studio_diagnostic(s,measurement_issue(measures),operation='measure')
        call refresh_studio_diagnostics(s)
        call show_geometry_measure(s%window,s%document,measures,title,targets,s%annotation)
        call s%surface%QtfWidget%update()
    end subroutine measure_selection

end submodule forcad_studio_ui_commands
