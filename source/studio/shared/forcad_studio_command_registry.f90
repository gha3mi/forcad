module forcad_studio_command_registry
    use forcad_studio_commands, only: interaction_options_command, appearance_options_command, snap_options_command, &
        sampling_command, direct_nurbs_command, lighting_output_command, &
        inspect_design_command, edit_dimension_command, about_command, add_patch_command, affine_geometry_command, &
        back_view_command, basis_derivative_command, basis_du_command, basis_dv_command, basis_dw_command, &
        basis_functions_command, basis_legend_command, basis_probe_command, basis_support_command, basis_u_command, &
        basis_v_command, basis_w_command, bottom_view_command, box_selection_command, canvas_command, chamfer_command, &
        circular_pattern_command, clean_display_command, clear_selection_command, close_project_tab_command, color_command, &
        control_drag_base, control_net_layer_command, control_structure_command, copy_geometry_command, deform_command, &
        domain_details_command, domain_insert_command, domain_probe_command, domain_remove_command, domain_reset_command, &
        domain_select_command, domain_zoom_in_command, domain_zoom_out_command, edit_controls_command, edit_interval_command, &
        edit_knot_values_command, edit_multipatch_command, elevate_assembly_degree_command, elevate_degree_command, &
        export_fortran_command, export_iges_command, export_mesh_command, export_vtk_command, extract_face_command, extract_edge_command, &
        sketch_command,sketch_edge_command, &
        bezier_command, fit_bspline_command, fit_nurbs_command, nurbs_command, radial_command, &
        extract_patch_command, extract_section_command, extrude_command, fill_surface_command, fill_volume_command, &
        fillet_command, fit_around_panels_command, fit_scene_command, fit_selection_command, frame_align_command, &
        frame_choice_command, frame_create_command, frame_normal_command, front_view_command, fullscreen_command, &
        generate_mesh_command, geometry_edges_command, grid_spacing_command, home_command, import_iges_command, &
        import_project_command, insert_assembly_knot_command, insert_knot_command, inspect_patch_command, &
        interaction_guide_command, auto_fps_command, interface_guides_command, interface_issues_command, camera_lens_command, &
        lighting_command, isometric_view_command, knots_u_command, knots_v_command, knots_w_command, lasso_selection_command, &
        left_view_command, linear_pattern_command, loft_command, measure_geometry_command, mesh_edges_command, &
        geometry_display_command, meshes_display_command, render_display_command, mesh_patch_counts_command, mesh_pick_command, &
        mesh_shaded_command, mesh_target_size_command, mirror_command, new_multipatch_command, new_project_command, &
        simulation_run_command, simulation_stop_command, simulation_accept_command, simulation_status_command, &
        simulation_manual_command, simulation_automatic_command, simulation_deferred_command, &
        mesh_sets_command, field_view_command, field_probe_command, &
        mesh_sizing_command, open_project_command, orbit_tool_command, parameter_grid_command, parameter_lines_layer, &
        paste_geometry_command, patch_colors_command, physical_knots_command, pick_controls_command, pick_mode_base, &
        pick_multipatch_command, primitive_command, project_collapse_command, project_duplicate_command, project_expand_command, &
        project_folder_command, project_hide_selection_command, project_isolate_command, project_remove_command, &
        project_rename_command, project_show_all_command, redo_patch_command, reduce_degree_command, refine_command, &
        remove_knot_command, remove_multipatch_command, reset_controls_command, reset_presentation_command, reset_probe_command, &
        restore_layout_command, reverse_patch_command, revolve_command, right_view_command, rotate_geometry_command, &
        save_as_command, save_project_command, scale_geometry_command, scene_exit_isolation_command, scene_reveal_command, &
        scene_select_mesh_source_command, screenshot_command, select_curve_command, select_surface_command, select_tool_command, &
        select_volume_command, shaded_display_command, shaded_edges_display_command, shaded_layer_command, show_basis_command, &
        show_inspector_command, show_knots_command, snap_closest_command, snap_command, snap_grid_command, snap_off_command, &
        snap_vertex_command, split_patch_command, sweep_command, toggle_assistant_command, toggle_panel_command_base, &
        toggle_patch_inspection_command, toggle_patch_visibility_command, top_view_command, transform_command, &
        transform_done_command, transform_exact_base, translate_geometry_command, translucent_command, undo_patch_command, &
        units_command, validate_multipatch_command, viewport_layer_base, wireframe_display_command, wireframe_layer_command, &
        world_grid_command, zoom_in_command, zoom_out_command, close_window_command, minimize_window_command, &
        maximize_window_command, close_panel_command_base, domain_split_command, inspector_section_command_base, &
        diagnose_with_ai_command, find_command, resume_project_command, studio_samples, transform_apply_command, &
        control_drag_names, vertex_snap, closest_snap, grid_snap, viewport_style_names, viewport_shaded, viewport_wireframe, &
        toggle_parameter_panels_command
    use forcad_studio_icons, only: icon_free_form_deformation, icon_bounding_face, icon_box_selection, icon_close, icon_copy, &
        icon_degree_elevate, icon_degree_reduce, icon_export, icon_extract_face, icon_extract_section, icon_face_grid, &
        icon_fit_panels, icon_fullscreen, icon_generate_mesh, icon_isolate, icon_lasso_selection, icon_chevron, &
        icon_chevron_right, icon_maximize, icon_measure, icon_mesh, icon_mesh_pick, icon_mesh_shaded, icon_paste, icon_refresh, &
        icon_bounding_edge, icon_exit_isolation, icon_scene_reference, icon_screenshot, icon_settings, icon_auto_fps, icon_quality, &
        viewport_style_icons, icon_save_as, icon_translucent, icon_parameter_panels, icon_interface_check, icon_clear_selection, &
        icon_interfaces, icon_patch_colors, icon_interface_issues, icon_lens, icon_light, icon_control_points, &
        icon_new_multipatch, icon_clean_display, icon_control_structure, icon_duplicate, icon_offset_copy, icon_knot_values, &
        icon_align_frames, icon_frame_normal, icon_domain_panel, icon_basis_panel, icon_design_parameters, icon_frame, &
        icon_add_frame, icon_mirror, icon_linear_pattern, icon_circular_pattern, icon_fillet, icon_chamfer, icon_fit_selection, &
        icon_mesh_size, icon_delete, icon_probe, icon_warning, icon_insert_knot, icon_remove_knot, icon_edit, icon_select, &
        icon_orbit, icon_assistant, icon_units, icon_snap, icon_grid_spacing, camera_icons, pick_icons, snap_icons, &
        control_drag_icons, icon_run, icon_stop, icon_check, icon_history, icon_studio








    implicit none(type, external)
    private
    public :: lowercase,direct_command, command_available, registered_command, explicit_target_field
    public :: popup_label
    public :: command_entry, command_context, commands, command_index, command_enabled, command_requires_approval
    public :: operation_needs_approval, command_records_edit, operation_records_edit, command_visual, search_commands, deformation_action_label, local_only

    character(*), parameter :: view_action='view', edit_action='edit', local_only='local'

    integer, parameter :: widget_only(*)=[find_command, minimize_window_command, maximize_window_command, &
        close_window_command, resume_project_command, diagnose_with_ai_command, transform_apply_command]

    type :: command_context
        integer :: entity_kind=0
        logical :: panel_open(8)=.false.
        logical :: has_project=.false., has_shape=.false., can_pattern=.false., can_measure=.false.
        logical :: can_mesh=.false., can_export_mesh=.false., has_guides=.false.
        logical :: has_curve=.false., has_surface=.false., has_volume=.false.
        logical :: has_visible_geometry=.false., has_selection=.false., can_fit_selection=.false., can_deform=.false.
        logical :: can_copy=.false., can_paste=.false.
        logical :: has_multipatch=.false., can_create_multipatch=.false., can_edit_assembly_controls=.false.
        logical :: has_mesh=.false., has_mesh_targets=.false., has_selected_mesh=.false., has_visible_mesh=.false.
        logical :: solver_connected=.false., solver_ready=.false., solver_running=.false., solver_results=.false., solver_permitted=.false.
        logical :: has_field_owner=.false., can_probe_field=.false., can_view_field=.false.
        logical :: has_shaded_mesh=.false., show_geometry=.true.
        logical :: can_edit=.false., can_remove_knot=.false., can_reduce_degree=.false.
        logical :: can_extract_edge=.false., has_profile=.false., has_assemblies=.false.
        logical :: has_sketch=.false.,can_link_segment=.false.
        logical :: can_restructure_patch=.false., can_undo=.false., can_redo=.false.
        logical :: can_sweep=.false., can_loft=.false., can_fill(2)=.false.
        logical :: has_isolation=.false., domain_knots_active=.false., can_remove_active_knot=.false.
        logical :: can_transform_gizmo=.false., can_transform=.false., transform_active=.false.
        logical :: project_appearance=.false.,can_style=.false.
    end type command_context

    type :: command_entry
        integer :: id
        character(64) :: key, label
        character(32) :: route
        character(192) :: keywords=''
        character(18) :: shortcut=''
        integer :: min_dimension=0
        character(24) :: op=''
        integer :: alternate_id=0
        character(48) :: caption=''
        integer :: glyph=-1
        logical :: switch=.false.
        character(16) :: field=''
        character(6) :: extension=''
        character(6) :: selector='op'
    end type command_entry

    type :: command_presentation_t
        character(:),allocatable :: caption
        integer :: glyph
        character(18) :: shortcut=''
    end type command_presentation_t

    interface command_index
        module procedure index_by_key,index_by_id
    end interface

    type(command_entry), parameter :: commands(*) = [ &
        command_entry(import_project_command, 'project.import-fcad', 'Import FCAD project', 'import_file', 'add merge another project geometry meshes', caption='Import FCAD', glyph=83, extension='.fcad'), &
        command_entry(import_iges_command, 'project.import-iges', 'Import IGES', 'import_file', 'open read igs curves surfaces', shortcut='Ctrl+I', glyph=83, extension='.iges'), &
        command_entry(export_iges_command, 'project.export-iges', 'Export geometry (IGES)', 'export_file', 'save geometry igs exchange', caption='Export IGES', glyph=icon_export, extension='.iges'), &
        command_entry(export_vtk_command, 'project.export-vtk', 'Export geometry (VTK)', 'export_file', 'save sampled geometry visualization vtk exchange', caption='Export VTK', glyph=icon_export, extension='.vtk'), &
        command_entry(export_fortran_command, 'project.export-fortran', 'Export Fortran', 'export_file', 'save project rebuild source program f90 exchange', glyph=icon_export, extension='.f90'), &
        command_entry(home_command, 'project.home', 'Home', local_only, 'welcome start samples', glyph=86), &
        command_entry(new_project_command, 'project.new', 'New project', 'new_project', 'blank empty document', shortcut='Ctrl+N', glyph=81), &
        command_entry(open_project_command, 'project.open', 'Open project', 'open_project', 'load file studio fcad', shortcut='Ctrl+O', glyph=82), &
        command_entry(save_project_command, 'project.save', 'Save project', 'save_project', 'write file studio fcad', shortcut='Ctrl+S', glyph=3), &
        command_entry(save_as_command, 'project.save-as', 'Save project as', 'save_project', 'write copy file studio fcad', shortcut='Ctrl+Shift+S', glyph=icon_save_as, field='path'), &
        command_entry(project_folder_command, 'project.folder', 'Working folder', local_only, 'project directory files attachments assistant', glyph=82), &
        command_entry(units_command, 'project.units', 'Project units', 'set_project_units', 'millimeters meters inches display scale', glyph=icon_units), &
        command_entry(screenshot_command, 'project.screenshot', 'Capture screenshot', 'export_file', 'capture export image png save', shortcut='Ctrl+Alt+S', caption='Screenshot', glyph=icon_screenshot, extension='.png'), &
        command_entry(close_project_tab_command, 'project.close', 'Close project tab', 'close_project_tab', 'document file', shortcut='Ctrl+W', caption='Close tab', glyph=icon_close), &
        command_entry(copy_geometry_command, 'clipboard.copy', 'Copy selected objects from this project', edit_action, caption='Copy', glyph=icon_copy), &
        command_entry(paste_geometry_command, 'clipboard.paste', 'Paste objects copied in the assigned folder', edit_action, caption='Paste', glyph=icon_paste), &
        command_entry(select_curve_command, 'workspace.curve', 'Recall last curve', view_action, 'select curve geometry scene patch', shortcut='Ctrl+1', glyph=23), &
        command_entry(select_surface_command, 'workspace.surface', 'Recall last surface', view_action, 'select surface geometry scene patch', shortcut='Ctrl+2', glyph=24), &
        command_entry(select_volume_command, 'workspace.volume', 'Recall last volume', view_action, 'select volume geometry scene patch', shortcut='Ctrl+3', glyph=8), &
        command_entry(reset_controls_command, 'workspace.reset', 'Reset workspace controls', view_action, 'restore camera defaults', shortcut='Ctrl+R', caption='Reset view and tools', glyph=icon_refresh), &
        command_entry(scene_exit_isolation_command, 'scene.exit-isolation', 'Exit isolation', view_action, 'restore previous scene visibility unisolate', glyph=icon_exit_isolation), &
        command_entry(scene_reveal_command, 'scene.reveal', 'Reveal in Scene', view_action, 'locate browser tree selection', glyph=2), &
        command_entry(project_expand_command, 'scene.expand', 'Expand all Scene tree branches', view_action, caption='Expand all', glyph=icon_chevron), &
        command_entry(project_collapse_command, 'scene.collapse', 'Collapse all Scene tree branches', view_action, caption='Collapse all', glyph=icon_chevron_right), &
        command_entry(clear_selection_command, 'selection.clear', 'Clear selection', view_action, 'deselect none', shortcut='Esc', glyph=icon_clear_selection), &
        command_entry(pick_mode_base, 'pick.automatic', 'Automatic picking', view_action, 'select body face edge vertex', caption='Auto', glyph=pick_icons(0)), &
        command_entry(pick_mode_base+1, 'pick.faces', 'Pick faces', view_action, 'select face boundary', caption='Faces', glyph=pick_icons(1)), &
        command_entry(pick_mode_base+2, 'pick.edges', 'Pick edges', view_action, 'select edges boundary', caption='Edges', glyph=pick_icons(2)), &
        command_entry(pick_mode_base+3, 'pick.vertices', 'Pick vertices', view_action, 'select corners points', caption='Vertices', glyph=pick_icons(3)), &
        command_entry(pick_controls_command, 'pick.controls', 'Pick control points', view_action, 'select spline controls vertices', caption='Control points', glyph=pick_icons(4)), &
        command_entry(pick_multipatch_command, 'pick.multipatches', 'Pick multipatches', view_action, 'select assembly groups', caption='Multipatches', glyph=pick_icons(5)), &
        command_entry(transform_command, 'model.transform', 'Exact transform', 'transform_selection', 'numeric move translate rotation scale', shortcut='Ctrl+T', glyph=38), &
        command_entry(affine_geometry_command, 'model.affine', 'Affine matrix', 'transform_selection', 'linear matrix offset pivot', op='affine', glyph=62), &
        command_entry(inspect_design_command, 'design.inspect', 'Project parameters', 'inspect_design', 'expressions dimensions features dependencies', glyph=icon_design_parameters), &
        command_entry(edit_dimension_command, 'design.edit', 'Edit parameters', 'edit_patch', 'dimension expression formula', op='dimension', glyph=icon_design_parameters), &
        command_entry(deform_command, 'model.deform', 'Free-form deformation', edit_action, 'ffd free form control lattice bend warp weight', glyph=icon_free_form_deformation), &
        command_entry(primitive_command, 'model.create', 'Create geometry', 'build_model', 'primitive shape', glyph=30), &
        command_entry(extrude_command, 'model.extrude', 'Extrude', 'construct', 'construction profile direction displacement surface volume', op='extrude', glyph=77), &
        command_entry(revolve_command, 'model.revolve', 'Revolve', 'construct', 'construction profile axis angle surface volume', op='revolve', glyph=78), &
        command_entry(sweep_command, 'model.sweep', 'Sweep', 'construct', 'construction profile path spine translation', op='sweep', glyph=79), &
        command_entry(loft_command, 'model.loft', 'Loft', 'construct', 'construction interpolate ordered sections surface volume', op='loft', glyph=80), &
        command_entry(mirror_command, 'model.mirror', 'Mirror across a plane', 'pattern_selection', 'reflect copy symmetry', op='mirror', caption='Mirror', glyph=icon_mirror), &
        command_entry(linear_pattern_command, 'model.linear-pattern', 'Linear pattern', 'pattern_selection', 'array translate copy repeat', op='linear', glyph=icon_linear_pattern), &
        command_entry(circular_pattern_command, 'model.circular-pattern', 'Circular pattern', 'pattern_selection', 'radial rotate polar array copy', op='circular', glyph=icon_circular_pattern), &
        command_entry(fill_surface_command, 'model.fill-surface', 'Fill surface from four curves', 'construct', 'boundary transfinite Coons', op='fill_surface', caption='Fill surface', glyph=24), &
        command_entry(fill_volume_command, 'model.fill-volume', 'Fill volume from six faces', 'construct', 'boundary transfinite block', op='fill_volume', caption='Fill volume', glyph=8), &
        command_entry(fillet_command, 'model.fillet', 'Fillet profile corners', 'construct', 'round radius tangent arc polyline', op='fillet', caption='Fillet', glyph=icon_fillet), &
        command_entry(chamfer_command, 'model.chamfer', 'Chamfer profile corners', 'construct', 'bevel asymmetric setback polyline', op='chamfer', caption='Chamfer', glyph=icon_chamfer), &
        command_entry(project_duplicate_command, 'model.duplicate', 'Duplicate selected patch', edit_action, 'copy object project', min_dimension=1, caption='Duplicate patch', glyph=icon_duplicate), &
        command_entry(project_rename_command, 'model.rename', 'Rename selected patch', 'rename_patch', 'name label object project', caption='Rename patch', glyph=icon_edit), &
        command_entry(split_patch_command, 'model.split', 'Split at parameter', 'edit_patch', 'divide partition parameter modeling ruler', min_dimension=1, op='split', caption='Split patch', glyph=90), &
        command_entry(extract_patch_command, 'model.extract', 'Extract range', 'edit_patch', 'restrict trim bounded patch interval modeling', min_dimension=1, op='extract', glyph=91), &
        command_entry(extract_section_command, 'model.extract-section', 'Extract section', 'edit_patch', 'exact isoparametric surface curve slice', min_dimension=2, op='extract_section', glyph=icon_extract_section), &
        command_entry(bezier_command, 'model.bezier', 'Extract Bézier patches', 'edit_patch', 'decompose bezier elements', min_dimension=1, op='bezier', glyph=icon_extract_section), &
        command_entry(fit_bspline_command, 'model.fit-bspline', 'Fit B-spline from samples', 'edit_patch', 'fit polynomial grid json', min_dimension=1, op='fit_bspline', glyph=icon_knot_values), &
        command_entry(fit_nurbs_command, 'model.fit-nurbs', 'Fit NURBS from samples', 'edit_patch', 'fit rational grid json', min_dimension=1, op='fit_nurbs', glyph=icon_control_structure), &
        command_entry(sketch_command, 'design.sketch', 'Create constrained sketch', 'edit_patch', 'constraints dimensions json', op='sketch', glyph=icon_design_parameters), &
        command_entry(sketch_edge_command, 'design.sketch-edge', 'Link sketch segment', 'edit_patch', 'segment edge json', min_dimension=1, op='sketch_edge', glyph=icon_extract_section), &
        command_entry(nurbs_command, 'model.nurbs', 'Create NURBS from data', 'build_model', 'knots weights points json', op='nurbs', glyph=icon_control_structure), &
        command_entry(radial_command, 'model.radial', 'Create radial volume', 'build_curved_volume', 'stations sectors multipatch levels json', glyph=8), &
        command_entry(extract_edge_command, 'model.extract-edge', 'Extract edge', 'edit_patch', 'exact boundary curve', min_dimension=2, op='extract_edge', glyph=icon_extract_face), &
        command_entry(extract_face_command, 'model.extract-face', 'Extract face', 'edit_patch', 'exact volume boundary surface slice', min_dimension=3, op='extract_face', glyph=icon_extract_face), &
        command_entry(reverse_patch_command, 'model.reverse', 'Reverse parameter direction', 'edit_patch', 'flip orientation active axis U V W modeling', min_dimension=1, op='reverse', caption='Reverse direction', glyph=92), &
        command_entry(measure_geometry_command, 'model.measure', 'Measure geometry', 'measure', 'inspect length area volume dimensions', caption='Measure', glyph=icon_measure), &
        command_entry(add_patch_command, 'model.copy', 'Offset copy', 'copy_patch', 'new create duplicate existing patch displacement', caption='Offset copy', glyph=icon_offset_copy), &
        command_entry(undo_patch_command, 'model.undo', 'Undo modeling edit', 'undo', 'restore geometry point knot degree', shortcut='Ctrl+Z', caption='Undo', glyph=4), &
        command_entry(redo_patch_command, 'model.redo', 'Redo modeling edit', 'redo', 'restore last undone geometry change', shortcut='Ctrl+Shift+Z', caption='Redo', glyph=5), &
        command_entry(refine_command, 'model.refine', 'Refine patch', 'edit_patch', 'split spans subdivide h p k degree elevation', min_dimension=1, op='refine', glyph=64), &
        command_entry(project_remove_command, 'model.delete', 'Delete selection', 'delete', 'remove geometry meshes', shortcut='Delete', glyph=icon_delete), &
        command_entry(transform_exact_base+1, 'model.move', 'Exact move', 'transform_selection', 'numeric transform', op='move', glyph=9), &
        command_entry(transform_exact_base+2, 'model.rotate', 'Exact rotation', 'transform_selection', 'numeric transform', op='rotate', glyph=60), &
        command_entry(transform_exact_base+3, 'model.scale', 'Exact scale', 'transform_selection', 'numeric transform', op='scale', glyph=61), &
        command_entry(primitive_command+1, 'model.point', 'Point', 'build_model', 'create primitive', op='point', glyph=69), &
        command_entry(primitive_command+2, 'model.line', 'Line', 'build_model', 'create primitive', op='line', glyph=70), &
        command_entry(primitive_command+3, 'model.circle', 'Circle', 'build_model', 'create primitive', op='circle', glyph=71), &
        command_entry(primitive_command+4, 'model.arc', 'Arc', 'build_model', 'create primitive', op='arc', glyph=72), &
        command_entry(primitive_command+5, 'model.rectangle', 'Rectangle', 'build_model', 'create primitive', op='rectangle', glyph=73), &
        command_entry(primitive_command+6, 'model.box', 'Box', 'build_model', 'create primitive', op='box', glyph=74), &
        command_entry(primitive_command+7, 'model.cylinder', 'Cylinder surface', 'build_model', 'create primitive', op='cylinder', glyph=75), &
        command_entry(primitive_command+8, 'model.tube', 'Tube volume', 'build_model', 'create primitive', op='tube', glyph=76), &
        command_entry(frame_create_command, 'frame.create', 'New working frame', 'set_working_frame', 'coordinate system local plane axes', glyph=icon_add_frame, field='definition'), &
        command_entry(frame_choice_command, 'frame.choose', 'Choose working frame', 'set_working_frame', 'coordinate system world local', glyph=icon_frame), &
        command_entry(frame_align_command, 'frame.align', 'Align frames', 'transform_selection', 'transform coordinates source target', op='align', glyph=icon_align_frames), &
        command_entry(edit_controls_command, 'controls.edit', 'Control points & weights', 'edit_patch', 'edit coordinates xyz weight', shortcut='Ctrl+E', op='control', caption='Points + weights', glyph=22), &
        command_entry(show_knots_command, 'knots.show', 'Edit knots in domain', view_action, 'knot vectors topology handle editor', min_dimension=1, glyph=icon_knot_values), &
        command_entry(domain_details_command, 'knots.groups', 'Show knot groups', view_action, 'parameter knot editing domain table', min_dimension=1, glyph=icon_knot_values), &
        command_entry(insert_knot_command, 'knots.insert', 'Insert knot', 'edit_patch', 'add knot refine multiplicity ruler', min_dimension=1, op='insert_knot', glyph=icon_insert_knot), &
        command_entry(remove_knot_command, 'knots.remove', 'Remove knot', 'edit_patch', 'delete knot multiplicity ruler', min_dimension=1, op='remove_knot', glyph=icon_remove_knot), &
        command_entry(edit_knot_values_command, 'knots.values', 'Edit knot values', 'edit_patch', 'move modify knot vector', min_dimension=1, op='set_knot_values', caption='Knot values', glyph=icon_knot_values), &
        command_entry(edit_interval_command, 'knots.domain', 'Set parameter range', 'edit_patch', 'domain bounds range reparameterize', min_dimension=1, op='set_interval', caption='Set domain', glyph=63), &
        command_entry(knots_u_command, 'knots.u', 'Knot axis U', view_action, 'parameter space knot vector', min_dimension=1, glyph=icon_knot_values), &
        command_entry(knots_v_command, 'knots.v', 'Knot axis V', view_action, 'parameter space knot vector', min_dimension=2, glyph=icon_knot_values), &
        command_entry(knots_w_command, 'knots.w', 'Knot axis W', view_action, 'parameter space knot vector', min_dimension=3, glyph=icon_knot_values), &
        command_entry(domain_select_command, 'knots.select-tool', 'Activate the Select Knot tool', view_action, min_dimension=1, caption='Select knot', glyph=icon_select), &
        command_entry(domain_insert_command, 'knots.insert-tool', 'Activate the Insert Knot tool', view_action, min_dimension=1, caption='Insert knot on ruler', glyph=icon_insert_knot), &
        command_entry(domain_split_command, 'knots.split-tool', 'Split at a ruler position', view_action, 'domain parameter space', min_dimension=1, caption='Split on ruler', glyph=90), &
        command_entry(domain_remove_command, 'knots.remove-tool', 'Activate the Remove Knot tool', view_action, min_dimension=1, caption='Remove knot on ruler', glyph=icon_remove_knot), &
        command_entry(elevate_degree_command, 'degree.elevate', 'Elevate degree', 'edit_patch', 'increase degree refine order', min_dimension=1, op='elevate_degree', glyph=icon_degree_elevate), &
        command_entry(reduce_degree_command, 'degree.reduce', 'Reduce degree', 'edit_patch', 'lower degree tolerance order', min_dimension=1, op='reduce_degree', glyph=icon_degree_reduce), &
        command_entry(inspect_patch_command, 'patch.inspect', 'Show domain plots', view_action, 'parameter space basis plot', min_dimension=1, caption='Domain plots', glyph=icon_parameter_panels), &
        command_entry(new_multipatch_command, 'multipatch.create', 'New multipatch', 'assemble', 'create group assembly connect multi-patch interfaces', shortcut='Ctrl+Shift+M', caption='New multipatch…', glyph=icon_new_multipatch), &
        command_entry(edit_multipatch_command, 'multipatch.edit', 'Edit assembly', 'assemble', 'manage assembly group membership connection interface', caption='Edit multipatch…', glyph=88, field='id'), &
        command_entry(insert_assembly_knot_command, 'multipatch.insert-knot', 'Insert multipatch knot', 'edit_patch', 'refine assembly connected knot split span', op='insert_knot', glyph=icon_insert_knot), &
        command_entry(elevate_assembly_degree_command, 'multipatch.elevate-degree', 'Elevate multipatch degree', 'edit_patch', 'refine assembly connected increase degree', op='elevate_degree', glyph=icon_degree_elevate), &
        command_entry(interface_guides_command, 'multipatch.interfaces', 'Continuity', view_action, 'multipatch join highlight boundaries show interfaces', glyph=icon_interfaces, switch=.true.), &
        command_entry(patch_colors_command, 'multipatch.colors', 'Color patches', view_action, 'multipatch members colors', glyph=icon_patch_colors, switch=.true.), &
        command_entry(interface_issues_command, 'multipatch.issues', 'Interface issues', view_action, 'multipatch invalid ambiguous unjoined', glyph=icon_interface_issues, switch=.true.), &
        command_entry(validate_multipatch_command, 'multipatch.validate', 'Check interfaces', view_action, 'verify connection interface continuity diagnostics', glyph=icon_interface_check), &
        command_entry(remove_multipatch_command, 'multipatch.dissolve', 'Dissolve multipatch', 'delete', 'delete assembly group', glyph=36), &
        command_entry(mesh_sizing_command, 'mesh.sizing', 'Generate mesh', 'mesh', 'remesh regenerate structured sizing cell counts target size', glyph=icon_generate_mesh), &
        command_entry(mesh_edges_command, 'mesh.toggle-visibility', 'Show or hide selected meshes', edit_action, 'visibility generated mesh cells viewport', caption='Selected meshes', glyph=31), &
        command_entry(export_mesh_command, 'mesh.export', 'Export mesh (VTK)', 'export_file', 'save generated structured cells connectivity', glyph=icon_export, extension='.vtk'), &
        command_entry(mesh_sets_command, 'mesh.sets', 'Named sets', 'edit_set', 'FEM IGA named groups boundary nodes cells control points', glyph=icon_interfaces), &
        command_entry(simulation_run_command, 'simulation.run', 'Run simulation', 'set_simulation', 'FEM IGA external solver', op='run', selector='action', glyph=icon_run), &
        command_entry(simulation_stop_command, 'simulation.stop', 'Stop simulation', 'set_simulation', 'cancel external solver', op='stop', selector='action', glyph=icon_stop), &
        command_entry(simulation_accept_command, 'simulation.accept', 'Accept simulation results', 'set_simulation', 'store external solver fields', op='accept', selector='action', glyph=icon_check), &
        command_entry(simulation_manual_command, 'simulation.manual', 'Manual simulation updates', 'set_simulation', 'external solver', op='manual', selector='action', glyph=icon_settings), &
        command_entry(simulation_automatic_command, 'simulation.automatic', 'Automatic simulation updates', 'set_simulation', 'external solver', op='automatic', selector='action', glyph=icon_refresh), &
        command_entry(simulation_deferred_command, 'simulation.deferred', 'Deferred simulation updates', 'set_simulation', 'external solver', op='deferred', selector='action', glyph=icon_history), &
        command_entry(simulation_status_command, 'simulation.status', 'Simulation status', 'inspect_simulation', 'FEM IGA external solver', glyph=icon_probe), &
        command_entry(field_view_command, 'mesh.fields', 'Display fields', 'set_field_view', 'FEM IGA results palette range deformation legend time playback step speed loop live', glyph=icon_patch_colors), &
        command_entry(field_probe_command, 'mesh.probe', 'Probe field', 'probe_field', 'FEM IGA result value node cell control point time history plot', glyph=icon_probe), &
        command_entry(mesh_pick_command, 'mesh.pick', 'Pick mesh cells', view_action, 'select line quadrilateral hexahedron cell viewport', caption='Mesh cells', glyph=icon_mesh_pick, switch=.true.), &
        command_entry(geometry_display_command, 'view.geometry', 'Geometry', view_action, 'show hide CAD patches guides', glyph=24, switch=.true.), &
        command_entry(meshes_display_command, 'view.meshes', 'Meshes', view_action, 'show hide generated meshes', glyph=icon_mesh, switch=.true.), &
        command_entry(render_display_command, 'view.render', 'Render', view_action, 'materials textures lights shadows reflections', glyph=icon_light, switch=.true.), &
        command_entry(mesh_shaded_command, 'mesh.shaded', 'Filled mesh faces', view_action, 'shade solid faces wireframe mesh display appearance', glyph=icon_mesh_shaded, switch=.true.), &
        command_entry(scene_select_mesh_source_command, 'mesh.select-source', 'Select mesh source', view_action, 'locate original geometry in scene browser', glyph=icon_scene_reference), &
        command_entry(generate_mesh_command, 'mesh.generate', 'Generate mesh with current sizing', 'mesh', glyph=icon_generate_mesh), &
        command_entry(mesh_patch_counts_command, 'mesh.cell-counts', 'Mesh cell counts', 'mesh', field='patch_cells', glyph=icon_mesh_size), &
        command_entry(mesh_target_size_command, 'mesh.target-size', 'Mesh target size', 'mesh', glyph=icon_mesh_size, field='target_size'), &
        command_entry(camera_lens_command, 'camera.lens', 'Camera lens', 'set_camera', &
            'projection perspective orthographic sensor focal length field of view eye target up trace samples output pilot stratified', glyph=icon_lens), &
        command_entry(isometric_view_command, 'camera.isometric', 'Isometric view', view_action, 'camera reset home', shortcut='R', caption='Isometric', glyph=camera_icons(1)), &
        command_entry(fit_scene_command, 'camera.fit', 'Fit scene', view_action, 'camera frame visible geometry', shortcut='F', caption='Fit all', glyph=19), &
        command_entry(fit_selection_command, 'camera.fit-selection', 'Fit selection', view_action, 'camera frame all selected geometry', shortcut='Shift+F', glyph=icon_fit_selection), &
        command_entry(fit_around_panels_command, 'camera.fit-panels', 'Fit around panels', view_action, 'camera fit clear work area', caption='Fit area', glyph=icon_fit_panels), &
        command_entry(front_view_command, 'camera.front', 'Front view', view_action, 'camera orientation', caption='Front', glyph=camera_icons(2)), &
        command_entry(back_view_command, 'camera.back', 'Back view', view_action, 'camera orientation rear', caption='Back', glyph=camera_icons(3)), &
        command_entry(left_view_command, 'camera.left', 'Left view', view_action, 'camera orientation side', caption='Left', glyph=camera_icons(4)), &
        command_entry(right_view_command, 'camera.right', 'Right view', view_action, 'camera orientation side', caption='Right', glyph=camera_icons(5)), &
        command_entry(top_view_command, 'camera.top', 'Top view', view_action, 'camera orientation', caption='Top', glyph=camera_icons(6)), &
        command_entry(bottom_view_command, 'camera.bottom', 'Bottom view', view_action, 'camera orientation underside', caption='Bottom', glyph=camera_icons(7)), &
        command_entry(zoom_in_command, 'camera.zoom-in', 'Zoom in', view_action, 'camera magnify', shortcut='Ctrl++', glyph=7), &
        command_entry(zoom_out_command, 'camera.zoom-out', 'Zoom out', view_action, 'camera reduce', shortcut='Ctrl+-', glyph=6), &
        command_entry(frame_normal_command, 'camera.frame_normal', 'Look normal to working grid', edit_action, 'camera frame view', caption='Normal to grid', glyph=icon_frame_normal), &
        command_entry(translate_geometry_command, 'view.move-gizmo', 'Move', view_action, 'move shift offset', glyph=9), &
        command_entry(rotate_geometry_command, 'view.rotate-gizmo', 'Rotate', view_action, 'orientation angles pivot', glyph=60), &
        command_entry(scale_geometry_command, 'view.scale-gizmo', 'Scale', view_action, 'resize factors pivot', glyph=61), &
        command_entry(snap_off_command, 'view.snap-off', 'Turn snapping off', view_action, 'disable control placement snapping', caption='Off', glyph=snap_icons(1)), &
        command_entry(snap_vertex_command, 'view.snap-vertex', 'Snap to vertices', view_action, 'snap corner point control placement', caption='Vertices', glyph=snap_icons(vertex_snap)), &
        command_entry(snap_closest_command, 'view.snap-closest', 'Snap to closest point', view_action, 'snap geometry curve surface volume control placement', caption='Closest point', glyph=snap_icons(closest_snap)), &
        command_entry(select_tool_command, 'view.select', 'Select tool', view_action, 'pick probe cursor', caption='Click', glyph=icon_select), &
        command_entry(orbit_tool_command, 'view.orbit', 'Orbit tool', view_action, 'rotate navigate camera', caption='Orbit', glyph=icon_orbit), &
        command_entry(grid_spacing_command, 'view.grid-spacing', 'Grid spacing', 'set_workspace', 'snap grid step distance', glyph=icon_grid_spacing, field='grid_step'), &
        command_entry(box_selection_command, 'view.box', 'Use box selection in the viewport', view_action, caption='Box', glyph=icon_box_selection), &
        command_entry(lasso_selection_command, 'view.lasso', 'Use lasso selection in the viewport', view_action, caption='Lasso', glyph=icon_lasso_selection), &
        command_entry(transform_done_command, 'view.end-transform', 'Close the 3D transform handles', view_action, caption='End transform', glyph=icon_close), &
        command_entry(snap_command, 'view.snap', 'Toggle snapping', view_action, caption='Snap', glyph=icon_snap), &
        command_entry(snap_grid_command, 'view.snap-grid', 'Snap ordinary controls to the working grid', view_action, caption='Working grid', glyph=snap_icons(grid_snap)), &
        command_entry(control_drag_base, 'view.control-free', 'Drag controls freely', view_action, 'constraint unrestricted', caption=control_drag_names(0), glyph=control_drag_icons(0)), &
        command_entry(control_drag_base+1, 'view.control-x', 'Drag controls along working X', view_action, 'constraint axis', caption=control_drag_names(1), glyph=control_drag_icons(1)), &
        command_entry(control_drag_base+2, 'view.control-y', 'Drag controls along working Y', view_action, 'constraint axis', caption=control_drag_names(2), glyph=control_drag_icons(2)), &
        command_entry(control_drag_base+3, 'view.control-z', 'Drag controls along working Z', view_action, 'constraint axis', caption=control_drag_names(3), glyph=control_drag_icons(3)), &
        command_entry(control_drag_base+4, 'view.control-xy', 'Drag controls on working XY', view_action, 'constraint plane', caption=control_drag_names(4), glyph=control_drag_icons(4)), &
        command_entry(toggle_patch_visibility_command, 'display.toggle-visibility', 'Show or hide selection', edit_action, 'scene object visibility eye', shortcut='Ctrl+Shift+H', glyph=31), &
        command_entry(physical_knots_command, 'display.physical-knots', 'Knot lines', view_action, 'geometry viewport physical knot boundaries spans grid', glyph=63, switch=.true.), &
        command_entry(wireframe_layer_command, 'display.wire-layer', 'Face grid', view_action, 'display wire overlay surface volume parameter lattice', alternate_id=viewport_layer_base+1, glyph=icon_face_grid, switch=.true.), &
        command_entry(viewport_layer_base+parameter_lines_layer-1, 'display.parameter-lines', 'Parameter lines', view_action, 'display guides isocurves sample selection', glyph=24, switch=.true.), &
        command_entry(world_grid_command, 'display.ground-grid', 'Working grid', view_action, 'display viewport work plane', glyph=12, switch=.true.), &
        command_entry(color_command, 'display.color', 'Material', 'set_material', &
            'object appearance metallic roughness opacity rgb texture mapping detail emission height normal specular anisotropy clearcoat '// &
            'reflection transmission refraction ior tint absorption ray depth', glyph=37), &
        command_entry(lighting_command, 'display.lighting', 'Lighting', 'set_light_source', &
            'directional point spot rectangle disk color temperature sky sun environment panorama reflection shadows', glyph=icon_light), &
        command_entry(lighting_output_command, 'display.output', 'Lighting and output', 'set_material', &
            'exposure key light HDR white balance compression transfer', op='lighting', selector='action', glyph=icon_light), &
        command_entry(translucent_command, 'display.translucency', 'Translucent', edit_action, 'material color opaque transparent', glyph=icon_translucent), &
        command_entry(project_isolate_command, 'display.isolate', 'Isolate selection', view_action, 'hide other objects visibility scene', glyph=icon_isolate), &
        command_entry(project_show_all_command, 'display.show-all', 'Show all objects', edit_action, 'reveal unhide geometry and meshes visibility scene', caption='Show all', glyph=31), &
        command_entry(sampling_command, 'view.sampling', 'Sampling', 'set_workspace', &
            'viewport quality antialiasing spacing tolerance adaptive samples target fps', glyph=icon_quality), &
        command_entry(direct_nurbs_command, 'view.direct-nurbs', 'Direct NURBS', view_action, &
            'trace picking CAD ray intersections', glyph=icon_quality, switch=.true.), &
        command_entry(auto_fps_command, 'display.auto-fps', 'Auto FPS', view_action, 'viewport quality navigation zoom performance', glyph=icon_auto_fps, switch=.true.), &
        command_entry(clean_display_command, 'display.clean', 'Clean display', view_action, 'display preset shaded', glyph=icon_clean_display), &
        command_entry(control_structure_command, 'display.structure', 'Control structure', view_action, 'display preset net lattice polygon', min_dimension=1, glyph=icon_control_structure), &
        command_entry(shaded_display_command, 'display.shaded-faces', 'Shaded', view_action, 'display geometry faces', caption=trim(viewport_style_names(viewport_shaded)), glyph=viewport_style_icons(viewport_shaded)), &
        command_entry(geometry_edges_command, 'display.edges', 'Edges', view_action, 'show hide boundary outlines on shaded geometry', glyph=icon_bounding_edge, switch=.true.), &
        command_entry(wireframe_display_command, 'display.wireframe', 'Wireframe', view_action, 'display geometry mesh edges', caption=trim(viewport_style_names(viewport_wireframe)), glyph=viewport_style_icons(viewport_wireframe)), &
        command_entry(project_hide_selection_command, 'display.hide-selection', 'Hide selection', edit_action, 'scene object visibility', caption='Hide selected', glyph=32), &
        command_entry(shaded_edges_display_command, 'display.shaded-edges', 'Show filled faces and geometry edges', view_action, glyph=8), &
        command_entry(shaded_layer_command, 'display.shaded', 'Toggle shaded geometry', view_action, alternate_id=viewport_layer_base, caption='Fill selected faces', glyph=icon_bounding_face, switch=.true.), &
        command_entry(control_net_layer_command, 'display.control-net', 'Control net', view_action, alternate_id=viewport_layer_base+2, glyph=22, switch=.true.), &
        command_entry(viewport_layer_base+3, 'display.control-points', 'Control points', view_action, glyph=icon_control_points, switch=.true.), &
        command_entry(toggle_patch_inspection_command, 'layout.toggle-focus', 'Domain plots', view_action, 'show hide parameter panels basis plot inspection', shortcut='Shift+F11', min_dimension=1, glyph=icon_parameter_panels), &
        command_entry(restore_layout_command, 'layout.restore', 'Restore all panels', view_action, 'window layout workspace', caption='Restore panels', glyph=icon_refresh), &
        command_entry(toggle_assistant_command, 'layout.assistant', 'Toggle Assistant', view_action, 'open close show hide agent chat OpenCode Codex Claude Ollama', shortcut='Ctrl+Shift+A', caption='Assistant', glyph=icon_assistant, switch=.true.), &
        command_entry(canvas_command, 'layout.canvas', 'Toggle canvas only', view_action, 'full viewport ribbon hide panels', shortcut='Ctrl+Shift+F', caption='Canvas Only', glyph=icon_maximize, switch=.true.), &
        command_entry(fullscreen_command, 'layout.fullscreen', 'Toggle fullscreen', view_action, 'full screen window display', shortcut='F11', caption='Fullscreen', glyph=icon_fullscreen, switch=.true.), &
        command_entry(interaction_options_command, 'view.interaction', 'Interaction', local_only, 'orbit zoom navigation pick', glyph=icon_settings), &
        command_entry(appearance_options_command, 'view.appearance', 'Appearance', local_only, 'edges background axes selection markers', glyph=icon_settings), &
        command_entry(snap_options_command, 'view.snapping', 'Snap settings', local_only, 'rotate scale increment radius', glyph=icon_settings), &
        command_entry(reset_presentation_command, 'layout.reset-defaults', 'Reset saved workspace layout and controls', edit_action, caption='Restore workspace defaults', glyph=icon_settings), &
        command_entry(toggle_panel_command_base+1, 'layout.scene', 'Scene panel', view_action, caption='Scene', glyph=2, switch=.true.), &
        command_entry(toggle_panel_command_base+5, 'layout.domain', 'Parameter Space', view_action, min_dimension=1, glyph=icon_domain_panel, switch=.true.), &
        command_entry(toggle_panel_command_base+6, 'layout.basis', 'Basis Plot', view_action, min_dimension=1, glyph=icon_basis_panel, switch=.true.), &
        command_entry(toggle_panel_command_base+8, 'layout.inspector', 'Inspector panel', view_action, caption='Inspector', glyph=40, switch=.true.), &
        command_entry(close_panel_command_base+1, 'layout.close-scene', 'Close Scene', view_action, glyph=icon_close), &
        command_entry(close_panel_command_base+5, 'layout.close-domain', 'Close Parameter Space', view_action, glyph=icon_close), &
        command_entry(close_panel_command_base+6, 'layout.close-basis', 'Close Basis Plot', view_action, glyph=icon_close), &
        command_entry(close_panel_command_base+8, 'layout.close-inspector', 'Close Inspector', view_action, glyph=icon_close), &
        command_entry(inspector_section_command_base+1, 'inspector.probe', 'Probe', 'set_workspace', 'inspector selection_probe', field='selection_probe', switch=.true., glyph=icon_probe), &
        command_entry(inspector_section_command_base+2, 'inspector.diagnostics', 'Diagnostics', 'set_workspace', 'inspector', field='diagnostics', switch=.true., glyph=icon_warning), &
        command_entry(show_inspector_command, 'inspector.show', 'Geometry Inspector', view_action, 'selection probe panel', caption='Inspector', glyph=40), &
        command_entry(parameter_grid_command, 'domain.grid', 'Toggle parameter grid', view_action, 'domain overlay', min_dimension=1, switch=.true., glyph=12), &
        command_entry(basis_support_command, 'domain.support', 'Toggle basis support', view_action, 'domain overlay', min_dimension=1, switch=.true., glyph=icon_basis_panel), &
        command_entry(domain_probe_command, 'domain.probe', 'Switch Parameter Space to the probe tool', view_action, min_dimension=1, caption='Probe in Parameter Space', glyph=icon_probe), &
        command_entry(domain_reset_command, 'domain.reset-view', 'Reset the parameter view', view_action, min_dimension=1, caption='Reset parameter view', glyph=icon_refresh), &
        command_entry(domain_zoom_in_command, 'domain.zoom-in', 'Zoom in on Parameter Space', view_action, min_dimension=1, glyph=7), &
        command_entry(domain_zoom_out_command, 'domain.zoom-out', 'Zoom out of Parameter Space', view_action, min_dimension=1, glyph=6), &
        command_entry(show_basis_command, 'basis.show', 'Show basis plot', view_action, 'basis inspector derivative panel', min_dimension=1, caption='Basis Plot', glyph=23), &
        command_entry(basis_u_command, 'basis.u', 'Basis in U', view_action, 'function chart plot', min_dimension=1, glyph=23), &
        command_entry(basis_v_command, 'basis.v', 'Basis in V', view_action, 'function chart plot', min_dimension=2, glyph=23), &
        command_entry(basis_w_command, 'basis.w', 'Basis in W', view_action, 'function chart plot', min_dimension=3, glyph=23), &
        command_entry(basis_du_command, 'basis.du', 'Derivative in U', view_action, 'basis chart plot', min_dimension=1, glyph=91), &
        command_entry(basis_dv_command, 'basis.dv', 'Derivative in V', view_action, 'basis chart plot', min_dimension=2, glyph=91), &
        command_entry(basis_dw_command, 'basis.dw', 'Derivative in W', view_action, 'basis chart plot', min_dimension=3, glyph=91), &
        command_entry(basis_functions_command, 'basis.functions', 'Show basis functions on the active axis', view_action, min_dimension=1, caption='Basis functions on active axis', glyph=23), &
        command_entry(basis_derivative_command, 'basis.derivative', 'Show the first derivative on the active axis', view_action, min_dimension=1, caption='First derivative on active axis', glyph=91), &
        command_entry(basis_legend_command, 'basis.legend', 'Toggle the basis plot legend', view_action, min_dimension=1, switch=.true., caption='Series legend', glyph=icon_basis_panel), &
        command_entry(basis_probe_command, 'basis.probe', 'Toggle the basis plot probe guide', view_action, min_dimension=1, switch=.true., caption='Probe guide', glyph=icon_probe), &
        command_entry(reset_probe_command, 'probe.reset', 'Reset probe', view_action, 'parameter coordinates selection', min_dimension=1, glyph=icon_refresh), &
        command_entry(about_command, 'help.about', 'About ForCAD Studio', local_only, 'application information', glyph=icon_studio), &
        command_entry(interaction_guide_command, 'help.guide', 'Interaction guide', local_only, 'help shortcuts keyboard', shortcut='F1', caption='Help', glyph=16) ]
contains
    function deformation_action_label(name,mode) result(label)
        character(*),intent(in) :: name,mode
        character(:),allocatable :: label
        if(name=='inspect_lattice')then
            label='Inspect control lattice'
        else
            select case(mode)
            case('preview')
                label='Preview deformation'
            case('cancel')
                label='Cancel deformation'
            case default
                label='Apply deformation'
            end select
        end if
    end function

    pure logical function direct_command(self)
        type(command_entry), intent(in) :: self
        direct_command=self%route==view_action.or.self%route==edit_action
    end function direct_command

    pure logical function registered_command(id) result(registered)
        integer,intent(in) :: id
        registered=id>0.and.(any(commands%id==id).or.any(commands%alternate_id==id).or. &
            any(widget_only==id).or.any(studio_samples%command==id))
    end function registered_command

    pure integer function index_by_key(key) result(i)
        character(*), intent(in) :: key
        i=findloc(commands%key,key,dim=1)
    end function index_by_key

    pure integer function index_by_id(id) result(i)
        integer,intent(in) :: id
        i=findloc(commands%id,id,dim=1)
        if(i==0.and.id>0)i=findloc(commands%alternate_id,id,dim=1)
    end function index_by_id

    ! Popup menus and the finder mark commands that first request further input.
    pure function popup_label(id,caption) result(label)
        integer,intent(in) :: id
        character(*),intent(in) :: caption
        character(:),allocatable :: label

        select case(id)
        case(new_project_command,open_project_command,save_as_command,project_folder_command, &
             import_project_command,import_iges_command,export_iges_command,export_vtk_command,export_fortran_command, &
             export_mesh_command, &
             edit_controls_command,edit_knot_values_command, &
             remove_multipatch_command)
            label=trim(caption)//'…'
        case default
            label=trim(caption)
        end select
    end function popup_label

    pure function command_visual(command,fallback_label,fallback_icon) result(visual)
        integer,intent(in) :: command,fallback_icon
        character(*),intent(in) :: fallback_label
        type(command_presentation_t) :: visual
        integer :: i

        visual=command_presentation_t(fallback_label,fallback_icon)
        select case(command)
        case(find_command)
            visual=command_presentation_t('Find command',27)
        case(diagnose_with_ai_command)
            visual=command_presentation_t('Ask Assistant…',icon_assistant)
        case(toggle_parameter_panels_command)
            visual=command_presentation_t('Domain plots',icon_parameter_panels)
        case default
            i=command_index(command)
            if(i==0)return
            visual%shortcut=commands(i)%shortcut
            visual%glyph=commands(i)%glyph
            if(len_trim(commands(i)%caption)>0)then
                visual%caption=trim(commands(i)%caption)
            else
                visual%caption=trim(commands(i)%label)
            end if
        end select
    end function command_visual

    pure logical function command_requires_approval(key) result(required)
        character(*), intent(in) :: key
        integer :: i
        i=command_index(key)
        required=.true.
        if(i>0)required=operation_needs_approval(commands(i)%route)
    end function command_requires_approval

    pure logical function operation_needs_approval(route,preview) result(required)
        character(*),intent(in) :: route
        logical,intent(in),optional :: preview

        required=.true.
        select case(route)
        case(view_action,'preview_model','inspect','inspect_design','closest_point','inspect_patch','inspect_assembly','inspect_view', &
             'preview_interfaces','preview_refinement','preview_controls','preview_mesh','inspect_mesh_quality', &
             'inspect_sets','inspect_fields','probe_field','set_field_view','inspect_simulation', &
             'measure','list_commands','list_project_tabs','studio_skill','inspect_lattice','select','set_selection', &
             'select_region','set_probe','set_camera','set_parameter_view','set_workspace','set_mesh_view','pick_mesh_cell')
            required=.false.
        case('construct','pattern_selection')
            if(present(preview))required=.not.preview
        case default
            continue
        end select
    end function operation_needs_approval

    pure logical function command_records_edit(entry) result(records)
        type(command_entry),intent(in) :: entry

        select case(entry%id)
        case(simulation_run_command,simulation_stop_command,simulation_manual_command:simulation_deferred_command, &
            copy_geometry_command,deform_command,frame_normal_command,reset_presentation_command)
            records=.false.
        case default
            records=operation_records_edit(entry%route)
        end select
    end function command_records_edit

    pure logical function operation_records_edit(route) result(records)
        character(*),intent(in) :: route

        select case(route)
        case('undo','redo','switch_project_tab','open_project','close_project_tab','new_project','save_project','export_file',local_only)
            records=.false.
        case default
            records=operation_needs_approval(route)
        end select
    end function operation_records_edit

    pure logical function command_enabled(id,state) result(enabled)
        integer, intent(in) :: id
        type(command_context), intent(in) :: state
        integer :: i
        i=command_index(id)
        enabled=.false.
        if(i>0)enabled=command_available(commands(i),state)
    end function command_enabled

    pure logical function command_available(self,state) result(enabled)
        type(command_entry), intent(in) :: self
        type(command_context), intent(in) :: state
        logical :: patch, profile, geometry

        enabled=state%entity_kind>=self%min_dimension.and.state%entity_kind<=3
        if(.not.enabled)return
        patch=state%can_edit.and..not.state%has_multipatch
        profile=state%has_curve.or.state%has_surface.or.state%has_profile
        geometry=profile.or.state%has_volume
        select case(self%id)
        case(select_curve_command)
            enabled=state%has_curve
        case(select_surface_command)
            enabled=state%has_surface
        case(select_volume_command)
            enabled=state%has_volume
        case(fit_scene_command,fit_around_panels_command)
            enabled=(state%has_visible_geometry.and.state%show_geometry).or.state%has_visible_mesh
        case(fit_selection_command)
            enabled=state%can_fit_selection
        case(scene_reveal_command)
            enabled=state%has_selection
        case(scene_exit_isolation_command)
            enabled=state%has_isolation
        case(copy_geometry_command)
            enabled=state%can_copy
        case(paste_geometry_command)
            enabled=state%can_paste
        case(project_duplicate_command,project_rename_command)
            enabled=patch
        case(project_remove_command,project_hide_selection_command)
            enabled=state%has_selection
        case(measure_geometry_command)
            enabled=state%can_measure
        case(export_iges_command)
            enabled=patch.and.state%entity_kind<3
        case(export_vtk_command)
            enabled=state%has_shape
        case(export_fortran_command)
            enabled=state%has_project
        case(export_mesh_command)
            enabled=state%can_export_mesh
        case(mirror_command,linear_pattern_command,circular_pattern_command)
            enabled=state%can_pattern
        case(fillet_command,chamfer_command)
            enabled=state%has_curve
        case(fill_surface_command:fill_volume_command)
            enabled=state%can_fill(self%id-fill_surface_command+1)
        case(add_patch_command)
            enabled=geometry
        case(scene_select_mesh_source_command)
            enabled=state%has_selected_mesh
        case(domain_probe_command,domain_reset_command,domain_zoom_in_command,domain_zoom_out_command,domain_details_command, &
             basis_functions_command,basis_derivative_command,basis_legend_command,basis_probe_command, &
             parameter_grid_command,basis_support_command,toggle_panel_command_base+5,toggle_panel_command_base+6, &
             inspect_patch_command,toggle_patch_inspection_command)
            enabled=patch
        case(close_panel_command_base+1:close_panel_command_base+8)
            enabled=state%panel_open(self%id-close_panel_command_base)
        case(domain_select_command,domain_insert_command,domain_split_command)
            enabled=patch.and.state%domain_knots_active
        case(domain_remove_command)
            enabled=patch.and.state%domain_knots_active.and.state%can_remove_active_knot
        case(deform_command)
            enabled=state%can_deform
        case(color_command)
            enabled=state%can_style.or.state%project_appearance
        case(translucent_command)
            enabled=state%can_style
        case(frame_align_command)
            enabled=state%has_shape.and.state%can_transform
        case(transform_command,affine_geometry_command,transform_exact_base+1:transform_exact_base+3)
            enabled=state%can_transform.or.state%can_transform_gizmo
        case(translate_geometry_command,rotate_geometry_command,scale_geometry_command)
            enabled=state%can_transform_gizmo
        case(transform_done_command)
            enabled=state%transform_active
        case(toggle_patch_visibility_command,project_isolate_command)
            enabled=state%has_selection
        case(project_show_all_command)
            enabled=geometry.or.state%has_mesh
        case(physical_knots_command)
            enabled=state%has_visible_geometry.and.state%show_geometry
        case(reset_probe_command,basis_u_command:basis_w_command,knots_u_command:knots_w_command, &
             show_knots_command,show_basis_command)
            enabled=patch
        case(control_structure_command,control_net_layer_command,viewport_layer_base+3,viewport_layer_base+parameter_lines_layer-1)
            enabled=state%has_guides
        case(inspector_section_command_base+1:inspector_section_command_base+2)
            enabled=state%panel_open(8)
        case(edit_controls_command)
            enabled=patch.or.state%can_edit_assembly_controls
        case(insert_assembly_knot_command,elevate_assembly_degree_command)
            enabled=state%can_edit_assembly_controls
        case(pick_multipatch_command)
            enabled=state%show_geometry
        case(basis_du_command:basis_dw_command,insert_knot_command,elevate_degree_command,edit_interval_command,refine_command)
            enabled=patch
        case(remove_knot_command,edit_knot_values_command)
            enabled=patch.and.state%can_remove_knot
        case(reduce_degree_command)
            enabled=patch.and.state%can_reduce_degree
        case(reverse_patch_command)
            enabled=patch.and.state%can_restructure_patch
        case(sketch_edge_command)
            enabled=patch.and.state%can_link_segment
        case(extract_edge_command)
            enabled=patch.and.state%can_extract_edge
        case(split_patch_command,extract_patch_command,extract_section_command,extract_face_command, &
             bezier_command,fit_bspline_command,fit_nurbs_command)
            enabled=patch
        case(undo_patch_command)
            enabled=state%can_undo
        case(redo_patch_command)
            enabled=state%can_redo
        case(extrude_command,revolve_command)
            enabled=profile
        case(sweep_command)
            enabled=state%can_sweep
        case(loft_command)
            enabled=state%can_loft
        case(new_multipatch_command)
            enabled=state%can_create_multipatch
        case(edit_multipatch_command,remove_multipatch_command,validate_multipatch_command)
            enabled=state%has_multipatch
        case(interface_guides_command,patch_colors_command,interface_issues_command)
            enabled=state%has_multipatch.and.state%show_geometry
        case(generate_mesh_command,mesh_sizing_command,mesh_target_size_command)
            enabled=state%can_mesh
        case(mesh_patch_counts_command)
            enabled=state%can_mesh.and.state%has_multipatch
        case(simulation_run_command)
            enabled=state%solver_ready
        case(simulation_stop_command)
            enabled=state%solver_connected.and.state%solver_running
        case(simulation_accept_command)
            enabled=state%solver_connected.and.state%solver_results.and..not.state%solver_running
        case(simulation_manual_command:simulation_deferred_command)
            enabled=state%solver_connected
        case(simulation_status_command)
            enabled=state%has_project.or.state%solver_connected
        case(mesh_sets_command)
            enabled=state%has_field_owner
        case(field_view_command)
            enabled=state%can_view_field
        case(field_probe_command)
            enabled=state%can_probe_field
        case(mesh_edges_command)
            enabled=state%has_mesh_targets
        case(mesh_pick_command)
            enabled=state%has_visible_mesh
        case(mesh_shaded_command)
            enabled=state%has_shaded_mesh
        case default
            continue
        end select
    end function command_available

    ! Only routes with their own typed target resolver can run independently
    ! of the current selection. The resolver still checks the exact object.
    pure function explicit_target_field(entry) result(field)
        type(command_entry), intent(in) :: entry
        character(8) :: field

        field=''
        select case(entry%route)
        case('edit_patch')
            if(entry%op/='dimension'.and.entry%op/='sketch')field='target'
        case('mesh','edit_set','probe_field','set_field_view')
            field='target'
        case('rename_patch','measure')
            field='id'
        case('assemble')
            if(entry%id==edit_multipatch_command)field='id'
        case default
            continue
        end select
    end function explicit_target_field

    pure logical function explicit_target_available(entry,state) result(available)
        type(command_entry), intent(in) :: entry
        type(command_context), intent(in) :: state

        available=len_trim(explicit_target_field(entry))>0
        if(.not.available)return
        select case(entry%id)
        case(mesh_sets_command,field_probe_command)
            available=state%has_mesh.or.state%has_curve.or.state%has_surface.or.state%has_volume
        case(field_view_command)
            available=state%has_mesh
        case(sketch_edge_command)
            available=state%has_sketch
        case(edit_multipatch_command,mesh_patch_counts_command,insert_assembly_knot_command,elevate_assembly_degree_command)
            available=state%has_assemblies
        case default
            available=state%has_volume.or.(state%has_surface.and.entry%min_dimension<=2).or. &
                (state%has_curve.and.entry%min_dimension<=1)
        end select
    end function explicit_target_available

    pure function search_commands(state,input,assistant) result(indices)
        type(command_context), intent(in) :: state
        character(*), intent(in) :: input
        logical,intent(in),optional :: assistant
        logical :: finder
        integer,allocatable :: indices(:)
        character(:),allocatable :: query,label,shortcut,terms
        integer :: i,rank,n,ranks(size(commands))

        finder=.true.
        if(present(assistant))finder=.not.assistant
        query=lowercase(trim(adjustl(input)))
        ranks=-1
        do i=1,size(commands)
            ! Keep distinct Assistant actions for starting a tool and committing
            ! an edit, but offer only one route to the same fields in the finder.
            if(finder)then
                if(any(commands(i)%id==[domain_insert_command,domain_remove_command,domain_split_command]))cycle
                if(commands(i)%id>transform_exact_base.and.commands(i)%id<=transform_exact_base+3.and.state%can_transform_gizmo)cycle
            else if(commands(i)%route=='set_simulation'.and..not.state%solver_permitted)then
                cycle
            else if(commands(i)%route==local_only)then
                cycle
            end if
            if(.not.command_available(commands(i),state))then
                if(finder)cycle
                if(.not.explicit_target_available(commands(i),state))cycle
            end if
            ranks(i)=0
            if(len(query)==0)cycle
            label=lowercase(trim(commands(i)%label))
            shortcut=lowercase(trim(commands(i)%shortcut))
            if(query==label.or.query==shortcut.or.query==commands(i)%key)then
                ranks(i)=3
            else if(index(label,query)==1)then
                ranks(i)=2
            else if(matches(query,label))then
                ranks(i)=1
            else
                terms=label//' '//lowercase(trim(commands(i)%caption))//' '//shortcut//' '//trim(commands(i)%key)//' '//trim(commands(i)%op)//' '//lowercase(trim(commands(i)%keywords))
                if(.not.matches(query,terms))ranks(i)=-1
            end if
        end do
        allocate(indices(count(ranks>=0)))
        n=0
        do rank=maxval(ranks),0,-1
            do i=1,size(commands)
                if(ranks(i)/=rank)cycle
                n=n+1
                indices(n)=i
            end do
        end do
    end function search_commands

    pure logical function matches(query,haystack)
        character(len=*), intent(in) :: query, haystack
        character(:), allocatable :: term
        integer :: first, last, position
        first=1
        do while (first<=len(query))
            if (index(' '//achar(9),query(first:first))>0) then
                first=first+1
                cycle
            end if
            last=first
            do while (last<=len(query))
                if (index(' '//achar(9),query(last:last))>0) exit
                last=last+1
            end do
            term=query(first:last-1)
            if (len(term)==1.and.index('uvw',term)>0.and.len_trim(adjustl(query))>1) then
                ! Axis initials are words in a multiword query. W must not match "show" or "view".
                position=index(' '//haystack//' ',' '//term//' ')
            else
                position=index(haystack,term)
            end if
            if (position==0) then
                matches=.false.
                return
            end if
            first=last
        end do
        matches=.true.
    end function matches

    pure function lowercase(input) result(output)
        character(len=*), intent(in) :: input
        character(len=len(input)) :: output
        integer :: i, letter
        output=input
        do i=1,len(input)
            letter=iachar(input(i:i))
            if (letter>=iachar('A').and.letter<=iachar('Z')) output(i:i)=achar(letter+32)
        end do
    end function lowercase

end module forcad_studio_command_registry
