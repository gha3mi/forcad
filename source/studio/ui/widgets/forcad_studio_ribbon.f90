module forcad_studio_ribbon
    use forcad_studio_commands, only: interaction_options_command, appearance_options_command, fill_surface_command, &
        fill_volume_command, fillet_command, chamfer_command, mirror_command, linear_pattern_command, circular_pattern_command, &
        camera_lens_command, lighting_command, inspect_design_command, measure_geometry_command, toggle_panel_command_base, &
        new_project_command, undo_patch_command, redo_patch_command, edit_controls_command, translate_geometry_command, &
        transform_command, affine_geometry_command, toggle_assistant_command, home_command, open_project_command, &
        save_project_command, save_as_command, project_folder_command, export_iges_command, export_vtk_command, &
        export_fortran_command, units_command, import_project_command, copy_geometry_command, paste_geometry_command, &
        close_project_tab_command, toggle_patch_inspection_command, insert_knot_command, remove_knot_command, &
        edit_knot_values_command, edit_interval_command, elevate_degree_command, reduce_degree_command, mesh_sizing_command, &
        simulation_run_command, simulation_stop_command, simulation_accept_command, &
        mesh_sets_command, field_view_command, field_probe_command, &
        mesh_edges_command, mesh_pick_command, mesh_shaded_command, export_mesh_command, fit_scene_command, &
        fit_selection_command, fit_around_panels_command, color_command, translucent_command, toggle_patch_visibility_command, &
        restore_layout_command, clean_display_command, viewport_layer_base, viewport_layer_count, parameter_lines_layer, &
        world_grid_command, viewport_style_count, viewport_style_commands, viewport_style_names, viewport_shaded, &
        geometry_edges_command, viewport_wireframe, physical_knots_command, canvas_command, refine_command, split_patch_command, &
        extract_patch_command, reverse_patch_command, extract_section_command, extract_face_command, new_multipatch_command, &
        sketch_command,sketch_edge_command, &
        bezier_command, fit_bspline_command, fit_nurbs_command, nurbs_command, radial_command, extract_edge_command, &
        edit_multipatch_command, validate_multipatch_command, interface_guides_command, patch_colors_command, &
        interface_issues_command, remove_multipatch_command, insert_assembly_knot_command, elevate_assembly_degree_command, &
        extrude_command, revolve_command, sweep_command, loft_command, primitive_command, add_patch_command, &
        clear_selection_command, box_selection_command, lasso_selection_command, pick_multipatch_command, pick_controls_command, &
        project_duplicate_command, project_rename_command, project_remove_command, back_view_command, left_view_command, &
        right_view_command, bottom_view_command, about_command, interaction_guide_command, model_ribbon_tab, &
        reset_controls_command, reset_presentation_command, close_window_command, select_curve_command, select_surface_command, &
        select_volume_command, screenshot_command, import_iges_command, isometric_view_command, front_view_command, &
        top_view_command, zoom_in_command, zoom_out_command, select_tool_command, orbit_tool_command, frame_align_command, &
        deform_command
    use forcad_studio_status_hints, only: set_status_hint, set_tab_status_hint, watch_status_hint, register_status_menu
    use qt, only: QAction,QComboBox,QWidget,QToolButton,QPushButton,QMenu,QLabel,QSize,QHBoxLayout,QVBoxLayout,QGridLayout,QTabWidget,QTabBar, &
        QSizePolicy_Fixed,QSizePolicy_Ignored,QScrollArea,Qt_ScrollBarAsNeeded,Qt_ScrollBarAlwaysOff, &
        QToolButton_InstantPopup,Qt_AlignCenter,Qt_AlignTop,Qt_AlignRight,Qt_AlignVCenter, &
        Qt_ToolButtonIconOnly,Qt_ToolButtonTextBesideIcon, &
        Qt_ToolButtonTextUnderIcon
    use forcad_studio_state, only: studio_t
    use forcad_studio_theme, only: studio_tooltip,studio_ribbon_fill,build_opaque_panel
    use forcad_studio_workspace_widgets, only: studio_ribbon_controls,ribbon_item
    use forcad_studio_icons, only: icon_run, icon_stop, icon_check, icon_probe, icon_lens, icon_light, icon_align_frames, icon_interfaces, icon_patch_colors, &
        icon_studio, icon_interface_issues, icon_parameter_panels, icon_select, icon_clear_selection, icon_orbit, icon_control_points, &
        icon_face_grid, icon_bounding_face, icon_mirror, icon_linear_pattern, icon_circular_pattern, icon_fillet, icon_chamfer, &
        line_icon, icon_close, icon_fit_selection, icon_fit_panels, icon_export, icon_mesh, icon_measure, icon_design_parameters, &
        icon_delete, icon_box_selection, icon_lasso_selection, icon_mesh_pick, icon_mesh_shaded, icon_free_form_deformation, &
        icon_bounding_edge, viewport_style_icons, icon_degree_elevate, icon_degree_reduce, icon_extract_section, &
        icon_extract_face, icon_generate_mesh, icon_refresh, icon_maximize, icon_duplicate, icon_offset_copy, icon_knot_values, &
        icon_pick_multipatch, icon_new_multipatch, icon_clean_display, icon_control_structure, icon_domain_panel, &
        icon_basis_panel
    use forcad_studio_quality_controls, only: build_quality_controls
    use forcad_studio_viewport_camera, only: camera_names,camera_icons,set_grid_plane,set_camera_reference,grid_plane_names
    use forcad_studio_core_primitives, only: primitive_names, point_shape, line_shape, circle_shape, arc_shape, rectangle_shape, &
        cylinder_shape, box_shape, tube_shape




    implicit none(type, external)
    private
    character(10),parameter :: tab_names(0:6)=[character(10)::'Project','Create','Model','Patch','Multipatch','Mesh','View']

    public :: studio_ribbon_controls, build_ribbon
    public :: parameter_directions, camera_commands, camera_names, sync_ribbon_density

    integer, parameter :: ribbon_tile_height=52, ribbon_stacked_height=24
    character(len=3),parameter :: parameter_directions='UVW'
    integer,parameter :: camera_commands(7)=[isometric_view_command,front_view_command,back_view_command,left_view_command, &
        right_view_command,top_view_command,bottom_view_command]

    abstract interface
        subroutine ribbon_action_factory(parent,text,shortcut,s,command,icon_kind,action)
            use qt, only: QObject,QAction
            import :: studio_t
            implicit none(type, external)
            class(QObject), intent(in) :: parent
            character(*), intent(in) :: text,shortcut
            type(studio_t), intent(inout), target :: s
            integer, intent(in) :: command,icon_kind
            type(QAction), intent(out) :: action
        end subroutine ribbon_action_factory

        subroutine ribbon_menu_factory(menu,s,command,menu_item)
            use qt, only: QMenu,QAction
            import :: studio_t
            implicit none(type, external)
            type(QMenu), intent(inout) :: menu
            type(studio_t), intent(inout), target :: s
            integer, intent(in) :: command
            type(QAction), intent(out), optional :: menu_item
        end subroutine ribbon_menu_factory

    end interface

    integer, parameter :: compact_group_spacing=2

contains

    subroutine build_ribbon(s,make_command,menu_action,fullscreen_action)
        type(studio_t),intent(inout),target::s
        type(studio_ribbon_controls),pointer :: controls
        procedure(ribbon_action_factory)::make_command
        procedure(ribbon_menu_factory)::menu_action
        type(QAction),intent(in)::fullscreen_action
        type(QTabWidget)::tabs
        type(QAction)::action,save_action,edit_controls_action,pick_points_action
        type(QGridLayout)::ribbon_layout
        type(QWidget)::frame,quick
        type(QHBoxLayout)::quick_row
        integer::i
        character(len=26),parameter::transform_buttons(3)=[character(len=26)::'studioTranslateButton', &
            'studioRotateButton','studioScaleButton']
        character(len=6),parameter::transform_labels(3)=[character(len=6)::'Move','Rotate','Scale']
        integer,parameter::transform_icons(3)=[9,60,61]
        character(64),parameter :: tab_hints(7)=[character(64):: &
            'Open and save projects, exchange files, and set project units.', &
            'Create basic shapes or build geometry from profiles.', &
            'Edit project parameters, transform objects and measure geometry.', &
            'Edit a patch’s parameters, control points, knots, and degree.', &
            'Connect patches, check joins, and edit shared controls.', &
            'Generate, inspect, display, and export structured meshes.', &
            'Set the camera, appearance, and workspace panels.']

        controls=>s%widgets%ribbon
        call build_opaque_panel(s%command_ribbon,frame,studio_ribbon_fill,'studioRibbonFrame',s%surface)
        call s%command_ribbon%setObjectName('studioRibbon')
        ribbon_layout=QGridLayout(frame)
        call ribbon_layout%setContentsMargins(1,1,1,1)
        call ribbon_layout%setSpacing(0)
        tabs=QTabWidget(frame)
        s%widgets%ribbon_tabs=tabs
        call ribbon_layout%addWidget(tabs,0,0)
        call tabs%setObjectName('studioRibbonTabs')
        call tabs%setAccessibleName('Ribbon categories')
        call make_command(s%surface,'Undo','Ctrl+Z',s,undo_patch_command,4,action)
        call make_command(s%surface,'Redo','Ctrl+Shift+Z',s,redo_patch_command,5,controls%redo_action)
        call make_command(s%surface,'Redo','Ctrl+Y',s,redo_patch_command,0,controls%alternate_redo_action)
        call make_command(s%surface,'Save project','Ctrl+S',s,save_project_command,3,save_action)
        call make_command(s%surface,'Control points','',s,pick_controls_command,icon_control_points,pick_points_action)
        call make_command(s%surface,'Control points and weights…','Ctrl+E',s,edit_controls_command,22,edit_controls_action)
        call make_command(s%surface,'Quit','Ctrl+Q',s,close_window_command,0,action)
        call make_command(s%surface,'Domain plots','Shift+F11',s,toggle_patch_inspection_command,icon_parameter_panels,controls%parameters_ribbon)
        call controls%parameters_ribbon%setCheckable(.true.)

        call build_project_ribbon(tabs)
        call build_create_ribbon(tabs)
        call build_model_ribbon(tabs)
        call build_patch_ribbon(tabs)
        call build_multipatch_ribbon(tabs)
        call build_mesh_ribbon(tabs)
        call build_view_ribbon(tabs)
        do i=1,size(tab_hints)
            call set_tab_status_hint(tabs,i-1,trim(tab_hints(i)))
        end do
        call tabs%setCurrentIndex(model_ribbon_tab)

        quick=QWidget(frame)
        call quick%setObjectName('studioRibbonQuickActions')
        quick_row=QHBoxLayout(quick)
        call quick_row%setContentsMargins(2,0,6,0)
        call quick_row%setSpacing(4)
        call build_quick_actions(quick,quick_row)
        call ribbon_layout%addWidget(quick,0,0,alignment=ior(Qt_AlignTop,Qt_AlignRight))
        call quick%raise()

    contains

        subroutine build_quick_actions(parent,row)
            type(QWidget),intent(in)::parent
            type(QHBoxLayout),intent(inout)::row
            type(QAction)::help,about

            call quick_action(parent,row,save_action,'studioQuickSaveButton')
            call quick_action(parent,row,s%widgets%undo_patch_action,'studioUndoControlsButton')
            call quick_action(parent,row,controls%redo_action,'studioRedoControlsButton')
            call quick_divider(parent,row)
            call quick_action(parent,row,fullscreen_action,'studioFullscreenButton')
            call s%panel_actions(8)%setIconText('Inspector')
            call quick_action(parent,row,s%panel_actions(8),'studioQuickInspectorButton',labeled=.true.)
            call make_command(s%surface,'Assistant','Ctrl+Shift+A',s,toggle_assistant_command,29,controls%assistant_toggle_action)
            call controls%assistant_toggle_action%setCheckable(.true.)
            call quick_action(parent,row,controls%assistant_toggle_action,'studioAssistantButton',labeled=.true.)
            call quick_divider(parent,row)
            call make_command(s%surface,'Help','F1',s,interaction_guide_command,16,help)
            call set_status_hint(help,studio_tooltip('Help','Open the interaction guide and keyboard shortcuts.','F1'))
            call quick_action(parent,row,help,'studioHelpButton')
            call make_command(s%surface,'About ForCAD Studio','',s,about_command,icon_studio,about)
            call about%setObjectName('studioAboutAction')
            call quick_action(parent,row,about,'studioAboutButton')
        end subroutine build_quick_actions

        subroutine build_create_ribbon(tabs)
            type(QTabWidget),intent(inout)::tabs
            type(QHBoxLayout)::groups,row
            type(QWidget)::group
            type(QVBoxLayout)::column

            call ribbon_page(tabs,30,groups)
            call ribbon_group(groups,'Points & curves',group,row,priority=1)
            call ribbon_column(row,column)
            call primitive_tile(row,group,point_shape,'Point','studioCreatePointButton',column)
            call primitive_tile(row,group,line_shape,'Line','studioCreateLineButton',column)
            call primitive_tile(row,group,circle_shape,'Circle','studioCreateCircleButton')
            call primitive_tile(row,group,arc_shape,'Arc','studioCreateArcButton')
            call ribbon_group(groups,'Surfaces',group,row)
            call primitive_tile(row,group,rectangle_shape,'Rectangle','studioCreateRectangleButton')
            call primitive_tile(row,group,cylinder_shape,'Cylinder','studioCreateCylinderButton')
            call ribbon_group(groups,'Volumes',group,row)
            call primitive_tile(row,group,box_shape,'Box','studioCreateBoxButton')
            call primitive_tile(row,group,tube_shape,'Tube','studioCreateTubeButton')
            call ribbon_group(groups,'From data',group,row,priority=2)
            call ribbon_column(row,column)
            call ribbon_command(row,group,'Import NURBS knots, points and weights from JSON','',nurbs_command,0, &
                'NURBS','studioNurbsData',column=column)
            call ribbon_command(row,group,'Import radial volume stations from JSON','',radial_command,0, &
                'Radial','studioRadialData',column=column)
            call ribbon_column(row,column)
            call ribbon_command(row,group,'Create a driven sketch from JSON','',sketch_command,0, &
                'Sketch','studioSketchData',column=column)
            call ribbon_command(row,group,'Link a selected sketch segment from JSON','',sketch_edge_command,0, &
                'Segment','studioSketchSegment',controls%sketch_segment,column=column)
            call ribbon_group(groups,'From profiles',group,row,priority=3)
            call ribbon_command(row,group,'Extrude','',extrude_command,0,'Extrude','studioExtrudeButton',controls%profile_actions(1))
            call ribbon_command(row,group,'Revolve','',revolve_command,0,'Revolve','studioRevolveButton',controls%profile_actions(2))
            call ribbon_command(row,group,'Sweep','',sweep_command,0,'Sweep','studioSweepButton',controls%profile_actions(3))
            call ribbon_command(row,group,'Loft','',loft_command,0,'Loft','studioLoftButton',controls%profile_actions(4))
            call ribbon_group(groups,'Boundary fill',group,row,priority=2)
            call ribbon_column(row,column)
            call ribbon_command(row,group,'Fill from four curves or selected edges','',fill_surface_command,24,'Surface','studioFillSurface',controls%boundary_tools(1),column=column)
            call ribbon_command(row,group,'Fill from six surfaces or selected faces','',fill_volume_command,8,'Volume','studioFillVolume',controls%boundary_tools(2),column=column)
            call ribbon_group(groups,'Profile corners',group,row,priority=2)
            call ribbon_column(row,column)
            call ribbon_command(row,group,'Round profile corners with tangent arcs','',fillet_command,icon_fillet,'Fillet','studioFillet',controls%boundary_tools(3),column=column)
            call ribbon_command(row,group,'Bevel profile corners with setbacks','',chamfer_command,icon_chamfer,'Chamfer','studioChamfer',controls%boundary_tools(4),column=column)
            call groups%addStretch()
        end subroutine build_create_ribbon

        subroutine primitive_tile(row,group,shape,caption,name,column)
            type(QVBoxLayout),optional,intent(inout)::column
            type(QHBoxLayout),intent(inout)::row
            type(QWidget),intent(in)::group
            integer,intent(in)::shape
            character(*),intent(in)::caption,name

            call ribbon_command(row,group,trim(primitive_names(shape)),'',primitive_command+shape,0,caption,name,column=column)
        end subroutine primitive_tile

        subroutine build_model_ribbon(tabs)
            type(QTabWidget),intent(inout)::tabs
            type(QHBoxLayout)::groups,row
            type(QVBoxLayout)::column
            type(QWidget)::group
            integer::index

            call ribbon_page(tabs,24,groups)
            call ribbon_group(groups,'Selection',group,row,priority=2)
            call ribbon_column(row,column)
            call ribbon_command(row,group,'Click','',select_tool_command,icon_select,'Click', &
                'studioModelSelectButton',controls%select_action,column=column)
            call controls%select_action%setCheckable(.true.)
            call ribbon_command(row,group,'Clear selection','',clear_selection_command,icon_clear_selection,'Clear', &
                'studioModelClearSelectionButton',controls%clear_selection_action,column=column)
            call ribbon_column(row,column)
            call ribbon_command(row,group,'Box selection','',box_selection_command,icon_box_selection,'Box', &
                'studioBoxSelectionButton',s%widgets%area_selection_actions(1),column=column)
            call ribbon_command(row,group,'Lasso selection','',lasso_selection_command,icon_lasso_selection,'Lasso', &
                'studioLassoSelectionButton',s%widgets%area_selection_actions(2),column=column)
            call s%widgets%area_selection_actions(1)%setCheckable(.true.)
            call s%widgets%area_selection_actions(2)%setCheckable(.true.)
            call ribbon_group(groups,'Design',group,row)
            call ribbon_command(row,group,'Project parameters','',inspect_design_command,icon_design_parameters,'Parameters', &
                'studioDesignParametersButton')
            call ribbon_group(groups,'Recent selections',group,row,priority=3)
            call ribbon_command(row,group,'Recall last selected curve','Ctrl+1',select_curve_command,23, &
                'Curve','studioRecallCurveButton')
            call ribbon_command(row,group,'Recall last selected surface','Ctrl+2',select_surface_command,24, &
                'Surface','studioRecallSurfaceButton')
            call ribbon_command(row,group,'Recall last selected volume','Ctrl+3',select_volume_command,8, &
                'Volume','studioRecallVolumeButton')
            call ribbon_group(groups,'Transform',group,row,priority=1)
            do index=1,size(controls%transform_tools)
                call make_command(s%surface,trim(transform_labels(index)),'',s,translate_geometry_command+index-1, &
                    transform_icons(index),controls%transform_tools(index))
                call controls%transform_tools(index)%setCheckable(.true.)
                call ribbon_action(row,group,controls%transform_tools(index),trim(transform_buttons(index)),trim(transform_labels(index)))
            end do
            call ribbon_column(row,column)
            call make_command(s%surface,'Exact transform','Ctrl+T',s,transform_command,38,action)
            call ribbon_command(row,group,'Affine matrix','',affine_geometry_command,62,'Affine','studioAffineButton',controls%affine,column=column)
            call ribbon_command(row,group,'Align selection between frames','',frame_align_command,icon_align_frames,'Align frames', &
                'studioAlignFrames',controls%align_frames,column=column)
            call ribbon_command(row,group,'Free-form deformation','',deform_command,icon_free_form_deformation, &
                'Deform','studioDeformButton',controls%deform)
            call ribbon_group(groups,'Copies',group,row,priority=2)
            call ribbon_column(row,column)
            call ribbon_command(row,group,'Duplicate patch','',project_duplicate_command,icon_duplicate,'Duplicate', &
                'studioModelDuplicateButton',s%widgets%project_duplicate_action,column=column)
            call ribbon_command(row,group,'Offset copy','',add_patch_command,icon_offset_copy,'Offset copy', &
                'studioCopyPatchButton',controls%offset_copy,column=column)
            call controls%offset_copy%setObjectName('studioCopyFromPatchAction')
            call ribbon_command(row,group,'Mirror about a plane','',mirror_command,icon_mirror,'Mirror','studioMirrorButton',controls%pattern_tools(1))
            call ribbon_column(row,column)
            call ribbon_command(row,group,'Linear pattern','',linear_pattern_command,icon_linear_pattern,'Linear','studioLinearPatternButton',controls%pattern_tools(2),column=column)
            call ribbon_command(row,group,'Circular pattern','',circular_pattern_command,icon_circular_pattern,'Circular','studioCircularPatternButton',controls%pattern_tools(3),column=column)
            call ribbon_group(groups,'Objects',group,row,priority=1)
            call ribbon_column(row,column)
            call ribbon_command(row,group,'Rename patch','',project_rename_command,68,'Rename', &
                'studioModelRenameButton',s%widgets%project_rename_action,column=column)
            call ribbon_command(row,group,'Delete selection','',project_remove_command,icon_delete,'Delete', &
                'studioModelDeleteButton',s%widgets%project_remove_action,column=column)
            call s%widgets%project_remove_action%setObjectName('studioProjectDeleteAction')
            call ribbon_group(groups,'Analysis',group,row)
            call ribbon_command(row,group,'Measure geometry…','',measure_geometry_command,icon_measure,'Measure', &
                'studioMeasureButton',controls%measure_action)
            call groups%addStretch()
        end subroutine build_model_ribbon

        subroutine ribbon_command(row,group,text,shortcut,command,icon_kind,display_text,object_name,action_out,primary,column)
            type(QHBoxLayout),intent(inout)::row
            type(QWidget),intent(in)::group
            character(*),intent(in)::text,shortcut
            integer,intent(in)::command,icon_kind
            character(*),intent(in),optional::display_text,object_name
            type(QAction),intent(out),optional::action_out
            logical,intent(in),optional::primary
            type(QVBoxLayout),intent(inout),optional::column
            type(QAction)::action
            type(QToolButton)::tile

            call make_command(s%surface,text,shortcut,s,command,icon_kind,action)
            call ribbon_action(row,group,action,object_name,display_text,tile,column)
            if(present(primary))call tile%setProperty('ribbonPrimary',primary)
            ! The shorter Remesh caption must not move the other tools.
            if(command==mesh_sizing_command)call tile%setMinimumWidth(tile%textWidth(tile%text())+32)
            if(present(action_out))action_out=action
        end subroutine ribbon_command

        subroutine build_project_ribbon(tabs)
            type(QTabWidget),intent(inout)::tabs
            type(QHBoxLayout)::groups,row
            type(QVBoxLayout)::column
            type(QWidget)::group
            type(QMenu)::menu

            call ribbon_page(tabs,82,groups)
            call ribbon_group(groups,'Files',group,row,priority=2)
            call ribbon_command(row,group,'Home','',home_command,86,object_name='studioHomeButton')
            call ribbon_column(row,column)
            call ribbon_command(row,group,'New project…','Ctrl+N',new_project_command,81,'New','studioNewProjectButton',column=column)
            call ribbon_command(row,group,'Open project…','Ctrl+O',open_project_command,82,'Open','studioOpenProjectButton',column=column)
            call ribbon_column(row,column)
            call ribbon_command(row,group,'Save project as…','Ctrl+Shift+S',save_as_command,3,'Save as','studioSaveProjectAsButton',column=column)
            call ribbon_command(row,group,'Close project tab','Ctrl+W',close_project_tab_command,icon_close,'Close tab', &
                'studioCloseProjectTabButton',s%project_tabs%close,column=column)
            call s%project_tabs%close%setEnabled(.false.)
            call ribbon_group(groups,'Exchange',group,row)
            call ribbon_column(row,column)
            call ribbon_command(row,group,'Import FCAD project into this model…','',import_project_command,83,'Import FCAD', &
                'studioImportProjectButton',column=column)
            call ribbon_command(row,group,'Import IGES…','Ctrl+I',import_iges_command,83,'Import IGES','studioImportButton',column=column)
            call ribbon_column(row,column)
            call ribbon_command(row,group,'Export geometry as VTK…','',export_vtk_command,icon_export,'Export VTK', &
                'studioExportVtkButton',column=column)
            call ribbon_command(row,group,'Export geometry as IGES…','',export_iges_command,icon_export,'Export IGES', &
                'studioExportIgesButton',column=column)
            call ribbon_command(row,group,'Export project as Fortran…','',export_fortran_command,icon_export,'Export Fortran', &
                'studioExportFortranButton')
            call ribbon_group(groups,'Capture',group,row)
            call ribbon_command(row,group,'Screenshot','Ctrl+Alt+S',screenshot_command,26,'Screenshot','studioCaptureButton')
            call ribbon_group(groups,'Clipboard',group,row,priority=1)
            call ribbon_column(row,column)
            call ribbon_command(row,group,'Copy selected objects','Ctrl+C',copy_geometry_command,11,'Copy','studioCopyGeometryButton', &
                s%project_tabs%copy,column=column)
            call ribbon_command(row,group,'Paste objects into this project','Ctrl+V',paste_geometry_command,83,'Paste','studioPasteGeometryButton', &
                s%project_tabs%paste,column=column)
            call set_status_hint(s%project_tabs%copy,studio_tooltip('Copy selected objects', &
                'Copy patches, multipatches or current meshes between project tabs.','Ctrl+C'))
            call set_status_hint(s%project_tabs%paste,studio_tooltip('Paste objects', &
                'Add the copied objects to the current project.','Ctrl+V'))
            call s%project_tabs%copy%setEnabled(.false.)
            call s%project_tabs%paste%setEnabled(.false.)
            call ribbon_group(groups,'Workspace',group,row,priority=1)
            call ribbon_column(row,column)
            call ribbon_command(row,group,'Working folder…','',project_folder_command,82,'Folder','studioProjectFolderButton',column=column)
            call ribbon_command(row,group,'Project units','',units_command,84,'Units','studioProjectUnitsButton',column=column)
            call ribbon_menu(row,group,'Options',33,menu,'studioApplicationMenuButton', &
                description='Adjust viewport interaction and appearance or restore defaults.')
            call menu_action(menu,s,interaction_options_command)
            call menu_action(menu,s,appearance_options_command)
            call menu_action(menu,s,reset_controls_command)
            call menu_action(menu,s,reset_presentation_command)
            call groups%addStretch()
        end subroutine build_project_ribbon

        subroutine control_group(groups,pick_name,edit_name)
            type(QHBoxLayout),intent(inout) :: groups
            character(*),intent(in) :: pick_name,edit_name
            type(QHBoxLayout) :: row
            type(QVBoxLayout) :: column
            type(QWidget) :: group

            call ribbon_group(groups,'Controls',group,row,priority=3)
            call ribbon_column(row,column)
            call ribbon_action(row,group,pick_points_action,pick_name,'Pick points',column=column)
            call ribbon_action(row,group,edit_controls_action,edit_name,'Points + weights',column=column)
        end subroutine control_group

        subroutine build_patch_ribbon(tabs)
            type(QTabWidget),intent(inout)::tabs
            type(QHBoxLayout)::groups,row
            type(QVBoxLayout)::column
            type(QWidget)::group

            call ribbon_page(tabs,33,groups)
            call control_group(groups,'studioPickPatchControlsButton','studioEditControlsButton')

            call ribbon_group(groups,'Domain',group,row,priority=1)
            call ribbon_column(row,column)
            call ribbon_command(row,group,'Set patch parameter range','',edit_interval_command,63,'Set domain', &
                'studioPatchRangeButton',column=column)
            call ribbon_action(row,group,controls%parameters_ribbon,'studioParametersButton','Domain plots',column=column)

            call ribbon_group(groups,'Knots',group,row,priority=3)
            call ribbon_column(row,column)
            call ribbon_command(row,group,'Insert knot','',insert_knot_command,65,'Insert knot','studioInsertKnotButton',column=column)
            call ribbon_command(row,group,'Remove knot','',remove_knot_command,66,'Remove knot','studioRemoveKnotButton',column=column)
            call ribbon_command(row,group,'Edit knot values…','',edit_knot_values_command,icon_knot_values,'Knot values','studioEditKnotValuesButton')

            call ribbon_group(groups,'Refinement',group,row,priority=2)
            call ribbon_column(row,column)
            call ribbon_command(row,group,'Elevate degree','',elevate_degree_command,icon_degree_elevate,'Elevate degree','studioElevateDegreeButton',column=column)
            call ribbon_command(row,group,'Reduce degree','',reduce_degree_command,icon_degree_reduce,'Reduce degree','studioReduceDegreeButton',column=column)
            call ribbon_command(row,group,'Refine patch','',refine_command,64,'Refine', &
                'studioRefinePatchButton',controls%refinement_action)

            call ribbon_group(groups,'Topology',group,row,priority=1)
            call ribbon_column(row,column)
            call ribbon_command(row,group,'Split patch','',split_patch_command,90,'Split', &
                'studioSplitPatchButton',controls%patch_tool_actions(1),column=column)
            call ribbon_command(row,group,'Reverse direction','',reverse_patch_command,92,'Reverse', &
                'studioReversePatchButton',controls%patch_tool_actions(3),column=column)
            call controls%patch_tool_actions(1)%setObjectName('studioSplitPatchAction')
            call controls%patch_tool_actions(3)%setObjectName('studioReversePatchAction')
            call ribbon_group(groups,'Extract',group,row,priority=2)
            call ribbon_column(row,column)
            call ribbon_command(row,group,'Extract parameter range','',extract_patch_command,91,'Range', &
                'studioExtractPatchButton',controls%patch_tool_actions(2),column=column)
            call ribbon_command(row,group,'Extract section','',extract_section_command,icon_extract_section,'Section', &
                'studioExtractSectionButton',controls%patch_tool_actions(4),column=column)
            call ribbon_column(row,column)
            call ribbon_command(row,group,'Extract volume face','',extract_face_command,icon_extract_face,'Face', &
                'studioExtractFaceButton',controls%patch_tool_actions(5),column=column)
            call ribbon_command(row,group,'Extract the selected edge','',extract_edge_command,0,'Edge', &
                'studioExtractEdgeButton',controls%patch_tool_actions(6),column=column)
            call ribbon_command(row,group,'Extract a Bézier element or all active spans','',bezier_command,0,'Bézier', &
                'studioBezierButton',controls%patch_tool_actions(7))
            call ribbon_group(groups,'Fit samples',group,row,priority=2)
            call ribbon_column(row,column)
            call ribbon_command(row,group,'Fit polynomial control points from a sample table or JSON','',fit_bspline_command,0,'B-spline', &
                'studioFitBSplineButton',controls%patch_tool_actions(8),column=column)
            call ribbon_command(row,group,'Fit rational control points and weights from a sample table or JSON','',fit_nurbs_command,0,'NURBS', &
                'studioFitNurbsButton',controls%patch_tool_actions(9),column=column)
            call controls%patch_tool_actions(2)%setObjectName('studioExtractPatchAction')
            call controls%patch_tool_actions(4)%setObjectName('studioExtractSectionAction')
            call controls%patch_tool_actions(5)%setObjectName('studioExtractFaceAction')

            call groups%addStretch()
        end subroutine build_patch_ribbon

        subroutine update_policy(group,column,choices,name,label,hint)
            type(QWidget),intent(in) :: group
            type(QVBoxLayout),intent(inout) :: column
            type(QComboBox),intent(out) :: choices
            character(*),intent(in) :: name,label,hint

            choices=QComboBox(group)
            call choices%setFixedHeight(ribbon_stacked_height)
            call choices%setObjectName(name)
            call choices%setAccessibleName(label)
            call choices%addItem('Manual')
            call choices%addItem('Automatic')
            call choices%addItem('Deferred')
            call set_status_hint(choices,hint)
            call column%addWidget(choices)
        end subroutine update_policy

        subroutine build_mesh_ribbon(tabs)
            type(QTabWidget),intent(inout)::tabs
            type(QHBoxLayout)::groups,row
            type(QVBoxLayout)::column
            type(QWidget)::group

            call ribbon_page(tabs,icon_mesh,groups)

            call ribbon_group(groups,'Build',group,row)
            call ribbon_command(row,group,'Generate mesh','',mesh_sizing_command,icon_generate_mesh, &
                'Generate mesh','studioGenerateMeshButton',controls%mesh_generate_action,primary=.true.)

            call ribbon_group(groups,'Updates',group,row)
            call ribbon_column(row,column)
            call update_policy(group,column,controls%mesh_updates,'studioMeshUpdates','Mesh updates after geometry edits', &
                'Update after each edit, after a pause (Deferred), or on request (Manual).')
            controls%update_meshes=QPushButton('Update stale',group)
            call controls%update_meshes%setFixedHeight(ribbon_stacked_height)
            call controls%update_meshes%setIcon(line_icon(icon_refresh))
            call controls%update_meshes%setObjectName('studioUpdateMeshes')
            call set_status_hint(controls%update_meshes,'Rebuild outdated meshes using their saved sizes and interface settings.')
            call controls%update_meshes%setEnabled(.false.)
            call column%addWidget(controls%update_meshes)

            call ribbon_group(groups,'Inspect',group,row)
            call ribbon_command(row,group,'Mesh cells','',mesh_pick_command,icon_mesh_pick, &
                'Pick cells','studioPickMeshCellButton',controls%mesh_pick_action)
            call controls%mesh_pick_action%setCheckable(.true.)
            call ribbon_command(row,group,'Named sets','',mesh_sets_command,icon_interfaces, &
                'Named sets','studioMeshSetsButton',controls%mesh_sets)

            call ribbon_group(groups,'Simulation',group,row,priority=2)
            controls%simulation_group=group
            call ribbon_column(row,column)
            call ribbon_command(row,group,'Run simulation','',simulation_run_command,icon_run, &
                'Run','studioRunSimulationButton',controls%simulation_run,column=column)
            call ribbon_command(row,group,'Stop simulation','',simulation_stop_command,icon_stop, &
                'Stop','studioStopSimulationButton',controls%simulation_stop,column=column)
            call ribbon_column(row,column)
            call update_policy(group,column,controls%simulation_updates,'studioSimulationUpdates','Simulation updates', &
                'Solve on request (Manual), when inputs change (Automatic), or after a pause (Deferred).')
            call ribbon_command(row,group,'Accept simulation results','',simulation_accept_command,icon_check, &
                'Accept','studioAcceptSimulationButton',controls%simulation_accept,column=column)
            call group%hide()

            call ribbon_group(groups,'Results',group,row)
            call ribbon_column(row,column)
            call ribbon_command(row,group,'Display fields','',field_view_command,icon_patch_colors, &
                'Fields','studioFieldsButton',controls%field_view,column=column)
            call ribbon_command(row,group,'Probe field','',field_probe_command,icon_probe, &
                'Probe','studioProbeFieldButton',controls%field_probe,column=column)

            call ribbon_group(groups,'Display',group,row,priority=3)
            call ribbon_column(row,column)
            call ribbon_command(row,group,'Show or hide meshes for the selection','',mesh_edges_command,31,'Selected meshes', &
                'studioMeshVisibilityButton',controls%mesh_edges_action,column=column)
            call ribbon_command(row,group,'Shade mesh faces','',mesh_shaded_command,icon_mesh_shaded, &
                'Fill faces','studioMeshShadedButton',controls%mesh_shaded_action,column=column)
            call controls%mesh_shaded_action%setCheckable(.true.)
            call controls%mesh_edges_action%setCheckable(.true.)
            call controls%mesh_edges_action%setObjectName('studioMeshVisibilityAction')

            call ribbon_group(groups,'Volume display',group,row)
            controls%volume_mesh_controls=QWidget(group)
            call row%addWidget(controls%volume_mesh_controls)

            call ribbon_group(groups,'Export',group,row)
            call ribbon_command(row,group,'Export mesh (VTK)…','',export_mesh_command,icon_export, &
                'Export VTK','studioExportMeshButton',controls%mesh_export_action)
            call groups%addStretch()
        end subroutine build_mesh_ribbon

        subroutine build_view_ribbon(tabs)
            type(QTabWidget),intent(inout)::tabs
            type(QHBoxLayout)::groups,row
            type(QVBoxLayout)::column
            type(QWidget)::group
            type(QAction)::action
            integer::i,panel
            integer,parameter::panel_ids(3)=[1,5,6],panel_icons(3)=[2,icon_domain_panel,icon_basis_panel]
            character(len=20),parameter::panel_names(3)=[character(len=20)::'Scene','Parameter Space','Basis Plot']
            character(len=32),parameter::panel_buttons(3)=[character(len=32)::'studioViewSceneButton', &
                'studioViewParameterSpaceButton','studioViewBasisPlotButton']
            character(len=26),parameter::camera_buttons(7)=[character(len=26)::'studioCameraIsoButton','studioCameraFrontButton', &
                'studioCameraBackButton','studioCameraLeftButton','studioCameraRightButton','studioCameraTopButton','studioCameraBottomButton']
            integer,parameter::layer_icons(viewport_layer_count)=[icon_bounding_face,icon_face_grid,22,icon_control_points,24]
            character(len=20),parameter::layer_labels(viewport_layer_count)=[character(len=20)::'Fill selected faces','Face grid', &
                'Control net','Control points','Parameter lines']
            character(len=20),parameter::presets(*)=[character(len=20)::'Clean display','Control structure']
            character(len=32),parameter::preset_buttons(*)=[character(len=32):: &
                'studioViewCleanPresetButton','studioViewStructurePresetButton']
            integer,parameter::preset_icons(*)=[icon_clean_display,icon_control_structure]
            character(len=28),parameter::style_action_names(viewport_style_count)=[character(len=28):: &
                'studioViewportShaded','studioViewportWireframe']

            do i=1,size(s%viewport_layers)
                call make_command(s%surface,trim(layer_labels(i)),'',s,viewport_layer_base+i-1,layer_icons(i),s%viewport_layers(i))
                call s%viewport_layers(i)%setCheckable(.true.)
            end do

            call ribbon_page(tabs,25,groups)
            call ribbon_group(groups,'Display',group,row,priority=3)
            associate(styles=>s%widgets%viewport_style_actions)
                do i=viewport_shaded,viewport_style_count
                    call make_command(s%surface,trim(viewport_style_names(i)),'',s,viewport_style_commands(i),viewport_style_icons(i),styles(i))
                    call styles(i)%setCheckable(.true.)
                    call styles(i)%setObjectName(trim(style_action_names(i)))
                end do
                call ribbon_column(row,column)
                call ribbon_action(row,group,styles(viewport_shaded),'studioShadedFacesButton',column=column)
                call ribbon_action(row,group,styles(viewport_wireframe),'studioWireframeButton',column=column)
                call ribbon_column(row,column)
                call make_command(s%surface,'Edges','',s,geometry_edges_command,icon_bounding_edge,s%widgets%geometry_edges_action)
                call s%widgets%geometry_edges_action%setCheckable(.true.)
                call s%widgets%geometry_edges_action%setObjectName('studioViewportEdges')
                call ribbon_action(row,group,s%widgets%geometry_edges_action,'studioEdgesButton',column=column)
            end associate
            call ribbon_action(row,group,s%viewport_layers(2),'studioWireOverlayButton','Face grid',column=column)
            call ribbon_group(groups,'Presets',group,row,priority=1)
            call ribbon_column(row,column)
            do i=1,size(presets)
                call make_command(s%surface,trim(presets(i)),'',s,clean_display_command+i-1,preset_icons(i),s%viewport_presets(i))
                call s%viewport_presets(i)%setCheckable(.true.)
                call ribbon_action(row,group,s%viewport_presets(i),trim(preset_buttons(i)), &
                    trim(merge('Clean   ','Controls',i==1)),column=column)
            end do

            call ribbon_group(groups,'Quality',group,row)
            call ribbon_column(row,column)
            call build_quality_controls(s,group,column,style_ribbon_tile)

            call ribbon_group(groups,'Camera',group,row,priority=1)
            call ribbon_column(row,column)
            call ribbon_command(row,group,'Orbit','',orbit_tool_command,icon_orbit,'Orbit', &
                'studioOrbitToolButton',controls%orbit_action,column=column)
            call controls%orbit_action%setCheckable(.true.)
            call ribbon_command(row,group,'Fit all','F',fit_scene_command,19,'Fit all', &
                'studioViewFitSceneButton',controls%fit_all_action,column=column)
            call ribbon_column(row,column)
            call ribbon_command(row,group,'Fit selection','Shift+F',fit_selection_command,icon_fit_selection,'Fit selection', &
                'studioViewFitSelectionButton',controls%view_fit_action,column=column)
            call ribbon_command(row,group,'Fit area','',fit_around_panels_command,icon_fit_panels,'Fit area', &
                'studioFitClearAreaButton',controls%fit_area_action,column=column)
            call ribbon_column(row,column)
            call make_command(s%surface,'Zoom in','Ctrl++',s,zoom_in_command,7,action)
            call compact_icon_action(row,group,action,'studioViewZoomInButton',column)
            call make_command(s%surface,'Zoom out','Ctrl+-',s,zoom_out_command,6,action)
            call compact_icon_action(row,group,action,'studioViewZoomOutButton',column)

            do i=1,size(camera_commands)
                if(i==1.or.mod(i,2)==0)call ribbon_column(row,column)
                call make_command(s%surface,trim(camera_names(i)),merge('R',' ',i==1),s,camera_commands(i),camera_icons(i),action)
                call action%setCheckable(.true.)
                s%widgets%camera_view_actions(i)=action
                call compact_icon_action(row,group,action,trim(camera_buttons(i)),column)
                if(i==1)then
                    call make_command(s%surface,'Camera lens','',s,camera_lens_command,icon_lens,controls%lens_action)
                    call controls%lens_action%setCheckable(.true.)
                    call compact_icon_action(row,group,controls%lens_action,'studioLensButton',column)
                end if
            end do

            call ribbon_group(groups,'Reference',group,row)
            call ribbon_column(row,column)
            controls%camera_reference=QComboBox(group)
            call controls%camera_reference%setFixedHeight(ribbon_stacked_height)
            call controls%camera_reference%setObjectName('studioCameraReference')
            call controls%camera_reference%setAccessibleName('Camera reference')
            call controls%camera_reference%addItem('World')
            call controls%camera_reference%addItem('Working')
            call set_status_hint(controls%camera_reference,'Choose the reference for the next standard view. The camera stays in place.')
            call controls%camera_reference%currentIndexChanged%connect(camera_reference_changed,s)
            call column%addWidget(controls%camera_reference)
            controls%grid_plane=QComboBox(group)
            call controls%grid_plane%setFixedHeight(ribbon_stacked_height)
            call controls%grid_plane%setObjectName('studioGridPlane')
            call controls%grid_plane%setAccessibleName('Working grid plane')
            do i=1,size(grid_plane_names)
                call controls%grid_plane%addItem('Grid '//grid_plane_names(i))
            end do
            call set_status_hint(controls%grid_plane,'Working grid plane · Free grid snapping preserves the coordinate perpendicular to this plane.')
            call controls%grid_plane%currentIndexChanged%connect(grid_plane_changed,s)
            call column%addWidget(controls%grid_plane)

            call ribbon_group(groups,'Guides',group,row,priority=2)
            call ribbon_column(row,column)
            call compact_icon_action(row,group,s%viewport_layers(3),'studioControlNetButton',column)
            call compact_icon_action(row,group,s%viewport_layers(4),'studioControlPointsButton',column)
            call ribbon_column(row,column)
            call ribbon_action(row,group,s%viewport_layers(parameter_lines_layer),'studioParameterLinesButton',column=column)
            call ribbon_command(row,group,'Knot boundaries','',physical_knots_command,63, &
                'Knot lines','studioPhysicalKnotsRibbonButton',controls%physical_knot_action,column=column)
            call controls%physical_knot_action%setCheckable(.true.)
            call ribbon_column(row,column)
            call make_command(s%surface,'Working grid','',s,world_grid_command,12,s%viewport_grid)
            call s%viewport_grid%setCheckable(.true.)
            call ribbon_action(row,group,s%viewport_grid,'studioGroundGridButton','Grid',column=column)
            call ribbon_group(groups,'Appearance',group,row,priority=1)
            call ribbon_column(row,column)
            call ribbon_command(row,group,'Material','',color_command,37,'Material','studioObjectColorButton',column=column)
            call ribbon_command(row,group,'Translucent','',translucent_command,21,'Translucent','studioTranslucentButton',column=column)
            call ribbon_column(row,column)
            call ribbon_command(row,group,'Lighting','',lighting_command,icon_light,'Lighting','studioLightingButton',column=column)
            call make_command(s%surface,'Show or hide selection','Ctrl+Shift+H',s,toggle_patch_visibility_command,31,controls%view_visibility_action)
            call ribbon_action(row,group,controls%view_visibility_action,'studioSelectionVisibilityButton','Show',column=column)

            call ribbon_group(groups,'Panels',group,row,priority=1)
            s%panel_actions(4)=QAction('3D View',s%surface)
            call s%panel_actions(4)%setCheckable(.true.)
            call s%panel_actions(4)%setChecked(.true.)
            call make_command(s%surface,'Inspector','',s,toggle_panel_command_base+8,40,s%panel_actions(8))
            call s%panel_actions(8)%setCheckable(.true.)
            call s%panel_actions(8)%setChecked(.true.)
            do i=1,size(panel_ids)
                if(i<=2)call ribbon_column(row,column)
                panel=panel_ids(i)
                call make_command(s%surface,trim(panel_names(i)),'',s,toggle_panel_command_base+panel,panel_icons(i),s%panel_actions(panel))
                call s%panel_actions(panel)%setCheckable(.true.)
                call s%panel_actions(panel)%setChecked(.true.)
                if(panel==1)then
                    call ribbon_action(row,group,s%panel_actions(panel),trim(panel_buttons(i)),column=column)
                    call make_command(s%surface,'Canvas only','Ctrl+Shift+F',s,canvas_command,icon_maximize,action)
                    call ribbon_action(row,group,action,'studioCanvasOnlyButton','Canvas only',column=column)
                else
                    call compact_icon_action(row,group,s%panel_actions(panel),trim(panel_buttons(i)),column)
                end if
            end do
            call ribbon_column(row,column)
            call make_command(s%surface,'Restore panel layout','',s,restore_layout_command,icon_refresh,action)
            call compact_icon_action(row,group,action,'studioRestoreLayoutButton',column)
            call groups%addStretch()
        end subroutine build_view_ribbon

        subroutine build_multipatch_ribbon(tabs)
            type(QTabWidget),intent(inout)::tabs
            type(QHBoxLayout)::groups,row
            type(QVBoxLayout)::column
            type(QWidget)::group
            type(QAction)::remove_action

            call ribbon_page(tabs,87,groups)
            call ribbon_group(groups,'Selection',group,row,priority=2)
            call ribbon_command(row,group,'Multipatches','',pick_multipatch_command,icon_pick_multipatch, &
                'Pick group','studioPickMultipatchesButton')
            call ribbon_group(groups,'Assembly',group,row,priority=2)
            call ribbon_command(row,group,'New multipatch…','Ctrl+Shift+M',new_multipatch_command,icon_new_multipatch, &
                'New…','studioNewMultipatchButton',controls%assembly_connect_action,primary=.true.)
            call ribbon_column(row,column)
            call ribbon_command(row,group,'Edit multipatch…','',edit_multipatch_command,88, &
                'Edit…','studioAssemblyEditButton',column=column)
            call ribbon_command(row,group,'Dissolve multipatch…','',remove_multipatch_command,36, &
                'Dissolve','studioDissolveMultipatchButton',remove_action,column=column)
            call remove_action%setObjectName('studioDissolveMultipatchAction')

            call control_group(groups,'studioPickSharedControlsButton','studioAssemblyControlsButton')

            call ribbon_group(groups,'Refinement',group,row,priority=2)
            call ribbon_column(row,column)
            call ribbon_command(row,group,'Insert multipatch knot','',insert_assembly_knot_command,65, &
                'Insert knot','studioAssemblyInsertKnotButton',controls%assembly_refine_actions(1),column=column)
            call ribbon_command(row,group,'Elevate multipatch degree','',elevate_assembly_degree_command,icon_degree_elevate, &
                'Elevate degree','studioAssemblyElevateButton',controls%assembly_refine_actions(2),column=column)

            call ribbon_group(groups,'Display',group,row,priority=3)
            call ribbon_column(row,column)
            call ribbon_command(row,group,'Color patches','',patch_colors_command,icon_patch_colors, &
                'Patch colors','studioAssemblyColorsButton',controls%patch_colors_action,column=column)
            call controls%patch_colors_action%setCheckable(.true.)
            call ribbon_command(row,group,'Continuity','',interface_guides_command,icon_interfaces, &
                'Continuity','studioAssemblyInterfacesButton',controls%interface_guides_action,column=column)
            call controls%interface_guides_action%setCheckable(.true.)
            call ribbon_group(groups,'Interfaces',group,row,priority=1)
            call ribbon_column(row,column)
            call ribbon_command(row,group,'Check interfaces','',validate_multipatch_command,89, &
                'Check','studioAssemblyValidateButton',column=column)
            call ribbon_command(row,group,'Interface issues','',interface_issues_command,icon_interface_issues, &
                'Issues','studioAssemblyIssuesButton',controls%interface_issues_action,column=column)
            call controls%interface_issues_action%setCheckable(.true.)

            call groups%addStretch()
        end subroutine build_multipatch_ribbon

        subroutine compact_icon_action(row,group,action,object_name,column)
            type(QHBoxLayout),intent(inout)::row
            type(QWidget),intent(in)::group
            type(QAction),intent(inout)::action
            character(*),intent(in)::object_name
            type(QVBoxLayout),intent(inout)::column
            type(QToolButton)::button

            call ribbon_action(row,group,action,object_name,tile=button,column=column,icon_only=.true.)
            call button%setFixedWidth(27)
            call button%setToolButtonStyle(Qt_ToolButtonIconOnly)
        end subroutine compact_icon_action

        subroutine ribbon_action(row,group,action,object_name,display_text,tile,column,icon_only)
            type(QHBoxLayout),intent(inout)::row
            type(QWidget),intent(in)::group
            type(QAction),intent(inout)::action
            character(len=*),intent(in),optional::object_name,display_text
            type(QToolButton),intent(out),optional::tile
            logical,intent(in),optional::icon_only
            integer :: priority
            type(QVBoxLayout),intent(inout),optional::column
            type(QToolButton)::button

            if(present(display_text))call action%setIconText(display_text)
            button=QToolButton(group)
            if(present(object_name))call button%setObjectName(object_name)
            call button%setDefaultAction(action)
            call watch_status_hint(button)
            call style_ribbon_tile(button,stacked=present(column))
            call button%setAccessibleName(action%text())
            if(present(column))then
                call column%addWidget(button)
            else
                call row%addWidget(button)
            end if
            if(present(tile))tile=button
            if(present(icon_only))return
            priority=group%intProperty('collapseOrder')
            if(priority==0)return
            if(.not.present(column))priority=3
            associate(page=>controls%pages(tabs%count()-1))
                if(.not.allocated(page%items))allocate(page%items(0))
                page%items=[page%items,ribbon_item(button,priority)]
            end associate
        end subroutine ribbon_action
    end subroutine build_ribbon

    subroutine camera_reference_changed(index,data)
        integer,intent(in) :: index
        class(*),intent(inout),optional :: data
        select type(s=>data)
        type is(studio_t)
            call set_camera_reference(s,index==1)
        end select
    end subroutine

    subroutine grid_plane_changed(index,data)
        integer,intent(in) :: index
        class(*),intent(inout),optional :: data
        select type(s=>data)
        type is(studio_t)
            call set_grid_plane(s,index+1)
        end select
    end subroutine

    subroutine sync_ribbon_density(s,available)
        type(studio_t),intent(inout) :: s
        integer,intent(in) :: available
        integer :: density,i
        type(QWidget) :: quick
        type(QTabBar) :: bar

        density=0
        if(available<1080)density=1
        if(available<920)density=2
        if(s%command_ribbon%intProperty('tabDensity')/=density)then
            call s%command_ribbon%setProperty('tabDensity',density)
            call s%command_ribbon%findChild('studioRibbonQuickActions',quick)
            call s%widgets%ribbon_tabs%findChild('qt_tabwidget_tabbar',bar)
            select case(density)
            case(2)
                call bar%setStyleSheet('QTabBar::tab { width:22px; padding:5px 5px; margin-right:1px; }')
            case(1)
                call bar%setStyleSheet('QTabBar::tab { padding:5px 4px; margin-right:1px; }')
            case default
                call bar%setStyleSheet('')
            end select
            if(density>0)then
                call quick%setStyleSheet('QToolButton[ribbonQuickAction="true"] { padding:3px 2px; }')
            else
                call quick%setStyleSheet('')
            end if
            do i=0,s%widgets%ribbon_tabs%count()-1
                if(density==2)then
                    call s%widgets%ribbon_tabs%setTabText(i,'')
                else
                    call s%widgets%ribbon_tabs%setTabText(i,trim(tab_names(i)))
                end if
            end do
        end if
        call fit_ribbon_page(s,available-4)
    end subroutine sync_ribbon_density

    ! Cache the natural widths of the current page. During a resize we only
    ! change the columns that cross a measured width, never the whole ribbon.
    subroutine fit_ribbon_page(s,width)
        integer,intent(in) :: width
        type(studio_t),intent(inout) :: s
        integer :: tab,level,i,previous
        type(QWidget) :: strip,page,group
        type(QSize) :: hint
        logical :: compact,stacked

        tab=s%widgets%ribbon_tabs%currentIndex()
        if(tab<0)return
        associate(layout=>s%widgets%ribbon%pages(tab))
            if(.not.allocated(layout%items))return
            strip=s%widgets%ribbon_tabs%widget(tab)
            call strip%findChild('studioRibbonPage',page)
            if(width<100)return
            previous=layout%level
            hint=page%minimumSizeHint()
            layout%required(previous)=hint%width
            do level=0,ubound(layout%required,1)
                if(layout%required(level)>width.and.level<ubound(layout%required,1))cycle
                if(level/=previous)then
                    do i=1,size(layout%items)
                        associate(item=>layout%items(i))
                            compact=item%priority<=level
                            if(compact.eqv.(item%priority<=previous))cycle
                            stacked=item%button%boolProperty('ribbonStacked')
                            call set_tile_label(item%button,stacked,compact)
                            associate(parent=>item%button%parent())
                                call group%attach(parent%ptr)
                                ! Resolve the nested column before measuring the page again.
                                call group%adjustSize()
                            end associate
                        end associate
                    end do
                    layout%level=level
                    previous=level
                    hint=page%minimumSizeHint()
                    layout%required(level)=hint%width
                end if
                if(layout%required(level)<=width)exit
            end do
        end associate
    end subroutine fit_ribbon_page

    subroutine ribbon_page(tabs,glyph,groups)
        type(QTabWidget),intent(inout)::tabs
        character(:),allocatable :: caption
        integer,intent(in)::glyph
        type(QHBoxLayout),intent(out)::groups
        type(QWidget)::page
        type(QScrollArea)::strip

        caption=trim(tab_names(tabs%count()))
        page=QWidget()
        call page%setObjectName('studioRibbonPage')
        groups=QHBoxLayout(page)
        call groups%setContentsMargins(4,2,4,0)
        call groups%setSpacing(compact_group_spacing)
        strip=QScrollArea(tabs)
        call strip%setObjectName('studioRibbonStrip')
        call strip%setProperty('compactCommandRibbon',.true.)
        call strip%setAccessibleName(caption//' commands')
        call strip%setSizePolicy(QSizePolicy_Ignored,QSizePolicy_Fixed)
        call strip%setFixedHeight(82)
        call strip%setHorizontalScrollBarPolicy(Qt_ScrollBarAsNeeded)
        call strip%setVerticalScrollBarPolicy(Qt_ScrollBarAlwaysOff)
        call strip%setWidgetResizable(.true.)
        call strip%setWidget(page)
        call tabs%addTab(strip,caption)
        call tabs%setTabIcon(tabs%count()-1,line_icon(glyph))
    end subroutine ribbon_page

    subroutine ribbon_menu(row,group,label,glyph,menu,object_name,description,column)
        type(QHBoxLayout),intent(inout)::row
        type(QWidget),intent(in)::group
        character(*),intent(in)::label
        integer,intent(in)::glyph
        type(QMenu),intent(out)::menu
        character(*),intent(in),optional::object_name,description
        type(QVBoxLayout),intent(inout),optional::column
        type(QToolButton)::button

        button=QToolButton(group)
        if(present(object_name))call button%setObjectName(object_name)
        call button%setText(label)
        call button%setIcon(line_icon(glyph))
        call button%setAccessibleName(label)
        call set_status_hint(button,studio_tooltip(label,description))
        call style_ribbon_tile(button,stacked=present(column))
        menu=QMenu(label,button)
        call register_status_menu(menu)
        call button%setMenu(menu)
        call button%setPopupMode(QToolButton_InstantPopup)
        if(present(column))then
            call column%addWidget(button)
        else
            call row%addWidget(button)
        end if
    end subroutine ribbon_menu

    subroutine quick_divider(parent,row)
        type(QWidget),intent(in)::parent
        type(QHBoxLayout),intent(inout)::row
        type(QWidget)::divider

        divider=QWidget(parent)
        call divider%setObjectName('studioRibbonQuickDivider')
        call divider%setFixedSize(1,18)
        call row%addWidget(divider,alignment=Qt_AlignVCenter)
    end subroutine quick_divider

    subroutine quick_action(parent,row,action,name,labeled)
        type(QWidget),intent(in)::parent
        type(QHBoxLayout),intent(inout)::row
        type(QAction),intent(in)::action
        character(*),intent(in)::name
        logical,intent(in),optional::labeled
        type(QToolButton)::button
        logical::show_label

        show_label=.false.
        if(present(labeled))show_label=labeled
        button=QToolButton(parent)
        call button%setObjectName(name)
        call button%setDefaultAction(action)
        call watch_status_hint(button)
        call button%setAccessibleName(action%text())
        call style_quick_button(button,show_label)
        call row%addWidget(button)
    end subroutine quick_action

    subroutine style_quick_button(button,labeled)
        type(QToolButton),intent(inout)::button
        logical,intent(in)::labeled

        call button%setProperty('ribbonQuickAction',.true.)
        call button%setFixedHeight(32)
        call button%setMinimumWidth(32)
        call button%setIconSize(20,20)
        call button%setToolButtonStyle(merge(Qt_ToolButtonTextBesideIcon,Qt_ToolButtonIconOnly,labeled))
    end subroutine style_quick_button

    subroutine ribbon_group(groups,caption,group,row,priority)
        integer,optional,intent(in) :: priority
        type(QHBoxLayout),intent(inout)::groups
        character(len=*),intent(in)::caption
        type(QWidget),intent(out)::group
        type(QHBoxLayout),intent(out)::row
        type(QVBoxLayout)::layout
        type(QLabel)::label
        integer,parameter::side_margin=2
        group=QWidget(); call group%setObjectName('ribbonGroup')
        call group%setProperty('firstRibbonGroup',groups%count()==0)
        if(present(priority))call group%setProperty('collapseOrder',priority)
        call group%setSizePolicy(QSizePolicy_Fixed,QSizePolicy_Fixed)
        layout=QVBoxLayout(group); call layout%setContentsMargins(side_margin,2,side_margin,2); call layout%setSpacing(1)
        row=QHBoxLayout(); call row%setContentsMargins(0,0,0,0); call row%setSpacing(2)
        call layout%addLayout(row)
        label=QLabel(caption); call label%setObjectName('ribbonCaption')
        call label%setAlignment(Qt_AlignCenter)
        call layout%addWidget(label)
        call groups%addWidget(group)
    end subroutine ribbon_group

    subroutine ribbon_column(row,column)
        type(QHBoxLayout),intent(inout)::row
        type(QVBoxLayout),intent(out)::column

        column=QVBoxLayout()
        call column%setContentsMargins(0,0,0,0)
        call column%setSpacing(ribbon_tile_height-2*ribbon_stacked_height)
        call row%addLayout(column)
    end subroutine ribbon_column

    subroutine style_ribbon_tile(button,stacked)
        type(QToolButton),intent(inout)::button
        logical,intent(in),optional::stacked
        logical::compact

        compact=.false.
        if(present(stacked))compact=stacked
        call button%setProperty('ribbonTile',.true.)
        if(compact)then
            call button%setProperty('ribbonStacked',.true.)
            call button%setFixedHeight(ribbon_stacked_height)
            call button%setIconSize(18,18)
        else
            call button%setFixedHeight(ribbon_tile_height)
            call button%setIconSize(29,29)
        end if
        call set_tile_label(button,compact,.false.)
    end subroutine style_ribbon_tile

    subroutine set_tile_label(button,stacked,icon_only)
        type(QToolButton),intent(inout) :: button
        logical,intent(in) :: stacked,icon_only

        if(icon_only)then
            call button%setMinimumWidth(29)
            call button%setToolButtonStyle(Qt_ToolButtonIconOnly)
        else if(stacked)then
            call button%setMinimumWidth(max(47,button%textWidth(button%text())+28))
            call button%setToolButtonStyle(Qt_ToolButtonTextBesideIcon)
        else
            call button%setMinimumWidth(47)
            call button%setToolButtonStyle(Qt_ToolButtonTextUnderIcon)
        end if
    end subroutine set_tile_label

end module forcad_studio_ribbon
