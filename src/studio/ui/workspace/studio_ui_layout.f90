submodule(studio_ui) studio_ui_layout
    use studio_mcp_construction, only: apply_preview_click,apply_linked_preview_click,discard_preview_click, &
        display_construction_draft,flip_canvas_loft_preview
    use studio_canvas_build, only: review_canvas_build,cancel_canvas_build,drop_canvas_build_pick, &
        update_canvas_build,refresh_canvas_build_geometry
    use studio_commands, only: canvas_revolve_command,canvas_nurbs_command,canvas_primitive_draw_command, &
        canvas_extrude_command,fill_surface_command,fill_volume_command,fillet_command,chamfer_command, &
        canvas_grab_surface_command,canvas_extract_boundary_command,canvas_mesh_connected_command,canvas_disconnect_command, &
        canvas_face_reshape_command
    use studio_canvas_primitive, only: choose_canvas_primitive,cancel_canvas_primitive,prepare_canvas_primitive,place_primitive_at
    use studio_forcad_primitives, only: point_shape,line_shape,rectangle_shape,circle_shape,arc_shape,cylinder_shape,tube_shape
    use studio_canvas_nurbs, only: update_canvas_nurbs,cancel_canvas_nurbs,review_canvas_nurbs_section,apply_canvas_nurbs_edit, &
        rebuild_canvas_section_guide,finish_canvas_knot_drag
    use studio_canvas_parametric, only: canvas_insert,canvas_remove,canvas_elevate,canvas_split,canvas_reduce
    use studio_commands, only: canvas_join_command,canvas_export_command,canvas_isolate_command, &
        canvas_check_mesh_command,canvas_check_joins_command
    use studio_canvas_input, only: register_face_pull_handler, register_box_draw_handler, register_bow_handler, &
        register_canvas_mesh_handler,register_curve_sketch_handler,register_canvas_build_handler, &
        register_canvas_primitive_handler,register_live_grab_handler,register_canvas_knot_handler
    use studio_canvas_mesh_plan, only: canvas_mesh_plan_current,adjust_canvas_mesh_plan, &
        canvas_mesh_min_step,canvas_mesh_max_step
    use studio_viewport_mesh_sizing, only: cancel_canvas_mesh,canvas_mesh_feedback,toggle_canvas_mesh_lock, &
        schedule_canvas_mesh_estimate,refresh_live_mesh_estimate
    use studio_viewport_bow, only: commit_bow
    use studio_viewport_box_draw, only: prepare_box_draw_draft, cancel_box_draw,place_box_at
    use studio_viewport_curve_sketch, only: prepare_canvas_sketch,cancel_curve_sketch,append_curve_local_point
    use studio_canvas_workplane, only: reset_world_plane,refresh_drawing_readout,drawing_frame_current
    use studio_workplane_frame, only: world_xy,world_xz,world_yz
    use studio_state, only: viewport_face_pull_t,sync_canvas_actions,drawing_plane_editable,drawing_point_is_height
    use studio_commands, only: presentation_mode_command,canvas_box_command,canvas_pull_command,curve_sketch_command, &
        translate_geometry_command,rotate_geometry_command,scale_geometry_command,deform_command, &
        canvas_mesh_command,canvas_loft_command,canvas_sweep_command, &
        geometry_layer_command,control_points_layer_command,mesh_visual_layer_command
    use studio_construction_draft, only: construction_draft
    use studio_link_repair_dialog, only: choose_link_replacements
    use studio_problem_scan, only: studio_problem_t,scan_studio_problems
    use studio_link_report, only: studio_link_row,scan_patch_links,link_state_label,link_operation_label,linked_current
    use studio_construction_transaction, only: prepare_repair_draft,prepare_detach_draft,publish_construction_draft
    use studio_viewport_face_pull, only: prepare_face_pull_draft,cancel_face_pull
    use studio_signals, only: connect_notification
    use studio_window_frame, only: install_window_frame,layout_window_grips
    use studio_viewport_deformation, only: build_deformation_controls
    use qt, only: QAbstractButton, QActionGroup, QButtonGroup, QHeaderView, QHeaderView_Fixed, QHeaderView_Stretch, &
        QPointF, QSlider, QShortcut, Qt_FramelessWindowHint, Qt_WidgetShortcut, Qt_ToolButtonTextOnly, QToolButton_MenuButtonPopup
    use studio_live_viewport, only: pick_mesh_cell,transform_gizmo_hint,connect_viewport_knot_cache
    use studio_viewport_camera, only: sync_viewport_orientation,capture_review_framing,restore_review_framing,view_drawing_plane
    use studio_viewport_latency, only: start_latency,stop_latency,cancel_latency_input,latency_statistics, &
        latency_statistics_t
    use studio_commands, only: patch_ribbon_tab,multipatch_ribbon_tab,mesh_ribbon_tab, &
        geometry_layer_command,control_points_layer_command,mesh_visual_layer_command
    use studio_icons, only: icon_scene_filter,viewport_style_icons,icon_box_selection,icon_lasso_selection,icon_fullscreen
    use studio_viewport_scene, only: pick_selected_control,pick_shared_control,viewport_patch_target
    use studio_selection_status, only: selection_status_text,mesh_counts_text
    use studio_status_hints, only: register_status_hints,register_status_menu
    use studio_theme, only: studio_panel_fill,studio_viewport_controls_fill,build_opaque_panel,studio_style_primary
    use studio_command_presentation, only: command_visual
    use qt, only: QInputDialog_getItem,QTimer
    use qt_core_classes, only: QSettings
    use studio_preferences, only: application_settings
    use studio_platform_files, only: resolved_file_path
    use studio_review_views, only: review_view_t,review_slot_count,review_note_limit,read_review_view,write_review_view, &
        delete_review_view,read_portable_review_view,write_portable_review_view
    implicit none(type, external)
    integer,parameter :: restore_review=1,remove_review=2,annotate_review=3,share_review=4,read_review_note=5
    character(*),parameter :: review_file_filter='ForCAD review view (*.fcview.ini)'
    integer, parameter :: workspace_side_inset=12, workspace_bottom_inset=10, workspace_gap=8
    integer, parameter :: panel_inset=10
    integer, parameter :: quick_action_label_width=1280, assistant_min_width=318
    character(*), parameter :: center_column_name='studioCenterColumn', inspector_column_name='studioInspectorColumn'
    character(*), parameter :: assistant_space_name='studioAssistantSpace'
    character(*), parameter :: camera_guidance='Orbit: Shift+middle or right drag · Pan: Middle drag · Zoom: Scroll'
    integer, parameter :: viewer_button_width=27, viewport_button_width=34, viewer_button_height=26, viewer_icon_size=18
    abstract interface
        subroutine review_view_action(data)
            implicit none(type,external)
            class(*),intent(inout),optional :: data
        end subroutine review_view_action
    end interface

    character(6),parameter :: canvas_swatch_hex(5)=['67C9D7','E3A55C','96CCA2','AE9AD9','E5EAEE']
    character(9),parameter :: canvas_swatch_name(5)=[character(9) :: 'Lagoon','Amber','Jade','Lilac','Porcelain']
contains

    module procedure finish_canvas_construction
        character(:),allocatable :: error
        integer :: group,kind,id

        if(.not.allocated(draft))return
        if(.not.s%canvas_only)then
            call display_construction_draft(s,draft)
            return
        end if
        call publish_construction_draft(s%document,draft,group,kind,id,error)
        if(len(error)>0)then
            call s%status%showMessage(error,6500,warning=.true.)
            call sync_canvas_actions(s)
            return
        end if
        deallocate(draft)
        call rebuild_project_tree(s)
        if(group>0)then
            call select_multipatch_group(s,group,reveal=.false.)
        else if(kind>0.and.id>0)then
            call select_patch(s,kind,id,reveal=.false.)
        end if
        call s%surface%setFocus()
        call repaint_all(s)
        call s%status%showMessage('Done · Undo with Ctrl+Z',3500)
    end procedure finish_canvas_construction

    subroutine on_live_knot_released(s)
        type(studio_t),intent(inout),target :: s
        type(selection_target_t) :: target
        character(:),allocatable :: error
        logical :: changed

        target=s%canvas_nurbs%target
        call finish_canvas_knot_drag(s,changed,error)
        if(len(error)>0)call s%status%showMessage(error,5500,warning=.true.)
        if(changed)call on_assistant_geometry_changed(s,target%rank,target%id)
    end subroutine on_live_knot_released

    subroutine on_live_grab_released(s,error)
        type(studio_t),intent(inout),target :: s
        character(:),allocatable,intent(out) :: error

        call publish_workspace_deformation(s,error)
        if(len(error)==0)call sync_canvas_actions(s)
    end subroutine on_live_grab_released

    subroutine on_face_pull_released(s,pull)
        type(studio_t), intent(inout), target :: s
        type(viewport_face_pull_t), intent(in) :: pull
        type(construction_draft),allocatable :: draft
        character(:),allocatable :: error
        call prepare_face_pull_draft(s,pull,draft,error)
        if(len(error)>0)then
            call s%status%showMessage(error,5000)
            return
        end if
        if(s%canvas_only.and.allocated(draft))then
            if(allocated(draft%extension_link_option%profiles))draft%link=draft%extension_link_option
        end if
        call finish_canvas_construction(s,draft)
    end subroutine on_face_pull_released

    subroutine on_box_drawn(s)
        type(studio_t), intent(inout), target :: s
        type(construction_draft),allocatable :: draft
        character(:),allocatable :: error
        call prepare_box_draw_draft(s,draft,error)
        if(len(error)>0)then
            call s%status%showMessage(error,5000)
            return
        end if
        call cancel_box_draw(s)
        call finish_canvas_construction(s,draft)
    end subroutine on_box_drawn

    subroutine on_curve_sketched(s)
        type(studio_t),intent(inout),target :: s
        type(construction_draft),allocatable :: draft
        character(:),allocatable :: error

        call prepare_canvas_sketch(s,draft,error)
        if(len(error)>0)then
            call s%status%showMessage(error,5000)
            return
        end if
        call cancel_curve_sketch(s)
        call finish_canvas_construction(s,draft)
    end subroutine on_curve_sketched

    subroutine on_bow_applied(s)
        type(studio_t), intent(inout), target :: s
        logical :: changed
        character(:),allocatable :: error
        call commit_bow(s,changed,error)
        if(len(error)>0)then
            call s%status%showMessage(error,5000)
        else if(changed)then
            call on_assistant_geometry_changed(s,3,0)
        end if
    end subroutine on_bow_applied

    subroutine on_canvas_mesh_confirmed(s)
        type(studio_t),intent(inout),target :: s
        type(mesh_sizing_t) :: sizing
        type(mesh_source_t) :: source
        character(:),allocatable :: error
        integer :: id
        if(.not.allocated(s%mesh_plan))return
        if(.not.canvas_mesh_plan_current(s%document,s%mesh_plan))then
            call cancel_canvas_mesh(s)
            call s%status%showMessage('The mesh source changed. Start another sizing preview.',5000)
            return
        end if
        if(.not.allocated(s%mesh_plan%cells))return
        sizing%cells=s%mesh_plan%cells
        sizing%preview_revisions=s%mesh_plan%revisions
        sizing%target_size=s%mesh_plan%target
        sizing%synchronize=.true.
        sizing%conforming=s%mesh_plan%conforming
        source=s%mesh_plan%source
        call generate_workspace_mesh(s,mesh_id=id,failure=error,source_override=source,prepared_sizing=sizing)
        if(id>0)call cancel_canvas_mesh(s)
    end subroutine on_canvas_mesh_confirmed
    module procedure build_ui
        type(QWidget) :: root, brand, left, center, right, lower_row
        type(QWidget) :: p, domain_panel, basis_panel, basis_modes
        type(QVBoxLayout) :: root_layout, workspace_layout, left_layout, p_layout, basis_layout
        type(QHBoxLayout) :: brand_layout, center_layout, lower_layout, tabs
        type(QLabel) :: label
        type(QIcon) :: brand_icon
        type(QPushButton) :: button
        type(QAction) :: find_action, fullscreen_action
        type(QShortcut) :: delete_selection
        type(QtfEventFilter) :: window_events, assistant_columns_events, assistant_space_events
        integer :: i
        character(len=16), parameter :: basis_text(2) = [character(len=16) :: 'Basis functions', 'First derivative']

        s%callback%workspace=>s
        call initialize_studio_patch_catalog(s%document%patches)

        if(present(empty_document))then
            if(empty_document)then
                call reset_studio_project(s%document%scene,s%document%multipatches,catalog=s%document%patches)
                s%document%show_templates=.false.
            end if
        end if
        s%window = QMainWindow()
        call s%window%setWindowFlag(Qt_FramelessWindowHint)
        call s%window%setWindowTitle(studio_product_name)
        call s%window%resize(studio_default_width,studio_default_height)
        call s%window%setMinimumSize(studio_min_width,studio_min_height)
        call s%window%setStyleSheet(studio_style_sheet())
        call s%window%setWindowIcon(line_icon(17))
        call register_status_hints(s%window,on_status_hint,s,s%status)
        root = QWidget(); call root%setObjectName('root')
        root_layout = QVBoxLayout(root)
        call root_layout%setContentsMargins(0,0,0,0); call root_layout%setSpacing(0)
        brand = QWidget(); call brand%setObjectName('brand'); call brand%setFixedHeight(36)
        brand_layout = QHBoxLayout(brand)
        call brand_layout%setContentsMargins(14,0,8,0); call brand_layout%setSpacing(8)
        label=QLabel(''); call label%setFixedSize(23,23)
        call label%setScaledContents(.true.)
        brand_icon=line_icon(17,label); call brand_icon%delete()
        call brand_layout%addWidget(label)
        label = QLabel(studio_product_name)
        call label%setObjectName('brandTitle'); call brand_layout%addWidget(label)
        s%widgets%project_caption=QLabel('')
        call s%widgets%project_caption%setObjectName('studioDocumentTitle')
        call s%widgets%project_caption%setTextFormat(Qt_PlainText)
        call s%widgets%project_caption%setSizePolicy(QSizePolicy_Ignored,QSizePolicy_Preferred)
        call brand_layout%addWidget(s%widgets%project_caption,1)
        call build_document_tabs(s,brand_layout)
        call make_command(brand,'Find command','Ctrl+K',s,find_command,27,find_action)
        s%widgets%find_command_button=QToolButton(brand)
        call s%widgets%find_command_button%setDefaultAction(find_action)
        call watch_status_hint(s%widgets%find_command_button)
        call s%widgets%find_command_button%setToolButtonStyle(Qt_ToolButtonTextBesideIcon)
        call s%widgets%find_command_button%setObjectName('studioFindCommandButton')
        call s%widgets%find_command_button%setFixedHeight(26)
        call brand_layout%addWidget(s%widgets%find_command_button)
        call title_button(button,brand_layout,s,minimize_window_command)
        call title_button(s%widgets%maximize_button,brand_layout,s,maximize_window_command)
        call title_button(button,brand_layout,s,close_window_command)
        call root_layout%addWidget(brand)
        s%surface%QtfWidget=QtfWidget()
        s%workspace=s%surface%QtfWidget
        s%panels(4)=s%surface%QWidget
        call s%surface%setMinimumSize(298,230)
        call s%surface%setAccessibleName('Interactive 3D scene')
        call s%surface%setMouseTracking(.true.)
        call s%surface%setObjectName('surfaceCanvas')
        call connect_notification(s%workspace%resizeEvent,on_workspace_resize,s)
        workspace_layout=QVBoxLayout(s%surface)
        call workspace_layout%setContentsMargins(workspace_side_inset,workspace_gap,workspace_side_inset,workspace_bottom_inset)
        call workspace_layout%setSpacing(workspace_gap)
        call make_command(s%window,'Fullscreen','F11',s,fullscreen_command,icon_fullscreen,fullscreen_action)
        call fullscreen_action%setObjectName('studioFullscreenAction')
        call fullscreen_action%setCheckable(.true.)
        call fullscreen_action%setProperty('autoRepeat',.false.)
        call set_status_hint(fullscreen_action,studio_tooltip('Fullscreen','Fill the screen. Repeat to restore the window.','F11'))
        s%widgets%fullscreen_action=fullscreen_action
        call build_ribbon(s,make_command,menu_action,fullscreen_action)
        window_events=QtfEventFilter(s%window)
        call window_events%showEvent%connect(on_window_shown,s)
        call connect_notification(window_events%resizeEvent,on_window_shown,s)
        call build_volume_mesh_controls(s)
        call workspace_layout%addWidget(s%command_ribbon)
        s%columns = QSplitter(Qt_Horizontal)
        call s%columns%setObjectName('studioWorkspaceColumns')
        call s%columns%setChildrenCollapsible(.false.); call s%columns%setHandleWidth(workspace_gap)
        left = QWidget(); s%left_column=left; call left%setMinimumWidth(208)
        left_layout = QVBoxLayout(left)
        call left_layout%setContentsMargins(0,0,0,0); call left_layout%setSpacing(8)
        call create_panel('Scene',p,p_layout,s,1)
        call build_project_tree(p_layout,s)
        call left_layout%addWidget(p,1)
        center = QWidget(); call center%setObjectName(center_column_name)
        center_layout = QHBoxLayout(center)
        call center_layout%setContentsMargins(0,0,0,0); call center_layout%setSpacing(workspace_gap)
        s%center_rows = QSplitter(Qt_Vertical)
        call s%center_rows%setChildrenCollapsible(.false.); call s%center_rows%setHandleWidth(workspace_gap)
        s%viewport_aperture=QtfWidget()
        call s%viewport_aperture%setObjectName('studioViewportAperture')
        call set_status_hint(s%viewport_aperture,camera_guidance)
        call s%viewport_aperture%setMinimumSize(285,230)
        call connect_notification(s%viewport_aperture%resizeEvent,on_viewport_aperture_resize,s)
        call build_viewport_controls(s)
        call s%center_rows%addWidget(s%viewport_aperture)
        lower_row = QWidget(); s%lower_row=lower_row; lower_layout = QHBoxLayout(lower_row)
        call lower_layout%setContentsMargins(0,0,0,0)
        call create_panel('Basis Functions (U)',basis_panel,basis_layout,s,6)
        call basis_panel%setMinimumWidth(260)
        basis_modes=QWidget(); call basis_modes%setObjectName('studioPlotControls')
        tabs=QHBoxLayout(basis_modes)
        call tabs%setContentsMargins(panel_inset,6,panel_inset,4); call tabs%setSpacing(4)
        do i=1,size(s%basis_buttons)
            s%basis_buttons(i)=QPushButton(trim(basis_text(i)))
            call s%basis_buttons(i)%setObjectName('axisTab')
            call s%basis_buttons(i)%setCheckable(.true.)
            call s%basis_buttons(i)%setChecked(i==1)
            call connect_button(s%basis_buttons(i),s,basis_functions_command+i-1)
            call tabs%addWidget(s%basis_buttons(i))
        end do
        call set_status_hint(s%basis_buttons(1),'Basis functions on the active axis')
        call set_status_hint(s%basis_buttons(2),'First derivative on the active axis')
        call tabs%addStretch()
        call basis_layout%addWidget(basis_modes)
        s%basis=QtfWidget(); call s%basis%setMinimumSize(250,155)
        call s%basis%setObjectName('basisCanvas')
        call s%basis%setAccessibleName('Basis functions and derivatives plot')
        call basis_layout%addWidget(s%basis,1)
        call lower_layout%addWidget(basis_panel,51)
        call s%center_rows%addWidget(lower_row)
        call s%center_rows%setSizes([488,293])
        call center_layout%addWidget(s%center_rows,63)
        call create_panel('Domain (U–V)',domain_panel,p_layout,s,5)
        call domain_panel%setMinimumWidth(276)
        call domain_panel%setMaximumWidth(435)
        call build_domain(p_layout,s)
        call center_layout%addWidget(domain_panel,37)
        call create_panel('Inspector',right,p_layout,s,8)
        call right%setObjectName(inspector_column_name)
        call right%setMinimumWidth(330); call right%setMaximumWidth(455)
        call build_inspector(p_layout,s)
        call domain_panel%showEvent%connect(sync_parameter_panels,s)
        call domain_panel%hideEvent%connect(sync_parameter_panels,s)
        call basis_panel%showEvent%connect(sync_parameter_panels,s)
        call basis_panel%hideEvent%connect(sync_parameter_panels,s)
        call right%showEvent%connect(on_inspector_visibility,s)
        call right%hideEvent%connect(on_inspector_visibility,s)
        call s%columns%addWidget(left); call s%columns%addWidget(center); call s%columns%addWidget(right)
        call s%columns%setSizes([264,1041,342]); call s%columns%setStretchFactor(1,1)
        call connect_notification(s%columns%splitterMoved,on_scene_divider_moved,s)
        s%assistant_columns=QSplitter(Qt_Horizontal)
        call s%assistant_columns%setObjectName('studioAssistantColumns')
        call s%assistant_columns%setChildrenCollapsible(.false.)
        call s%assistant_columns%setHandleWidth(workspace_gap)
        s%assistant_space=QWidget()
        call s%assistant_space%setObjectName(assistant_space_name)
        call s%assistant_space%setMinimumWidth(assistant_min_width)
        call s%assistant_columns%addWidget(s%columns)
        call s%assistant_columns%addWidget(s%assistant_space)
        call s%assistant_columns%setStretchFactor(0,1)
        call s%assistant_space%hide()
        call connect_notification(s%assistant_columns%splitterMoved,on_assistant_divider_moved,s)
        assistant_columns_events=QtfEventFilter(s%assistant_columns)
        call connect_notification(assistant_columns_events%resizeEvent,on_assistant_columns_resize,s)
        assistant_space_events=QtfEventFilter(s%assistant_space)
        call connect_notification(assistant_space_events%resizeEvent,on_assistant_space_resize,s)
        call workspace_layout%addWidget(s%assistant_columns,1)
        s%panel_resize_guide=QWidget(s%command_ribbon)
        call s%panel_resize_guide%setObjectName('studioPanelResizeGuide')
        call s%panel_resize_guide%setFixedSize(3,12)
        call s%panel_resize_guide%hide()
        call connect_panel_resize(s,s%columns,[character(24)::center_column_name,inspector_column_name])
        call connect_panel_resize(s,s%assistant_columns,[assistant_space_name])
        s%pages=QStackedWidget()
        call s%pages%addWidget(s%workspace)
        call build_project_home(s,connect_button)
        call root_layout%addWidget(s%pages,1)
        call s%window%setCentralWidget(root)
        call s%status%build(s%window,root)
        call start_recovery_timer(s)
        call install_window_frame(s%frame,s%window,brand,s%project_tabs%bar,s%widgets%maximize_button)
        call s%status%context%clicked%connect(on_status_selection,s%callback)
        call s%status%unit_button%clicked%connect(on_status_units,s%callback)
        call s%status%assistant%clicked%connect(on_status_assistant,s%callback)
        call set_status_hint(s%status%context,'Open the Inspector for selection details')
        call set_status_hint(s%status%unit_button,'Change project units')
        call set_status_hint(s%status%assistant,'Open the Assistant')
        call s%widgets%ribbon_tabs%currentChanged%connect(on_ribbon_tab_changed,s)
        call show_ready(s)
        call refresh_inspector(s)
        call refresh_knot_table(s)
        call connect_canvases(s,control_move=on_control_move,control_selected=on_control_selection, &
            control_open=on_control_open,selection_changed=apply_workspace_selection,transform_committed=on_transform_drag, &
            viewport_context=show_viewport_context,transform_exited=on_transform_exit,region_selected=apply_workspace_selection_batch)
        call connect_viewport_knot_cache(s)
        call register_face_pull_handler(on_face_pull_released)
        call register_box_draw_handler(on_box_drawn)
        call register_curve_sketch_handler(on_curve_sketched)
        call register_canvas_build_handler(on_canvas_build_review)
        call register_canvas_primitive_handler(on_canvas_primitive_review)
        call register_bow_handler(on_bow_applied)
        call register_canvas_mesh_handler(on_canvas_mesh_confirmed)
        call register_live_grab_handler(on_live_grab_released)
        call register_canvas_knot_handler(on_live_knot_released)
        delete_selection=QShortcut('Del',s%surface)
        call delete_selection%setContext(Qt_WidgetShortcut)
        call delete_selection%setAutoRepeat(.false.)
        call delete_selection%activated%connect(on_viewport_delete,s)
        call connect_knot_interactions(s,on_knot_interaction,domain_knot_fraction,domain_knot_point)
        call select_entity(s,s%entity_kind)
    end procedure build_ui

    module procedure refresh_workspace_status
        character(:),allocatable :: guidance
        integer :: mesh_id

        if(allocated(s%construction))then
            if(s%construction%stamp/=document_undo_stamp(s%document))deallocate(s%construction)
        end if
        if(.not.allocated(s%construction).and..not.s%construction_bar%isNull())call s%construction_bar%hide()
        call sync_canvas_actions(s)
        if(.not.s%dragging.and.s%box_draw%phase==0.and.s%face_pull%group==0.and..not.allocated(s%bow).and. &
            .not.allocated(s%mesh_plan).and..not.s%curve_sketch%active)then
            call s%status%setActivity('')
        end if
        if(s%home_active)then
            call s%status%setContext('','','Start a project or open a sample')
            return
        end if
        guidance='Ready'
        if(s%focused_surface.or.s%canvas_only)guidance=camera_guidance
        if(.not.s%canvas_only)then
            select case(s%widgets%ribbon_tabs%currentIndex())
            case(patch_ribbon_tab)
                if(.not.s%widgets%edit_controls_action%isEnabled())guidance='Select one patch to edit its controls or parameters'
            case(multipatch_ribbon_tab)
                if(.not.s%widgets%multipatch_actions(1)%isEnabled())then
                    guidance='Select a multipatch or group patches of the same type'
                    if(.not.s%widgets%ribbon%assembly_connect_action%isEnabled())guidance='Add two patches of the same type to form a multipatch'
                end if
            case(mesh_ribbon_tab)
                guidance='Select one patch, valid multipatch, or mesh with a source'
                if(s%widgets%ribbon%mesh_generate_action%isEnabled())then
                    guidance='Ready to mesh'
                    mesh_id=mesh_context_record(s)
                    if(mesh_id>0)then
                        guidance='Mesh needs update · Remesh to rebuild'
                        if(studio_mesh_valid(s,mesh_id))then
                            guidance='Remesh replaces the existing mesh'
                            if(s%selected_mesh==0)guidance='Mesh · '//mesh_counts_text(s%document%meshes(mesh_id))
                        end if
                    end if
                end if
            case default
                continue
            end select
        end if
        if(s%isolation%count()>0)guidance='Scene isolated · Exit isolation to restore visibility'
        if(s%mesh_only)guidance='Meshes only · Select a visible mesh'
        if(s%mesh_pick)guidance='Select a visible mesh cell'
        select case(s%area_selection_tool)
        case(area_box)
            guidance='Box select · Drag left to right to enclose, right to left to cross'
        case(area_lasso)
            guidance='Lasso select · Draw around or across the objects'
        case default
            continue
        end select
        if(s%transform_mode>0)guidance=transform_gizmo_hint(s)
        call s%status%setContext(selection_status_text(s),project_unit_status(s),guidance, &
            compact=selection_status_text(s,compact=.true.))
    end procedure refresh_workspace_status

    subroutine on_status_selection(data)
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s

        s=>callback_workspace(data)
        if(.not.associated(s))return
        call invoke_command(s,show_inspector_command)
    end subroutine on_status_selection

    subroutine on_status_units(data)
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s

        s=>callback_workspace(data)
        if(.not.associated(s))return
        call invoke_command(s,units_command)
    end subroutine on_status_units

    subroutine on_status_assistant(data)
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s

        s=>callback_workspace(data)
        if(.not.associated(s))return
        call invoke_command(s,show_assistant_command)
    end subroutine on_status_assistant

    subroutine on_ribbon_tab_changed(index,data)
        integer,intent(in) :: index
        class(*),intent(inout),optional :: data

        if(index<0)return
        select type(s=>data)
        type is(studio_t)
            call refresh_workspace_status(s)
        end select
    end subroutine on_ribbon_tab_changed

    subroutine on_status_hint(text,data)
        character(*),intent(in) :: text
        class(*),intent(inout),optional :: data

        select type(s=>data)
        type is(studio_t)
            call s%status%setHint(text)
        end select
    end subroutine on_status_hint

    module procedure sync_window_controls
        type(QToolButton) :: quick_inspector,quick_assistant
        integer :: button_style
        logical :: fullscreen, restore_icon

        call layout_window_grips(s%frame)
        button_style=merge(Qt_ToolButtonTextBesideIcon,Qt_ToolButtonIconOnly,s%window%width()>=quick_action_label_width)
        call s%command_ribbon%findChild('studioQuickInspectorButton',quick_inspector)
        call s%command_ribbon%findChild('studioAssistantButton',quick_assistant)
        call quick_inspector%setToolButtonStyle(button_style)
        call quick_assistant%setToolButtonStyle(button_style)
        fullscreen=s%window%boolProperty('fullScreen')
        if(.not.fullscreen.and..not.s%window%isMinimized())s%widgets%restore_maximized=s%window%isMaximized()
        call s%widgets%fullscreen_action%setChecked(fullscreen)
        restore_icon=fullscreen.or.s%window%isMaximized()
        if(restore_icon.eqv.s%widgets%window_restore_icon)return
        s%widgets%window_restore_icon=restore_icon
        call s%widgets%maximize_button%setIcon(line_icon(merge(icon_restore,icon_maximize,restore_icon)))
    end procedure sync_window_controls

    subroutine on_window_shown(data)
        class(*),intent(inout),optional :: data

        select type(s=>data)
        type is(studio_t)
            call sync_window_controls(s)
        end select
    end subroutine on_window_shown

    recursive subroutine on_workspace_resize(data)
        class(*),intent(inout),optional::data
        select type(s=>data)
        type is(studio_t)
            call sync_assistant_layout(s)
            if(allocated(s%mesh_plan))call canvas_mesh_feedback(s)
        end select
    end subroutine on_workspace_resize

    subroutine on_viewport_aperture_resize(data)
        class(*),intent(inout),optional::data

        select type(s=>data)
        type is(studio_t)
            call s%workspace%update()
        end select
    end subroutine on_viewport_aperture_resize

    subroutine on_inspector_visibility(data)
        class(*), intent(inout), optional :: data
        logical :: visible

        select type(s=>data)
        type is(studio_t)
            visible=s%panels(8)%isVisible()
            call s%panel_actions(8)%setChecked(visible)
        end select
    end subroutine on_inspector_visibility

    subroutine sync_parameter_panels(data)
        class(*), intent(inout), optional :: data
        logical :: visible

        select type(s=>data)
        type is(studio_t)
            visible=s%panels(5)%isVisible().and.s%panels(6)%isVisible()
            call s%widgets%ribbon%parameters_ribbon%setChecked(visible)
        end select
    end subroutine sync_parameter_panels

    module procedure assistant_shares_inspector_space
        shares_space=studio_assistant_is_docked(s).and.s%window%width()<wide_workspace_with_chat
    end procedure assistant_shares_inspector_space

    subroutine connect_panel_resize(s,splitter,child_names)
        type(studio_t),intent(inout),target :: s
        type(QSplitter),intent(in) :: splitter
        character(*),intent(in) :: child_names(:)
        type(QWidget) :: handles(size(child_names))
        type(QtfEventFilter) :: events
        integer :: i

        do i=1,size(handles)
            call splitter%findChild('qt_splithandle_'//trim(child_names(i)),handles(i))
            if(handles(i)%isNull())return
            if(.not.handles(i)%inherits('QSplitterHandle'))return
        end do
        call splitter%setProperty('opaqueResize',.false.)
        do i=1,size(handles)
            events=QtfEventFilter(handles(i))
            call events%mouseMoveEvent%connect(on_panel_resize_move,s)
            call events%mouseReleaseEvent%connect(on_panel_resize_release,s)
            call events%hideEvent%connect(hide_panel_resize_guide,s)
        end do
    end subroutine connect_panel_resize

    subroutine on_panel_resize_move(event,data)
        type(QMouseEvent),intent(in) :: event
        class(*),intent(inout),optional :: data
        type(QPointF) :: global_position
        type(QPoint) :: position
        integer :: x,y

        select type(s=>data)
        type is(studio_t)
            if(iand(event%buttons(),Qt_LeftButton)==0)then
                call hide_panel_resize_guide(s)
                return
            end if
            global_position=event%globalPosition()
            position=s%command_ribbon%mapFromGlobal(QPoint(nint(global_position%x),nint(global_position%y)))
            x=max(0,min(position%x-1,s%command_ribbon%width()-s%panel_resize_guide%width()))
            y=s%command_ribbon%height()-s%panel_resize_guide%height()
            call s%panel_resize_guide%move(x,y)
            if(.not.s%panel_resize_guide%isVisible())then
                call s%panel_resize_guide%raise()
                call s%panel_resize_guide%show()
            end if
            call event%accept()
        end select
    end subroutine on_panel_resize_move

    subroutine on_panel_resize_release(event,data)
        type(QMouseEvent),intent(in) :: event
        class(*),intent(inout),optional :: data

        if(event%button()==Qt_LeftButton)call hide_panel_resize_guide(data)
    end subroutine on_panel_resize_release

    subroutine hide_panel_resize_guide(data)
        class(*),intent(inout),optional :: data

        select type(s=>data)
        type is(studio_t)
            if(.not.s%panel_resize_guide%isNull())call s%panel_resize_guide%hide()
        end select
    end subroutine hide_panel_resize_guide

    subroutine on_scene_divider_moved(data)
        class(*),intent(inout),optional :: data
        integer :: width

        select type(s=>data)
        type is(studio_t)
            if(.not.s%focused_surface.or..not.s%left_column%isVisible())return
            width=s%left_column%width()
            s%normal_columns(2)=max(1,s%normal_columns(2)+s%normal_columns(1)-width)
            s%normal_columns(1)=width
        end select
    end subroutine on_scene_divider_moved

    subroutine on_assistant_divider_moved(data)
        class(*),intent(inout),optional :: data

        select type(s=>data)
        type is(studio_t)
            if(.not.s%assistant_space%isVisible())return
            s%assistant_width=s%assistant_space%width()
            call position_assistant_overlay(s)
        end select
    end subroutine on_assistant_divider_moved

    subroutine on_assistant_columns_resize(data)
        class(*),intent(inout),optional :: data

        select type(s=>data)
        type is(studio_t)
            call size_assistant_column(s)
        end select
    end subroutine on_assistant_columns_resize

    subroutine on_assistant_space_resize(data)
        class(*),intent(inout),optional :: data

        select type(s=>data)
        type is(studio_t)
            call position_assistant_overlay(s)
        end select
    end subroutine on_assistant_space_resize

    subroutine size_assistant_column(s)
        type(studio_t),intent(inout) :: s
        integer :: available

        if(.not.s%assistant_space%isVisible())return
        available=s%assistant_columns%width()-workspace_gap
        call s%assistant_columns%setSizes([max(1,available-s%assistant_width),s%assistant_width])
    end subroutine size_assistant_column

    subroutine position_assistant_overlay(s)
        type(studio_t),intent(inout) :: s
        integer :: top,width,card_height

        if(s%assistant_overlay%isNull().or..not.s%assistant_space%isVisible())return
        width=s%assistant_space%width()
        top=s%command_ribbon%y()+s%command_ribbon%height()+workspace_gap
        card_height=max(0,s%surface%height()-top-workspace_bottom_inset)
        call s%assistant_overlay%setGeometry(QRect(s%surface%width()-width-workspace_side_inset,top,width,card_height))
        call s%assistant_overlay%raise()
    end subroutine position_assistant_overlay

    module procedure sync_assistant_layout
        logical :: docked

        if(s%widgets%updating_assistant_layout.or.s%assistant_space%isNull())return
        s%widgets%updating_assistant_layout=.true.
        docked=studio_assistant_is_docked(s)
        if(.not.docked)call s%assistant_space%hide()
        if(assistant_shares_inspector_space(s))then
            s%widgets%inspector_covered_by_chat=.true.
            call s%panels(8)%hide()
        else if(s%widgets%inspector_covered_by_chat)then
            s%widgets%inspector_covered_by_chat=.false.
            call s%panels(8)%setVisible(s%widgets%inspector_requested.and..not.s%focused_surface)
        end if
        if(.not.s%assistant_overlay%isNull())then
            if(docked)then
                if(.not.s%assistant_space%isVisible())then
                    call s%assistant_space%show()
                    call size_assistant_column(s)
                end if
                call position_assistant_overlay(s)
            else
                ! Keep the QWidget owner visible so a detached Qt dock stays on screen.
                call s%assistant_overlay%setGeometry(QRect(-s%assistant_width,-s%surface%height(),0,0))
            end if
        end if
        call s%widgets%ribbon%assistant_toggle_action%setChecked(studio_assistant_is_visible(s))
        s%widgets%updating_assistant_layout=.false.
    end procedure sync_assistant_layout

    module procedure show_ready
        call refresh_workspace_status(s)
    end procedure show_ready

    subroutine title_button(button,layout,s,command)
        type(QPushButton),intent(inout)::button
        type(QHBoxLayout),intent(inout)::layout
        type(studio_t),intent(inout),target::s
        integer,intent(in)::command
        button=QPushButton('')
        call button%setObjectName('titleControl'); call button%setFixedSize(37,27)
        call button%setFocusPolicy(Qt_ClickFocus)
        call button%setIconSize(15,15)
        select case(command)
        case(close_window_command)
            call button%setIcon(line_icon(icon_close))
            call button%setProperty('windowClose',.true.)
            call set_status_hint(button,'Close ForCAD Studio'); call button%setAccessibleName('Close window')
        case(minimize_window_command)
            call button%setIcon(line_icon(icon_minimize))
            call set_status_hint(button,'Minimize ForCAD Studio'); call button%setAccessibleName('Minimize window')
        case(maximize_window_command)
            call button%setIcon(line_icon(icon_maximize))
            call set_status_hint(button,'Maximize or restore window')
            call button%setAccessibleName('Maximize or restore window')
        case default
            call button%delete()
            return
        end select
        call connect_button(button,s,command); call layout%addWidget(button)
    end subroutine title_button

    subroutine create_panel(title,panel,layout,s,index)
        character(len=*),intent(in)::title
        type(QWidget),intent(out)::panel
        type(QVBoxLayout),intent(out)::layout
        type(studio_t),intent(inout),target::s
        integer,intent(in)::index
        type(QWidget)::frame,header
        type(QHBoxLayout)::header_layout
        type(QLabel)::label

        call build_opaque_panel(panel,frame,studio_panel_fill,'panel')
        s%panels(index)=panel
        call panel%setAccessibleName(title)
        if(any(index==[1,5,6]))then
            call panel%showEvent%connect(on_panel_shown,s%panel_actions(index))
            call panel%hideEvent%connect(on_panel_hidden,s%panel_actions(index))
        end if
        layout=QVBoxLayout(frame)
        call layout%setContentsMargins(1,1,1,1); call layout%setSpacing(0)
        header=QWidget(); call header%setObjectName('panelHeader'); call header%setFixedHeight(32)
        header_layout=QHBoxLayout(header)
        call header_layout%setContentsMargins(panel_inset,0,6,0); call header_layout%setSpacing(4)
        label=QLabel(title); call label%setObjectName('panelTitle')
        s%panel_titles(index)=label
        if(index==6)s%basis_title=label
        call header_layout%addWidget(label,1)
        if(index==1)then
            call panel%setAccessibleName('Scene browser')
            call build_project_actions(header_layout,header,s)
        end if
        if(index==5)then
            call build_domain_camera_tools(header_layout,s)
        else if(index==6)then
            call build_basis_display_menu(header_layout,header,s)
        end if
        s%close_buttons(index)=QPushButton('',header)
        call s%close_buttons(index)%setObjectName('panelClose')
        call s%close_buttons(index)%setFixedSize(27,27)
        call s%close_buttons(index)%setIcon(line_icon(icon_close))
        call s%close_buttons(index)%setIconSize(15,15)
        if(index==5.or.index==6)then
            call set_status_hint(s%close_buttons(index),'Hide '//title)
        else
            call set_status_hint(s%close_buttons(index),studio_tooltip('Hide '//title,'Reopen it from the View ribbon.'))
        end if
        call s%close_buttons(index)%setAccessibleName('Close '//title)
        call connect_button(s%close_buttons(index),s,close_panel_command_base+index)
        call header_layout%addWidget(s%close_buttons(index))
        call layout%addWidget(header)
    end subroutine create_panel

    subroutine on_panel_shown(data)
        class(*), intent(inout), optional :: data

        select type(action=>data)
        type is(QAction)
            call action%setChecked(.true.)
        end select
    end subroutine on_panel_shown

    subroutine on_panel_hidden(data)
        class(*), intent(inout), optional :: data

        select type(action=>data)
        type is(QAction)
            call action%setChecked(.false.)
        end select
    end subroutine on_panel_hidden

    subroutine build_project_actions(row,parent,s)
        type(QHBoxLayout),intent(inout)::row
        type(QWidget),intent(in)::parent
        type(studio_t),intent(inout),target::s
        type(QToolButton)::button
        type(QMenu)::menu
        type(QAction)::find,reveal

        button=QToolButton(parent)
        call button%setObjectName('studioProjectActionsButton')
        call button%setIcon(line_icon(icon_more))
        call button%setIconSize(17,17)
        call button%setFixedSize(25,25)
        call set_status_hint(button,studio_tooltip('Scene commands','Find, isolate, rename, or organize objects in the scene.'))
        call button%setAccessibleName('Scene commands')
        menu=QMenu('Scene',button)
        call register_status_menu(menu)
        call menu%setObjectName('studioProjectSelectionMenu')
        find=QAction('Find in Scene',menu)
        call find%setShortcut('Ctrl+F')
        call find%setIcon(line_icon(27))
        call s%surface%addAction(find)
        call menu%addAction(find)
        call find%triggered%connect(focus_scene_search,s%callback)
        call menu_action(menu,'Reveal in Scene','',s,scene_reveal_command,2,reveal)
        call reveal%setObjectName('studioSceneRevealAction')
        call menu%addSeparator()
        call menu_action(menu,'Fit selection','',s,fit_selection_command,icon_fit_selection,s%widgets%project_fit_action)
        call menu_action(menu,'Show or hide selection','',s,toggle_patch_visibility_command,31,s%widgets%scene_selection_visibility_action)
        call s%widgets%scene_selection_visibility_action%setObjectName('studioSceneSelectionVisibilityAction')
        call menu_action(menu,'Isolate selection','',s,project_isolate_command,31)
        call menu_action(menu,'Show all objects','',s,project_show_all_command,13)
        call menu%addSeparator()
        call menu_action(menu,'Inspect parameters','',s,inspect_patch_command,33,s%widgets%project_inspect_action)
        call s%widgets%project_fit_action%setObjectName('studioProjectFitAction')
        call s%widgets%project_inspect_action%setObjectName('studioProjectInspectAction')
        call menu%addAction(s%widgets%transform_action)
        call menu%addAction(s%widgets%project_duplicate_action)
        call menu%addAction(s%widgets%project_rename_action)
        call menu%addSeparator()
        call menu_action(menu,'Expand all','',s,project_expand_command,30)
        call menu_action(menu,'Collapse all','',s,project_collapse_command,36)
        call menu%addSeparator()
        call menu%addAction(s%widgets%project_remove_action)
        call button%setMenu(menu)
        call button%setPopupMode(QToolButton_InstantPopup)
        call row%addWidget(button)
    end subroutine build_project_actions

    subroutine focus_scene_search(data)
        class(*),intent(inout),optional::data
        type(studio_t),pointer :: s

        s=>callback_workspace(data)
        if(.not.associated(s))return
        if(.not.s%workspace%isVisible())return
        if(s%canvas_only)call invoke_command(s,canvas_command)
        if(.not.s%panels(1)%isVisible())call invoke_command(s,toggle_panel_command_base+1)
        call s%widgets%project_browser%search%setFocus()
    end subroutine focus_scene_search

    subroutine viewer_menu(row,parent,button,menu,name,label,icon_number,viewport,split)
        type(QHBoxLayout),intent(inout)::row
        type(QWidget),intent(in)::parent
        type(QToolButton),intent(out)::button
        type(QMenu),intent(out)::menu
        character(*),intent(in)::name,label
        integer,intent(in)::icon_number
        logical,optional,intent(in)::viewport,split

        button=QToolButton(parent)
        call button%setObjectName(name//'Button')
        call button%setProperty('viewerSettings',.true.)
        if(present(viewport))then
            call button%setProperty('viewportMenu',viewport)
            call button%setFocusPolicy(Qt_StrongFocus)
            call button%setToolButtonStyle(Qt_ToolButtonIconOnly)
        end if
        if(present(split))call button%setProperty('viewportSplit',split)
        call button%setFixedSize(viewer_button_width,viewer_button_height)
        if(present(viewport))call button%setFixedWidth(viewport_button_width)
        call button%setIcon(line_icon(icon_number))
        call button%setIconSize(viewer_icon_size,viewer_icon_size)
        call set_status_hint(button,label)
        call button%setAccessibleName(label)
        menu=QMenu(label,button)
        if(present(viewport))call menu%setProperty('viewportMenu',viewport)
        call register_status_menu(menu)
        call menu%setObjectName(name//'Menu')
        call button%setMenu(menu)
        call button%setPopupMode(QToolButton_InstantPopup)
        if(present(split))then
            if(split)call button%setPopupMode(QToolButton_MenuButtonPopup)
        end if
        call row%addWidget(button)
    end subroutine viewer_menu

    subroutine viewer_menu_heading(menu,title,separator)
        type(QMenu),intent(in) :: menu
        character(*),intent(in) :: title
        logical,optional,intent(in) :: separator
        type(QAction) :: heading

        if(present(separator))then
            if(separator)call menu%addSeparator()
        end if
        heading=QAction(title,menu)
        call heading%setEnabled(.false.)
        call menu%addAction(heading)
    end subroutine viewer_menu_heading

    subroutine build_viewport_snap_menu(row,parent,s)
        type(QHBoxLayout),intent(inout)::row
        type(QWidget),intent(in)::parent
        type(studio_t),intent(inout),target :: s
        type(QMenu)::menu

        call viewer_menu(row,parent,s%widgets%viewport_snap,menu,'studioViewportSnap','Snap',39,viewport=.true.,split=.true.)
        call make_command(parent,'Snap','',s,snap_command,39,s%widgets%viewport_snap_action)
        call s%widgets%viewport_snap_action%setCheckable(.true.)
        call s%widgets%viewport_snap%setDefaultAction(s%widgets%viewport_snap_action)
        call menu_action(menu,'Snap off','',s,snap_off_command,0)
        call menu_action(menu,'Snap to vertices','',s,snap_vertex_command,icon_bounding_vertex)
        call menu_action(menu,'Snap to closest point','',s,snap_closest_command,93)
    end subroutine build_viewport_snap_menu

    subroutine build_selection_filter(row,parent,s)
        type(QHBoxLayout),intent(inout)::row
        type(QWidget),intent(in)::parent
        type(studio_t),intent(inout),target::s
        type(QMenu)::menu

        call viewer_menu(row,parent,s%widgets%viewport_pick,menu,'studioViewportPick','Selection filter',18,viewport=.true.)
        call viewer_menu_heading(menu,'Method')
        call menu_action(menu,'Click','',s,select_tool_command,18,s%widgets%viewport_click_action)
        call s%widgets%viewport_click_action%setCheckable(.true.)
        call menu%addAction(s%widgets%area_selection_actions(1))
        call menu%addAction(s%widgets%area_selection_actions(2))
        call viewer_menu_heading(menu,'Pick',separator=.true.)
        call menu_action(menu,'Auto','',s,pick_mode_base,18)
        call menu_action(menu,'Faces','',s,pick_mode_base+1,icon_bounding_face)
        call menu_action(menu,'Edges','',s,pick_mode_base+2,icon_bounding_edge)
        call menu_action(menu,'Vertices','',s,pick_mode_base+3,icon_bounding_vertex)
        call menu%addAction(s%widgets%pick_actions(pick_multipatch+1))
        call menu%addAction(s%widgets%pick_actions(pick_control_points+1))
        call menu%addAction(s%widgets%ribbon%mesh_pick_action)
        call menu%addSeparator()
        call menu_action(menu,'Clear selection','',s,clear_selection_command,icon_close)
    end subroutine build_selection_filter

    module procedure sync_selection_filter
        integer,parameter :: pick_icons(0:5)=[18,icon_bounding_face,icon_bounding_edge,icon_bounding_vertex,22,87]
        integer :: i,glyph
        character(:),allocatable :: target,method,hint
        type(QIcon) :: icon
        logical :: picks_mesh,clicking

        if(s%widgets%viewport_pick%isNull())return
        clicking=s%surface_tool==1.and.s%area_selection_tool==area_click.and.s%transform_mode==0
        call s%toolbar_actions(6)%setChecked(clicking)
        call s%widgets%viewport_click_action%setChecked(clicking)
        call s%toolbar_actions(7)%setChecked(s%surface_tool==2)
        do i=1,size(s%widgets%area_selection_actions)
            call s%widgets%area_selection_actions(i)%setChecked(s%area_selection_tool==i)
        end do
        picks_mesh=s%mesh_pick.or.s%mesh_only
        do i=1,size(s%widgets%pick_actions)
            call s%widgets%pick_actions(i)%setEnabled(.not.s%mesh_only)
            call s%widgets%pick_actions(i)%setChecked(.not.picks_mesh.and.i-1==s%feature_pick_mode)
        end do
        call s%widgets%ribbon%mesh_pick_action%setChecked(s%mesh_pick)
        target=s%widgets%pick_actions(s%feature_pick_mode+1)%text()
        if(s%mesh_only)target='Meshes'
        if(s%mesh_pick.and.s%area_selection_tool==area_click)target='Mesh cells'
        if(picks_mesh.and.s%area_selection_tool/=area_click)target='Meshes'
        method='Click'
        if(s%area_selection_tool==area_box)method='Box'
        if(s%area_selection_tool==area_lasso)method='Lasso'
        if(s%surface_tool==2)method='Orbit'
        hint='Selection · '//method//' · '//target
        if(method=='Orbit')hint='Orbit tool active · Choose a selection method to resume picking'
        glyph=pick_icons(s%feature_pick_mode)
        if(picks_mesh)glyph=icon_mesh
        if(s%mesh_pick.and.s%area_selection_tool==area_click)glyph=icon_mesh_pick
        if(s%area_selection_tool==area_box)glyph=icon_box_selection
        if(s%area_selection_tool==area_lasso)glyph=icon_lasso_selection
        if(s%surface_tool==2)glyph=18
        if(s%widgets%viewport_pick%intProperty('studioSelectionGlyph')/=glyph)then
            icon=line_icon(glyph)
            call s%widgets%viewport_pick%setIcon(icon)
            call icon%delete()
            call s%widgets%viewport_pick%setProperty('studioSelectionGlyph',glyph)
        end if
        call set_status_hint(s%widgets%viewport_pick,hint)
        call s%widgets%viewport_pick%setAccessibleName(hint)
    end procedure sync_selection_filter

    subroutine build_viewport_display_menu(row,parent,s)
        type(QHBoxLayout),intent(inout)::row
        type(QWidget),intent(in)::parent
        type(studio_t),intent(inout),target::s
        type(QMenu)::menu,advanced,review,responsiveness
        type(QAction)::presentation_action
        type(QActionGroup) :: styles
        integer::i

        call viewer_menu(row,parent,s%viewport_display,menu,'studioViewportDisplay','3D display',33,viewport=.true.)
        call viewer_menu_heading(menu,'Layers')
        call make_command(parent,'Geometry','',s,geometry_layer_command,18,s%visual_layers(1))
        call make_command(parent,'Knot lines','',s,physical_knots_command,21,s%visual_layers(2))
        call make_command(parent,'Control points','',s,control_points_layer_command,22,s%visual_layers(3))
        call make_command(parent,'Mesh','',s,mesh_visual_layer_command,icon_mesh,s%visual_layers(4))
        do i=1,size(s%visual_layers)
            call s%visual_layers(i)%setCheckable(.true.)
            call menu%addAction(s%visual_layers(i))
        end do
        call s%visual_layers(1)%setObjectName('studioLayerGeometry')
        call s%visual_layers(2)%setObjectName('studioLayerKnots')
        call s%visual_layers(2)%setText('Knot lines')
        call s%visual_layers(3)%setObjectName('studioLayerControls')
        call s%visual_layers(4)%setObjectName('studioLayerMesh')
        call viewer_menu_heading(menu,'Shading and style',separator=.true.)
        s%widgets%displayed_viewport_style=0
        styles=QActionGroup(menu)
        call styles%setExclusive(.true.)
        do i=1,size(s%widgets%viewport_style_actions)
            call styles%addAction(s%widgets%viewport_style_actions(i))
            call menu%addAction(s%widgets%viewport_style_actions(i))
        end do
        call menu%addAction(s%widgets%geometry_edges_action)
        call sync_viewport_style(s)
        call viewer_menu_heading(menu,'Presets',separator=.true.)
        do i=1,size(s%viewport_presets)
            call menu%addAction(s%viewport_presets(i))
        end do
        call make_command(parent,'Toggle presentation','',s,presentation_mode_command,18,presentation_action)
        call menu%addAction(presentation_action)
        review=menu%addMenu('Saved views')
        call saved_views_action(review,'Save current view…',save_review_view_clicked,s)
        call saved_views_action(review,'Restore saved view…',restore_review_view_clicked,s)
        call saved_views_action(review,'Back to previous view',back_review_view_clicked,s)
        call saved_views_action(review,'Read view note…',read_review_note_clicked,s)
        call saved_views_action(review,'Add or edit view note…',annotate_review_view_clicked,s)
        call saved_views_action(review,'Export saved view…',share_review_view_clicked,s)
        call saved_views_action(review,'Import saved view…',import_review_view_clicked,s)
        call saved_views_action(review,'Delete saved view…',delete_review_view_clicked,s)
        responsiveness=menu%addMenu('Responsiveness')
        call saved_views_action(responsiveness,'Start or reset recording',start_viewport_latency,s)
        call saved_views_action(responsiveness,'Show measurements…',show_viewport_latency,s)
        call saved_views_action(responsiveness,'Stop recording',stop_viewport_latency,s)
        advanced=menu%addMenu('Advanced guides')
        do i=1,size(s%viewport_layers)
            call advanced%addAction(s%viewport_layers(i))
        end do
        call advanced%addAction(s%viewport_grid)
    end subroutine build_viewport_display_menu

    subroutine saved_views_action(menu,label,handler,s)
        type(QMenu),intent(in) :: menu
        character(*),intent(in) :: label
        procedure(review_view_action) :: handler
        type(studio_t),intent(inout),target :: s
        type(QAction) :: action

        action=QAction(label,menu)
        call action%triggered%connect(handler,s%callback)
        call menu%addAction(action)
    end subroutine saved_views_action

    subroutine start_viewport_latency(data)
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s

        s=>callback_workspace(data)
        if(.not.associated(s))return
        call start_latency(s%viewport_latency)
        if(s%viewport_latency%enabled)then
            call s%status%showMessage('Recording canvas orbit, pan and wheel zoom timings.',5000)
        else
            call s%status%showMessage('A monotonic timer is not available.',4500,warning=.true.)
        end if
    end subroutine start_viewport_latency

    subroutine stop_viewport_latency(data)
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s

        s=>callback_workspace(data)
        if(.not.associated(s))return
        call stop_latency(s%viewport_latency)
        call s%status%showMessage('Recording stopped. Measurements are available in 3D display.',4000)
    end subroutine stop_viewport_latency

    subroutine show_viewport_latency(data)
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s
        type(latency_statistics_t) :: response,settle
        character(:),allocatable :: message
        integer :: accepted

        s=>callback_workspace(data)
        if(.not.associated(s))return
        response=latency_statistics(s%viewport_latency,.false.)
        settle=latency_statistics(s%viewport_latency,.true.)
        if(response%count==0.and.settle%count==0)then
            message='Start recording, then orbit, pan or scroll the canvas. Let it settle between gestures.'
        else
            message=latency_line('First scene paint',response)//new_line('a')// &
                latency_line('Normal view after release or last scroll',settle)//new_line('a')//new_line('a')// &
                'These are application paint times, not monitor latency. Background refinement may continue.'
        end if
        call cancel_latency_input(s%viewport_latency)
        accepted=QMessageBox_information('Viewport responsiveness',message,parent=s%window)
        if(accepted==0)return
    end subroutine show_viewport_latency

    function latency_line(title,stats) result(line)
        character(*),intent(in) :: title
        type(latency_statistics_t),intent(in) :: stats
        character(:),allocatable :: line
        character(96) :: numbers

        if(stats%count==0)then
            line=title//': no samples'
        else
            write(numbers,'(i0,a,f0.1,a,f0.1,a)')stats%count,' samples; median ',stats%p50,' ms, 95th ',stats%p95,' ms'
            line=title//': '//trim(numbers)
        end if
    end function latency_line

    module procedure review_project_key

        path=''
        if(.not.allocated(s%document%project_path))return
        path=resolved_file_path(s%document%project_path)
        if(len(path)==0)path=s%document%project_path
    end procedure review_project_key

    subroutine collect_review_views(settings,path,views,slots,count,empty)
        type(QSettings),intent(inout) :: settings
        character(*),intent(in) :: path
        type(review_view_t),intent(out) :: views(review_slot_count)
        integer,intent(out) :: slots(review_slot_count),count,empty
        integer :: slot
        logical :: found

        count=0
        empty=0
        slots=0
        do slot=1,review_slot_count
            call read_review_view(settings,path,slot,views(slot),found)
            if(found)then
                count=count+1
                slots(count)=slot
            else if(empty==0)then
                empty=slot
            end if
        end do
    end subroutine collect_review_views

    module procedure set_named_review_view
        type(QSettings) :: settings
        type(review_view_t) :: views(review_slot_count),view
        character(:),allocatable :: path
        integer :: slots(review_slot_count),used,empty,i,slot
        logical :: written

        path=review_project_key(s)
        error='Save this project before bookmarking a view.'
        if(len(path)==0)return
        error='Use a view name from 1 to 48 characters.'
        if(len_trim(name)<1.or.len_trim(name)>48.or.index(name,achar(0))/=0)return
        error='Use a note no longer than 512 characters.'
        if(len(note)>review_note_limit.or.index(note,achar(0))/=0)return

        settings=application_settings()
        call collect_review_views(settings,path,views,slots,used,empty)
        slot=0
        do i=1,used
            if(name==views(slots(i))%name)then
                slot=slots(i)
                exit
            end if
        end do
        select case(action)
        case('save')
            error='That view name is already in use.'
            if(slot==0)then
                error='All eight saved views are in use. Delete one to save another.'
                if(empty>0)then
                    call capture_review_view(s,view)
                    view%name=name
                    view%note=trim(note)
                    call write_review_view(settings,path,empty,view,written)
                    error='Could not save this view.'
                    if(written)error=''
                end if
            end if
        case('restore')
            error='No saved view has that name in this project.'
            if(slot>0)then
                call remember_review_view(s,path)
                call recall_review_view(s,views(slot))
                error=''
            end if
        case('annotate')
            error='No saved view has that name in this project.'
            if(slot>0)then
                views(slot)%note=trim(note)
                call write_review_view(settings,path,slot,views(slot),written)
                error='Could not save this view note.'
                if(written)error=''
            end if
        case default
            error='Choose save, restore, or annotate.'
        end select
        call settings%delete()
    end procedure set_named_review_view

    subroutine save_review_view_clicked(data)
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s
        character(:),allocatable :: path,name,problem
        integer(int64) :: session
        logical :: accepted

        s=>callback_workspace(data)
        if(.not.associated(s))return
        path=review_project_key(s)
        if(len(path)==0)then
            call s%status%showMessage('Save this project before bookmarking a view.',5000)
            return
        end if
        session=s%document%document_revision
        name=QInputDialog_getText('Save current view','Name this view (saved on this computer)',ok=accepted,parent=s%window)
        if(.not.accepted.or.session/=s%document%document_revision.or.path/=review_project_key(s))return
        name=trim(adjustl(name))
        call set_named_review_view(s,'save',name,'',problem)
        if(len(problem)==0)then
            call s%status%showMessage('Saved view: '//name,3500)
        else
            call s%status%showMessage(problem,5000,warning=.true.)
        end if
    end subroutine save_review_view_clicked

    subroutine restore_review_view_clicked(data)
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s

        s=>callback_workspace(data)
        if(.not.associated(s))return
        call choose_review_view(s,restore_review)
    end subroutine restore_review_view_clicked

    subroutine delete_review_view_clicked(data)
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s

        s=>callback_workspace(data)
        if(.not.associated(s))return
        call choose_review_view(s,remove_review)
    end subroutine delete_review_view_clicked

    subroutine read_review_note_clicked(data)
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s
        s=>callback_workspace(data)
        if(associated(s))call choose_review_view(s,read_review_note)
    end subroutine read_review_note_clicked

    subroutine annotate_review_view_clicked(data)
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s
        s=>callback_workspace(data)
        if(associated(s))call choose_review_view(s,annotate_review)
    end subroutine annotate_review_view_clicked

    subroutine share_review_view_clicked(data)
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s
        s=>callback_workspace(data)
        if(associated(s))call choose_review_view(s,share_review)
    end subroutine share_review_view_clicked

    subroutine import_review_view_clicked(data)
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s
        type(QSettings) :: settings
        type(review_view_t) :: views(review_slot_count),imported
        character(:),allocatable :: path,source
        integer :: slots(review_slot_count),used,empty,i
        integer(int64) :: session
        logical :: ready

        s=>callback_workspace(data)
        if(.not.associated(s))return
        path=review_project_key(s)
        if(len(path)==0)then
            call s%status%showMessage('Save this project before importing a view.',5000)
            return
        end if
        session=s%document%document_revision
        source=QFileDialog_getOpenFileName('Import saved view',filter=review_file_filter,parent=s%window)
        if(len(source)==0)return
        if(session/=s%document%document_revision.or.path/=review_project_key(s))return
        call read_portable_review_view(source,imported,ready)
        if(.not.ready)then
            call s%status%showMessage('This is not a valid ForCAD review view.',5000,warning=.true.)
            return
        end if
        settings=application_settings()
        call collect_review_views(settings,path,views,slots,used,empty)
        do i=1,used
            if(imported%name/=views(slots(i))%name)cycle
            call settings%delete()
            call s%status%showMessage('A saved view with that name already exists. Nothing was replaced.',5000)
            return
        end do
        if(empty==0)then
            call settings%delete()
            call s%status%showMessage('All eight saved views are in use. Delete one before importing.',5000)
            return
        end if
        call write_review_view(settings,path,empty,imported,ready)
        call settings%delete()
        if(ready)then
            call s%status%showMessage('Imported view: '//imported%name//'. Open Restore saved view to see it.',5000)
        else
            call s%status%showMessage('Could not import this view.',5000,warning=.true.)
        end if
    end subroutine import_review_view_clicked

    subroutine choose_review_view(s,action)
        type(studio_t),intent(inout) :: s
        integer,intent(in) :: action
        type(QSettings) :: settings
        type(review_view_t) :: views(review_slot_count)
        character(48) :: labels(review_slot_count)
        character(:),allocatable :: path,choice,title,detail,note,destination,problem
        integer :: slots(review_slot_count),used,empty,i,slot
        integer(int64) :: session
        logical :: accepted,deleted

        path=review_project_key(s)
        if(len(path)==0)then
            call s%status%showMessage('Save this project before bookmarking a view.',5000)
            return
        end if
        settings=application_settings()
        call collect_review_views(settings,path,views,slots,used,empty)
        session=s%document%document_revision
        if(used==0)then
            call s%status%showMessage('No saved views yet. Use Save current view to create one.',5000)
        else
            do i=1,used
                labels(i)=views(slots(i))%name
            end do
            select case(action)
            case(remove_review)
                title='Delete saved view'
            case(annotate_review)
                title='Add or edit view note'
            case(read_review_note)
                title='Read view note'
            case(share_review)
                title='Export saved view'
            case default
                title='Restore saved view'
            end select
            detail='Saved on this computer'
            if(action==share_review)detail='Only the view and its note are exported. Share the project separately.'
            choice=QInputDialog_getItem(title,detail,labels(:used),editable=.false.,ok=accepted,parent=s%window)
            if(accepted.and.session==s%document%document_revision.and.path==review_project_key(s))then
                i=findloc(labels(:used),choice,dim=1)
                if(i>0)then
                    slot=slots(i)
                    select case(action)
                    case(remove_review)
                        accepted=QMessageBox_question('Delete saved view?','Delete "'//choice//'"?', &
                            buttons=ior(QMessageBox_Yes,QMessageBox_No),defaultButton=QMessageBox_No, &
                            parent=s%window)==QMessageBox_Yes
                        if(accepted)then
                            call delete_review_view(settings,path,slot,deleted)
                            if(deleted)then
                                call s%status%showMessage('Deleted view: '//choice,3500)
                            else
                                call s%status%showMessage('Could not delete this view.',5000,warning=.true.)
                            end if
                        end if
                    case(read_review_note)
                        note=views(slot)%note
                        if(len_trim(note)==0)note='No note is attached to this view.'
                        if(QMessageBox_information(choice,review_note_markup(note),parent=s%window)==0)then
                            call settings%delete()
                            return
                        end if
                    case(annotate_review)
                        note=QInputDialog_getText('View note','Note for anyone reviewing this view (optional)', &
                            text=views(slot)%note,ok=accepted,parent=s%window)
                        if(accepted.and.session==s%document%document_revision.and.path==review_project_key(s))then
                            call set_named_review_view(s,'annotate',choice,note,problem)
                            if(len(problem)==0)then
                                call s%status%showMessage('Saved the note for '//choice,3500)
                            else
                                call s%status%showMessage(problem,5000,warning=.true.)
                            end if
                        end if
                    case(share_review)
                        destination=QFileDialog_getSaveFileName('Export saved view','review.fcview.ini', &
                            review_file_filter,parent=s%window)
                        if(len(destination)>0)then
                            if(.not.has_review_view_suffix(destination))then
                                call settings%delete()
                                call s%status%showMessage('Use the .fcview.ini extension for a saved view file.',5000)
                                return
                            end if
                            call write_portable_review_view(destination,views(slot),deleted)
                            if(deleted)then
                                call s%status%showMessage('Exported view and note. Share the project separately.',4500)
                            else
                                call s%status%showMessage('Could not write this review view.',5000,warning=.true.)
                            end if
                        end if
                    case default
                        call set_named_review_view(s,'restore',choice,'',problem)
                        if(len(problem)>0)call s%status%showMessage(problem,5000,warning=.true.)
                    end select
                end if
            end if
        end if
        call settings%delete()
    end subroutine choose_review_view

    function review_note_markup(note) result(markup)
        character(*),intent(in) :: note
        character(:),allocatable :: markup
        integer :: i

        markup='<p>'
        do i=1,len_trim(note)
            select case(note(i:i))
            case('&')
                markup=markup//'&amp;'
            case('<')
                markup=markup//'&lt;'
            case('>')
                markup=markup//'&gt;'
            case(achar(10))
                markup=markup//'<br>'
            case default
                markup=markup//note(i:i)
            end select
        end do
        markup=markup//'</p>'
    end function review_note_markup

    logical function has_review_view_suffix(path) result(present_suffix)
        character(*),intent(in) :: path
        character(*),parameter :: suffix='.fcview.ini'
        integer :: first

        first=len_trim(path)-len(suffix)+1
        present_suffix=.false.
        if(first>0)present_suffix=path(first:len_trim(path))==suffix
    end function has_review_view_suffix

    subroutine capture_review_view(s,view)
        type(studio_t),intent(in) :: s
        type(review_view_t),intent(out) :: view

        view%yaw=s%yaw; view%pitch=s%pitch; view%zoom=s%zoom
        view%pan=[s%pan_x,s%pan_y]
        view%style=s%viewport_style; view%quality=s%viewport_quality
        view%layers=s%layers; view%edges=s%geometry_edges; view%grid=s%world_grid
        view%geometry=s%geometry_layer_on; view%mesh=s%mesh_layer_on; view%knots=s%physical_knots
        view%mesh_mode=s%mesh_view; view%mesh_only=s%mesh_only; view%mesh_shaded=s%mesh_shaded
        view%layer_axis=s%mesh_layer_axis; view%layer_index=s%mesh_layer_index
        view%section_axis=s%mesh_section_axis; view%section=s%mesh_section_fraction
        view%model_unit=s%document%model_unit
        call capture_review_framing(s,view%focus,view%framing_span,view%model_framing)
    end subroutine capture_review_view

    subroutine remember_review_view(s,path)
        type(studio_t),intent(inout) :: s
        character(*),intent(in) :: path

        if(.not.allocated(s%previous_review_view))allocate(s%previous_review_view)
        call capture_review_view(s,s%previous_review_view)
        s%previous_review_view%name='previous view'
        s%previous_review_path=path
        s%previous_review_session=s%document%document_revision
    end subroutine remember_review_view

    subroutine back_review_view_clicked(data)
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s
        type(review_view_t) :: previous
        character(:),allocatable :: path
        logical :: ready

        s=>callback_workspace(data)
        if(.not.associated(s))return
        path=review_project_key(s)
        ready=.false.
        if(allocated(s%previous_review_view).and.allocated(s%previous_review_path))then
            ready=path==s%previous_review_path.and.s%document%document_revision==s%previous_review_session
        end if
        if(.not.ready)then
            call s%status%showMessage('Restore a saved view first to make Back available.',4500)
            return
        end if
        previous=s%previous_review_view
        ! Back restores the exact local state, not the portable framing transform.
        previous%model_framing=.false.
        deallocate(s%previous_review_view)
        call recall_review_view(s,previous)
    end subroutine back_review_view_clicked

    subroutine recall_review_view(s,view)
        type(studio_t),intent(inout) :: s
        type(review_view_t),intent(in) :: view
        logical :: framed
        character(:),allocatable :: message

        s%yaw=view%yaw; s%pitch=view%pitch; s%zoom=view%zoom
        s%pan_x=view%pan(1); s%pan_y=view%pan(2)
        s%viewport_style=view%style; s%viewport_quality=view%quality
        s%layers=view%layers; s%geometry_edges=view%edges; s%world_grid=view%grid
        s%geometry_layer_on=view%geometry; s%mesh_layer_on=view%mesh; s%physical_knots=view%knots
        s%mesh_view=view%mesh_mode; s%mesh_shaded=view%mesh_shaded
        s%mesh_only=view%mesh_only.and.studio_mesh_count(s)>0
        s%mesh_layer_axis=view%layer_axis; s%mesh_layer_index=view%layer_index
        s%mesh_section_axis=view%section_axis; s%mesh_section_fraction=view%section
        s%canvas_gesture%viewport_hover=0
        s%canvas_gesture%viewport_mesh_hover=0
        s%canvas_gesture%viewport_shared_hover=0
        call sync_controls(s)
        framed=.false.
        if(view%model_framing.and.view%model_unit==s%document%model_unit)then
            call restore_review_framing(s,view%focus,view%framing_span,framed)
        end if
        call repaint_all(s)
        message='Restored view: '//view%name
        if(view%model_framing.and..not.framed)message=message//' (saved focus unavailable; used relative framing)'
        if(allocated(view%note))then
            if(len_trim(view%note)>0)message=message//' · Review note: '//view%note
        end if
        call s%status%showMessage(message,8500)
    end subroutine recall_review_view


    subroutine sync_viewport_style(s)
        type(studio_t), intent(inout) :: s
        character(:), allocatable :: hint
        type(QIcon) :: icon
        integer :: i,style

        if(s%viewport_display%isNull())return
        style=s%viewport_style
        call s%widgets%geometry_edges_action%setChecked(s%geometry_edges.or.style==viewport_wireframe)
        call s%widgets%geometry_edges_action%setEnabled(style==viewport_shaded)
        if(style==s%widgets%displayed_viewport_style)return
        s%widgets%displayed_viewport_style=style
        do i=1,size(s%widgets%viewport_style_actions)
            call s%widgets%viewport_style_actions(i)%setChecked(i==style)
        end do
        hint='3D display · '//trim(viewport_style_names(style))
        icon=line_icon(viewport_style_icons(style))
        call s%viewport_display%setIcon(icon)
        call icon%delete()
        call s%viewport_display%setAccessibleName(hint)
        call set_status_hint(s%viewport_display,hint)
    end subroutine sync_viewport_style

    subroutine build_domain_camera_tools(row,s)
        type(QHBoxLayout),intent(inout)::row
        type(studio_t),intent(inout),target::s
        type(QPushButton)::button

        call domain_button(row,button,s,domain_zoom_out_command,6,'DomainZoomOut','Zoom out')
        call domain_button(row,button,s,domain_zoom_in_command,7,'DomainZoomIn','Zoom in')
        call domain_button(row,button,s,domain_reset_command,19,'DomainFit','Fit parameter space')
    end subroutine build_domain_camera_tools

    subroutine build_domain_overlays(row,parent,s)
        type(QHBoxLayout),intent(inout)::row
        type(QWidget),intent(in)::parent
        type(studio_t),intent(inout),target::s
        type(QToolButton)::button
        integer::i
        integer,parameter::icons(5)=[12,63,24,33,22]
        character(len=22),parameter::options(5)=[character(len=22)::'Parameter grid','Knot divisions', &
            'Elements','Basis support','Selected element']

        do i=1,5
            s%domain_overlays(i)=QAction(trim(options(i)),parent)
            call s%domain_overlays(i)%setIcon(line_icon(icons(i)))
            call s%domain_overlays(i)%setCheckable(.true.)
            call s%domain_overlays(i)%setChecked(s%domain_layers(i))
            call connect_notification(s%domain_overlays(i)%toggled,on_domain,s)
            button=QToolButton(parent)
            call button%setDefaultAction(s%domain_overlays(i))
            call watch_status_hint(button)
            call button%setIconSize(17,17)
            call button%setFixedSize(28,27)
            call button%setAccessibleName('Toggle '//trim(options(i)))
            if(i==1)then
                call button%setObjectName('studioDomainDisplay')
                s%domain_display=button
            end if
            call row%addWidget(button)
        end do
    end subroutine build_domain_overlays

    subroutine build_basis_display_menu(row,parent,s)
        type(QHBoxLayout),intent(inout)::row
        type(QWidget),intent(in)::parent
        type(studio_t),intent(inout),target::s
        type(QMenu)::menu
        integer::i

        call viewer_menu(row,parent,s%basis_display,menu,'studioBasisDisplay','Basis Plot display settings',33)
        call menu_action(menu,'Series legend','',s,basis_legend_command,0,s%basis_options(1))
        call menu_action(menu,'Probe guide','',s,basis_probe_command,0,s%basis_options(2))
        do i=1,2
            call s%basis_options(i)%setCheckable(.true.)
        end do
    end subroutine build_basis_display_menu

    subroutine domain_button(row,button,s,command,glyph,name,caption)
        type(QHBoxLayout),intent(inout)::row
        type(QPushButton),intent(out)::button
        type(studio_t),intent(inout),target::s
        integer,intent(in)::command,glyph
        character(len=*),intent(in)::name,caption

        button=QPushButton('')
        call button%setFixedSize(28,27)
        call button%setProperty('viewerTool',.true.)
        call button%setIcon(line_icon(glyph))
        call button%setIconSize(viewer_icon_size,viewer_icon_size)
        call button%setObjectName('studio'//name)
        call set_status_hint(button,caption)
        call button%setAccessibleName(caption)
        call connect_button(button,s,command)
        call row%addWidget(button)
    end subroutine domain_button

    subroutine build_viewport_controls(s)
        type(studio_t),intent(inout),target::s
        type(QWidget)::frame
        type(QVBoxLayout)::controls_layout,stack,review_layout
        type(QHBoxLayout)::tools_row,actions
        type(QPushButton) :: discard

        controls_layout=QVBoxLayout(s%viewport_aperture)
        call controls_layout%setContentsMargins(0,0,0,0)
        call build_opaque_panel(s%viewport_controls,frame,studio_viewport_controls_fill, &
            'studioViewportControlsFrame',s%viewport_aperture)
        call s%viewport_controls%setObjectName('viewportControls')
        stack=QVBoxLayout(frame)
        call stack%setContentsMargins(4,4,4,4)
        call stack%setSpacing(6)
        s%canvas_expert_view=QWidget(frame)
        tools_row=QHBoxLayout(s%canvas_expert_view)
        call tools_row%setContentsMargins(0,0,0,0)
        call tools_row%addStretch()
        call tools_row%setSpacing(2)
        call build_selection_filter(tools_row,frame,s)
        call build_viewport_snap_menu(tools_row,frame,s)
        call add_viewer_divider(tools_row,frame)
        call build_viewport_fit_menu(tools_row,frame,s)
        call build_viewport_orientation_menu(tools_row,frame,s)
        call add_viewer_divider(tools_row,frame)
        call build_viewport_display_menu(tools_row,frame,s)
        call build_viewport_visibility_menu(tools_row,frame,s)
        s%widgets%leave_canvas_button=QPushButton('',frame)
        call s%widgets%leave_canvas_button%setObjectName('studioExitCanvasOnly')
        call s%widgets%leave_canvas_button%setIcon(line_icon(icon_restore))
        call s%widgets%leave_canvas_button%setIconSize(15,15)
        call s%widgets%leave_canvas_button%setFixedSize(viewport_button_width,viewer_button_height)
        call s%widgets%leave_canvas_button%setAccessibleName('Exit Canvas Only')
        call set_status_hint(s%widgets%leave_canvas_button,'Exit Canvas Only · Ctrl+Shift+F')
        call connect_button(s%widgets%leave_canvas_button,s,canvas_command)
        call tools_row%addWidget(s%widgets%leave_canvas_button)
        call s%widgets%leave_canvas_button%hide()
        call stack%addWidget(s%canvas_expert_view)
        call build_canvas_direct_view(stack,frame,s)
        call build_canvas_action_strip(stack,frame,s)
        call build_canvas_operation_fields(stack,frame,s)
        call build_canvas_selection_panel(stack,frame,s)
        call build_drawing_plane_controls(stack,frame,s)
        call build_canvas_nurbs_panel(stack,frame,s)
        call build_canvas_control_panel(stack,frame,s)
        call build_canvas_primitive_panel(stack,frame,s)
        call build_canvas_mesh_controls(stack,frame,s)
        call build_transform_strip(stack,frame,s)
        s%construction_bar=QWidget(frame)
        review_layout=QVBoxLayout(s%construction_bar)
        call review_layout%setContentsMargins(0,0,0,0)
        s%construction_summary=QLabel('',s%construction_bar)
        call s%construction_summary%setWordWrap(.true.)
        call s%construction_summary%setMaximumWidth(330)
        call s%construction_summary%setObjectName('studioConstructionSummary')
        call review_layout%addWidget(s%construction_summary)
        actions=QHBoxLayout()
        call review_layout%addLayout(actions)
        call actions%setContentsMargins(0,0,0,0)
        s%construction_apply=QPushButton('Apply preview')
        s%construction_apply_linked=QPushButton('Keep linked')
        s%construction_flip=QPushButton('Flip last section')
        call s%construction_flip%setObjectName('studioFlipLoftPreview')
        call set_status_hint(s%construction_flip,'Reverse U on the last loft section without changing its source')
        discard=QPushButton('Discard')
        call set_status_hint(s%construction_apply,'Create the previewed geometry in one Undo step')
        call set_status_hint(s%construction_apply_linked,'Apply so future assembly edits also update the extension')
        call set_status_hint(discard,'Remove the proposed geometry from the viewport')
        call s%construction_apply%clicked%connect(apply_preview_click,s%callback)
        call s%construction_apply_linked%clicked%connect(apply_linked_preview_click,s%callback)
        call s%construction_flip%clicked%connect(on_flip_loft_preview,s%callback)
        call discard%clicked%connect(discard_preview_click,s)
        call actions%addWidget(s%construction_apply)
        call actions%addWidget(s%construction_apply_linked)
        call actions%addWidget(s%construction_flip)
        call s%construction_flip%hide()
        call s%construction_apply_linked%hide()
        call actions%addWidget(discard)
        call stack%addWidget(s%construction_bar)
        call s%construction_bar%hide()
        call controls_layout%addWidget(s%viewport_controls,alignment=Qt_AlignRight)
        call controls_layout%addStretch(1)
        call build_deformation_controls(s,controls_layout,finish_workspace_deformation,toggle_canvas)
        call sync_selection_filter(s)
        call sync_canvas_actions(s)
    end subroutine build_viewport_controls

    subroutine build_canvas_direct_view(stack,parent,s)
        type(QVBoxLayout),intent(inout) :: stack
        type(QWidget),intent(in) :: parent
        type(studio_t),intent(inout),target :: s
        type(QHBoxLayout) :: row
        type(QPushButton) :: button
        character(8),parameter :: names(4)=[character(8)::'Geometry','Knots','Controls','Mesh']
        integer,parameter :: commands(4)=[geometry_layer_command,physical_knots_command, &
            control_points_layer_command,mesh_visual_layer_command]
        integer :: i

        s%canvas_direct_view=QWidget(parent)
        call s%canvas_direct_view%setObjectName('studioCanvasDirectView')
        row=QHBoxLayout(s%canvas_direct_view)
        call row%setContentsMargins(0,0,0,0)
        call row%setSpacing(4)
        call add_button(button,'New','studioCanvasNew',new_project_command)
        call add_button(button,'Open','studioCanvasOpen',open_project_command)
        call add_button(button,'Save','studioCanvasSave',save_project_command)
        call add_button(button,'Undo','studioCanvasUndo',undo_patch_command)
        call add_button(button,'Redo','studioCanvasRedo',redo_patch_command)
        call add_button(button,'Export','studioCanvasExport',canvas_export_command)
        call set_status_hint(button,'Review IGES geometry or export the selected mesh as VTK')
        call add_button(button,'Fit','studioCanvasFit',fit_scene_command)
        do i=1,size(names)
            call add_button(s%canvas_direct_layer(i),trim(names(i)),'studioCanvasView'//trim(names(i)),commands(i))
            call s%canvas_direct_layer(i)%setCheckable(.true.)
        end do
        call set_status_hint(s%canvas_direct_layer(2),'Select a shape, then drag an interior knot mark on the model')
        call set_status_hint(s%canvas_direct_layer(3),'Select a shape, then drag its square control handles')
        call stack%addWidget(s%canvas_direct_view)
        call s%canvas_direct_view%hide()
    contains
        subroutine add_button(action,label,name,command)
            type(QPushButton),intent(out) :: action
            character(*),intent(in) :: label,name
            integer,intent(in) :: command
            action=QPushButton(label,s%canvas_direct_view)
            call action%setObjectName(name)
            call connect_button(action,s,command)
            call row%addWidget(action)
        end subroutine add_button
    end subroutine build_canvas_direct_view

    subroutine build_drawing_plane_controls(stack,parent,s)
        type(QVBoxLayout),intent(inout) :: stack
        type(QWidget),intent(in) :: parent
        type(studio_t),intent(inout),target :: s
        type(QVBoxLayout) :: layout
        type(QHBoxLayout) :: choices,origin_row,point_row
        type(QButtonGroup) :: worlds
        type(QPushButton) :: view
        type(QLabel) :: origin_label
        character(2),parameter :: names(3)=['XY','XZ','YZ']
        integer :: i

        s%drawing_panel=QWidget(parent)
        call s%drawing_panel%setObjectName('studioDrawingPlane')
        layout=QVBoxLayout(s%drawing_panel)
        call layout%setContentsMargins(0,0,0,0)
        s%drawing_readout=QLabel('',s%drawing_panel)
        call layout%addWidget(s%drawing_readout)
        choices=QHBoxLayout()
        call layout%addLayout(choices)
        worlds=QButtonGroup(s%drawing_panel)
        call worlds%setExclusive(.false.)
        do i=world_xy,world_yz
            s%drawing_frame_button(i)=QPushButton('World '//names(i),s%drawing_panel)
            call s%drawing_frame_button(i)%setCheckable(.true.)
            call s%drawing_frame_button(i)%setObjectName('studioDrawingWorld'//names(i))
            call worlds%addButton(s%drawing_frame_button(i),i)
            call choices%addWidget(s%drawing_frame_button(i))
        end do
        call worlds%idClicked%connect(on_drawing_world_plane,s%callback)
        s%drawing_face=QPushButton('Pick face',s%drawing_panel)
        call s%drawing_face%setCheckable(.true.)
        call s%drawing_face%clicked%connect(on_drawing_pick_face,s%callback)
        call choices%addWidget(s%drawing_face)
        view=QPushButton('Look square',s%drawing_panel)
        call view%clicked%connect(on_drawing_plane_view,s%callback)
        call choices%addWidget(view)
        origin_row=QHBoxLayout()
        call layout%addLayout(origin_row)
        origin_label=QLabel('Origin XYZ',s%drawing_panel)
        call origin_row%addWidget(origin_label)
        do i=1,3
            s%drawing_origin(i)=QLineEdit('0',s%drawing_panel)
            call s%drawing_origin(i)%setMaximumWidth(105)
            call s%drawing_origin(i)%setMaxLength(48)
            call s%drawing_origin(i)%setAccessibleName('World '//achar(87+i)//' coordinate of drawing origin')
            call origin_row%addWidget(s%drawing_origin(i))
        end do
        s%drawing_set_origin=QPushButton('Set origin',s%drawing_panel)
        call s%drawing_set_origin%clicked%connect(on_drawing_set_origin,s%callback)
        call origin_row%addWidget(s%drawing_set_origin)
        point_row=QHBoxLayout()
        call layout%addLayout(point_row)
        do i=1,2
            s%drawing_coordinate(i)=QLineEdit('',s%drawing_panel)
            call s%drawing_coordinate(i)%setMaximumWidth(105)
            call s%drawing_coordinate(i)%setMaxLength(48)
            call s%drawing_coordinate(i)%setAccessibleName('Sketch coordinate along drawing axis '//integer_text(i))
            call s%drawing_coordinate(i)%setObjectName('studioDrawingCoordinate'//integer_text(i))
            call point_row%addWidget(s%drawing_coordinate(i))
        end do
        s%drawing_add_point=QPushButton('Add exact point',s%drawing_panel)
        call s%drawing_add_point%clicked%connect(on_drawing_add_exact,s%callback)
        call point_row%addWidget(s%drawing_add_point)
        call stack%addWidget(s%drawing_panel)
        call s%drawing_panel%hide()
    end subroutine build_drawing_plane_controls

    subroutine on_drawing_world_plane(code,data)
        integer,intent(in) :: code
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s

        s=>callback_workspace(data)
        if(.not.associated(s))return
        if(.not.drawing_plane_editable(s).or.code<world_xy.or.code>world_yz)return
        call reset_world_plane(s,code)
        call sync_canvas_actions(s)
        call s%surface%setFocus()
        call s%surface%QWidget%update()
    end subroutine on_drawing_world_plane

    subroutine on_drawing_pick_face(data)
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s

        s=>callback_workspace(data)
        if(.not.associated(s))return
        if(.not.drawing_plane_editable(s))return
        s%drawing_pick_face=s%drawing_face%isChecked()
        if(s%drawing_pick_face)call s%status%showMessage('Click the face you want to draw on. Esc cancels the pick.',5000)
        call s%surface%setFocus()
        call s%surface%QWidget%update()
    end subroutine on_drawing_pick_face

    subroutine on_drawing_plane_view(data)
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s

        s=>callback_workspace(data)
        if(.not.associated(s))return
        call view_drawing_plane(s,s%drawing_frame%basis(:,3))
        call s%surface%setFocus()
    end subroutine on_drawing_plane_view

    subroutine on_drawing_set_origin(data)
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s
        real(dp) :: origin(3)
        integer :: i

        s=>callback_workspace(data)
        if(.not.associated(s))return
        if(.not.drawing_plane_editable(s))return
        do i=1,3
            if(parse_parameter_number(s%widgets%interval_validator,s%drawing_origin(i)%text(),origin(i)))cycle
            call s%drawing_origin(i)%setFocus()
            call s%status%showMessage('Enter the three world coordinates of the origin.',5000,warning=.true.)
            return
        end do
        s%drawing_frame%origin=model_length(origin,s%document%model_unit,s%document%display_unit)
        s%drawing_frame%source=selection_target_t()
        s%drawing_frame%caption='Offset drawing plane'
        s%drawing_cursor_valid=.false.
        s%drawing_pick_face=.false.
        call refresh_drawing_readout(s)
        call sync_canvas_actions(s)
        call s%surface%setFocus()
        call s%surface%QWidget%update()
    end subroutine on_drawing_set_origin

    subroutine on_drawing_add_exact(data)
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s
        real(dp) :: point(2)
        integer :: i,count
        logical :: finished
        character(:),allocatable :: error

        s=>callback_workspace(data)
        if(.not.associated(s))return
        if(.not.(s%curve_sketch%active.or.s%box_draw%phase>0.or.s%canvas_primitive%active))return
        count=merge(1,2,drawing_point_is_height(s))
        point=0.0_dp
        do i=1,count
            if(parse_parameter_number(s%widgets%interval_validator,s%drawing_coordinate(i)%text(),point(i)))cycle
            call s%drawing_coordinate(i)%setFocus()
            call s%status%showMessage('Enter the two coordinates on the current drawing plane.',5000,warning=.true.)
            return
        end do
        s%drawing_pick_face=.false.

        point=model_length(point,s%document%model_unit,s%document%display_unit)
        if(s%curve_sketch%active)then
            call append_curve_local_point(s,point)
        else if(s%box_draw%phase>0)then
            call place_box_at(s,point,finished,error)
            if(len(error)>0)call s%status%showMessage(error,5000,warning=.true.)
            if(finished)call on_box_drawn(s)
        else if(s%canvas_primitive%active)then
            call place_primitive_at(s,point,finished,error)
            if(len(error)>0)call s%status%showMessage(error,5000,warning=.true.)
            if(finished)call on_canvas_primitive_review(s)
        end if
        call sync_canvas_actions(s)
        if(s%drawing_coordinate(1)%isVisible())call s%drawing_coordinate(1)%setFocus()
    end subroutine on_drawing_add_exact

    subroutine build_canvas_action_strip(stack,parent,s)
        type(QVBoxLayout),intent(inout) :: stack
        type(QWidget),intent(in) :: parent
        type(studio_t),intent(inout),target :: s
        type(QHBoxLayout) :: row

        s%canvas_action_strip=QWidget(parent)
        call s%canvas_action_strip%setObjectName('studioCanvasActions')
        s%mesh_estimate_timer=QTimer(parent)
        call s%mesh_estimate_timer%setSingleShot(.true.)
        call s%mesh_estimate_timer%timeout%connect(refresh_live_mesh_estimate,s%callback)
        s%canvas_build_timer=QTimer(parent)
        call s%canvas_build_timer%setSingleShot(.true.)
        call s%canvas_build_timer%timeout%connect(refresh_canvas_build_geometry,s%callback)
        row=QHBoxLayout(s%canvas_action_strip)
        call row%setContentsMargins(0,2,0,0)
        call row%setSpacing(4)
        s%canvas_action_hint=QLabel('Create',s%canvas_action_strip)
        call row%addWidget(s%canvas_action_hint)
        call row%addStretch()
        call action(s%canvas_sketch,'Sketch','studioCanvasQuickSketch',curve_sketch_command)
        call action(s%canvas_box,'Draw box','studioCanvasQuickBox',canvas_box_command)
        call action(s%canvas_primitive_open,'Place shape','studioCanvasPlaceShape',canvas_primitive_draw_command)
        call action(s%canvas_move,'Move','studioCanvasQuickMove',translate_geometry_command)
        call action(s%canvas_rotate,'Rotate','studioCanvasQuickRotate',rotate_geometry_command)
        call action(s%canvas_scale,'Scale','studioCanvasQuickScale',scale_geometry_command)
        call set_status_hint(s%canvas_rotate,'Drag a ring on the selected shape to rotate it')
        call set_status_hint(s%canvas_scale,'Drag an axis handle on the selected shape to scale it')
        call action(s%canvas_shape,'Shape','studioCanvasQuickShape',deform_command)
        call action(s%canvas_grab,'Grab surface','studioCanvasQuickGrab',canvas_grab_surface_command)
        call set_status_hint(s%canvas_grab,'Directly deform a surface, keeping pins and validated joins')
        call action(s%canvas_face_deform,'Pull face','studioCanvasFaceReshape',canvas_face_reshape_command)
        call set_status_hint(s%canvas_face_deform,'Pull or push this face without adding a separate patch')
        call action(s%canvas_pull,'Extend face','studioCanvasQuickPull',canvas_pull_command)
        call set_status_hint(s%canvas_pull,'Add an exact joined patch outward along this flat boundary''s normal')
        call action(s%canvas_extrude,'Extrude','studioCanvasExtrude',canvas_extrude_command)
        call action(s%canvas_fill_surface,'Fill surface','studioCanvasFillSurface',fill_surface_command)
        call action(s%canvas_fill_volume,'Fill volume','studioCanvasFillVolume',fill_volume_command)
        call action(s%canvas_fillet,'Fillet corner','studioCanvasFillet',fillet_command)
        call action(s%canvas_chamfer,'Chamfer corner','studioCanvasChamfer',chamfer_command)
        call set_status_hint(s%canvas_fillet,'Round this planar polyline corner; the original curve is kept')
        call set_status_hint(s%canvas_chamfer,'Bevel this planar polyline corner; the original curve is kept')
        call action(s%canvas_loft,'Loft','studioCanvasQuickLoft',canvas_loft_command)
        call set_status_hint(s%canvas_loft,'Build through the selected sections in pick order')
        call action(s%canvas_sweep,'Sweep','studioCanvasQuickSweep',canvas_sweep_command)
        call set_status_hint(s%canvas_sweep,'First pick is the profile; second pick is the path')
        call action(s%canvas_revolve,'Revolve','studioCanvasQuickRevolve',canvas_revolve_command)
        call action(s%canvas_extract_boundary,'Extract','studioCanvasExtractBoundary',canvas_extract_boundary_command)
        call set_status_hint(s%canvas_extract_boundary,'Extract an exact vertex, edge or face from the selected geometry')
        call action(s%canvas_nurbs_open,'NURBS','studioCanvasNurbs',canvas_nurbs_command)
        call set_status_hint(s%canvas_nurbs_open,'Edit knots, refine the spline, split it, or extract a section')
        call set_status_hint(s%canvas_revolve,'Pick a straight axis and drag an angle before reviewing')
        call action(s%canvas_join,'Join','studioCanvasQuickJoin',canvas_join_command)
        call action(s%canvas_disconnect,'Disconnect seam','studioCanvasDisconnectSeam',canvas_disconnect_command)
        call set_status_hint(s%canvas_disconnect,'Remove the connection at this boundary, leaving both shapes in place')
        call action(s%canvas_join_smooth,'Smooth','studioCanvasSmoothJoin',0)
        call s%canvas_join_smooth%setCheckable(.true.)
        call set_status_hint(s%canvas_join_smooth,'Require matching tangents as well as a shared boundary')
        call s%canvas_join_smooth%clicked%connect(on_canvas_smooth_join,s%callback)
        call set_status_hint(s%canvas_join,'Preview matching seams between existing patches without copying geometry')
        call action(s%canvas_mesh,'Mesh','studioCanvasQuickMesh',canvas_mesh_command)
        call action(s%canvas_mesh_connected,'Mesh joined shape','studioCanvasMeshConnected',canvas_mesh_connected_command)
        call set_status_hint(s%canvas_mesh_connected,'Size and estimate a shared mesh across the entire joined shape')
        call action(s%canvas_check_mesh,'Check mesh','studioCanvasQuickCheckMesh',canvas_check_mesh_command)
        call set_status_hint(s%canvas_check_mesh,'Check cells in bounded groups and show each bad cell in the viewport')
        call action(s%canvas_check_joins,'Check joins','studioCanvasQuickCheckJoins',canvas_check_joins_command)
        call set_status_hint(s%canvas_check_joins,'Check the assembly and select both boundaries of a failed join')
        call action(s%canvas_isolate,'Isolate','studioCanvasQuickIsolate',canvas_isolate_command)
        call action(s%canvas_focus,'Focus','studioCanvasQuickFocus',canvas_command)
        call set_status_hint(s%canvas_focus,'Hide panels and menus; Ctrl+Shift+F restores expert tools')
        s%canvas_mesh_size=QLabel('',s%canvas_action_strip)
        call row%addWidget(s%canvas_mesh_size)
        s%canvas_mesh_slider=QSlider(Qt_Horizontal,s%canvas_action_strip)
        call s%canvas_mesh_slider%setObjectName('studioCanvasMeshSize')
        call s%canvas_mesh_slider%setAccessibleName('Mesh target size, finer to coarser')
        call s%canvas_mesh_slider%setRange(canvas_mesh_min_step,canvas_mesh_max_step)
        call s%canvas_mesh_slider%setFixedWidth(96)
        call s%canvas_mesh_slider%valueChanged%connect(on_canvas_mesh_size,s%callback)
        call row%addWidget(s%canvas_mesh_slider)
        s%canvas_revolve_value=QLineEdit('',s%canvas_action_strip)
        call s%canvas_revolve_value%setObjectName('studioRevolveExactAngle')
        call s%canvas_revolve_value%setPlaceholderText('Angle °')
        call s%canvas_revolve_value%setAccessibleName('Enter an exact signed revolution angle in degrees')
        call s%canvas_revolve_value%setFixedWidth(82)
        call connect_notification(s%canvas_revolve_value%textChanged,on_canvas_exact_angle,s%callback)
        call row%addWidget(s%canvas_revolve_value)
        s%canvas_revolve_angle=QSlider(Qt_Horizontal,s%canvas_action_strip)
        call s%canvas_revolve_angle%setObjectName('studioRevolveAngle')
        call s%canvas_revolve_angle%setAccessibleName('Signed revolve angle in degrees')
        call s%canvas_revolve_angle%setRange(-360,360)
        call s%canvas_revolve_angle%setFixedWidth(108)
        call s%canvas_revolve_angle%valueChanged%connect(on_canvas_revolve_angle,s%callback)
        call row%addWidget(s%canvas_revolve_angle)
        call action(s%canvas_mesh_lock,'Keep seams','studioCanvasQuickMeshLock',0)
        call s%canvas_mesh_lock%setCheckable(.true.)
        call s%canvas_mesh_lock%clicked%connect(on_canvas_mesh_lock,s%callback)
        call action(s%canvas_control_edit,'Coordinates & weight','studioCanvasExactControl',edit_controls_command)
        call set_status_hint(s%canvas_control_edit,'Edit the selected control point without leaving the canvas')
        call action(s%canvas_build_flip,'Flip last','studioCanvasLiveFlip',0)
        call s%canvas_build_flip%setCheckable(.true.)
        call s%canvas_build_flip%clicked%connect(on_canvas_live_flip,s%callback)
        call action(s%canvas_back,'Back','studioCanvasBuildBack',0)
        call set_status_hint(s%canvas_back,'Remove the last construction pick · Backspace')
        call s%canvas_back%clicked%connect(on_canvas_build_back,s%callback)
        call action(s%canvas_review,'Review','studioCanvasQuickReview',0)
        call studio_style_primary(s%canvas_review)
        call action(s%canvas_cancel,'Cancel','studioCanvasQuickCancel',0)
        call s%canvas_review%clicked%connect(on_canvas_review,s%callback)
        call s%canvas_cancel%clicked%connect(on_canvas_cancel,s%callback)
        call stack%addWidget(s%canvas_action_strip)
    contains
        subroutine action(button,label,name,command)
            type(QPushButton),intent(out) :: button
            character(*),intent(in) :: label,name
            integer,intent(in) :: command
            button=QPushButton(label,s%canvas_action_strip)
            call button%setObjectName(name)
            if(command/=0)call connect_button(button,s,command)
            call row%addWidget(button)
        end subroutine action
    end subroutine build_canvas_action_strip

    subroutine build_canvas_operation_fields(stack,parent,s)
        type(QVBoxLayout),intent(inout) :: stack
        type(QWidget),intent(in) :: parent
        type(studio_t),intent(inout),target :: s
        type(QHBoxLayout) :: row
        type(QLabel) :: label
        character(3),parameter :: xyz='XYZ'
        integer :: i

        s%canvas_extrude_fields=QWidget(parent)
        row=QHBoxLayout(s%canvas_extrude_fields)
        call row%setContentsMargins(0,0,0,0)
        call row%addStretch()
        label=QLabel('World displacement',s%canvas_extrude_fields)
        call row%addWidget(label)
        do i=1,3
            s%canvas_extrude_xyz(i)=QLineEdit('',s%canvas_extrude_fields)
            call s%canvas_extrude_xyz(i)%setObjectName('studioCanvasExtrude'//xyz(i:i))
            call s%canvas_extrude_xyz(i)%setPlaceholderText(xyz(i:i))
            call s%canvas_extrude_xyz(i)%setAccessibleName('Exact extrude displacement along world '//xyz(i:i))
            call s%canvas_extrude_xyz(i)%setMaximumWidth(89)
            call connect_notification(s%canvas_extrude_xyz(i)%textChanged,on_canvas_operation_values,s%callback)
            call row%addWidget(s%canvas_extrude_xyz(i))
        end do
        call stack%addWidget(s%canvas_extrude_fields)
        call s%canvas_extrude_fields%hide()

        s%canvas_corner_fields=QWidget(parent)
        row=QHBoxLayout(s%canvas_corner_fields)
        call row%setContentsMargins(0,0,0,0)
        call row%addStretch()
        s%canvas_corner_size=QLineEdit('',s%canvas_corner_fields)
        call s%canvas_corner_size%setObjectName('studioCanvasCornerSize')
        call s%canvas_corner_size%setPlaceholderText('Radius / setback')
        call s%canvas_corner_size%setAccessibleName('Exact fillet radius or chamfer setback in display units')
        call connect_notification(s%canvas_corner_size%textChanged,on_canvas_operation_values,s%callback)
        call row%addWidget(s%canvas_corner_size)
        call stack%addWidget(s%canvas_corner_fields)
        call s%canvas_corner_fields%hide()
    end subroutine build_canvas_operation_fields

    subroutine on_canvas_operation_values(data)
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s
        real(dp) :: vector(3),length
        integer :: i

        s=>callback_workspace(data)
        if(.not.associated(s))return
        if(s%canvas_build%sync_operation_fields)return
        select case(s%canvas_build%command)
        case(canvas_extrude_command)
            do i=1,3
                if(.not.parse_parameter_number(s%widgets%interval_validator,s%canvas_extrude_xyz(i)%text(),vector(i)))then
                    s%canvas_build%operation_vector=0.0_dp
                    call update_canvas_build(s)
                    return
                end if
            end do
            s%canvas_build%operation_vector=model_length(vector,s%document%model_unit,s%document%display_unit)
        case(fillet_command,chamfer_command)
            if(.not.parse_parameter_number(s%widgets%interval_validator,s%canvas_corner_size%text(),length))length=0.0_dp
            s%canvas_build%operation_size=model_length(length,s%document%model_unit,s%document%display_unit)
        case default
            return
        end select
        call update_canvas_build(s)
    end subroutine on_canvas_operation_values

    subroutine build_canvas_selection_panel(stack,parent,s)
        type(QVBoxLayout),intent(inout) :: stack
        type(QWidget),intent(in) :: parent
        type(studio_t),intent(inout),target :: s
        type(QVBoxLayout) :: body
        type(QHBoxLayout) :: actions,colors
        type(QButtonGroup) :: swatches
        type(QPushButton) :: button
        integer :: i

        s%canvas_selection_panel=QWidget(parent)
        call s%canvas_selection_panel%setObjectName('studioCanvasSelectionActions')
        body=QVBoxLayout(s%canvas_selection_panel)
        call body%setContentsMargins(0,0,0,0)
        call body%setSpacing(4)
        actions=QHBoxLayout()
        call actions%addStretch()
        s%canvas_whole=QPushButton('Select whole',s%canvas_selection_panel)
        call s%canvas_whole%setObjectName('studioCanvasSelectWhole')
        call set_status_hint(s%canvas_whole,'Select the object that owns this point, edge, face, or cell')
        call s%canvas_whole%clicked%connect(on_canvas_select_whole,s%callback)
        call actions%addWidget(s%canvas_whole)
        s%canvas_color=QPushButton('Color',s%canvas_selection_panel)
        call s%canvas_color%setObjectName('studioCanvasObjectColor')
        call s%canvas_color%setCheckable(.true.)
        call s%canvas_color%setToolTip('Set geometry color directly. Meshes use their own display colors.')
        call s%canvas_color%clicked%connect(on_canvas_color_toggle,s%callback)
        call actions%addWidget(s%canvas_color)
        s%canvas_delete=QPushButton('Delete shape',s%canvas_selection_panel)
        call s%canvas_delete%setObjectName('studioCanvasDeleteGeometry')
        call s%canvas_delete%setIcon(line_icon(icon_delete))
        call s%canvas_delete%setEnabled(.false.)
        call s%canvas_delete%clicked%connect(on_canvas_delete_click,s%callback)
        call actions%addWidget(s%canvas_delete)
        call body%addLayout(actions)

        s%canvas_color_row=QWidget(s%canvas_selection_panel)
        colors=QHBoxLayout(s%canvas_color_row)
        call colors%setContentsMargins(0,0,0,0)
        call colors%addStretch()
        swatches=QButtonGroup(s%canvas_color_row)
        do i=1,size(canvas_swatch_hex)
            button=QPushButton('',s%canvas_color_row)
            call button%setFixedSize(24,22)
            call button%setAccessibleName(trim(canvas_swatch_name(i)))
            call button%setToolTip(trim(canvas_swatch_name(i))//' · #'//canvas_swatch_hex(i))
            call button%setStyleSheet('background-color:#'//canvas_swatch_hex(i)//';border:1px solid #d5e4ef;border-radius:4px;')
            call swatches%addButton(button,i)
            call colors%addWidget(button)
        end do
        call swatches%idClicked%connect(on_canvas_swatch,s%callback)
        s%canvas_color_hex=QLineEdit('',s%canvas_color_row)
        call s%canvas_color_hex%setObjectName('studioCanvasHexColor')
        call s%canvas_color_hex%setPlaceholderText('#RRGGBB')
        call s%canvas_color_hex%setAccessibleName('Enter an exact RGB color as a hex triplet')
        call s%canvas_color_hex%setMaxLength(7)
        call s%canvas_color_hex%setMaximumWidth(89)
        call s%canvas_color_hex%returnPressed%connect(on_canvas_color_hex,s%callback)
        call colors%addWidget(s%canvas_color_hex)
        button=QPushButton('Set color',s%canvas_color_row)
        call button%setObjectName('studioCanvasSetHexColor')
        call button%clicked%connect(on_canvas_color_hex,s%callback)
        call colors%addWidget(button)
        call body%addWidget(s%canvas_color_row)
        call s%canvas_color_row%hide()
        call stack%addWidget(s%canvas_selection_panel)
        call s%canvas_selection_panel%hide()
    end subroutine build_canvas_selection_panel

    subroutine on_canvas_delete_click(data)
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s

        s=>callback_workspace(data)
        if(.not.associated(s))return
        if(s%dragging.or.s%updating.or..not.s%canvas_delete%isEnabled())return
        call run_project_delete(s)
        call s%surface%setFocus()
    end subroutine on_canvas_delete_click

    subroutine on_canvas_select_whole(data)
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s
        type(selection_target_t) :: target

        s=>callback_workspace(data)
        if(.not.associated(s))return
        if(s%dragging.or.s%updating.or.s%selection%count()/=1)return
        target=primary_workspace_target(s)
        select case(target%category)
        case(selection_control,selection_patch)
            target=selection_target_t(selection_patch,target%id,target%rank)
        case(selection_mesh)
            target=selection_target_t(selection_mesh,target%id)
        case default
            return
        end select
        call apply_workspace_selection(s,target,selection_replace)
        call s%surface%setFocus()
    end subroutine on_canvas_select_whole

    subroutine on_canvas_color_toggle(data)
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s
        integer :: rgb(3),opacity
        character(7) :: hex

        s=>callback_workspace(data)
        if(.not.associated(s))return
        if(s%dragging.or.s%updating.or.s%selection%count()/=1)return
        s%canvas_color_active=s%canvas_color%isChecked()
        s%canvas_color_target=primary_workspace_target(s)
        s%canvas_color_document=s%document%document_revision
        call s%canvas_color_row%setVisible(s%canvas_color_active)
        if(.not.s%canvas_color_active)return
        call s%canvas_color_hex%setText('')
        associate(t=>s%canvas_color_target)
            if(t%category/=selection_patch)return
            call get_studio_material(s%document%scene,t%rank,t%id,rgb,opacity)
        end associate
        write(hex,'(A,3Z2.2)')'#',rgb
        call s%canvas_color_hex%setText(hex)
    end subroutine on_canvas_color_toggle

    subroutine on_canvas_swatch(index,data)
        integer,intent(in) :: index
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s

        s=>callback_workspace(data)
        if(.not.associated(s))return
        if(index<1.or.index>size(canvas_swatch_hex))return
        call s%canvas_color_hex%setText('#'//canvas_swatch_hex(index))
        call on_canvas_color_hex(data)
    end subroutine on_canvas_swatch

    subroutine on_canvas_color_hex(data)
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s
        type(selection_target_t) :: target
        character(:),allocatable :: value,error
        integer :: packed,status
        logical :: changed

        s=>callback_workspace(data)
        if(.not.associated(s))return
        if(s%dragging.or.s%updating.or..not.s%canvas_color_active.or.s%selection%count()/=1)return
        if(s%canvas_color_document/=s%document%document_revision)return
        target=primary_workspace_target(s)
        associate(old=>s%canvas_color_target)
            if(target%category/=old%category.or.target%id/=old%id.or.target%rank/=old%rank.or. &
                target%item/=old%item.or.target%feature/=old%feature)return
        end associate
        value=trim(adjustl(s%canvas_color_hex%text()))
        if(len(value)>0)then
            if(value(1:1)=='#')value=value(2:)
        end if
        if(len(value)/=6.or.verify(value,'0123456789ABCDEFabcdef')/=0)then
            call s%status%showMessage('Enter six RGB hex digits, for example #67C9D7.',4500)
            return
        end if
        read(value,'(Z6)',iostat=status)packed
        if(status/=0)return
        call set_workspace_material(s,changed,error,rgb=[ibits(packed,16,8),ibits(packed,8,8),ibits(packed,0,8)])
        if(len(error)>0)call s%status%showMessage(error,4500,warning=.true.)
        call s%surface%setFocus()
    end subroutine on_canvas_color_hex

    subroutine build_canvas_primitive_panel(stack,parent,s)
        type(QVBoxLayout),intent(inout) :: stack
        type(QWidget),intent(in) :: parent
        type(studio_t),intent(inout),target :: s
        type(QVBoxLayout) :: panel
        type(QHBoxLayout) :: row
        type(QButtonGroup) :: kinds
        type(QPushButton) :: button
        character(9),parameter :: names(7)=[character(9)::'Point','Line','Rectangle','Circle','Arc','Cylinder','Tube']
        integer,parameter :: shapes(7)=[point_shape,line_shape,rectangle_shape,circle_shape,arc_shape,cylinder_shape,tube_shape]
        integer :: i

        s%canvas_primitive_panel=QWidget(parent)
        call s%canvas_primitive_panel%setObjectName('studioCanvasPrimitivePanel')
        panel=QVBoxLayout(s%canvas_primitive_panel)
        call panel%setContentsMargins(0,0,0,0)
        s%canvas_primitive_hint=QLabel('',s%canvas_primitive_panel)
        call panel%addWidget(s%canvas_primitive_hint)
        row=QHBoxLayout()
        call panel%addLayout(row)
        kinds=QButtonGroup(s%canvas_primitive_panel)
        do i=1,size(shapes)
            button=QPushButton(trim(names(i)),s%canvas_primitive_panel)
            call button%setObjectName('studioCanvasPrimitive'//trim(names(i)))
            call kinds%addButton(button,shapes(i))
            call row%addWidget(button)
        end do
        call kinds%idClicked%connect(on_canvas_primitive_kind,s%callback)
        button=QPushButton('Cancel',s%canvas_primitive_panel)
        call button%clicked%connect(on_canvas_primitive_cancel,s%callback)
        call row%addWidget(button)
        call stack%addWidget(s%canvas_primitive_panel)
        call s%canvas_primitive_panel%hide()
    end subroutine build_canvas_primitive_panel

    subroutine on_canvas_primitive_kind(kind,data)
        integer,intent(in) :: kind
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s

        s=>callback_workspace(data)
        if(associated(s))call choose_canvas_primitive(s,kind)
    end subroutine on_canvas_primitive_kind

    subroutine on_canvas_primitive_cancel(data)
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s

        s=>callback_workspace(data)
        if(associated(s))call cancel_canvas_primitive(s)
    end subroutine on_canvas_primitive_cancel

    subroutine on_canvas_primitive_review(s)
        type(studio_t),intent(inout),target :: s
        type(construction_draft),allocatable :: draft
        character(:),allocatable :: error

        call prepare_canvas_primitive(s,draft,error)
        if(allocated(draft))then
            call finish_canvas_construction(s,draft)
        else if(len(error)>0)then
            call s%status%showMessage(error,5500)
        end if
    end subroutine on_canvas_primitive_review

    subroutine build_canvas_control_panel(stack,parent,s)
        type(QVBoxLayout),intent(inout) :: stack
        type(QWidget),intent(in) :: parent
        type(studio_t),intent(inout),target :: s
        type(QVBoxLayout) :: panel
        type(QHBoxLayout) :: row
        type(QPushButton) :: button
        type(QLabel) :: label
        character(6),parameter :: names(4)=[character(6)::'X','Y','Z','Weight']
        integer :: i

        s%canvas_control_panel=QWidget(parent)
        call s%canvas_control_panel%setObjectName('studioCanvasControlFields')
        panel=QVBoxLayout(s%canvas_control_panel)
        call panel%setContentsMargins(0,0,0,0)
        s%canvas_control_title=QLabel('',s%canvas_control_panel)
        call panel%addWidget(s%canvas_control_title)
        row=QHBoxLayout()
        call panel%addLayout(row)
        do i=1,4
            label=QLabel(trim(names(i)),s%canvas_control_panel)
            call row%addWidget(label)
            s%canvas_control_field(i)=QLineEdit('',s%canvas_control_panel)
            call s%canvas_control_field(i)%setAccessibleName(trim(names(i))//' of the selected control point')
            call s%canvas_control_field(i)%setMaxLength(48)
            call s%canvas_control_field(i)%setMaximumWidth(110)
            call s%canvas_control_field(i)%returnPressed%connect(on_canvas_control_apply,s%callback)
            call row%addWidget(s%canvas_control_field(i))
        end do
        button=QPushButton('Apply',s%canvas_control_panel)
        call button%setObjectName('studioCanvasControlApply')
        call studio_style_primary(button)
        call button%clicked%connect(on_canvas_control_apply,s%callback)
        call row%addWidget(button)
        button=QPushButton('Cancel',s%canvas_control_panel)
        call button%clicked%connect(on_canvas_control_cancel,s%callback)
        call row%addWidget(button)
        call stack%addWidget(s%canvas_control_panel)
        call s%canvas_control_panel%hide()
    end subroutine build_canvas_control_panel

    subroutine on_canvas_control_apply(data)
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s

        s=>callback_workspace(data)
        if(associated(s))call apply_exact_canvas_control(s)
    end subroutine on_canvas_control_apply

    subroutine on_canvas_control_cancel(data)
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s

        s=>callback_workspace(data)
        if(.not.associated(s))return
        s%canvas_control_active=.false.
        call sync_canvas_actions(s)
        call s%surface%setFocus()
    end subroutine on_canvas_control_cancel

    subroutine build_canvas_nurbs_panel(stack,parent,s)
        type(QVBoxLayout),intent(inout) :: stack
        type(QWidget),intent(in) :: parent
        type(studio_t),intent(inout),target :: s
        type(QVBoxLayout) :: panel
        type(QHBoxLayout) :: axis_row,edit_row,degree_row
        type(QButtonGroup) :: directions,edits
        type(QPushButton) :: button
        character(3),parameter :: names='UVW'
        integer :: i

        s%canvas_nurbs_panel=QWidget(parent)
        call s%canvas_nurbs_panel%setObjectName('studioCanvasNurbsPanel')
        s%canvas_nurbs_timer=QTimer(parent)
        call s%canvas_nurbs_timer%setSingleShot(.true.)
        call s%canvas_nurbs_timer%timeout%connect(rebuild_canvas_section_guide,s%callback)
        panel=QVBoxLayout(s%canvas_nurbs_panel)
        call panel%setContentsMargins(0,0,0,0)
        axis_row=QHBoxLayout()
        call panel%addLayout(axis_row)
        directions=QButtonGroup(s%canvas_nurbs_panel)
        call directions%setExclusive(.true.)
        do i=1,3
            s%canvas_nurbs_axis(i)=QPushButton(names(i:i),s%canvas_nurbs_panel)
            call s%canvas_nurbs_axis(i)%setCheckable(.true.)
            call directions%addButton(s%canvas_nurbs_axis(i),i)
            call axis_row%addWidget(s%canvas_nurbs_axis(i))
        end do
        call directions%idClicked%connect(on_canvas_nurbs_axis,s%callback)
        s%canvas_nurbs_readout=QLabel('',s%canvas_nurbs_panel)
        call panel%addWidget(s%canvas_nurbs_readout)
        s%canvas_nurbs_position=QSlider(Qt_Horizontal,s%canvas_nurbs_panel)
        call s%canvas_nurbs_position%setRange(0,1000)
        call s%canvas_nurbs_position%setAccessibleName('Position of the dashed spline section on the model')
        call s%canvas_nurbs_position%valueChanged%connect(on_canvas_nurbs_position,s%callback)
        call panel%addWidget(s%canvas_nurbs_position)
        edit_row=QHBoxLayout()
        call panel%addLayout(edit_row)
        edits=QButtonGroup(s%canvas_nurbs_panel)
        call add_edit(edit_row,'Insert knot',canvas_insert)
        call add_edit(edit_row,'Remove nearest knot',canvas_remove)
        call add_edit(edit_row,'Split',canvas_split)
        degree_row=QHBoxLayout()
        call panel%addLayout(degree_row)
        call add_edit(degree_row,'Elevate degree',canvas_elevate)
        call add_edit(degree_row,'Reduce degree',canvas_reduce)
        s%canvas_nurbs_tolerance=QLineEdit('1e-10',s%canvas_nurbs_panel)
        call s%canvas_nurbs_tolerance%setMaxLength(48)
        call s%canvas_nurbs_tolerance%setMaximumWidth(105)
        call s%canvas_nurbs_tolerance%setAccessibleName('Maximum shape error for reducing degree, in model units')
        call set_status_hint(s%canvas_nurbs_tolerance,'Maximum shape error for reducing degree, in model units')
        call degree_row%addWidget(s%canvas_nurbs_tolerance)
        call edits%idClicked%connect(on_canvas_nurbs_edit,s%callback)
        s%canvas_nurbs_extract=QPushButton('Extract',s%canvas_nurbs_panel)
        call s%canvas_nurbs_extract%clicked%connect(on_canvas_nurbs_extract,s%callback)
        call edit_row%addWidget(s%canvas_nurbs_extract)
        s%canvas_nurbs_link=QPushButton('Linked',s%canvas_nurbs_panel)
        call s%canvas_nurbs_link%setCheckable(.true.)
        call s%canvas_nurbs_link%clicked%connect(on_canvas_nurbs_link,s%callback)
        call axis_row%addWidget(s%canvas_nurbs_link)
        button=QPushButton('Done',s%canvas_nurbs_panel)
        call button%clicked%connect(on_canvas_nurbs_done,s%callback)
        call axis_row%addWidget(button)
        call stack%addWidget(s%canvas_nurbs_panel)
        call s%canvas_nurbs_panel%hide()
    contains
        subroutine add_edit(row,label,operation)
            type(QHBoxLayout),intent(inout) :: row
            character(*),intent(in) :: label
            integer,intent(in) :: operation
            type(QPushButton) :: action
            action=QPushButton(label,s%canvas_nurbs_panel)
            call row%addWidget(action)
            call edits%addButton(action,operation)
        end subroutine add_edit
    end subroutine build_canvas_nurbs_panel

    subroutine on_canvas_nurbs_axis(axis,data)
        integer,intent(in) :: axis
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s

        s=>callback_workspace(data)
        if(.not.associated(s))return
        if(.not.s%canvas_nurbs%active.or.axis<1.or.axis>s%canvas_nurbs%target%rank)return
        s%canvas_nurbs%axis=axis
        call update_canvas_nurbs(s,inspect_knot=.true.)
    end subroutine on_canvas_nurbs_axis

    subroutine on_canvas_nurbs_position(step,data)
        integer,intent(in) :: step
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s

        s=>callback_workspace(data)
        if(.not.associated(s))return
        if(.not.s%canvas_nurbs%active.or.step==s%canvas_nurbs%step)return
        s%canvas_nurbs%step=step
        call update_canvas_nurbs(s)
    end subroutine on_canvas_nurbs_position

    subroutine on_canvas_nurbs_link(data)
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s

        s=>callback_workspace(data)
        if(.not.associated(s))return
        if(.not.s%canvas_nurbs%active)return
        s%canvas_nurbs%linked=s%canvas_nurbs_link%isChecked()
    end subroutine on_canvas_nurbs_link

    subroutine on_canvas_nurbs_edit(operation,data)
        integer,intent(in) :: operation
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s
        type(selection_target_t) :: target
        character(:),allocatable :: error
        integer :: created,assembly
        logical :: changed
        real(dp) :: tolerance
        character(:),allocatable :: value

        s=>callback_workspace(data)
        if(.not.associated(s))return
        if(.not.s%canvas_nurbs%active.or.s%dragging.or.s%updating)return
        target=s%canvas_nurbs%target
        tolerance=1.0e-10_dp
        if(operation==canvas_reduce)then
            value=s%canvas_nurbs_tolerance%text()
            if(.not.parse_parameter_number(s%widgets%interval_validator,value,tolerance))then
                call s%status%showMessage('Enter a nonnegative shape tolerance in model units.',6500,warning=.true.)
                return
            end if
        end if
        call apply_canvas_nurbs_edit(s,operation,created,assembly,changed,error,tolerance)
        if(len(error)>0)then
            call s%status%showMessage(error,6500,warning=.true.)
            return
        end if
        if(.not.changed)return
        if(assembly>0)then
            call select_multipatch_group(s,assembly,reveal=.false.)
        else if(created>0)then
            call rebuild_project_tree(s)
            call select_patch(s,target%rank,created,reveal=.false.)
        else
            call on_assistant_geometry_changed(s,target%rank,target%id)
        end if
        call s%status%showMessage('Spline edit applied · Undo restores the previous model',5000)
    end subroutine on_canvas_nurbs_edit

    subroutine on_canvas_nurbs_extract(data)
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s
        type(construction_draft),allocatable :: draft
        character(:),allocatable :: error

        s=>callback_workspace(data)
        if(.not.associated(s))return
        if(.not.s%canvas_nurbs%active.or.s%dragging.or.s%updating)return
        call review_canvas_nurbs_section(s,draft,error)
        if(len(error)>0)then
            call s%status%showMessage(error,6500,warning=.true.)
        else
            call finish_canvas_construction(s,draft)
        end if
    end subroutine on_canvas_nurbs_extract

    subroutine on_canvas_nurbs_done(data)
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s

        s=>callback_workspace(data)
        if(associated(s))call cancel_canvas_nurbs(s)
    end subroutine on_canvas_nurbs_done

    subroutine on_canvas_revolve_angle(value,data)
        integer,intent(in) :: value
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s

        s=>callback_workspace(data)
        if(.not.associated(s))return
        if(s%sync_revolve_angle.or.s%canvas_build%command/=canvas_revolve_command)return
        if(real(value,dp)==s%canvas_build%sweep_angle)return
        s%sync_revolve_angle=.true.
        call s%canvas_revolve_value%setText(integer_text(value))
        s%sync_revolve_angle=.false.
        s%canvas_build%sweep_angle=real(value,dp)
        call update_canvas_build(s)
    end subroutine on_canvas_revolve_angle

    subroutine on_canvas_exact_angle(data)
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s
        real(dp) :: angle

        s=>callback_workspace(data)
        if(.not.associated(s))return
        if(s%sync_revolve_angle.or.s%canvas_build%command/=canvas_revolve_command.or..not.s%canvas_build%axis_valid)return
        angle=0.0_dp
        if(.not.parse_parameter_number(s%widgets%interval_validator,s%canvas_revolve_value%text(),angle))angle=0.0_dp
        if(abs(angle)>360.0_dp)angle=0.0_dp
        if(angle==s%canvas_build%sweep_angle)return
        s%canvas_build%sweep_angle=angle
        call update_canvas_build(s)
    end subroutine on_canvas_exact_angle

    subroutine on_canvas_mesh_size(value,data)
        integer,intent(in) :: value
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s

        s=>callback_workspace(data)
        if(.not.associated(s))return
        if(.not.allocated(s%mesh_plan))return
        if(value==s%mesh_plan%step)return
        call adjust_canvas_mesh_plan(s%mesh_plan,value)
        call schedule_canvas_mesh_estimate(s)
    end subroutine on_canvas_mesh_size

    subroutine on_canvas_mesh_lock(data)
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s

        s=>callback_workspace(data)
        if(.not.associated(s))return
        call toggle_canvas_mesh_lock(s)
    end subroutine on_canvas_mesh_lock

    subroutine on_flip_loft_preview(data)
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s
        character(:),allocatable :: error

        s=>callback_workspace(data)
        if(.not.associated(s))return
        if(s%dragging.or.s%control_dragging.or.s%updating)return
        call flip_canvas_loft_preview(s,error)
        if(len(error)>0)call s%status%showMessage(error,5000)
    end subroutine on_flip_loft_preview

    subroutine on_canvas_build_review(s)
        type(studio_t),intent(inout),target :: s
        type(construction_draft),allocatable :: draft
        character(:),allocatable :: error

        call review_canvas_build(s,draft,error)
        if(allocated(draft))then
            call finish_canvas_construction(s,draft)
        else if(len(error)>0)then
            call s%status%showMessage(error,5500)
        end if
    end subroutine on_canvas_build_review

    subroutine on_canvas_review(data)
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s
        type(viewport_face_pull_t) :: pull

        s=>callback_workspace(data)
        if(.not.associated(s))return
        if(s%canvas_build%command/=0)then
            call on_canvas_build_review(s)
        else if(allocated(s%mesh_plan))then
            call on_canvas_mesh_confirmed(s)
        else if(s%curve_sketch%active)then
            call on_curve_sketched(s)
        else if(s%box_draw%phase>0)then
            call on_box_drawn(s)
        else if(s%face_pull%group>0.and.s%face_pull%distance>0.0_dp)then
            pull=s%face_pull
            call cancel_face_pull(s)
            call on_face_pull_released(s,pull)
        end if
        call sync_canvas_actions(s)
    end subroutine on_canvas_review

    subroutine on_canvas_smooth_join(data)
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s

        s=>callback_workspace(data)
        if(.not.associated(s))return
        if(s%canvas_build%command/=canvas_join_command)return
        s%canvas_build%smooth_join=s%canvas_join_smooth%isChecked()
        call update_canvas_build(s)
    end subroutine on_canvas_smooth_join

    subroutine on_canvas_live_flip(data)
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s

        s=>callback_workspace(data)
        if(.not.associated(s))return
        if(s%canvas_build%command/=canvas_loft_command.or.s%canvas_build%picks%count()<2)return
        s%canvas_build%flip_last=s%canvas_build_flip%isChecked()
        call update_canvas_build(s)
    end subroutine on_canvas_live_flip

    subroutine on_canvas_build_back(data)
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s

        s=>callback_workspace(data)
        if(.not.associated(s))return
        call drop_canvas_build_pick(s)
        call s%surface%setFocus()
    end subroutine on_canvas_build_back

    subroutine on_canvas_cancel(data)
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s

        s=>callback_workspace(data)
        if(.not.associated(s))return
        if(s%canvas_build%command/=0)call cancel_canvas_build(s)
        if(allocated(s%mesh_plan))call cancel_canvas_mesh(s)
        if(s%curve_sketch%active)call cancel_curve_sketch(s)
        if(s%box_draw%phase>0)call cancel_box_draw(s)
        if(s%face_pull%group>0)call cancel_face_pull(s)
        call s%status%setActivity('')
        call s%surface%setFocus()
        call s%surface%update()
        call sync_canvas_actions(s)
    end subroutine on_canvas_cancel

    subroutine build_viewport_fit_menu(row,parent,s)
        type(QHBoxLayout),intent(inout)::row
        type(QWidget),intent(in)::parent
        type(studio_t),intent(inout),target::s
        type(QMenu)::menu
        type(QAction)::fit

        call viewer_menu(row,parent,s%widgets%viewport_fit,menu,'studioViewportFit','Fit all',19,viewport=.true.,split=.true.)
        call menu_action(menu,'Fit scene','',s,fit_scene_command,19,fit)
        call set_status_hint(fit,'Fit all · F')
        call s%widgets%viewport_fit%setDefaultAction(fit)
        call set_status_hint(s%widgets%viewport_fit,'Fit all · F')
        call menu%addAction(s%widgets%ribbon%view_fit_action)
        call menu_action(menu,'Fit around panels','',s,fit_around_panels_command,icon_fit_panels)
    end subroutine build_viewport_fit_menu

    subroutine build_viewport_orientation_menu(row,parent,s)
        type(QHBoxLayout),intent(inout)::row
        type(QWidget),intent(in)::parent
        type(studio_t),intent(inout),target::s
        type(QMenu)::menu
        type(QActionGroup)::views
        integer::i

        call viewer_menu(row,parent,s%widgets%viewport_orientation,menu,'studioViewportOrientation', &
            'Orientation',25,viewport=.true.)
        views=QActionGroup(menu)
        call views%setExclusive(.true.)
        s%widgets%free_orbit_action=QAction('Free orbit',menu)
        call s%widgets%free_orbit_action%setObjectName('studioViewportFreeOrbit')
        call s%widgets%free_orbit_action%setCheckable(.true.)
        call s%widgets%free_orbit_action%setEnabled(.false.)
        call views%addAction(s%widgets%free_orbit_action)
        call menu%addAction(s%widgets%free_orbit_action)
        call menu%addSeparator()
        do i=1,size(s%widgets%camera_view_actions)
            call views%addAction(s%widgets%camera_view_actions(i))
            call menu%addAction(s%widgets%camera_view_actions(i))
        end do
        call sync_viewport_orientation(s)
    end subroutine build_viewport_orientation_menu

    subroutine build_viewport_visibility_menu(row,parent,s)
        type(QHBoxLayout),intent(inout)::row
        type(QWidget),intent(in)::parent
        type(studio_t),intent(inout),target::s
        type(QMenu)::menu
        type(QAction)::show_all

        call viewer_menu(row,parent,s%widgets%viewport_visibility,menu,'studioViewportVisibility', &
            'Visibility',31,viewport=.true.,split=.true.)
        call s%widgets%viewport_visibility%setCheckable(.true.)
        call s%widgets%viewport_visibility%clicked%connect(on_viewport_visibility,s%callback)
        call menu_action(menu,'Exit isolation','',s,scene_exit_isolation_command,icon_restore,s%widgets%viewport_exit_isolation_action)
        call s%widgets%viewport_exit_isolation_action%setObjectName('studioViewportExitIsolation')
        call s%widgets%viewport_exit_isolation_action%setProperty('visible',.false.)
        call menu_action(menu,'Hide selected','',s,project_hide_selection_command,32,s%widgets%viewport_hide_action)
        call s%widgets%viewport_hide_action%setObjectName('studioViewportHideSelected')
        call menu_action(menu,'Isolate selection','',s,project_isolate_command,13,s%widgets%viewport_isolate_action)
        call s%widgets%viewport_isolate_action%setObjectName('studioViewportIsolateSelection')
        call menu_action(menu,'Show all','',s,project_show_all_command,31,show_all)
        call show_all%setObjectName('studioViewportShowAll')
        call menu%addSeparator()
        call menu%addAction(s%widgets%ribbon%mesh_only_action)
    end subroutine build_viewport_visibility_menu

    subroutine on_viewport_visibility(data)
        class(*),intent(inout),optional::data
        type(studio_t),pointer :: s

        s=>callback_workspace(data)
        if(.not.associated(s))return
        if(s%isolation%count()>0)then
            call invoke_command(s,scene_exit_isolation_command)
        else
            call s%widgets%viewport_visibility%setChecked(s%mesh_only)
            call s%widgets%viewport_visibility%showMenu()
        end if
    end subroutine on_viewport_visibility

    subroutine add_viewer_divider(row,parent)
        type(QHBoxLayout), intent(inout) :: row
        type(QWidget), intent(in) :: parent
        type(QWidget) :: divider

        divider=QWidget(parent)
        call divider%setObjectName('studioViewerDivider')
        call divider%setFixedSize(1,18)
        call row%addWidget(divider,alignment=Qt_AlignVCenter)
    end subroutine add_viewer_divider

    subroutine build_volume_mesh_controls(s)
        type(studio_t),intent(inout),target::s
        type(QVBoxLayout)::fields
        type(QHBoxLayout)::mode_row,layer_row
        type(QButtonGroup)::modes
        integer::axis,mode
        character(31),parameter :: button_names(mesh_exterior:mesh_layer)=[character(31):: &
            'studioVolumeMeshExteriorButton','studioVolumeMeshLatticeButton','studioVolumeMeshLayerButton']
        character(64),parameter :: hints(mesh_exterior:mesh_layer)=[character(64):: &
            'Exterior · Show the outer faces of the volume mesh.', &
            'Full lattice · Show the interior mesh edges as well.', &
            'Cell layer · Inspect one layer of cells along U, V, or W.']

        call s%widgets%ribbon%volume_mesh_controls%setFixedHeight(52)
        call s%widgets%ribbon%volume_mesh_controls%setStyleSheet( &
            'QComboBox,QSpinBox { min-height:20px; padding-top:1px; padding-bottom:1px; }')
        fields=QVBoxLayout(s%widgets%ribbon%volume_mesh_controls)
        call fields%setContentsMargins(1,0,1,0)
        call fields%setSpacing(2)
        modes=QButtonGroup(s%widgets%ribbon%volume_mesh_controls)
        call modes%setExclusive(.true.)
        mode_row=QHBoxLayout()
        call mode_row%setSpacing(2)
        do mode=mesh_exterior,mesh_layer
            associate(button=>s%widgets%ribbon%volume_mesh_modes(mode+1))
                button=QToolButton(s%widgets%ribbon%volume_mesh_controls)
                call button%setObjectName(trim(button_names(mode)))
                call button%setText(trim(mesh_presentation_names(mode)))
                call button%setAccessibleName(trim(mesh_presentation_names(mode))//' volume mesh view')
                call button%setToolButtonStyle(Qt_ToolButtonTextOnly)
                call button%setCheckable(.true.)
                call button%setFixedHeight(25)
                call button%setProperty('ribbonTile',.true.)
                call button%setProperty('ribbonStacked',.true.)
                call button%setFocusPolicy(Qt_StrongFocus)
                call set_status_hint(button,trim(hints(mode)))
                call modes%addButton(button,mode)
                call mode_row%addWidget(button,1)
            end associate
        end do
        call s%widgets%ribbon%volume_mesh_modes(s%mesh_view+1)%setChecked(.true.)
        call modes%idClicked%connect(volume_mesh_style_changed,s)
        call fields%addLayout(mode_row)

        s%widgets%ribbon%volume_mesh_layer_controls=QWidget(s%widgets%ribbon%volume_mesh_controls)
        layer_row=QHBoxLayout(s%widgets%ribbon%volume_mesh_layer_controls)
        call layer_row%setContentsMargins(0,0,0,0)
        call layer_row%setSpacing(4)
        s%widgets%ribbon%volume_mesh_axis=QComboBox(s%widgets%ribbon%volume_mesh_layer_controls)
        call s%widgets%ribbon%volume_mesh_axis%setObjectName('studioVolumeMeshLayerAxis')
        call s%widgets%ribbon%volume_mesh_axis%setAccessibleName('Volume mesh layer direction')
        call set_status_hint(s%widgets%ribbon%volume_mesh_axis,'Direction normal to the visible cell layer')
        call s%widgets%ribbon%volume_mesh_axis%setFixedHeight(25)
        do axis=1,3
            call s%widgets%ribbon%volume_mesh_axis%addItem(parameter_directions(axis:axis))
        end do
        call s%widgets%ribbon%volume_mesh_axis%setCurrentIndex(s%mesh_layer_axis-1)
        call layer_row%addWidget(s%widgets%ribbon%volume_mesh_axis,1)
        s%widgets%ribbon%volume_mesh_layer=QSpinBox(s%widgets%ribbon%volume_mesh_layer_controls)
        call s%widgets%ribbon%volume_mesh_layer%setObjectName('studioVolumeMeshLayer')
        call s%widgets%ribbon%volume_mesh_layer%setAccessibleName('Volume mesh cell layer number')
        call set_status_hint(s%widgets%ribbon%volume_mesh_layer,'Cell layer number')
        call s%widgets%ribbon%volume_mesh_layer%setFixedHeight(25)
        call s%widgets%ribbon%volume_mesh_layer%setRange(1,1)
        call layer_row%addWidget(s%widgets%ribbon%volume_mesh_layer,1)
        call fields%addWidget(s%widgets%ribbon%volume_mesh_layer_controls)
        call fields%addStretch()
        call s%widgets%ribbon%volume_mesh_controls%setObjectName('studioVolumeMeshControls')
        call s%widgets%ribbon%volume_mesh_axis%currentIndexChanged%connect(volume_mesh_axis_changed,s)
        call s%widgets%ribbon%volume_mesh_layer%valueChanged%connect(volume_mesh_layer_changed,s)
    end subroutine build_volume_mesh_controls

    subroutine build_canvas_mesh_controls(stack,parent,s)
        type(QWidget), intent(in) :: parent
        type(QVBoxLayout), intent(inout) :: stack
        type(studio_t), intent(inout), target :: s
        type(QVBoxLayout) :: rows
        type(QHBoxLayout) :: row, layer, section
        integer :: i
        character(*), parameter :: axes='XYZ'

        associate(hud=>s%widgets%canvas_mesh)
            hud%panel=QWidget(parent)
            call hud%panel%setObjectName('studioCanvasMeshControls')
            rows=QVBoxLayout(hud%panel)
            call rows%setContentsMargins(1,5,1,1)
            call rows%setSpacing(4)

            row=QHBoxLayout()
            call row%setSpacing(4)
            hud%presentation=QComboBox(hud%panel)
            call hud%presentation%setObjectName('studioCanvasMeshView')
            call hud%presentation%setAccessibleName('Volume mesh display')
            call set_status_hint(hud%presentation,'Volume mesh · Show the exterior, full lattice, or a cell layer')
            call hud%presentation%setFixedSize(108,26)
            do i=mesh_exterior,mesh_layer
                call hud%presentation%addItem(trim(mesh_presentation_names(i)))
            end do
            call row%addWidget(hud%presentation)

            hud%layer_controls=QWidget(hud%panel)
            layer=QHBoxLayout(hud%layer_controls)
            call layer%setContentsMargins(0,0,0,0)
            call layer%setSpacing(4)
            hud%layer_axis=QComboBox(hud%layer_controls)
            call hud%layer_axis%setObjectName('studioCanvasMeshLayerAxis')
            call hud%layer_axis%setAccessibleName('Volume mesh layer direction')
            call set_status_hint(hud%layer_axis,'Layer direction · U, V or W in the patch parameter space')
            call hud%layer_axis%setFixedSize(47,26)
            do i=1,3
                call hud%layer_axis%addItem(parameter_directions(i:i))
            end do
            call layer%addWidget(hud%layer_axis)
            hud%layer_index=QSlider(Qt_Horizontal,hud%layer_controls)
            call configure_mesh_scrubber(hud%layer_index,'studioCanvasMeshLayer','Cell layer number',1,1)
            call layer%addWidget(hud%layer_index,1)
            hud%layer_value=QLabel('',hud%layer_controls)
            call configure_mesh_value(hud%layer_value)
            call layer%addWidget(hud%layer_value)
            call row%addWidget(hud%layer_controls,1)
            call rows%addLayout(row)

            row=QHBoxLayout()
            call row%setSpacing(4)
            hud%section_axis=QComboBox(hud%panel)
            call hud%section_axis%setObjectName('studioCanvasMeshSectionAxis')
            call hud%section_axis%setAccessibleName('Mesh section plane')
            call set_status_hint(hud%section_axis,'Mesh section · Reveal interior cells along a world X, Y, or Z plane')
            call hud%section_axis%setFixedSize(108,26)
            call hud%section_axis%addItem('No cut')
            do i=1,3
                call hud%section_axis%addItem('Cut '//axes(i:i))
            end do
            call row%addWidget(hud%section_axis)
            hud%section_position=QWidget(hud%panel)
            section=QHBoxLayout(hud%section_position)
            call section%setContentsMargins(0,0,0,0)
            call section%setSpacing(4)
            hud%section_offset=QSlider(Qt_Horizontal,hud%section_position)
            call configure_mesh_scrubber(hud%section_offset,'studioCanvasMeshSectionOffset','Section plane position',0,100)
            call section%addWidget(hud%section_offset,1)
            hud%section_value=QLabel('',hud%section_position)
            call configure_mesh_value(hud%section_value)
            call section%addWidget(hud%section_value)
            call row%addWidget(hud%section_position,1)
            call rows%addLayout(row)

            call hud%presentation%currentIndexChanged%connect(volume_mesh_style_changed,s)
            call hud%layer_axis%currentIndexChanged%connect(volume_mesh_axis_changed,s)
            call hud%layer_index%valueChanged%connect(volume_mesh_layer_changed,s)
            call hud%section_axis%currentIndexChanged%connect(mesh_section_axis_changed,s)
            call hud%section_offset%valueChanged%connect(mesh_section_offset_changed,s)
            call stack%addWidget(hud%panel)
            call hud%panel%hide()
        end associate
    end subroutine build_canvas_mesh_controls

    subroutine configure_mesh_scrubber(slider,name,label,lower,upper)
        type(QSlider), intent(inout) :: slider
        character(*), intent(in) :: name,label
        integer, intent(in) :: lower,upper

        call slider%setObjectName(name)
        call slider%setProperty('viewportSlider',.true.)
        call slider%setAccessibleName(label)
        call set_status_hint(slider,label//' · Drag or use the arrow keys')
        call slider%setMinimumSize(48,24)
        call slider%setRange(lower,upper)
    end subroutine configure_mesh_scrubber

    subroutine configure_mesh_value(label)
        type(QLabel), intent(inout) :: label

        call label%setObjectName('studioCanvasMeshValue')
        call label%setAlignment(Qt_AlignRight+Qt_AlignVCenter)
        call label%setMinimumWidth(32)
    end subroutine configure_mesh_value

    subroutine build_transform_strip(stack,parent,s)
        type(QWidget), intent(in) :: parent
        type(QVBoxLayout),intent(inout)::stack
        type(studio_t),intent(inout),target::s
        type(QVBoxLayout)::layout
        type(QHBoxLayout)::row,place_values
        type(QGridLayout)::values
        type(QPushButton)::button
        integer::i
        character(3),parameter::axes='XYZ'

        s%widgets%transform_strip=QWidget(parent)
        call s%widgets%transform_strip%setObjectName('transformStrip')
        layout=QVBoxLayout(s%widgets%transform_strip)
        call layout%setContentsMargins(8,7,8,8)
        call layout%setSpacing(6)
        row=QHBoxLayout()
        s%widgets%transform_caption=QLabel('Move')
        call s%widgets%transform_caption%setObjectName('transformCaption')
        call row%addWidget(s%widgets%transform_caption,1)
        s%widgets%transform_snap_button=QPushButton('Snap')
        call s%widgets%transform_snap_button%setObjectName('studioGizmoSnap')
        call s%widgets%transform_snap_button%setCheckable(.true.)
        call s%widgets%transform_snap_button%setIcon(line_icon(39))
        call set_status_hint(s%widgets%transform_snap_button,'Snap drag increments · Hold Shift to snap temporarily')
        call connect_button(s%widgets%transform_snap_button,s,snap_command)
        call row%addWidget(s%widgets%transform_snap_button)
        button=QPushButton('')
        call button%setObjectName('panelClose')
        call button%setFixedSize(26,26)
        call button%setIcon(line_icon(icon_close))
        call button%setIconSize(15,15)
        call set_status_hint(button,'Exit transform · Esc')
        call button%setAccessibleName('Exit transform')
        call connect_button(button,s,transform_done_command)
        call row%addWidget(button)
        call layout%addLayout(row)
        values=QGridLayout()
        call values%setSpacing(4)
        do i=1,3

            s%transform_axis_label(i)=QLabel(axes(i:i),s%widgets%transform_strip)
            call s%transform_axis_label(i)%setObjectName('muted')
            call values%addWidget(s%transform_axis_label(i),0,i-1)
            s%widgets%transform_inputs(i)=QDoubleSpinBox(s%widgets%transform_strip)
            call s%widgets%transform_inputs(i)%setObjectName('studioGizmoValue'//axes(i:i))
            call s%widgets%transform_inputs(i)%setAccessibleName('Exact transform value along '//axes(i:i))
            call s%widgets%transform_inputs(i)%setDecimals(6)
            call s%widgets%transform_inputs(i)%setFixedSize(78,28)
            call values%addWidget(s%widgets%transform_inputs(i),1,i-1)
        end do
        call layout%addLayout(values)
        row=QHBoxLayout()
        s%transform_frame_button=QPushButton('Drawing frame')
        call s%transform_frame_button%setCheckable(.true.)
        call s%transform_frame_button%clicked%connect(on_transform_frame_choice,s%callback)
        call set_status_hint(s%transform_frame_button,'Use drawing axes and their origin as the pivot')
        call row%addWidget(s%transform_frame_button)
        s%canvas_place_toggle=QPushButton('Place XYZ',s%widgets%transform_strip)
        call s%canvas_place_toggle%setObjectName('studioCanvasPlaceXYZ')
        call s%canvas_place_toggle%setCheckable(.true.)
        call set_status_hint(s%canvas_place_toggle,'Move the visible pivot to an exact world position')
        call s%canvas_place_toggle%clicked%connect(on_canvas_place_toggle,s%callback)
        call row%addWidget(s%canvas_place_toggle)
        button=QPushButton('Exact…')
        call button%setObjectName('studioGizmoExact')
        call set_status_hint(button,'Open the full numeric editor with pivot controls')
        call connect_button(button,s,transform_exact_base)
        call row%addWidget(button)
        call row%addStretch()
        button=QPushButton('Apply values')
        call button%setObjectName('studioGizmoApply')
        call button%setIcon(line_icon(35))
        call connect_button(button,s,transform_apply_command)
        call row%addWidget(button)
        call layout%addLayout(row)
        s%canvas_place_row=QWidget(s%widgets%transform_strip)
        place_values=QHBoxLayout(s%canvas_place_row)
        call place_values%setContentsMargins(0,0,0,0)
        do i=1,3
            s%canvas_place_xyz(i)=QLineEdit('',s%canvas_place_row)
            call s%canvas_place_xyz(i)%setPlaceholderText('World '//axes(i:i))
            call s%canvas_place_xyz(i)%setAccessibleName('Exact world '//axes(i:i)//' coordinate of the pivot')
            call s%canvas_place_xyz(i)%setMaximumWidth(89)
            call s%canvas_place_xyz(i)%returnPressed%connect(on_canvas_place_xyz,s%callback)
            call place_values%addWidget(s%canvas_place_xyz(i))
        end do
        button=QPushButton('Place',s%canvas_place_row)
        call button%setObjectName('studioCanvasConfirmXYZ')
        call button%clicked%connect(on_canvas_place_xyz,s%callback)
        call place_values%addWidget(button)
        call layout%addWidget(s%canvas_place_row)
        call s%canvas_place_row%hide()
        call stack%addWidget(s%widgets%transform_strip)
        call s%widgets%transform_strip%hide()
    end subroutine build_transform_strip

    subroutine on_canvas_place_toggle(data)
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s
        integer :: i

        s=>callback_workspace(data)
        if(.not.associated(s))return
        if(s%transform_mode/=1.or.s%dragging.or.s%updating.or.s%transform_uses_drawing)return
        call s%canvas_place_row%setVisible(s%canvas_place_toggle%isChecked())
        if(.not.s%canvas_place_toggle%isChecked())return
        do i=1,3
            call s%canvas_place_xyz(i)%setText('')
        end do
        call s%canvas_place_xyz(1)%setFocus()
        call s%status%showMessage('Place the visible pivot at world XYZ · '//project_unit_status(s),4500)
    end subroutine on_canvas_place_toggle

    subroutine on_canvas_place_xyz(data)
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s
        type(affine_transform_t) :: transform
        real(dp) :: destination(3)
        integer :: i

        s=>callback_workspace(data)
        if(.not.associated(s))return
        if(s%transform_mode/=1.or.s%dragging.or.s%updating.or.s%transform_uses_drawing)return
        if(.not.transform_gizmo_available(s).or..not.s%canvas_place_toggle%isChecked())return
        do i=1,3
            if(parse_parameter_number(s%widgets%interval_validator,s%canvas_place_xyz(i)%text(),destination(i)))cycle
            call s%canvas_place_xyz(i)%setFocus()
            call s%status%showMessage('Enter all three exact world coordinates for the pivot.',4500)
            return
        end do
        destination=model_length(destination,s%document%model_unit,active_length_unit(s))
        transform%pivot=transform_gizmo_pivot(s)
        transform%offset=destination-transform%pivot
        call apply_geometry_transform(s,transform,fit_after=.false.)
        call s%surface%setFocus()
    end subroutine on_canvas_place_xyz

    subroutine on_transform_frame_choice(data)
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s

        s=>callback_workspace(data)
        if(.not.associated(s))return
        if(s%dragging.or.s%transform_mode==0)return
        if(s%transform_frame_button%isChecked().and..not.drawing_frame_current(s))then
            call s%transform_frame_button%setChecked(.false.)
            call s%status%showMessage('Choose a current drawing plane before using its axes.',5200)
            return
        end if
        s%transform_uses_drawing=s%transform_frame_button%isChecked()
        call reset_transform_values(s)
        call sync_transform_controls(s)
        call s%surface%setFocus()
        call s%surface%update()
    end subroutine on_transform_frame_choice

    subroutine show_viewport_context(s,x,y)
        type(studio_t), intent(inout), target :: s
        real(dp), intent(in) :: x,y
        type(selection_target_t) :: target
        integer :: kind,id,element,number,mesh,part,cell,face,point

        if(s%canvas_only)return
        if(s%mesh_pick.or.s%mesh_only)then
            call pick_mesh_cell(s,x,y,mesh,part,cell,face)
            if(mesh>0)then
                target=selection_target_t(selection_mesh,mesh)
                if(s%mesh_pick)target=selection_target_t(selection_mesh,mesh,part=part,item=cell,feature=face)
            end if
        else
            if(s%feature_pick_mode==pick_automatic.or.s%feature_pick_mode==pick_control_points)then
                point=pick_shared_control(s,x,y)
                if(point>0)then
                    target=selection_target_t(selection_assembly,s%selected_multipatch,item=point)
                else
                    call pick_selected_control(s,x,y,kind,id,point)
                    if(point>0)target=selection_target_t(selection_control,id,kind,item=point)
                end if
            end if
            if(target%category==0)then
                select case(s%feature_pick_mode)
                case(pick_automatic)
                    call pick_scene_patch(s,x,y,kind,id)
                    if(kind>0)then
                        target=selection_target_t(selection_patch,id,kind)
                    else
                        call pick_mesh_cell(s,x,y,mesh,part,cell,face)
                        if(mesh>0)target=selection_target_t(selection_mesh,mesh)
                    end if
                case(pick_multipatch)
                    call pick_scene_patch(s,x,y,kind,id)
                    target=viewport_patch_target(s,kind,id)
                case(pick_control_points)
                    continue
                case default
                    call pick_scene_patch(s,x,y,kind,id,element,number)
                    if(kind>0)target=selection_target_t(selection_patch,id,kind,item=number,feature=element)
                end select
            end if
        end if
        call show_scene_context(s,target,s%surface%mapToGlobal(QPoint(nint(x),nint(y))))
    end subroutine show_viewport_context

    subroutine build_project_tree(layout,s)
        type(QVBoxLayout),intent(inout)::layout
        type(studio_t),intent(inout),target::s
        type(QtfEventFilter)::press_filter,key_filter

        call build_scene_search(layout,s)
        call build_scene_empty(layout,s)
        call create_project_tree_widgets(s%widgets%project_browser,layout)
        press_filter=QtfEventFilter(s%widgets%project_browser%viewport)
        call press_filter%mousePressEvent%connect(on_project_mouse_press,s%callback)
        key_filter=QtfEventFilter(s%widgets%project_browser%tree)
        call key_filter%keyPressEvent%connect(on_project_key,s%callback)
        call key_filter%showEvent%connect(on_scene_tree_shown,s)
        call s%widgets%project_browser%viewport%contextMenuEvent%connect(on_project_context,s%callback)
        call rebuild_project_tree(s)
        call s%widgets%project_browser%tree%currentItemChanged%connect(on_tree_selection,s%callback)
        call s%widgets%project_browser%tree%itemClicked%connect(on_tree_click,s%callback)
        call s%widgets%project_browser%tree%itemDoubleClicked%connect(on_tree_open,s%callback)
        call s%widgets%project_browser%tree%itemExpanded%connect(on_scene_branch_open,s)
    end subroutine build_project_tree

    subroutine on_scene_branch_open(item,data)
        type(QTreeWidgetItem),intent(in) :: item
        class(*),optional,intent(inout) :: data

        select type(s=>data)
        type is(studio_t)
            if(s%updating.or.s%applying_selection.or.item%isNull())return
            if(s%selection%count()>1)call sync_selection_rows(s)
        end select
    end subroutine on_scene_branch_open

    subroutine on_scene_tree_shown(data)
        class(*),optional,intent(inout) :: data

        select type(s=>data)
        type is(studio_t)
            if(s%updating.or.s%applying_selection)return
            if(s%selection%count()>1)call sync_selection_rows(s)
        end select
    end subroutine on_scene_tree_shown

    subroutine build_scene_search(layout,s)
        type(QVBoxLayout),intent(inout)::layout
        type(studio_t),intent(inout),target::s
        type(QWidget)::bar
        type(QHBoxLayout)::row
        type(QMenu)::menu
        type(QActionGroup)::choices
        type(QAction)::exit_action
        integer::i
        character(15),parameter::labels(9)=[character(15):: &
            'All objects','Geometry','Multipatches','Meshes','Hidden','Needs update','Curves','Surfaces','Volumes']
        integer,parameter::menu_order(9)=[1,2,7,8,9,3,4,5,6]

        bar=QWidget(s%panels(1))
        call bar%setObjectName('studioSceneSearchBar')
        row=QHBoxLayout(bar)
        call row%setContentsMargins(panel_inset,6,panel_inset,4)
        call row%setSpacing(5)
        associate(view=>s%widgets%project_browser)
            view%search=QLineEdit(parent=bar)
            call view%search%setObjectName('studioSceneSearch')
            call view%search%setPlaceholderText('Find in scene')
            call view%search%setAccessibleName('Find in scene')
            call set_status_hint(view%search,'Find objects by name · Ctrl+F')
            call view%search%setClearButtonEnabled(.true.)
            call view%search%setFixedHeight(29)
            call view%search%textChanged%connect(on_scene_search,s)
            call row%addWidget(view%search,1)
            view%filter_button=QToolButton(bar)
            call view%filter_button%setObjectName('studioSceneFilterButton')
            call view%filter_button%setIcon(line_icon(icon_scene_filter))
            call view%filter_button%setIconSize(19,19)
            call view%filter_button%setFixedSize(31,29)
            call view%filter_button%setCheckable(.true.)
            call view%filter_button%setAccessibleName('Filter scene objects')
            call set_status_hint(view%filter_button,'Filter scene objects')
            menu=QMenu('Filter scene objects',view%filter_button)
            call register_status_menu(menu)
            choices=QActionGroup(menu)
            call choices%setExclusive(.true.)
            do i=1,size(labels)
                view%filters(i)=QAction(trim(labels(i)),menu)
                call view%filters(i)%setObjectName('studioSceneFilter'//integer_text(i-1))
                call view%filters(i)%setCheckable(.true.)
                call choices%addAction(view%filters(i))
            end do
            do i=1,size(menu_order)
                if(i==2.or.i==8)call menu%addSeparator()
                call menu%addAction(view%filters(menu_order(i)))
            end do
            call view%filters(1)%setChecked(.true.)
            call choices%triggered%connect(on_scene_filter,s)
            call view%filter_button%setMenu(menu)
            call view%filter_button%setPopupMode(QToolButton_InstantPopup)
            call row%addWidget(view%filter_button)
            call layout%addWidget(bar)

            view%exit_isolation=QToolButton(s%panels(1))
            call view%exit_isolation%setObjectName('studioSceneExitIsolation')
            call make_command(s%panels(1),'Exit isolation','',s,scene_exit_isolation_command,icon_restore,exit_action)
            call view%exit_isolation%setDefaultAction(exit_action)
            call view%exit_isolation%setToolButtonStyle(Qt_ToolButtonTextBesideIcon)
            call view%exit_isolation%setAccessibleName('Exit isolation')
            call set_status_hint(view%exit_isolation,'Restore the scene visibility before isolation')
            call view%exit_isolation%setFixedHeight(28)
            call layout%addWidget(view%exit_isolation)
            call view%exit_isolation%hide()
        end associate
    end subroutine build_scene_search

    subroutine build_scene_empty(layout,s)
        type(QVBoxLayout),intent(inout)::layout
        type(studio_t),intent(inout),target::s
        type(QVBoxLayout)::content

        associate(view=>s%widgets%project_browser)
            view%empty_state=QWidget(s%panels(1))
            call view%empty_state%setObjectName('studioSceneEmpty')
            content=QVBoxLayout(view%empty_state)
            call content%setContentsMargins(24,12,24,12)
            call content%setSpacing(7)
            call content%addStretch()
            view%empty_title=QLabel('No geometry yet',view%empty_state)
            call view%empty_title%setObjectName('studioSceneEmptyTitle')
            call view%empty_title%setAlignment(Qt_AlignCenter)
            call content%addWidget(view%empty_title)
            view%empty_clear=QPushButton('Clear filters',view%empty_state)
            call view%empty_clear%setObjectName('studioSceneClearFilters')
            call view%empty_clear%clicked%connect(clear_scene_filters,s)
            call content%addWidget(view%empty_clear)
            call content%addStretch()
            call layout%addWidget(view%empty_state,1)
            call view%empty_state%hide()
        end associate
    end subroutine build_scene_empty

    subroutine on_scene_search(text,data)
        character(*),intent(in)::text
        class(*),intent(inout),optional::data

        select type(s=>data)
        type is(studio_t)
            if(s%widgets%project_browser%changing_filter)return
            s%widgets%project_browser%search_text=text
            call sync_scene_filter_ui(s)
        end select
    end subroutine on_scene_search

    subroutine on_scene_filter(index,data)
        integer,intent(in)::index
        class(*),intent(inout),optional::data

        select type(s=>data)
        type is(studio_t)
            if(s%widgets%project_browser%changing_filter)return
            if(index<0.or.index>=size(s%widgets%project_browser%filters))return
            s%widgets%project_browser%filter_mode=index
            call sync_scene_filter_ui(s)
        end select
    end subroutine on_scene_filter

    subroutine clear_scene_filters(data)
        class(*),intent(inout),optional::data

        select type(s=>data)
        type is(studio_t)
            associate(view=>s%widgets%project_browser)
                view%changing_filter=.true.
                call view%search%clear()
                call view%filters(1)%setChecked(.true.)
                view%filter_mode=0
                view%search_text=''
                view%changing_filter=.false.
            end associate
            call sync_scene_filter_ui(s)
            call s%widgets%project_browser%search%setFocus()
        end select
    end subroutine clear_scene_filters

    subroutine sync_scene_filter_ui(s)
        type(studio_t),intent(inout)::s
        logical::was_updating

        was_updating=s%updating
        s%updating=.true.
        call apply_project_filter(s%widgets%project_browser)
        call sync_selection_rows(s)
        s%updating=was_updating
    end subroutine sync_scene_filter_ui

    subroutine build_domain(layout,s)
        type(QVBoxLayout),intent(inout)::layout
        type(studio_t),intent(inout),target::s
        type(QHBoxLayout)::row
        type(QVBoxLayout)::groups_layout
        type(QWidget)::display_row,knot_frame
        type(QHeaderView)::knot_header,knot_rows
        type(QLabel)::dash
        character(len=*),parameter::axes='UVW'
        integer::i

        row=QHBoxLayout()
        call row%setContentsMargins(panel_inset,6,panel_inset,5)
        call row%setSpacing(3)
        s%widgets%domain_probe_button=QPushButton('Probe')
        s%widgets%domain_knots_button=QPushButton('Knots')
        call s%widgets%domain_probe_button%setObjectName('axisTab')
        call s%widgets%domain_knots_button%setObjectName('axisTab')
        call s%widgets%domain_probe_button%setCheckable(.true.)
        call s%widgets%domain_knots_button%setCheckable(.true.)
        call set_status_hint(s%widgets%domain_probe_button,'Move the parameter probe')
        call set_status_hint(s%widgets%domain_knots_button,'Edit knots · Hold Shift temporarily')
        call connect_button(s%widgets%domain_probe_button,s,domain_probe_command)
        call connect_button(s%widgets%domain_knots_button,s,90)
        call row%addWidget(s%widgets%domain_probe_button)
        call row%addWidget(s%widgets%domain_knots_button)
        call row%addStretch()
        do i=1,3
            s%knot_buttons(i)=QPushButton(axes(i:i))
            call s%knot_buttons(i)%setObjectName('axisTab')
            call s%knot_buttons(i)%setProperty('parameterAxis',axes(i:i))
            call s%knot_buttons(i)%setCheckable(.true.)
            call set_status_hint(s%knot_buttons(i),'Activate parameter axis '//axes(i:i))
            call s%knot_buttons(i)%setAccessibleName('Parameter axis '//axes(i:i))
            call connect_button(s%knot_buttons(i),s,39+i)
            call row%addWidget(s%knot_buttons(i))
        end do
        call layout%addLayout(row)

        row=QHBoxLayout()
        call row%setContentsMargins(panel_inset,0,panel_inset,6)
        call row%setSpacing(5)
        s%widgets%interval_label=QLabel('U range')
        call s%widgets%interval_label%setObjectName('muted')
        call row%addWidget(s%widgets%interval_label)
        s%widgets%interval_lower=QLineEdit()
        s%widgets%interval_upper=QLineEdit()
        call s%widgets%interval_lower%setObjectName('studioDomainLower')
        call s%widgets%interval_upper%setObjectName('studioDomainUpper')
        call s%widgets%interval_lower%setAccessibleName('Lower parameter bound')
        call s%widgets%interval_upper%setAccessibleName('Upper parameter bound')
        call s%widgets%interval_lower%setMaxLength(128)
        call s%widgets%interval_upper%setMaxLength(128)
        call set_status_hint(s%widgets%interval_lower,'Lower bound · Enter applies')
        call set_status_hint(s%widgets%interval_upper,'Upper bound · Enter applies')
        call s%widgets%interval_lower%returnPressed%connect(on_interval_apply,s%callback)
        call s%widgets%interval_upper%returnPressed%connect(on_interval_apply,s%callback)
        call row%addWidget(s%widgets%interval_lower,1)
        dash=QLabel('–')
        call row%addWidget(dash)
        call row%addWidget(s%widgets%interval_upper,1)
        call domain_button(row,s%widgets%interval_apply,s,apply_interval_command,35,'DomainApplyInterval','Apply parameter bounds')
        call layout%addLayout(row)
        s%widgets%interval_validator=QRegularExpressionValidator(parameter_number_pattern,s%window)
        s%widgets%interval_context=0
        s%widgets%interval_revision=-1_int64

        display_row=QWidget(); call display_row%setObjectName('studioPlotControls')
        row=QHBoxLayout(display_row)
        call row%setContentsMargins(panel_inset,0,panel_inset,6)
        call row%setSpacing(4)
        call build_domain_overlays(row,display_row,s)
        call row%addStretch()
        s%widgets%domain_refine_button=QPushButton('Refine…')
        call s%widgets%domain_refine_button%setObjectName('studioRefinePatch')
        call s%widgets%domain_refine_button%setIcon(line_icon(64))
        call s%widgets%domain_refine_button%setIconSize(17,17)
        call set_status_hint(s%widgets%domain_refine_button,'Subdivide spans and elevate degree with one Undo step')
        call connect_button(s%widgets%domain_refine_button,s,refine_command)
        call row%addWidget(s%widgets%domain_refine_button)
        call layout%addWidget(display_row)

        s%domain=QtfWidget()
        call s%domain%setMinimumSize(200,140)
        call s%domain%setAccessibleName('Interactive parameter space')
        call s%domain%setMouseTracking(.true.)
        call s%domain%setFocusPolicy(Qt_StrongFocus)
        call s%domain%setObjectName('domainCanvas')
        call layout%addWidget(s%domain,1)

        s%widgets%domain_knot_tools=QWidget()
        call s%widgets%domain_knot_tools%setObjectName('studioDomainKnotTools')
        row=QHBoxLayout(s%widgets%domain_knot_tools)
        call row%setContentsMargins(panel_inset,3,panel_inset,4)
        call row%setSpacing(4)
        call domain_button(row,s%widgets%domain_knot_buttons(1),s,domain_select_command,18,'DomainSelectKnot','Select or drag knots')
        call domain_button(row,s%widgets%domain_knot_buttons(2),s,domain_insert_command,30,'DomainInsertKnot','Click a ruler gap to insert')
        call domain_button(row,s%widgets%domain_knot_buttons(3),s,domain_remove_command,36,'DomainRemoveKnot','Click an interior knot to remove')
        do i=1,3
            call s%widgets%domain_knot_buttons(i)%setCheckable(.true.)
        end do
        call row%addStretch()
        call domain_button(row,s%widgets%domain_groups_button,s,domain_details_command,67,'DomainGroupsButton','Show exact knot groups')
        call s%widgets%domain_groups_button%setCheckable(.true.)
        call domain_button(row,s%widgets%insert_knot_button,s,insert_knot_command,65,'InsertKnotButton','Insert at an exact value')
        call domain_button(row,s%widgets%remove_knot_button,s,remove_knot_command,66,'RemoveKnotButton','Remove at an exact value')
        call domain_button(row,s%widgets%domain_values_button,s,edit_knot_values_command,68,'DomainKnotValues','Edit exact knot values')
        call layout%addWidget(s%widgets%domain_knot_tools)

        knot_frame=QWidget()
        s%widgets%domain_groups=knot_frame
        groups_layout=QVBoxLayout(knot_frame)
        call groups_layout%setContentsMargins(panel_inset,0,panel_inset,4)
        s%knot_table=QTableWidget(0,3)
        call s%knot_table%setObjectName('knotTable')
        call s%knot_table%setVerticalHeaderVisible(.false.)
        call s%knot_table%setWordWrap(.false.)
        call s%knot_table%setAlternatingRowColors(.true.)
        call s%knot_table%setMouseTracking(.true.)
        knot_rows=s%knot_table%verticalHeader()
        call knot_rows%setSectionResizeMode(QHeaderView_Fixed)
        knot_header=s%knot_table%horizontalHeader()
        call knot_header%setSectionResizeMode(0,QHeaderView_Fixed)
        call knot_header%setSectionResizeMode(1,QHeaderView_Stretch)
        call knot_header%setSectionResizeMode(2,QHeaderView_Fixed)
        call s%knot_table%setProperty('horizontalScrollBarPolicy',Qt_ScrollBarAlwaysOff)
        call s%knot_table%setAccessibleName('Grouped knots of the active parameter axis')
        call s%knot_table%setAccessibleDescription('Indices, knot value and multiplicity for each group.')
        call s%knot_table%setSelectionMode(QAbstractItemView_SingleSelection)
        call s%knot_table%setSelectionBehavior(QAbstractItemView_SelectRows)
        call s%knot_table%setEditTriggers(QAbstractItemView_NoEditTriggers)
        call s%knot_table%cellDoubleClicked%connect(on_knot_double_click,s%callback)
        call s%knot_table%currentCellChanged%connect(on_knot_table_selection,s)
        call groups_layout%addWidget(s%knot_table)
        call layout%addWidget(s%widgets%domain_groups)
        call s%widgets%domain_groups%hide()
        call s%widgets%domain_knot_tools%hide()

    end subroutine build_domain

    subroutine build_inspector(layout,s)
        type(QVBoxLayout),intent(inout)::layout
        type(studio_t),intent(inout),target::s

        call build_inspector_widgets(layout,[s%u,s%v,s%w],s%inspector,s%probe_u,s%probe_v,s%probe_w, &
            s%probe_label,s%diagnostic_label)
        call connect_button(s%inspector%headers(1),s,inspector_section_command_base+1)
        call connect_notification(s%probe_u%valueChanged,on_probe,s)
        call connect_notification(s%probe_v%valueChanged,on_probe,s)
        call connect_notification(s%probe_w%valueChanged,on_probe,s)
        call connect_button(s%inspector%reset_probe,s,reset_probe_command)
        call connect_button(s%inspector%edit_control,s,edit_controls_command)
        call connect_button(s%inspector%headers(2),s,inspector_section_command_base+2)
        call connect_button(s%inspector%repair_diagnostic,s,diagnose_with_ai_command)
        call s%inspector%replace_link_source%clicked%connect(on_replace_link_sources,s%callback)
        call s%inspector%detach_link%clicked%connect(on_detach_link,s%callback)
        call s%inspector%find_problems%clicked%connect(on_find_problems,s%callback)
        call s%inspector%trace_links%clicked%connect(on_trace_links,s%callback)
    end subroutine build_inspector

    subroutine on_trace_links(data)
        use studio_single_patch, only: single_patch_lineage
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s
        integer,parameter :: capacity=24
        type(studio_link_row) :: rows(capacity)
        type(selection_target_t) :: target
        character(180) :: labels(capacity+2)
        character(:),allocatable :: choice,role,name
        integer :: i,offset,used,total,n,next,previous
        integer(int64) :: rev,stamp
        logical :: accepted

        s=>callback_workspace(data)
        if(.not.associated(s))return
        if(s%dragging.or.s%control_dragging.or.s%updating.or.s%selection%count()>1)return
        if(allocated(s%construction).or.allocated(s%deformation%draft))then
            call s%status%showMessage('Apply or discard the current preview first.',5000)
            return
        end if
        target=primary_workspace_target(s)
        if(target%category/=selection_patch)return
        offset=0
        rev=s%document%document_revision
        stamp=document_undo_stamp(s%document)
        do
            call scan_patch_links(s%document,target%rank,target%id,offset,rows,total,used)
            if(total==0)then
                call s%status%showMessage('This patch has no linked construction sources or results.',5000)
                return
            end if
            do i=1,used
                role='Used by'
                if(rows(i)%source)role='Source'
                name=rows(i)%name
                if(rows(i)%target%id==0)name='Profile slot '//integer_text(rows(i)%slot)
                labels(i)=integer_text(offset+i)//'. '//role//' · '//name//' · '//link_operation_label(rows(i)%operation)
                if(rows(i)%state/=linked_current)labels(i)=trim(labels(i))//' ('//link_state_label(rows(i)%state)//')'
                if(allocated(rows(i)%blocker_name))labels(i)=trim(labels(i))//' · Check source '// &
                    integer_text(rows(i)%blocker_slot)//' of '//rows(i)%blocker_name
            end do
            n=used
            previous=0
            next=0
            if(offset>0)then
                n=n+1
                previous=n
                labels(n)='Previous page'
            end if
            if(offset+used<total)then
                n=n+1
                next=n
                labels(n)='Next page'
            end if
            choice=QInputDialog_getItem('Trace links','Choose a source or a result to inspect',labels(:n), &
                editable=.false.,ok=accepted,parent=s%window)
            if(.not.accepted)return
            if(s%document%document_revision/=rev.or.document_undo_stamp(s%document)/=stamp)then
                call s%status%showMessage('The project changed. Trace links again.',5000)
                return
            end if
            i=findloc(labels(:n),choice,dim=1)
            if(i==0)return
            if(i==previous)then
                offset=max(0,offset-capacity)
                cycle
            end if
            if(i==next)then
                offset=offset+used
                cycle
            end if
            associate(row=>rows(i))
                if(row%target%id==0)then
                    call s%status%showMessage('That profile is unavailable. Use Replace source on the linked result.',6500)
                    return
                end if
                if(single_patch_lineage(s%document%patches,row%target%rank,row%target%id)/=row%lineage)then
                    call s%status%showMessage('The linked object changed. Trace links again.',5000)
                    return
                end if
                call select_patch(s,row%target%rank,row%target%id,reveal=.false.)
                if(row%source)then
                    call s%status%showMessage('Selected the recorded source of this '//link_operation_label(row%operation),5000)
                else
                    call s%status%showMessage('Selected the result that uses this profile.',5000)
                end if
            end associate
            return
        end do
    end subroutine on_trace_links

    subroutine on_find_problems(data)
        use studio_problem_navigation, only: focus_problem_interface
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s
        integer,parameter :: capacity=24
        type(studio_problem_t) :: rows(capacity)
        character(180) :: labels(capacity+2)
        character(:),allocatable :: choice,error
        integer :: i,offset,used,total,n,next,previous,count_after,used_after
        type(studio_problem_t) :: scratch(0)
        integer(int64) :: rev,stamp,report,confirmed
        logical :: accepted,framed

        s=>callback_workspace(data)
        if(.not.associated(s))return
        if(s%dragging.or.s%control_dragging.or.s%updating)return
        offset=0
        rev=s%document%document_revision
        stamp=document_undo_stamp(s%document)
        do
            call scan_studio_problems(s%document,offset,rows,total,used,report)
            if(total==0)then
                call s%status%showMessage('No broken links, stale meshes or known assembly problems.',6000)
                return
            end if
            do i=1,used
                if(rows(i)%code=='assembly_check_needed')then
                    labels(i)=integer_text(offset+i)//'. Validate '//rows(i)%name
                else
                    labels(i)=integer_text(offset+i)//'. '//rows(i)%name//' · '//rows(i)%detail
                end if
            end do
            n=used
            previous=0
            next=0
            if(offset>0)then
                n=n+1
                previous=n
                labels(n)='Previous page'
            end if
            if(offset+used<total)then
                n=n+1
                next=n
                labels(n)='Next page'
            end if
            choice=QInputDialog_getItem('Find problems','Choose a problem to inspect',labels(:n), &
                editable=.false.,ok=accepted,parent=s%window)
            if(.not.accepted)return
            if(s%document%document_revision/=rev.or.document_undo_stamp(s%document)/=stamp)then
                call s%status%showMessage('The project changed. Run Find problems again.',5000)
                return
            end if
            call scan_studio_problems(s%document,0,scratch,count_after,used_after,confirmed)
            if(total/=count_after.or.report/=confirmed)then
                call s%status%showMessage('The problem list changed. Run Find problems again.',5000)
                return
            end if
            i=findloc(labels(:n),choice,dim=1)
            if(i==0)return
            if(i==previous)then
                offset=max(0,offset-capacity)
                cycle
            end if
            if(i==next)then
                offset=offset+used
                cycle
            end if
            associate(target=>rows(i)%target)
                select case(target%category)
                case(selection_patch)
                    call select_patch(s,target%rank,target%id,reveal=.false.)
                case(selection_assembly)
                    if(rows(i)%interface>0.and.all(rows(i)%boundaries%id>0))then
                        call focus_problem_interface(s,target%id,rows(i)%interface,error,framed,detail=rows(i)%detail)
                        if(len(error)>0)call s%status%showMessage(error,5500)
                        return
                    end if
                    call select_multipatch_group(s,target%id,reveal=.false.)
                    if(rows(i)%code=='assembly_check_needed')then
                        associate(validation=>s%document%multipatches%groups(target%id)%validation)
                            if(validation%valid)then
                                call s%status%showMessage('Assembly validation passed.',5000)
                            else if(allocated(validation%message))then
                                call s%status%showMessage(validation%message,9000)
                            end if
                        end associate
                        return
                    end if
                case(selection_mesh)
                    call select_project_mesh(s,target%id)
                case default
                    return
                end select
            end associate
            call s%status%showMessage(rows(i)%detail,9000)
            return
        end do
    end subroutine on_find_problems

    subroutine on_detach_link(data)
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s
        type(selection_target_t) :: target
        type(construction_draft),allocatable :: draft
        character(:),allocatable :: error

        s=>callback_workspace(data)
        if(.not.associated(s))return
        if(s%dragging.or.s%control_dragging.or.s%updating.or.s%curve_sketch%active)return
        if(allocated(s%construction).or.allocated(s%deformation%draft))then
            call s%status%showMessage('Apply or discard the current preview first.',5000)
            return
        end if
        if(s%selection%count()>1.or.s%selected_multipatch>0.or.s%selected_mesh>0)return
        target=primary_workspace_target(s)
        if(target%category/=selection_patch)return
        call prepare_detach_draft(s%document,target%rank,target%id,draft,error)
        if(len(error)>0)then
            call s%status%showMessage(error,5500)
            return
        end if
        call display_construction_draft(s,draft)
        call s%construction_apply%setFocus()
        call s%status%showMessage('Make independent stops automatic source updates. Shape, mesh and joins stay.',8000)
    end subroutine on_detach_link

    subroutine on_replace_link_sources(data)
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s
        type(selection_target_t) :: target
        type(selection_target_t),allocatable :: replacements(:)
        type(construction_draft),allocatable :: draft
        integer,allocatable :: slots(:)
        integer(int64) :: revision,stamp
        character(:),allocatable :: error

        s=>callback_workspace(data)
        if(.not.associated(s))return
        if(s%dragging.or.s%control_dragging.or.s%updating)return
        if(allocated(s%construction).or.allocated(s%deformation%draft))then
            call s%status%showMessage('Apply or discard the current preview first.',5000)
            return
        end if
        if(s%selection%count()>1.or.s%selected_multipatch>0.or.s%selected_mesh>0)return
        target=primary_workspace_target(s)
        revision=s%document%document_revision
        stamp=document_undo_stamp(s%document)
        call choose_link_replacements(s%window,s%document,target,slots,replacements)
        if(.not.allocated(replacements))return
        if(s%document%document_revision/=revision.or.document_undo_stamp(s%document)/=stamp)then
            call s%status%showMessage('The project changed. Choose replacements again.',5000)
            return
        end if
        if(allocated(s%construction).or.allocated(s%deformation%draft))return
        call prepare_repair_draft(s%document,target%rank,target%id,slots,replacements,draft,error)
        if(len(error)>0)then
            call s%status%showMessage(error,7000)
            return
        end if
        call display_construction_draft(s,draft)
        call s%construction_apply%setFocus()
        call s%status%showMessage('Review the proposed shape, then Apply or Discard.',6000)
    end subroutine on_replace_link_sources

    subroutine menu_action(menu,text,shortcut,s,command,icon_kind,menu_item)
        type(QMenu),intent(inout)::menu
        character(len=*),intent(in)::text,shortcut
        type(studio_t),intent(inout),target::s
        integer,intent(in)::command,icon_kind
        type(QAction),intent(out),optional::menu_item
        type(QAction)::action
        call make_command(menu,text,shortcut,s,command,icon_kind,action)
        call menu%addAction(action)
        if(present(menu_item))menu_item=action
    end subroutine menu_action

    subroutine make_command(parent,text,shortcut,s,command,icon_kind,action)
        class(QObject),intent(in)::parent
        character(*),intent(in)::text,shortcut
        type(studio_t),intent(inout),target::s
        integer,intent(in)::command,icon_kind
        type(QAction),intent(out)::action

        associate(visual=>command_visual(command,text,icon_kind))
            action=QAction(visual%caption,parent)
            call set_status_hint(action,studio_command_tooltip(command,visual%caption,shortcut))
            if(visual%glyph>0)call action%setIcon(line_icon(visual%glyph))
        end associate
        if(len_trim(shortcut)>0)then
            call action%setShortcut(shortcut)
            select case(command)
            case(new_project_command,open_project_command,import_iges_command,find_command,canvas_command, &
                 close_project_tab_command,fullscreen_command)
                call s%window%addAction(action)
            case default
                call s%surface%addAction(action)
            end select
        end if
        if(command==edit_controls_command)s%widgets%edit_controls_action=action
        if(command==undo_patch_command)s%widgets%undo_patch_action=action
        if(command==insert_knot_command)s%widgets%insert_knot_action=action
        if(command==remove_knot_command)s%widgets%remove_knot_action=action
        if(command==elevate_degree_command)s%widgets%elevate_degree_action=action
        if(command==reduce_degree_command)s%widgets%reduce_degree_action=action
        if(command==edit_knot_values_command)then
            s%widgets%edit_knot_values_action=action
            call action%setObjectName('studioEditKnotValuesAction')
        end if
        if(command==edit_interval_command)s%widgets%edit_interval_action=action
        select case(command)
        case(transform_command)
            s%widgets%transform_action=action
        case(color_command)
            s%widgets%material_color_action=action
        case(translucent_command)
            s%widgets%translucent_action=action
            call action%setCheckable(.true.)
        case(export_iges_command)
            s%widgets%export_iges_action=action
        case(export_vtk_command)
            s%widgets%export_vtk_action=action
        case(canvas_command)
            s%widgets%canvas_action=action
            call action%setCheckable(.true.)
        case(snap_off_command:snap_closest_command)
            s%widgets%snap_mode_actions(command-snap_off_command+1)=action
            call action%setObjectName('studioSnapMode'//integer_text(command-snap_off_command))
            call action%setCheckable(.true.)
        case(pick_mode_base:pick_mode_base+3,pick_controls_command,pick_multipatch_command)
            s%widgets%pick_actions(pick_action_index(command))=action
            call action%setCheckable(.true.)
        case default
            continue
        end select
        if(command>=edit_multipatch_command.and.command<=remove_multipatch_command) then
          s%widgets%multipatch_actions(command-edit_multipatch_command+1)=action
        end if
        if(command>=select_curve_command.and.command<=select_volume_command)then
            s%widgets%entity_menu_actions(command-select_curve_command+1)=action
        end if
        if(command==0)then
            call action%setEnabled(.false.)
            call set_status_hint(action,studio_tooltip(text,'Planned for a later ForCAD Studio release.'))
        else
            call register_action(s,command)
            call action%triggered%connect(on_action,s%action_bindings(s%action_count))
        end if
    end subroutine make_command

    module procedure sync_controls
        logical::was_updating
        integer::i,preset
        was_updating=s%updating; s%updating=.true.
        preset=0
        if(s%viewport_style==viewport_shaded.and.s%geometry_edges)preset=display_style(s%layers)
        call sync_viewport_style(s)
        if(.not.s%visual_layers(1)%isNull())then
            call s%visual_layers(1)%setChecked(s%geometry_layer_on.and..not.s%mesh_only)
            call s%visual_layers(2)%setChecked(s%physical_knots.and..not.s%mesh_only)
            call s%visual_layers(2)%setEnabled(.not.s%mesh_only)
            call s%visual_layers(3)%setChecked(any(s%layers(3:4)).and..not.s%mesh_only)
            call s%visual_layers(4)%setChecked(s%mesh_layer_on)
        end if
        call s%probe_u%setValue(s%u); call s%probe_v%setValue(s%v); call s%probe_w%setValue(s%w)
        do i=1,size(s%viewport_layers)
            call s%viewport_layers(i)%setChecked(s%layers(i))
        end do
        do i=1,5
            call s%domain_overlays(i)%setChecked(s%domain_layers(i))
        end do
        call s%basis_buttons(1)%setChecked(.not.s%basis_derivative)
        call s%basis_buttons(2)%setChecked(s%basis_derivative)
        do i=1,size(s%knot_buttons)
            call s%knot_buttons(i)%setChecked(i==s%knot_axis)
        end do
        do i=1,size(s%viewport_presets)
            call s%viewport_presets(i)%setChecked(i==preset)
        end do
        call s%basis_options(1)%setChecked(s%basis_legend)
        call s%basis_options(2)%setChecked(s%basis_probe_guide)
        call s%viewport_grid%setChecked(s%world_grid)
        call sync_quality_controls(s)
        call sync_transform_controls(s)
        call s%toolbar_actions(11)%setChecked(s%layers(1))
        call s%toolbar_actions(12)%setChecked(s%layers(2))
        call s%toolbar_actions(15)%setChecked(s%domain_layers(1))
        call s%toolbar_actions(16)%setChecked(s%layers(3))
        call s%toolbar_actions(17)%setChecked(s%domain_layers(4))
        call sync_parameter_panels(s)
        call s%widgets%domain_probe_button%setChecked(.not.s%domain_edit_knots)
        call s%widgets%domain_knots_button%setChecked(s%domain_edit_knots)
        call s%widgets%domain_groups_button%setChecked(s%domain_knot_details)
        if(s%domain_knot_tool==knot_remove_tool)then
            if(.not.can_remove_knot(s))s%domain_knot_tool=knot_select_tool
        end if
        do i=1,3
            call s%widgets%domain_knot_buttons(i)%setChecked(i-1==s%domain_knot_tool)
        end do
        call s%widgets%domain_knot_tools%setVisible(s%domain_edit_knots)
        call s%widgets%domain_groups%setVisible(s%domain_edit_knots.and.s%domain_knot_details)
        call s%widgets%project_inspect_action%setEnabled(s%selected_multipatch==0.and.s%live_scene%valid)
        call s%widgets%canvas_action%setChecked(s%canvas_only)
        call sync_snap_controls(s)
        call sync_selection_filter(s)
        call sync_viewport_orientation(s)
        s%updating=was_updating
        call refresh_workspace_status(s)
    end procedure sync_controls

    integer function display_style(layers) result(index)
        logical,intent(in)::layers(viewport_layer_count)
        integer::i

        index=0
        do i=1,size(display_layer_presets,2)
            if(.not.all(layers.eqv.display_layer_presets(:,i)))cycle
            index=i
            return
        end do
    end function display_style

    subroutine register_action(s,command)
        type(studio_t),intent(inout),target::s
        integer,intent(in)::command
        s%action_count=s%action_count+1
        if(s%action_count>size(s%action_bindings))error stop 'Too many UI actions'
        s%action_bindings(s%action_count)%state=>s; s%action_bindings(s%action_count)%command=command
    end subroutine register_action

    subroutine connect_button(button,s,command)
        class(QAbstractButton),intent(inout)::button
        type(studio_t),intent(inout),target::s
        integer,intent(in)::command
        call register_action(s,command)
        call button%clicked%connect(on_action,s%action_bindings(s%action_count))
    end subroutine connect_button

    subroutine on_viewport_delete(data)
        class(*),intent(inout),optional::data
        select type(s=>data)
        type is(studio_t)
            if(s%dragging.or.s%updating)return
            if(s%widgets%project_remove_action%isEnabled())call s%widgets%project_remove_action%trigger()
        end select
    end subroutine on_viewport_delete

    subroutine on_action(data)
        class(*),intent(inout),optional::data
        select type(context=>data)
        type is(studio_action_binding_t)
            call invoke_command(context%state,context%command)
        end select
    end subroutine on_action

    module procedure restore_workspace_layout
        integer::i,panel
        logical :: visible

        s%focused_surface=s%selected_multipatch>0
        s%saved_panels=.false.
        s%saved_panels(workspace_panels)=.true.
        do i=1,size(workspace_panels)
            panel=workspace_panels(i)
            visible=panel<5.or..not.s%focused_surface
            call set_panel_visibility(s,panel,visible)
        end do
        call s%columns%setSizes([264,1041,342]); call s%center_rows%setSizes([488,293])
        s%normal_columns=s%columns%sizes(); s%normal_center=s%center_rows%sizes()
        s%assistant_width=default_assistant_width
        call size_assistant_column(s)
        call position_assistant_overlay(s)
        call sync_project_column(s)
    end procedure restore_workspace_layout

    module procedure leave_viewport_focus
        integer::i,panel
        s%focused_surface=.false.
        do i=1,size(workspace_panels)
            panel=workspace_panels(i)
            call set_panel_visibility(s,panel,s%saved_panels(panel))
        end do
        call s%columns%setSizes(s%normal_columns); call s%center_rows%setSizes(s%normal_center)
        call sync_project_column(s)
    end procedure leave_viewport_focus

    module procedure toggle_canvas

        if(.not.s%canvas_only)then
            s%before_canvas_focus=s%focused_surface
            s%before_canvas_project=s%panels(1)%isVisible()
            s%before_canvas_ai=studio_assistant_is_visible(s)
            if(.not.s%focused_surface)call invoke_command(s,toggle_parameter_panels_command)
            s%canvas_only=.true.
            call s%command_ribbon%hide()
            call s%widgets%leave_canvas_button%hide()
            call set_panel_visibility(s,1,.false.)
            call hide_studio_assistant(s)
        else
            s%canvas_only=.false.
            call s%command_ribbon%show()
            call s%widgets%leave_canvas_button%hide()
            if(.not.s%before_canvas_focus.and.s%selected_multipatch==0)call invoke_command(s,toggle_parameter_panels_command)
            call set_panel_visibility(s,1,s%before_canvas_project)
            if(s%before_canvas_ai)call invoke_command(s,show_assistant_command)
        end if
        call sync_project_column(s)
        call s%widgets%find_command_button%show()
        call sync_canvas_actions(s)
        call s%surface%setFocus()
    end procedure toggle_canvas

    module procedure set_panel_visibility
        logical :: in_left_column

        in_left_column=index==1
        if(in_left_column.and.visible.and..not.s%canvas_only)call s%left_column%show()
        if(visible.and.(index==5.or.index==6).and..not.s%canvas_only)s%focused_surface=.false.
        call s%panels(index)%setVisible(visible)
        if(index==6)call s%lower_row%setVisible(visible)
        if(index==4)call s%panel_actions(index)%setChecked(visible)
        if(index==8)s%widgets%inspector_requested=visible
        if(in_left_column)call sync_project_column(s)
    end procedure set_panel_visibility

    module procedure sync_project_column

        if(s%canvas_only)then
            call s%left_column%hide()
        else if(s%workspace%isVisible())then
            call s%left_column%setVisible(s%panels(1)%isVisible())
        end if
    end procedure sync_project_column
end submodule studio_ui_layout
