submodule(forcad_studio_ui) forcad_studio_ui_layout
    use forcad_render, only: camera_t => camera
    use forcad_studio_view_controls, only: build_view_options
    use forcad_studio_commands, only: snap_options_command, edit_dimension_command, frame_create_command, frame_normal_command, &
        patch_ribbon_tab, multipatch_ribbon_tab, mesh_ribbon_tab
    use forcad_studio_canvas_controls, only: build_control_fields
    use forcad_studio_create_patch, only: build_copy_bar
    use forcad_studio_boundary_controls, only: build_fill_bar,prepare_boundary_fill,close_fill
    use forcad_studio_join_controls, only: build_join_bar,select_join,edit_join
    use forcad_studio_ribbon, only: sync_ribbon_density
    use forcad_studio_camera_controls, only: build_camera_bar
    use forcad_studio_quality_controls, only: build_quality_bar
    use forcad_studio_mcp_construction,only: finish_gui_construction
    use forcad_studio_ruler_extract,only: build_ruler_extract,sync_ruler_extract,cancel_ruler_extract
    use forcad_studio_knot_interaction, only: build_knot_inputs,sync_knot_inputs
    use forcad_studio_canvas_create, only: build_construction_bar,construction_current,cancel_canvas_construction
    use forcad_studio_state,only: sync_tool_row
    use forcad_studio_tool_style, only: tool_number,tool_row,exit_transform
    use forcad_studio_icons, only: icon_add_frame, icon_frame_normal, icon_knot_values, icon_select, icon_orbit, pick_icons, &
        icon_snap, icon_exit_canvas, icon_mesh_exterior, icon_mesh_lattice, icon_mesh_layer, icon_probe, icon_domain_panel, &
        icon_basis_panel, icon_scene, icon_isolate, icon_scene_filter, viewport_style_icons, icon_box_selection, &
        icon_lasso_selection, icon_fullscreen, icon_studio, add_studio_brand
    use qt, only: QScrollArea, Qt_ScrollBarAsNeeded, QSizePolicy_Fixed, QAbstractButton, QActionGroup, QButtonGroup, QHeaderView, &
        QHeaderView_Fixed, QHeaderView_Stretch, QPointF, QSlider, QShortcut, QTimer, Qt_FramelessWindowHint, Qt_WidgetShortcut, &
        Qt_WidgetWithChildrenShortcut, Qt_ToolButtonTextUnderIcon, QToolButton_MenuButtonPopup
    use forcad_studio_signals, only: connect_notification
    use forcad_studio_window_frame, only: install_window_frame,layout_window_grips
    use forcad_studio_viewport_deform, only: build_deformation_controls,resize_lattice_fields
    use forcad_studio_live_viewport, only: pick_mesh_cell,transform_gizmo_hint
    use forcad_studio_viewport_transform,only: update_numeric_transform
    use forcad_studio_viewport_camera, only: sync_viewport_orientation,prepare_camera,clear_fit_bounds
    use forcad_studio_viewport_scene, only: pick_selected_control,pick_shared_control,viewport_patch_target
    use forcad_studio_selection_status, only: selection_status_text,mesh_counts_text
    use forcad_studio_status_hints, only: register_status_hints,register_status_menu
    use forcad_studio_status_bar, only: camera_guidance
    use forcad_studio_theme, only: studio_panel_fill,studio_viewport_controls_fill,build_opaque_panel,build_panel_header,style_panel_action
    use forcad_studio_command_registry, only: command_visual
    use forcad_studio_workspace_widgets, only: workspace_action,set_action_icon
    implicit none(type, external)
    integer, parameter :: workspace_side_inset=12, workspace_bottom_inset=10, workspace_gap=8
    integer, parameter :: panel_inset=10
    integer, parameter :: quick_action_label_width=1280, assistant_min_width=318
    character(*), parameter :: center_column_name='studioCenterColumn', inspector_column_name='studioInspectorColumn'
    character(*), parameter :: assistant_space_name='studioAssistantSpace'
    integer, parameter :: viewer_button_width=27, viewport_button_width=34, viewer_button_height=26, viewer_icon_size=18
contains
    subroutine on_fill_clicked(data)
        use fordebug, only: debug
        use forcad_studio_diagnostics, only: show_studio_diagnostic
        use forcad_studio_create_draft, only: construction_draft
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s
        type(construction_draft),allocatable :: draft
        type(debug) :: issue
        character(:),allocatable :: error

        s=>callback_workspace(data)
        if(.not.associated(s))return
        call prepare_boundary_fill(s,draft,error,issue)
        if(issue%has_error())then
            call show_studio_diagnostic(s,issue,6000,'fill')
            return
        end if
        call clear_studio_diagnostic(s,'fill')
        if(allocated(draft).and.len(error)==0)call finish_gui_construction(s,draft,error)
        if(len(error)>0)then
            call s%status%showMessage(error,6000,warning=.true.)
        else if(allocated(draft))then
            call close_fill(s)
        end if
    end subroutine on_fill_clicked

    module procedure build_ui
        type(QWidget) :: root, brand, left, center, right, lower_row
        type(QWidget) :: p, domain_panel, basis_panel, basis_modes
        type(QVBoxLayout) :: root_layout, workspace_layout, left_layout, p_layout, basis_layout
        type(QHBoxLayout) :: brand_layout, center_layout, lower_layout, tabs
        type(QIcon) :: brand_icon
        type(QPushButton) :: button
        type(QAction) :: find_action, fullscreen_action
        type(QShortcut) :: delete_selection
        type(QtfEventFilter) :: window_events, assistant_columns_events, assistant_space_events
        integer :: i
        character(len=16), parameter :: basis_text(2) = [character(len=16) :: 'Basis functions', 'First derivative']

        s%callback%workspace=>s
        call s%document%patches%initialize()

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
        call apply_studio_theme(s%window)
        brand_icon=line_icon(icon_studio)
        call s%window%setWindowIcon(brand_icon)
        call brand_icon%delete()
        call register_status_hints(s%window,on_status_hint,s,s%status)
        root = QWidget(); call root%setObjectName('root')
        root_layout = QVBoxLayout(root)
        call root_layout%setContentsMargins(0,0,0,0); call root_layout%setSpacing(0)
        brand = QWidget(); call brand%setObjectName('brand'); call brand%setFixedHeight(36)
        brand_layout = QHBoxLayout(brand)
        call brand_layout%setContentsMargins(14,0,8,0); call brand_layout%setSpacing(8)
        call add_studio_brand(brand_layout,112,'brandTitle')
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
        call build_tool_strip(s,workspace_layout)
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
        s%widgets%panel_layout_timer=QTimer(s%surface)
        call s%widgets%panel_layout_timer%setSingleShot(.true.)
        call s%widgets%panel_layout_timer%timeout%connect(on_panel_layout_settled,s)
        s%viewport_aperture=QtfWidget()
        call s%viewport_aperture%setObjectName('studioViewportAperture')
        call s%viewport_aperture%setMinimumSize(230,172)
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
        call s%basis_buttons(1)%setIcon(line_icon(23))
        call s%basis_buttons(2)%setIcon(line_icon(91))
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
        call create_panel('Parameter Space',domain_panel,p_layout,s,5)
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
        call s%assistant_columns%setSizePolicy(QSizePolicy_Ignored,QSizePolicy_Ignored)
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
        call s%pages%setSizePolicy(QSizePolicy_Ignored,QSizePolicy_Ignored)
        call s%pages%addWidget(s%workspace)
        call build_project_home(s,connect_button)
        call root_layout%addWidget(s%pages,1)
        call s%window%setCentralWidget(root)
        ! Qt takes the clear icon from the inherited style when enabling the button.
        call s%widgets%project_browser%search%setClearButtonEnabled(.true.)
        call s%parameters%search%setClearButtonEnabled(.true.)
        call s%status%build(s%window,root)
        call install_window_frame(s%frame,s%window,brand,s%project_tabs%bar,s%widgets%maximize_button)
        call s%status%context%clicked%connect(on_status_selection,s%callback)
        call s%status%unit_button%clicked%connect(on_status_units,s%callback)
        call s%status%assistant%clicked%connect(on_status_assistant,s%callback)
        call s%status%cancel_progress%clicked%connect(on_status_cancel,s%callback)
        call set_status_hint(s%status%cancel_progress,'Cancel operation')
        call set_status_hint(s%status%context,'Inspect selection')
        call set_status_hint(s%status%unit_button,'Change project units')
        call set_status_hint(s%status%assistant,'Open Assistant · Ctrl+Shift+A')
        call set_status_hint(s%status%performance,'Frame rate · Last frame time · Viewport cache size')
        call set_status_hint(s%status%messages,'View project messages and warnings')
        call set_status_hint(s%status%close_drawer,'Close Messages · Esc')
        call s%widgets%ribbon_tabs%currentChanged%connect(on_ribbon_tab_changed,s)
        call show_ready(s)
        call refresh_inspector(s)
        call refresh_knot_table(s)
        call connect_canvases(s,control_move=on_control_move,control_selected=on_control_selection, &
            control_open=on_control_open,selection_changed=apply_workspace_selection,transform_committed=on_transform_drag, &
            viewport_context=show_viewport_context,transform_exited=on_transform_exit,region_selected=apply_workspace_selection_batch, &
            inspect_selection=inspect_canvas_selection)
        delete_selection=QShortcut('Del',s%surface)
        call delete_selection%setContext(Qt_WidgetShortcut)
        call delete_selection%setAutoRepeat(.false.)
        call delete_selection%activated%connect(on_viewport_delete,s)
        call connect_knot_interactions(s,on_knot_interaction,domain_knot_fraction,domain_knot_point)
        call select_entity(s,s%entity_kind)
    end procedure build_ui

    module procedure refresh_workspace_status
        character(:),allocatable :: guidance,selection,compact
        integer :: mesh_id

        if(s%mesh_tool%active)then
            if(.not.mesh_sizing_current(s))call close_mesh_sizing(s)
        end if
        if(s%tool%command/=0)then
            if(.not.construction_current(s).or.s%home_active)call cancel_canvas_construction(s)
        end if
        if(allocated(s%construction))then
            if(s%construction%stamp/=document_undo_stamp(s%document))deallocate(s%construction)
        end if
        if(.not.s%dragging)call s%status%setActivity('')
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
                        guidance='Mesh needs update · Mesh → Update stale'
                        if(s%document%mesh_valid(mesh_id))then
                            guidance='Remesh replaces the existing mesh'
                            if(s%selected_mesh==0)guidance='Mesh · '//mesh_counts_text(s%document%meshes(mesh_id))
                        end if
                    end if
                end if
            case default
                continue
            end select
        end if
        if(s%isolation%count()>0)guidance='Isolated · Exit isolation to restore visibility'
        if(.not.s%display%geometry)guidance='Select a visible mesh'
        if(.not.(s%display%geometry.or.s%display%meshes))guidance='Show geometry or meshes'
        if(s%mesh_pick)guidance='Select a visible mesh cell'
        select case(s%area_selection_tool)
        case(area_box)
            guidance='Box · Drag right to enclose or left to cross'
        case(area_lasso)
            guidance='Lasso · Draw around or across objects'
        case default
            continue
        end select
        if(s%transform_mode>0)guidance=transform_gizmo_hint(s)
        if(guidance=='Ready')then
            call set_status_hint(s%viewport_aperture,camera_guidance)
        else
            call set_status_hint(s%viewport_aperture,guidance)
        end if
        call selection_status_text(s,selection,compact)
        call s%status%setContext(selection,project_unit_status(s),guidance,compact)
    end procedure refresh_workspace_status

    subroutine inspect_canvas_selection(s)
        type(studio_t),intent(inout),target :: s

        call invoke_command(s,show_inspector_command)
    end subroutine inspect_canvas_selection

    subroutine on_status_selection(data)
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s

        s=>callback_workspace(data)
        if(.not.associated(s))return
        call inspect_canvas_selection(s)
    end subroutine on_status_selection

    subroutine on_status_units(data)
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s

        s=>callback_workspace(data)
        if(.not.associated(s))return
        call invoke_command(s,units_command)
    end subroutine on_status_units

    subroutine on_status_cancel(data)
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s

        s=>callback_workspace(data)
        if(.not.associated(s))return
        call cancel_workspace_progress(s, s%status%activeProgress())
    end subroutine on_status_cancel

    module procedure cancel_workspace_progress
        use forcad_studio_simulation, only: simulation_action
        use forcad_studio_status_bar, only: progress_simulation
        use forcad_core, only: simulation_issue=>diagnostic
        use forcad_studio_status_bar,only: progress_trace,progress_texture,progress_mesh,progress_assistant,progress_lights,progress_project
        use forcad_studio_progressive,only: stop_output
        use forcad_studio_ai,only: cancel_studio_assistant

        type(simulation_issue) :: issue

        select case(source)
        case(progress_simulation)
            call simulation_action(s,'stop',issue)
        case(progress_project)
            if(associated(s%study_worker))call s%study_worker%requestInterruption()
        case(progress_trace)
            call stop_output(s)
        case(progress_lights)
            if(associated(s%display_cache%rays))call s%display_cache%ray_worker%requestInterruption()
        case(progress_texture)
            if(associated(s%material%job))then
                if(.not.s%material%job%compressing)call s%material%import_image%click()
            end if
        case(progress_mesh)
            call close_mesh_sizing(s)
        case(progress_assistant)
            call cancel_studio_assistant(s)
        case default
            return
        end select
    end procedure cancel_workspace_progress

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
            call sync_ribbon_density(s,s%window%width()-2*workspace_side_inset)
            call sync_tool_row(s)
            call resize_tool_labels(s)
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
        use forcad_studio_create_controls, only: resize_construction
        type(QToolButton) :: quick_inspector,quick_assistant
        integer :: button_style
        logical :: fullscreen, restore_icon

        call layout_window_grips(s%frame)
        call sync_ribbon_density(s,s%window%width()-2*workspace_side_inset)
        call sync_home_density(s)
        call resize_construction(s)
        call resize_lattice_fields(s)
        call resize_tool_labels(s)
        call s%widgets%find_command_button%setToolButtonStyle(merge(Qt_ToolButtonTextBesideIcon,Qt_ToolButtonIconOnly,s%window%width()>=760))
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
            if(all(s%fitted_view==[s%yaw,s%pitch,s%zoom,s%pan_x,s%pan_y]))call s%widgets%panel_layout_timer%start(0)
        end select
    end subroutine on_workspace_resize

    subroutine on_viewport_aperture_resize(data)
        class(*),intent(inout),optional::data

        select type(s=>data)
        type is(studio_t)
            if(s%widgets%before_panel_bounds(3)>0)call s%widgets%panel_layout_timer%start(0)
            call s%workspace%update()
        end select
    end subroutine on_viewport_aperture_resize

    subroutine on_panel_layout_settled(data)
        class(*),intent(inout),optional :: data
        type(camera_t) :: camera
        real(dp) :: old(4),new(4),offset(2),factor,span(2)

        select type(s=>data)
        type is(studio_t)
            old=s%widgets%before_panel_bounds
            s%widgets%before_panel_bounds=0.0_dp
            if(s%home_active.or.s%canvas_only.or..not.s%viewport_aperture%isVisible())return
            if(old(3)>0.and.any(s%widgets%before_panel_view/=[s%yaw,s%pitch,s%zoom,s%pan_x,s%pan_y]))return
            if(old(3)==0.and.all(s%fitted_view==[s%yaw,s%pitch,s%zoom,s%pan_x,s%pan_y]))then
                call fit_framed_scene_in_clear_area(s)
                call s%surface%update()
                return
            end if
            new=clear_fit_bounds(s)
            if(any(old(3:)<=old(:2)).or.any(new(3:)<=new(:2)).or.all(new==old))return
            if(.not.prepare_camera(s,camera))return
            span=1.0_dp
            if(s%document%scene%framed)span=s%document%scene%span
            factor=minval((new(3:)-new(:2))/span)/minval((old(3:)-old(:2))/span)
            offset=camera%screen-0.5_dp*(old(:2)+old(3:))
            offset=0.5_dp*(new(:2)+new(3:))+factor*offset-camera%screen
            s%zoom=s%zoom*factor
            s%pan_x=s%pan_x+offset(1)
            s%pan_y=s%pan_y+offset(2)
            call s%surface%update()
        end select
    end subroutine on_panel_layout_settled

    subroutine on_inspector_visibility(data)
        class(*), intent(inout), optional :: data
        logical :: visible

        select type(s=>data)
        type is(studio_t)
            visible=s%panels(8)%isVisible()
            call s%panel_actions(8)%setChecked(visible)
            if(visible)call refresh_parameters(s)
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
        top=s%assistant_columns%y()
        card_height=max(0,s%surface%height()-top-workspace_bottom_inset)
        call s%assistant_overlay%setGeometry(QRect(s%surface%width()-width-workspace_side_inset,top,width,card_height))
        call s%assistant_overlay%raise()
    end subroutine position_assistant_overlay

    module procedure sync_assistant_layout
        logical :: docked,scene,inspector,domain,cover_chat,single_side,shared_right

        if(s%widgets%updating_assistant_layout.or.s%assistant_space%isNull())return
        s%widgets%updating_assistant_layout=.true.
        ! A narrow window temporarily covers panels. Keep the requested layout
        ! and the native dock alive, including the draft and current chat.
        single_side=s%window%width()<single_side_panel_width
        shared_right=s%window%width()<wide_workspace_with_chat
        associate(w=>s%widgets)
            scene=w%scene_requested.and..not.s%canvas_only
            inspector=w%inspector_requested.and..not.s%canvas_only
            domain=w%domain_requested.and..not.s%canvas_only
            docked=studio_assistant_is_docked(s).or.w%chat_covered
            if(single_side.and.scene.and.w%prefer_scene)inspector=.false.
            if(shared_right.and.w%prefer_domain)inspector=.false.
            cover_chat=docked.and.(s%canvas_only.or.(single_side.and.scene.and.w%prefer_scene).or. &
                (shared_right.and.(w%prefer_domain.or.(inspector.and.w%prefer_inspector))))
            if(cover_chat.neqv.w%chat_covered)then
                w%chat_covered=cover_chat
                call s%assistant_overlay%setVisible(.not.cover_chat)
            end if
            docked=docked.and..not.cover_chat
            if(shared_right.and.docked)inspector=.false.
            if(single_side.and.(docked.or.inspector.or.(scene.and.w%prefer_scene)))domain=.false.
            if(single_side.and.(docked.or.inspector.or.domain))scene=.false.
        end associate
        if(.not.docked)call s%assistant_space%hide()
        call s%panels(5)%setVisible(domain)
        call s%panels(8)%setVisible(inspector)
        if(inspector.and.s%pending_knots)call refresh_knot_table(s)
        call s%left_column%setVisible(scene)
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
        integer,parameter :: panel_icons(*)=[icon_scene,0,0,0,icon_domain_panel,icon_basis_panel,0,40]

        call build_opaque_panel(panel,frame,studio_panel_fill,'panel')
        s%panels(index)=panel
        call panel%setAccessibleName(title)
        if(any(index==[1,5,6]))then
            call panel%showEvent%connect(on_panel_shown,s%panel_actions(index))
            call panel%hideEvent%connect(on_panel_hidden,s%panel_actions(index))
        end if
        layout=QVBoxLayout(frame)
        call layout%setContentsMargins(1,1,1,1); call layout%setSpacing(0)
        call build_panel_header(header,header_layout,title,panel_icons(index),s%panel_titles(index))
        if(index==6)s%basis_title=s%panel_titles(index)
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
        call style_panel_action(s%close_buttons(index))
        call s%close_buttons(index)%setIcon(line_icon(icon_close))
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
        type(QShortcut)::find

        associate(isolate=>s%widgets%project_browser%isolate)
            isolate=QToolButton(parent)
            call isolate%setObjectName('studioSceneIsolation')
            call isolate%setIcon(line_icon(icon_isolate))
            call style_panel_action(isolate)
            call isolate%setCheckable(.true.)
            call isolate%setAccessibleName('Isolate selection')
            call set_status_hint(isolate,'Isolate selection · Click again to restore the scene')
            call isolate%clicked%connect(on_scene_isolation,s%callback)
            call row%addWidget(isolate)
        end associate
        button=QToolButton(parent)
        call button%setObjectName('studioProjectActionsButton')
        call button%setIcon(line_icon(icon_more))
        call style_panel_action(button)
        call set_status_hint(button,'Show all objects or expand and collapse the Scene tree')
        call button%setAccessibleName('Scene commands')
        menu=QMenu('Scene',button)
        call register_status_menu(menu)
        call menu%setObjectName('studioProjectSelectionMenu')
        find=QShortcut('Ctrl+F',s%surface)
        call find%activated%connect(focus_scene_search,s%callback)
        call menu_action(menu,s,project_show_all_command,s%widgets%viewport_show_all_action)
        call s%widgets%viewport_show_all_action%setObjectName('studioViewportShowAll')
        call menu%addSeparator()
        call menu_action(menu,s,project_expand_command)
        call menu_action(menu,s,project_collapse_command)
        call button%setMenu(menu)
        call button%setPopupMode(QToolButton_InstantPopup)
        call row%addWidget(button)
    end subroutine build_project_actions

    subroutine on_scene_isolation(data)
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s

        s=>callback_workspace(data)
        if(.not.associated(s))return
        if(s%isolation%count()>0)then
            call s%widgets%viewport_exit_isolation_action%trigger()
        else
            call s%widgets%viewport_isolate_action%trigger()
        end if
        call s%widgets%project_browser%isolate%setChecked(s%isolation%count()>0)
    end subroutine on_scene_isolation

    subroutine focus_scene_search(data)
        class(*),intent(inout),optional::data
        type(studio_t),pointer :: s

        s=>callback_workspace(data)
        if(.not.associated(s))return
        if(.not.s%workspace%isVisible())return
        if(s%canvas_only)call invoke_command(s,canvas_command)
        if(.not.s%panels(1)%isVisible())call invoke_command(s,toggle_panel_command_base+1)
        call cancel_scene_rename(s)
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

    subroutine viewer_menu_heading(menu,title,separator,item)
        type(QMenu),intent(in) :: menu
        character(*),intent(in) :: title
        logical,optional,intent(in) :: separator
        type(QAction),optional,intent(out) :: item
        type(QAction) :: heading

        if(present(separator))then
            if(separator)call menu%addSeparator()
        end if
        heading=QAction(title,menu)
        call heading%setEnabled(.false.)
        call menu%addAction(heading)
        if(present(item))item=heading
    end subroutine viewer_menu_heading

    subroutine build_viewport_snap_menu(row,parent,s)
        type(QHBoxLayout),intent(inout)::row
        type(QWidget),intent(in)::parent
        type(studio_t),intent(inout),target :: s
        type(QMenu)::menu
        type(QActionGroup) :: targets,constraints
        integer :: i

        call viewer_menu(row,parent,s%widgets%viewport_snap,menu,'studioViewportSnap','Snap',icon_snap,viewport=.true.,split=.true.)
        call make_command(parent,'Snap','',s,snap_command,icon_snap,s%widgets%viewport_snap_action)
        call s%widgets%viewport_snap_action%setCheckable(.true.)
        call s%widgets%viewport_snap%setDefaultAction(s%widgets%viewport_snap_action)
        call viewer_menu_heading(menu,'Snap target')
        call menu_action(menu,s,snap_off_command)
        call menu_action(menu,s,snap_vertex_command)
        call menu_action(menu,s,snap_closest_command)
        call menu_action(menu,s,snap_grid_command)
        targets=QActionGroup(menu)
        call targets%setExclusive(.true.)
        do i=1,size(s%widgets%snap_mode_actions)
            call targets%addAction(s%widgets%snap_mode_actions(i))
        end do
        call menu_action(menu,s,grid_spacing_command,s%widgets%grid_step_action)
        call menu_action(menu,s,snap_options_command)
        call viewer_menu_heading(menu,'Control drag',separator=.true.,item=s%widgets%viewport_control_heading)
        constraints=QActionGroup(menu)
        call constraints%setExclusive(.true.)
        do i=0,4
            call menu_action(menu,s,control_drag_base+i,s%widgets%control_drag_actions(i))
            call s%widgets%control_drag_actions(i)%setCheckable(.true.)
            call s%widgets%control_drag_actions(i)%setObjectName('studioControlDragConstraint'//integer_text(i))
            call constraints%addAction(s%widgets%control_drag_actions(i))
        end do
    end subroutine build_viewport_snap_menu

    subroutine build_selection_filter(row,parent,s)
        type(QHBoxLayout),intent(inout)::row
        type(QWidget),intent(in)::parent
        type(studio_t),intent(inout),target::s
        type(QMenu)::menu

        call viewer_menu(row,parent,s%widgets%viewport_pick,menu,'studioViewportPick','Selection',icon_select,viewport=.true.)
        call viewer_menu_heading(menu,'Method')
        call menu%addAction(s%widgets%ribbon%select_action)
        call menu%addAction(s%widgets%area_selection_actions(1))
        call menu%addAction(s%widgets%area_selection_actions(2))
        call viewer_menu_heading(menu,'Targets',separator=.true.)
        call menu_action(menu,s,pick_mode_base)
        call menu_action(menu,s,pick_mode_base+1)
        call menu_action(menu,s,pick_mode_base+2)
        call menu_action(menu,s,pick_mode_base+3)
        call menu%addAction(s%widgets%pick_actions(pick_multipatch+1))
        call menu%addAction(s%widgets%pick_actions(pick_control_points+1))
        call menu%addAction(s%widgets%ribbon%mesh_pick_action)
        call menu%addSeparator()
        call menu%addAction(s%widgets%ribbon%clear_selection_action)
    end subroutine build_selection_filter

    module procedure sync_selection_filter
        integer :: i,glyph
        character(:),allocatable :: target,method,hint
        type(QIcon) :: icon
        logical :: picks_mesh,clicking

        if(s%widgets%viewport_pick%isNull())return
        clicking=s%surface_tool==1.and.s%area_selection_tool==area_click.and.s%transform_mode==0
        call s%widgets%ribbon%select_action%setChecked(clicking)
        call s%widgets%ribbon%orbit_action%setChecked(s%surface_tool==2)
        do i=1,size(s%widgets%area_selection_actions)
            call s%widgets%area_selection_actions(i)%setChecked(s%area_selection_tool==i)
        end do
        picks_mesh=s%mesh_pick.or..not.s%display%geometry
        do i=1,size(s%widgets%pick_actions)
            call s%widgets%pick_actions(i)%setEnabled(s%display%geometry)
            call s%widgets%pick_actions(i)%setChecked(.not.picks_mesh.and.i-1==s%feature_pick_mode)
        end do
        call s%widgets%ribbon%mesh_pick_action%setChecked(s%mesh_pick)
        target=s%widgets%pick_actions(s%feature_pick_mode+1)%text()
        if(.not.s%display%geometry)target='Meshes'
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
        if(s%surface_tool==2)glyph=icon_orbit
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
        type(QMenu)::menu
        type(QActionGroup) :: styles
        integer::i

        call viewer_menu(row,parent,s%viewport_display,menu,'studioViewportDisplay','3D display',33,viewport=.true.)
        call viewer_menu_heading(menu,'Shading')
        s%widgets%displayed_viewport_style=0
        styles=QActionGroup(menu)
        call styles%setExclusive(.true.)
        do i=1,size(s%widgets%viewport_style_actions)
            call styles%addAction(s%widgets%viewport_style_actions(i))
            call menu%addAction(s%widgets%viewport_style_actions(i))
        end do
        call menu%addAction(s%widgets%geometry_edges_action)
        call menu%addAction(s%viewport_layers(2))
        call menu%addAction(s%viewport_layers(1))
        call sync_viewport_style(s)
        call viewer_menu_heading(menu,'Presets',separator=.true.)
        do i=1,size(s%viewport_presets)
            call menu%addAction(s%viewport_presets(i))
        end do
        call viewer_menu_heading(menu,'Guides',separator=.true.)
        do i=3,size(s%viewport_layers)
            call menu%addAction(s%viewport_layers(i))
        end do
        call menu%addAction(s%widgets%ribbon%physical_knot_action)
        call menu%addAction(s%viewport_grid)
    end subroutine build_viewport_display_menu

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
        call menu_action(menu,s,basis_legend_command,s%basis_options(1))
        call menu_action(menu,s,basis_probe_command,s%basis_options(2))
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
        if(command/=0)call connect_button(button,s,command)
        call row%addWidget(button)
    end subroutine domain_button

    subroutine edit_working_frame(data)
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s

        s=>callback_workspace(data)
        if(.not.associated(s))return
        if(s%home_active.or.s%updating.or.s%document%frames%active==0)return
        call open_coordinate_bar(s,affine=.false.,edit_active=.true.)
    end subroutine

    subroutine on_working_frame(index,data)
        use forcad_studio_operations,only: activate_command
        use forcad_studio_commands,only: frame_choice_command
        use qt,only: QJsonObject
        integer,intent(in) :: index
        class(*),intent(inout),optional :: data
        type(QJsonObject) :: inputs
        type(studio_t),pointer :: s

        s=>callback_workspace(data)
        if(.not.associated(s))return
        if(s%updating.or.index<0.or.s%home_active.or.index==s%document%frames%active)return
        if(s%transform_drag%axis>0)call cancel_transform_drag(s)
        if(index>s%document%frames%count())return
        inputs=QJsonObject()
        call inputs%insert('name',s%document%frames%name_at(index))
        call activate_command(s,frame_choice_command,inputs)
        call inputs%delete()
        if(s%document%frames%active/=index)call sync_controls(s)
    end subroutine on_working_frame

    subroutine sync_frame_selector(s)
        type(studio_t),intent(inout) :: s
        integer :: i,n
        logical :: rebuild
        associate(combo=>s%widgets%viewport_frame,frames=>s%document%frames)
            if(combo%isNull())return
            n=frames%count()
            rebuild=combo%count()/=n+1
            if(.not.rebuild)then
                do i=1,n
                    if(combo%itemText(i)==frames%name_at(i))cycle
                    rebuild=.true.
                    exit
                end do
            end if
            if(rebuild)then
                call combo%clear()
                do i=0,n
                    call combo%addItem(frames%name_at(i))
                end do
            end if
            call combo%setCurrentIndex(frames%active)
            call set_status_hint(combo,'Working frame · '//frames%name_at(frames%active)//' · Choose axes for coordinates and transforms')
            call resize_tool_labels(s)
            call combo%setEnabled(n>0)
            call s%widgets%edit_frame%setEnabled(frames%active>0)
        end associate
    end subroutine sync_frame_selector

    module procedure resize_tool_labels
        use qt,only: QFontMetrics,Qt_ElideRight
        type(QFontMetrics) :: metrics
        integer :: width,available,i
        logical :: mesh

        if(s%widgets%frame_title%isNull())return
        width=s%window%width()
        mesh=s%widgets%ribbon_tabs%currentIndex()==mesh_ribbon_tab
        call s%widgets%frame_title%setVisible(.not.mesh.or.width>=1140)
        associate(hud=>s%widgets%canvas_mesh)
            ! The layer spin box still supports keyboard, wheel and exact entry.
            call hud%layer_index%setVisible(width>=900)
            call hud%section_flip%setText(trim(merge('Flip','    ',width>=900)))
        end associate
        if(.not.s%join_bar%jet_label%isNull())then
            call s%join_bar%jet_label%setText(trim(merge('Jet        ','Derivatives',width<900)))
        end if
        associate(t=>s%mesh_tool)
            if(.not.t%bar%isNull())then
                call t%match_joins%setText(trim(merge('Sync        ','Match counts',width<900)))
                call t%counts_label%setVisible(width>=900.or.t%source%assembly_id==0.or.t%physical%isChecked())
            end if
        end associate
        associate(r=>s%refinement)
            if(r%active.and.r%command==insert_assembly_knot_command)then
                call r%steps_label%setVisible(width>=740)
                if(width>=740)then
                    call r%steps%setPrefix('')
                else
                    call r%steps%setPrefix('× ')
                end if
                call r%steps%setFixedWidth(merge(66,52,width>=740))
            end if
        end associate
        associate(combo=>s%widgets%viewport_frame,caption=>s%widgets%transform_caption)
            available=merge(max(84,width-840),320,mesh)
            call combo%setMinimumWidth(min(available,320,max(84,combo%textWidth(combo%currentText())+52)))
            if(.not.s%transform_visible)return
            do i=1,3
                call s%widgets%transform_inputs(i)%setMinimumWidth(merge(66,54,width>=900))
                call s%widgets%transform_pivot_inputs(i)%setMinimumWidth(merge(66,54,width>=900))
            end do
            available=min(360,width/3)
            if(s%transform_mode>1.and.s%transform_pivot_mode==2)available=min(available,max(98,width-766))
            metrics=QFontMetrics(caption%font())
            call caption%setText(metrics%elidedText(caption%accessibleName(),Qt_ElideRight,available))
            call metrics%delete()
        end associate
    end procedure resize_tool_labels

    subroutine grid_input_key(event,data)
        use forcad_studio_parameter_editor,only: focus_exact_input
        use qt,only: Qt_Key_Return,Qt_Key_Enter,QRegularExpressionValidator
        use, intrinsic :: ieee_arithmetic,only: ieee_is_finite
        type(QKeyEvent),intent(in) :: event
        class(*),optional,intent(inout) :: data
        type(QRegularExpressionValidator) :: validator
        logical :: valid
        real(dp) :: spacing

        if(.not.any(event%key()==[Qt_Key_Return,Qt_Key_Enter,Qt_Key_Escape]))return
        call event%accept()
        select type(s=>data)
        type is(studio_t)
            if(event%key()/=Qt_Key_Escape)then
                validator=QRegularExpressionValidator(parameter_number_pattern,s%window)
                valid=parse_parameter_number(validator,s%widgets%grid_input%text(),spacing)
                call validator%delete()
                if(valid)spacing=model_length(spacing,s%document%model_unit,active_length_unit(s))
                if(.not.valid.or..not.ieee_is_finite(spacing).or.spacing<=0.0_dp)then
                    call s%status%showMessage('Enter a positive finite grid spacing.',4500,warning=.true.)
                    call focus_exact_input(s%widgets%grid_input)
                    return
                end if
                call set_workspace_grid_spacing(s,spacing)
            end if
            call hide_grid_input(s)
            call s%surface%setFocus()
        end select
    end subroutine

    subroutine build_tool_strip(s,workspace)
        use forcad_studio_tool_style, only: tool_field
        type(QtfEventFilter) :: grid_keys
        type(studio_t),intent(inout),target :: s
        type(QVBoxLayout),intent(inout) :: workspace
        type(QScrollArea) :: strip
        type(QWidget) :: page
        type(QVBoxLayout) :: stack
        type(QHBoxLayout) :: row
        type(QPushButton) :: button

        s%tool_strip=QWidget(s%surface)
        call s%tool_strip%setObjectName('studioToolStrip')
        call s%tool_strip%setSizePolicy(QSizePolicy_Ignored,QSizePolicy_Fixed)
        call s%tool_strip%setFixedHeight(40)
        s%strip%layout=QHBoxLayout(s%tool_strip)
        call s%strip%layout%setContentsMargins(8,1,6,1)
        call s%strip%layout%setSpacing(4)
        s%strip%symbol=QLabel('',s%tool_strip)
        call s%strip%symbol%setFixedSize(20,20)
        call s%strip%symbol%setScaledContents(.true.)
        call s%strip%layout%addWidget(s%strip%symbol)
        strip=QScrollArea(s%tool_strip)
        call strip%setObjectName('studioToolScroll')
        call strip%setSizePolicy(QSizePolicy_Ignored,QSizePolicy_Preferred)
        call s%strip%layout%addWidget(strip,1)
        ! Adjust snap spacing without discarding an active construction or transform.
        associate(field=>s%widgets%grid_input,label=>s%widgets%grid_label)
            label=QLabel('',s%tool_strip)
            field=QLineEdit(parent=s%tool_strip)
            call field%setObjectName('studioGridSpacing')
            call field%setAccessibleName('Grid spacing')
            call set_status_hint(field,'Grid spacing in display units · Enter to set · Esc to leave unchanged')
            call tool_field(field)
            call s%strip%layout%addWidget(label)
            call s%strip%layout%addWidget(field)
            call hide_grid_input(s)
            grid_keys=QtfEventFilter(field)
            call grid_keys%keyPressEvent%connect(grid_input_key,s)
            call connect_notification(grid_keys%focusOutEvent,hide_grid_input,s)
        end associate
        s%strip%scroll=strip%horizontalScrollBar()
        call strip%setHorizontalScrollBarPolicy(Qt_ScrollBarAsNeeded)
        call strip%setVerticalScrollBarPolicy(Qt_ScrollBarAlwaysOff)
        call strip%setWidgetResizable(.true.)
        page=QWidget()
        stack=QVBoxLayout(page)
        call stack%setContentsMargins(0,0,0,0)
        call stack%setSpacing(0)
        s%frame_row=QWidget(page)
        call s%frame_row%setObjectName('studioFrameRow')
        row=QHBoxLayout(s%frame_row)
        call tool_row(row)
        s%widgets%frame_title=QLabel('Working frame',s%frame_row)
        call s%widgets%frame_title%setObjectName('studioToolCaption')
        call row%addWidget(s%widgets%frame_title)
        associate(combo=>s%widgets%viewport_frame)
            combo=QComboBox(s%frame_row)
            call combo%setObjectName('studioViewportFrame')
            call combo%setAccessibleName('Working coordinate frame')
            call set_status_hint(combo,'Choose the working axes for coordinates and transforms')
            call combo%setMinimumWidth(84)
            call combo%setMaximumWidth(320)
            call combo%currentIndexChanged%connect(on_working_frame,s%callback)
            call row%addWidget(combo)
        end associate
        call domain_button(row,button,s,frame_create_command,icon_add_frame,'CreateFrame','New coordinate frame')
        call domain_button(row,s%widgets%edit_frame,s,0,68,'EditFrame','Edit working frame and linked geometry')
        call s%widgets%edit_frame%clicked%connect(edit_working_frame,s%callback)
        call domain_button(row,button,s,frame_normal_command,icon_frame_normal,'NormalToGrid','Look normal to the working grid')
        call build_mesh_section_controls(row,s%frame_row,s)
        call row%addStretch()
        call stack%addWidget(s%frame_row)
        call build_quality_bar(s,stack,page)
        call build_view_options(s,stack,page)
        call build_camera_bar(s,stack,page)
        call build_join_bar(s,stack,page,on_join_changed)
        call build_deformation_controls(s,stack,page,finish_workspace_deformation)
        call build_transform_strip(stack,page,s)
        call build_coordinate_bar(stack,page,s)
        call build_alignment_strip(stack,page,s)
        call build_unit_strip(stack,page,s)
        call build_field_strip(stack,page,s)
        call build_material_strip(stack,page,s)
        call build_mesh_sizing_strip(s,stack,page)
        call build_refinement_bar(s,stack,page)
        call build_control_fields(s,stack,page,apply_control_values)
        call build_construction_bar(s,stack,page,show_created_patch,finish_gui_construction)
        call build_copy_bar(s,stack,page,finish_offset_copy)
        call build_fill_bar(s,stack,page,on_fill_clicked)
        call strip%setWidget(page)
        call workspace%addWidget(s%tool_strip)
        call sync_tool_row(s)
    end subroutine build_tool_strip

    subroutine on_join_changed(data)
        class(*),intent(inout),optional :: data
        character(:),allocatable :: error
        logical :: changed,awaiting_jet
        integer :: join_id,group_id
        type(studio_t),pointer :: s

        s=>callback_workspace(data)
        if(.not.associated(s))return
        if(s%join_bar%updating.or.s%join_view%selected<=0)return
        if(.not.s%join_bar%row%isVisible())return
        join_id=s%join_view%selected
        group_id=s%selected_multipatch
        call edit_join(s,changed,awaiting_jet,error)
        if(len(error)>0)then
            call s%status%showMessage(error,5000,warning=.true.)
            if(.not.awaiting_jet)call select_join(s,join_id)
        else if(changed)then
            call rebuild_project_tree(s)
            call select_multipatch_group(s,group_id,reveal=.false.)
            if(s%join_view%mode==show_continuity)call select_join(s,join_id)
            call s%status%showMessage('Join updated · Ctrl+Z to undo',3000)
            call s%surface%update()
        end if
    end subroutine

    subroutine build_viewport_controls(s)
        type(studio_t),intent(inout),target::s
        type(QWidget)::frame
        type(QVBoxLayout)::controls_layout,stack
        type(QHBoxLayout)::tools_row
        integer,parameter :: switches(*)=[geometry_display_command,meshes_display_command,render_display_command]
        integer :: i

        controls_layout=QVBoxLayout(s%viewport_aperture)
        call controls_layout%setContentsMargins(0,0,0,0)
        call build_opaque_panel(s%viewport_controls,frame,studio_viewport_controls_fill, &
            'studioViewportControlsFrame',s%viewport_aperture)
        call s%viewport_controls%setObjectName('viewportControls')
        stack=QVBoxLayout(frame)
        call stack%setContentsMargins(4,4,4,4)
        call stack%setSpacing(6)
        tools_row=QHBoxLayout()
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
        call add_viewer_divider(tools_row,frame)
        do i=1,size(switches)
            associate(button=>s%widgets%viewport_switch(i),visual=>command_visual(switches(i),'',0))
                button=QPushButton('',frame)
                call button%setObjectName('studioViewport'//visual%caption)
                call button%setProperty('viewerTool',.true.)
                call button%setAccessibleName(visual%caption)
                call button%setIcon(line_icon(visual%glyph))
                call button%setIconSize(16,16)
                call button%setFixedSize(viewer_button_width,viewer_button_height)
                call button%setCheckable(.true.)
                call set_status_hint(button,studio_command_tooltip(switches(i),visual%caption))
                call connect_button(button,s,switches(i))
                call tools_row%addWidget(button)
            end associate
        end do
        s%widgets%leave_canvas_button=QPushButton('',frame)
        call s%widgets%leave_canvas_button%setObjectName('studioExitCanvasOnly')
        call s%widgets%leave_canvas_button%setIcon(line_icon(icon_exit_canvas))
        call s%widgets%leave_canvas_button%setIconSize(15,15)
        call s%widgets%leave_canvas_button%setFixedSize(viewport_button_width,viewer_button_height)
        call s%widgets%leave_canvas_button%setAccessibleName('Exit Canvas Only')
        call set_status_hint(s%widgets%leave_canvas_button,'Exit Canvas Only · Ctrl+Shift+F')
        call connect_button(s%widgets%leave_canvas_button,s,canvas_command)
        call tools_row%addWidget(s%widgets%leave_canvas_button)
        call s%widgets%leave_canvas_button%hide()
        call stack%addLayout(tools_row)
        call controls_layout%addWidget(s%viewport_controls,alignment=Qt_AlignRight)
        call controls_layout%addStretch(1)
        call sync_selection_filter(s)
    end subroutine build_viewport_controls

    subroutine build_viewport_fit_menu(row,parent,s)
        type(QHBoxLayout),intent(inout)::row
        type(QWidget),intent(in)::parent
        type(studio_t),intent(inout),target::s
        type(QMenu)::menu

        call viewer_menu(row,parent,s%widgets%viewport_fit,menu,'studioViewportFit','Fit all',19,viewport=.true.,split=.true.)
        associate(actions=>s%widgets%ribbon)
            call s%widgets%viewport_fit%setDefaultAction(actions%fit_all_action)
            call set_status_hint(s%widgets%viewport_fit,'Fit all · F · Open the menu for Fit selection or Fit area')
            call menu%addAction(actions%fit_all_action)
            call menu%addAction(actions%view_fit_action)
            call menu%addAction(actions%fit_area_action)
        end associate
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
        call set_action_icon(s%widgets%free_orbit_action,icon_orbit)
        call s%widgets%free_orbit_action%setObjectName('studioViewportFreeOrbit')
        call s%widgets%free_orbit_action%setCheckable(.true.)
        call s%widgets%free_orbit_action%setEnabled(.false.)
        call views%addAction(s%widgets%free_orbit_action)
        call menu%addAction(s%widgets%free_orbit_action)
        call viewer_menu_heading(menu,'World views',separator=.true.,item=s%widgets%viewport_orientation_heading)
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

        call viewer_menu(row,parent,s%widgets%viewport_visibility,menu,'studioViewportVisibility', &
            'Visibility',31,viewport=.true.,split=.true.)
        call s%widgets%viewport_visibility%setCheckable(.true.)
        call s%widgets%viewport_visibility%clicked%connect(on_viewport_visibility,s%callback)
        call menu_action(menu,s,scene_exit_isolation_command,s%widgets%viewport_exit_isolation_action)
        call s%widgets%viewport_exit_isolation_action%setObjectName('studioViewportExitIsolation')
        call s%widgets%viewport_exit_isolation_action%setProperty('visible',.false.)
        call menu_action(menu,s,project_hide_selection_command,s%widgets%viewport_hide_action)
        call s%widgets%viewport_hide_action%setObjectName('studioViewportHideSelected')
        call menu_action(menu,s,project_isolate_command,s%widgets%viewport_isolate_action)
        call s%widgets%viewport_isolate_action%setObjectName('studioViewportIsolateSelection')
        call menu%addAction(s%widgets%viewport_show_all_action)
    end subroutine build_viewport_visibility_menu

    subroutine on_viewport_visibility(data)
        class(*),intent(inout),optional::data
        type(studio_t),pointer :: s

        s=>callback_workspace(data)
        if(.not.associated(s))return
        if(s%isolation%count()>0)then
            call s%widgets%viewport_exit_isolation_action%trigger()
        else
            call s%widgets%viewport_visibility%setChecked(.false.)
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
        type(QHBoxLayout)::fields
        integer,parameter :: glyphs(mesh_exterior:mesh_layer)=[icon_mesh_exterior,icon_mesh_lattice,icon_mesh_layer]
        type(QButtonGroup)::modes
        integer::mode
        character(31),parameter :: button_names(mesh_exterior:mesh_layer)=[character(31):: &
            'studioVolumeMeshExteriorButton','studioVolumeMeshLatticeButton','studioVolumeMeshLayerButton']
        character(64),parameter :: hints(mesh_exterior:mesh_layer)=[character(64):: &
            'Exterior · Show the outer faces of the volume mesh.', &
            'Full lattice · Show the interior mesh edges as well.', &
            'Cell layer · Inspect one layer of cells along U, V, or W.']

        call s%widgets%ribbon%volume_mesh_controls%setFixedHeight(52)
        call s%widgets%ribbon%volume_mesh_controls%setObjectName('studioVolumeMeshControls')
        fields=QHBoxLayout(s%widgets%ribbon%volume_mesh_controls)
        call fields%setContentsMargins(1,0,1,0)
        call fields%setSpacing(2)
        modes=QButtonGroup(s%widgets%ribbon%volume_mesh_controls)
        call modes%setExclusive(.true.)
        do mode=mesh_exterior,mesh_layer
            associate(button=>s%widgets%ribbon%volume_mesh_modes(mode+1))
                button=QToolButton(s%widgets%ribbon%volume_mesh_controls)
                call button%setObjectName(trim(button_names(mode)))
                call button%setText(trim(mesh_presentation_names(mode)))
                call button%setAccessibleName(trim(mesh_presentation_names(mode))//' volume mesh view')
                call button%setToolButtonStyle(Qt_ToolButtonTextUnderIcon)
                call button%setIcon(line_icon(glyphs(mode)))
                call button%setIconSize(29,29)
                call button%setCheckable(.true.)
                call button%setFixedHeight(52)
                call button%setProperty('ribbonTile',.true.)
                call button%setFocusPolicy(Qt_StrongFocus)
                call set_status_hint(button,trim(hints(mode)))
                call modes%addButton(button,mode)
                call fields%addWidget(button)
            end associate
        end do
        call s%widgets%ribbon%volume_mesh_modes(s%mesh_view+1)%setChecked(.true.)
        call modes%idClicked%connect(volume_mesh_style_changed,s)

    end subroutine build_volume_mesh_controls

    subroutine build_mesh_section_controls(stack,parent,s)
        use forcad_studio_icons, only: icon_flip_section
        use forcad_studio_tool_style, only: tool_field
        type(QWidget), intent(in) :: parent
        type(QHBoxLayout), intent(inout) :: stack
        type(studio_t), intent(inout), target :: s
        type(QHBoxLayout) :: row, layer, section
        integer :: i
        character(*), parameter :: axes='XYZ'

        associate(hud=>s%widgets%canvas_mesh)
            hud%panel=QWidget(parent)
            call hud%panel%setObjectName('studioMeshSectionControls')
            row=QHBoxLayout(hud%panel)
            call row%setContentsMargins(4,0,0,0)
            call row%setSpacing(5)
            hud%layer_controls=QWidget(hud%panel)
            layer=QHBoxLayout(hud%layer_controls)
            call layer%setContentsMargins(0,0,0,0)
            call layer%setSpacing(4)
            call layer%addWidget(QLabel('Layer'))
            hud%layer_axis=QComboBox(hud%layer_controls)
            call hud%layer_axis%setObjectName('studioVolumeMeshLayerAxis')
            call hud%layer_axis%setAccessibleName('Volume mesh layer direction')
            call set_status_hint(hud%layer_axis,'Direction normal to the visible cell layer')
            call hud%layer_axis%setFixedSize(46,26)
            do i=1,3
                call hud%layer_axis%addItem(parameter_directions(i:i))
            end do
            call hud%layer_axis%setCurrentIndex(s%mesh_layer_axis-1)
            call layer%addWidget(hud%layer_axis)
            hud%layer_index=QSlider(Qt_Horizontal,hud%layer_controls)
            call configure_mesh_scrubber(hud%layer_index,'studioCanvasMeshLayer','Cell layer number',1,1)
            call layer%addWidget(hud%layer_index,1)
            hud%layer_number=QSpinBox(hud%layer_controls)
            call hud%layer_number%setObjectName('studioVolumeMeshLayer')
            call hud%layer_number%setAccessibleName('Volume mesh cell layer number')
            call set_status_hint(hud%layer_number,'Cell layer number')
            call hud%layer_number%setSizePolicy(QSizePolicy_Ignored,QSizePolicy_Fixed)
            call hud%layer_number%setMinimumWidth(56)
            call hud%layer_number%setMaximumWidth(86)
            call hud%layer_number%setFixedHeight(26)
            call hud%layer_number%setRange(1,1)
            call layer%addWidget(hud%layer_number,1)
            hud%layer_count=QLabel('',hud%layer_controls)
            call configure_mesh_value(hud%layer_count)
            call layer%addWidget(hud%layer_count)

            call row%addWidget(hud%layer_controls)
            hud%section_axis=QComboBox(hud%panel)
            call hud%section_axis%setObjectName('studioCanvasMeshSectionAxis')
            call hud%section_axis%setAccessibleName('Mesh section plane')
            call set_status_hint(hud%section_axis,'Cut on a working axis, the viewport grid, or a selected planar face')
            call hud%section_axis%setFixedSize(110,26)
            call hud%section_axis%addItem('No cut')
            do i=1,3
                call hud%section_axis%addItem('Cut '//axes(i:i))
            end do
            call hud%section_axis%addItem('Grid plane')
            call hud%section_axis%addItem('From face…')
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
            call hud%section_value%setMinimumWidth(42)
            call section%addWidget(hud%section_value)
            hud%section_distance=QLineEdit(parent=hud%section_position)
            call hud%section_distance%setObjectName('studioMeshCutDistance')
            call hud%section_distance%setAccessibleName('Exact cut offset from the plane origin')
            call tool_field(hud%section_distance)
            call hud%section_distance%setMinimumWidth(64)
            call hud%section_distance%setPlaceholderText('Offset')
            call set_status_hint(hud%section_distance,'Signed distance from the plane origin · Enter to set the cut')
            call section%addWidget(hud%section_distance,1)
            hud%section_unit=QLabel('',hud%section_position)
            call hud%section_unit%setObjectName('studioMeshCutUnit')
            call section%addWidget(hud%section_unit)
            hud%section_flip=QPushButton('Flip',hud%section_position)
            call hud%section_flip%setIcon(line_icon(icon_flip_section))
            call hud%section_flip%setCheckable(.true.)
            call hud%section_flip%setAccessibleName('Flip the retained side')
            call set_status_hint(hud%section_flip,'Keep the opposite side of the same section plane')
            call section%addWidget(hud%section_flip)
            call hud%section_flip%clicked%connect(mesh_section_flip_clicked,s)
            call hud%section_distance%returnPressed%connect(mesh_section_distance_entered,s)
            call row%addWidget(hud%section_position)
            call hud%layer_axis%currentIndexChanged%connect(volume_mesh_axis_changed,s)
            call hud%layer_number%valueChanged%connect(volume_mesh_layer_changed,s)
            call hud%layer_index%valueChanged%connect(volume_mesh_layer_changed,s)
            call hud%section_axis%currentIndexChanged%connect(mesh_section_axis_changed,s)
            call hud%section_offset%valueChanged%connect(mesh_section_offset_changed,s)
            call stack%addWidget(hud%panel)
        end associate
    end subroutine build_mesh_section_controls

    subroutine configure_mesh_scrubber(slider,name,label,lower,upper)
        type(QSlider), intent(inout) :: slider
        character(*), intent(in) :: name,label
        integer, intent(in) :: lower,upper

        call slider%setObjectName(name)
        call slider%setProperty('viewportSlider',.true.)
        call slider%setAccessibleName(label)
        call set_status_hint(slider,label//' · Drag or use the arrow keys')
        call slider%setMinimumSize(54,24)
        call slider%setMaximumWidth(144)
        call slider%setRange(lower,upper)
    end subroutine configure_mesh_scrubber

    subroutine configure_mesh_value(label)
        type(QLabel), intent(inout) :: label

        call label%setObjectName('studioCanvasMeshValue')
        call label%setAlignment(Qt_AlignRight+Qt_AlignVCenter)
        call label%setMinimumWidth(32)
    end subroutine configure_mesh_value

    subroutine on_transform_pivot_mode(index,data)
        integer,intent(in) :: index
        class(*),optional,intent(inout) :: data
        select type(s=>data)
        type is(studio_t)
            if(s%updating_transform_pivot)return
            s%transform_pivot_mode=index
            call resize_tool_labels(s)
            call s%widgets%transform_pivot_row%setVisible(s%transform_mode>1.and.index==2)
            call cancel_transform_drag(s)
            call update_numeric_transform(s)
        end select
    end subroutine

    subroutine on_transform_input(data)
        class(*),optional,intent(inout) :: data
        select type(s=>data)
        type is(studio_t)
            call update_numeric_transform(s)
        end select
    end subroutine

    subroutine on_transform_pivot_coordinate(value,data)
        use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
        real(dp),intent(in) :: value
        class(*),optional,intent(inout) :: data
        select type(binding=>data)
        type is(studio_action_binding_t)
            associate(s=>binding%state)
                if(s%updating_transform_pivot.or.s%transform_pivot_mode/=2)return
                if(.not.ieee_is_finite(value))return
                s%transform_custom_pivot(binding%command)=model_length(value,s%document%model_unit,active_length_unit(s))
                call cancel_transform_drag(s)
                call update_numeric_transform(s)
            end associate
        end select
    end subroutine

    subroutine build_transform_strip(stack,parent,s)
        use forcad_studio_tool_style, only: transform_pivot_selector
        type(QWidget), intent(in) :: parent
        type(QVBoxLayout),intent(inout)::stack
        type(studio_t),intent(inout),target::s
        type(QHBoxLayout)::layout,row
        type(QLabel)::axis_label
        type(QPushButton)::button
        type(QShortcut)::shortcut
        character(6),parameter :: keys(*)=[character(6)::'Return','Enter','Esc']
        integer,parameter :: commands(*)=[transform_apply_command,transform_apply_command,transform_done_command]
        integer::i
        character(3),parameter::axes='XYZ'

        s%widgets%transform_strip=QWidget(parent)
        call s%widgets%transform_strip%setObjectName('transformStrip')
        call s%widgets%transform_strip%setProperty('liveTool',.true.)
        layout=QHBoxLayout(s%widgets%transform_strip)
        call tool_row(layout)
        s%widgets%transform_caption=QLabel('Move')
        call s%widgets%transform_caption%setObjectName('studioToolCaption')
        call s%widgets%transform_caption%setTextFormat(Qt_PlainText)
        call layout%addWidget(s%widgets%transform_caption)
        do i=1,3
            axis_label=QLabel(axes(i:i))
            call layout%addWidget(axis_label)
            associate(field=>s%widgets%transform_inputs(i))
                field=tool_number(s%widgets%transform_strip,'studioGizmoValue'//axes(i:i),'Exact transform value along '//axes(i:i))
                call connect_notification(field%valueChanged,on_transform_input,s)
                call layout%addWidget(field)
            end associate
        end do
        s%widgets%transform_pivot=transform_pivot_selector('studioGizmoPivotMode')
        call set_status_hint(s%widgets%transform_pivot,'Pivot · Selection center, working frame origin or a custom point')
        call layout%addWidget(s%widgets%transform_pivot)
        s%widgets%transform_pivot_row=QWidget()
        call layout%addWidget(s%widgets%transform_pivot_row)
        call layout%addStretch()
        button=QPushButton('')
        call button%setObjectName('studioTransformClose')
        call set_status_hint(button,'Exit transform · Esc')
        call button%setAccessibleName('Exit transform')
        call connect_button(button,s,transform_done_command)
        call s%strip%add_exit(button,exit_transform)
        row=QHBoxLayout(s%widgets%transform_pivot_row)
        call row%setContentsMargins(0,0,0,0)
        call row%setSpacing(5)
        do i=1,3
            associate(field=>s%widgets%transform_pivot_inputs(i))
                field=tool_number(s%widgets%transform_pivot_row,'studioGizmoPivot'//axes(i:i),'Pivot '//axes(i:i)//' in display units')
                call row%addWidget(QLabel(axes(i:i)))
                call field%setRange(-huge(1.0_dp),huge(1.0_dp))
                call row%addWidget(field)
                call register_action(s,i)
                call field%valueChanged%connect(on_transform_pivot_coordinate,s%action_bindings(s%action_count))
            end associate
        end do
        call s%widgets%transform_pivot%currentIndexChanged%connect(on_transform_pivot_mode,s)
        do i=1,size(keys)
            shortcut=QShortcut(trim(keys(i)),s%widgets%transform_strip)
            call shortcut%setContext(Qt_WidgetWithChildrenShortcut)
            call shortcut%setAutoRepeat(.false.)
            call register_action(s,commands(i))
            call shortcut%activated%connect(on_action,s%action_bindings(s%action_count))
        end do
        call stack%addWidget(s%widgets%transform_strip)
        call s%widgets%transform_strip%hide()
    end subroutine build_transform_strip

    subroutine show_viewport_context(s,x,y)
        type(studio_t), intent(inout), target :: s
        real(dp), intent(in) :: x,y
        type(selection_target_t) :: target
        integer :: kind,id,element,number,mesh,part,cell,face,point

        if(s%mesh_pick.or..not.s%display%geometry)then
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

    subroutine cancel_scene_rename(data)
        class(*),intent(inout),optional :: data

        select type(s=>data)
        type is(studio_t)
            associate(view=>s%widgets%project_browser)
                if(view%rename_id==0)return
                view%rename_id=0
                call view%rename_bar%hide()
                call view%search%show()
                call view%filter_button%show()
            end associate
        end select
    end subroutine cancel_scene_rename

    subroutine on_rename_key(event,data)
        use qt,only: Qt_Key_Return,Qt_Key_Enter
        type(QKeyEvent),intent(in) :: event
        class(*),intent(inout),optional :: data
        type(selection_target_t) :: target
        character(:),allocatable :: error
        logical :: current

        if(.not.any(event%key()==[Qt_Key_Return,Qt_Key_Enter,Qt_Key_Escape]))return
        call event%accept()
        select type(s=>data)
        type is(studio_t)
            associate(view=>s%widgets%project_browser)
                if(view%rename_id==0)return
                if(event%key()/=Qt_Key_Escape)then
                    target=primary_workspace_target(s)
                    current=s%selection%count()<=1.and.view%stamp==view%rename_stamp.and.target%category==selection_patch.and. &
                        target%rank==view%rename_rank.and.target%id==view%rename_id
                    if(current)current=document_patch(s,target%rank,target%id)
                    if(current)current=s%document%patches%patch_revision(target%rank,target%id)==view%rename_revision
                    if(current)then
                        call rename_project_patch(s,target%rank,target%id,view%rename%text(),error)
                        if(len(error)>0)then
                            call s%status%showMessage(error,5000,warning=.true.)
                            return
                        end if
                    else
                        call s%status%showMessage('Selection changed · Select the patch again to rename it',5000,warning=.true.)
                    end if
                end if
                call cancel_scene_rename(s)
                call view%tree%setFocus()
            end associate
        end select
    end subroutine on_rename_key

    subroutine build_scene_search(layout,s)
        type(QVBoxLayout),intent(inout)::layout
        type(studio_t),intent(inout),target::s
        type(QWidget)::bar
        type(QHBoxLayout)::row,edit
        type(QLabel)::caption
        type(QtfEventFilter)::events
        type(QVBoxLayout)::fields
        type(QMenu)::menu
        type(QActionGroup)::choices
        integer::i
        character(15),parameter::labels(9)=[character(15):: &
            'All objects','Geometry','Multipatches','Meshes','Hidden','Needs update','Curves','Surfaces','Volumes']
        character(*),parameter::hints(*)=[character(66):: &
            'Show all object types, including hidden objects', 'List individual curves, surfaces and volumes outside multipatches', &
            'List multipatches and their members', 'List generated meshes', 'Find objects hidden in the viewport', &
            'Find objects that need updating', 'List curve patches', 'List surface patches', 'List volume patches']
        integer,parameter::menu_order(9)=[1,2,7,8,9,3,4,5,6]

        bar=QWidget(s%panels(1))
        call bar%setObjectName('studioSceneSearchBar')
        fields=QVBoxLayout(bar)
        call fields%setContentsMargins(panel_inset,6,panel_inset,4)
        call fields%setSpacing(4)
        row=QHBoxLayout()
        call fields%addLayout(row)
        call row%setSpacing(5)
        associate(view=>s%widgets%project_browser)
            view%search=QLineEdit(parent=bar)
            call view%search%setObjectName('studioSceneSearch')
            call view%search%setPlaceholderText('Find in scene')
            call view%search%setAccessibleName('Find in scene')
            call set_status_hint(view%search,'Find objects by name · Ctrl+F')
            call view%search%setFixedHeight(29)
            call view%search%textChanged%connect(on_scene_search,s)
            call row%addWidget(view%search,1)
            ! Keep the live search and scope intact while editing the patch name.
            view%rename_bar=QWidget(bar)
            edit=QHBoxLayout(view%rename_bar)
            call edit%setContentsMargins(0,0,0,0)
            call edit%setSpacing(5)
            caption=QLabel('Rename',view%rename_bar)
            call edit%addWidget(caption)
            view%rename=QLineEdit(parent=view%rename_bar)
            call view%rename%setObjectName('studioSceneRename')
            call view%rename%setAccessibleName('New patch name')
            call set_status_hint(view%rename,'Enter to rename the patch · Esc to cancel')
            call view%rename%setFixedHeight(29)
            call edit%addWidget(view%rename,1)
            call row%addWidget(view%rename_bar,1)
            call view%rename_bar%hide()
            events=QtfEventFilter(view%rename)
            call events%keyPressEvent%connect(on_rename_key,s)
            call connect_notification(events%focusOutEvent,cancel_scene_rename,s)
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
                view%filters(i)=workspace_action(s%surface,trim(labels(i)),0,trim(hints(i)), &
                    'studioSceneFilter'//integer_text(i-1))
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
            view%filter_clear=QToolButton(bar)
            call view%filter_clear%setObjectName('studioSceneFilterClear')
            call view%filter_clear%setProperty('panelScope',.true.)
            call view%filter_clear%setToolButtonStyle(Qt_ToolButtonTextBesideIcon)
            call view%filter_clear%setIcon(line_icon(icon_close))
            call view%filter_clear%setIconSize(14,14)
            call view%filter_clear%setFixedHeight(25)
            call view%filter_clear%clicked%connect(clear_scene_scope,s)
            call view%filter_clear%hide()
            call fields%addWidget(view%filter_clear)
            call layout%addWidget(bar)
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

    subroutine clear_scene_scope(data)
        class(*),intent(inout),optional::data

        select type(s=>data)
        type is(studio_t)
            call s%widgets%project_browser%filters(1)%trigger()
            call cancel_scene_rename(s)
        call s%widgets%project_browser%search%setFocus()
        end select
    end subroutine clear_scene_scope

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
            call cancel_scene_rename(s)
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
        call s%widgets%domain_probe_button%setIcon(line_icon(icon_probe))
        call s%widgets%domain_knots_button%setIcon(line_icon(63))
        call s%widgets%domain_probe_button%setIconSize(16,16)
        call s%widgets%domain_knots_button%setIconSize(16,16)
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
        call set_status_hint(s%widgets%interval_lower,'Lower bound · Enter to set the domain')
        call set_status_hint(s%widgets%interval_upper,'Upper bound · Enter to set the domain')
        call s%widgets%interval_lower%returnPressed%connect(on_interval_apply,s%callback)
        call s%widgets%interval_upper%returnPressed%connect(on_interval_apply,s%callback)
        call row%addWidget(s%widgets%interval_lower,1)
        dash=QLabel('–')
        call row%addWidget(dash)
        call row%addWidget(s%widgets%interval_upper,1)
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
        s%widgets%domain_refine_button=QPushButton('Refine')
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
        call build_ruler_extract(s,layout,extract_from_ruler)

        s%widgets%domain_knot_tools=QWidget()
        call s%widgets%domain_knot_tools%setObjectName('studioDomainKnotTools')
        row=QHBoxLayout(s%widgets%domain_knot_tools)
        call row%setContentsMargins(panel_inset,3,panel_inset,4)
        call row%setSpacing(4)
        call domain_button(row,s%widgets%domain_knot_buttons(1),s,domain_select_command,18,'DomainSelectKnot','Select or drag knots')
        call domain_button(row,s%widgets%domain_knot_buttons(2),s,domain_insert_command,65,'DomainInsertKnot','Insert at a ruler gap or enter an exact knot')
        call domain_button(row,s%widgets%domain_knot_buttons(3),s,domain_remove_command,66,'DomainRemoveKnot','Remove an interior knot on the ruler or choose a value')
        call domain_button(row,s%widgets%domain_knot_buttons(4),s,domain_split_command,90,'DomainSplit','Split on the ruler or enter an exact parameter')
        do i=1,size(s%widgets%domain_knot_buttons)
            call s%widgets%domain_knot_buttons(i)%setCheckable(.true.)
        end do
        call row%addStretch()
        call domain_button(row,s%widgets%domain_groups_button,s,domain_details_command,67,'DomainGroupsButton','Show exact knot groups')
        call s%widgets%domain_groups_button%setCheckable(.true.)
        call domain_button(row,s%widgets%domain_values_button,s,edit_knot_values_command,icon_knot_values,'DomainKnotValues','Edit exact knot values')
        call layout%addWidget(s%widgets%domain_knot_tools)
        call build_knot_inputs(s,layout,panel_inset)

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

        type(QVBoxLayout) :: body
        type(QtfEventFilter) :: events

        call build_parameter_panel(s,layout,body)
        call build_inspector_widgets(body,[s%u,s%v,s%w],s%inspector,s%probe_u,s%probe_v,s%probe_w, &
            s%probe_label,s%diagnostic_label)
        events=QtfEventFilter(s%probe_label)
        call events%showEvent%connect(on_probe,s%probe_label)
        events=QtfEventFilter(s%inspector%derivative_label)
        call events%showEvent%connect(on_probe,s%inspector%derivative_label)
        call connect_button(s%inspector%edit_parameters,s,edit_dimension_command)
        call s%inspector%detach_feature%clicked%connect(detach_feature,s)
        call s%inspector%quality_check%clicked%connect(check_mesh_quality,s)
        call s%inspector%quality_locate%clicked%connect(locate_mesh_finding,s)
        call connect_notification(s%inspector%quality_threshold%valueChanged,reset_mesh_quality,s)
        call connect_button(s%inspector%headers(1),s,inspector_section_command_base+1)
        call connect_notification(s%probe_u%valueChanged,on_probe,s)
        call connect_notification(s%probe_v%valueChanged,on_probe,s)
        call connect_notification(s%probe_w%valueChanged,on_probe,s)
        call s%inspector%fixed_axis%currentIndexChanged%connect(on_fixed_axis,s)
        call connect_button(s%inspector%reset_probe,s,reset_probe_command)
        call connect_button(s%inspector%edit_control,s,edit_controls_command)
        call connect_button(s%inspector%headers(2),s,inspector_section_command_base+2)
        call connect_button(s%inspector%repair_diagnostic,s,diagnose_with_ai_command)
    end subroutine build_inspector

    subroutine menu_action(menu,s,command,menu_item)
        type(QMenu),intent(inout)::menu
        type(studio_t),intent(inout),target::s
        integer,intent(in)::command
        type(QAction),intent(out),optional::menu_item
        type(QAction)::action
        ! Keep status tips in the workspace when a popup is navigated with the keyboard.
        associate(visual=>command_visual(command,'',0))
            call bind_command(s%surface,visual%caption,visual%shortcut,s,command,visual%glyph,action)
        end associate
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
            call bind_command(parent,visual%caption,shortcut,s,command,visual%glyph,action)
        end associate
    end subroutine make_command

    subroutine bind_command(parent,text,shortcut,s,command,icon_kind,action)
        class(QObject),intent(in)::parent
        character(*),intent(in)::text,shortcut
        type(studio_t),intent(inout),target::s
        integer,intent(in)::command,icon_kind
        type(QAction),intent(out)::action

        action=workspace_action(parent,text,icon_kind,studio_command_tooltip(command,text,shortcut))
        if(len_trim(shortcut)>0)then
            call action%setShortcut(trim(shortcut))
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
        case(snap_grid_command)
            s%widgets%snap_mode_actions(grid_snap)=action
            call action%setObjectName('studioSnapGrid')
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
    end subroutine bind_command

    subroutine extract_from_ruler(s,axis,lower,upper,section,error,diagnostic)
        use fordebug, only: debug
        type(debug),intent(out) :: diagnostic
        type(studio_t),intent(inout),target :: s
        integer,intent(in) :: axis
        real(dp),intent(in) :: lower,upper
        logical,intent(in) :: section
        character(:),allocatable,intent(out) :: error
        integer :: created
        if(section)then
            call apply_patch_section(s,axis,lower,created,error,diagnostic)
        else
            call apply_patch_range(s,axis,lower,upper,.false.,created,error,diagnostic=diagnostic)
        end if
    end subroutine

    module procedure sync_controls
        logical::was_updating
        integer::i,preset
        call refresh_parameters(s)
        call sync_ruler_extract(s)
        was_updating=s%updating; s%updating=.true.
        call sync_frame_selector(s)
        call sync_alignment_action(s)
        preset=0
        if(s%viewport_style==viewport_shaded.and.s%geometry_edges)preset=display_style(s%layers)
        call sync_viewport_style(s)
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
        call s%widgets%ribbon%grid_plane%setCurrentIndex(s%grid_plane-1)
        call s%widgets%ribbon%camera_reference%setCurrentIndex(merge(1,0,s%working_views))
        call sync_transform_controls(s)
        call sync_parameter_panels(s)
        call s%widgets%domain_probe_button%setChecked(.not.s%domain_edit_knots)
        call s%widgets%domain_knots_button%setChecked(s%domain_edit_knots)
        call s%widgets%domain_groups_button%setChecked(s%domain_knot_details)
        if(s%domain_knot_tool==knot_remove_tool)then
            if(.not.can_remove_knot(s))s%domain_knot_tool=knot_select_tool
        end if
        do i=1,size(s%widgets%domain_knot_buttons)
            call s%widgets%domain_knot_buttons(i)%setChecked(i-1==s%domain_knot_tool)
        end do
        call s%widgets%domain_knot_tools%setVisible(s%domain_edit_knots)
        call sync_knot_inputs(s)
        call s%widgets%domain_groups%setVisible(s%domain_edit_knots.and.s%domain_knot_details)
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
        use forcad_studio_operations,only: activate_command
        class(*),intent(inout),optional::data
        select type(context=>data)
        type is(studio_action_binding_t)
            select case(context%command)
            case(pick_controls_command,pick_multipatch_command,pick_mode_base+1:pick_mode_base+3)
                if(context%state%feature_pick_mode==pick_action_index(context%command)-1.and..not.context%state%mesh_pick)then
                    call activate_command(context%state,pick_mode_base)
                    return
                end if
            case default
                continue
            end select
            call activate_command(context%state,context%command)
        end select
    end subroutine on_action

    module procedure restore_workspace_layout
        integer::i,panel
        logical :: visible

        s%focused_surface=.false.
        s%widgets%prefer_scene=.false.
        s%widgets%prefer_inspector=.false.
        s%widgets%prefer_domain=.false.
        s%saved_panels=.false.
        s%saved_panels(workspace_panels)=.true.
        do i=1,size(workspace_panels)
            panel=workspace_panels(i)
            visible=(panel/=5.and.panel/=6).or.(s%selected_multipatch==0.and.s%selected_mesh==0)
            call set_panel_visibility(s,panel,visible)
        end do
        call s%columns%setSizes([264,1041,342]); call s%center_rows%setSizes([488,293])
        s%normal_columns=s%columns%sizes(); s%normal_center=s%center_rows%sizes()
        s%assistant_width=default_assistant_width
        call size_assistant_column(s)
        call position_assistant_overlay(s)
        call sync_assistant_layout(s)
    end procedure restore_workspace_layout

    module procedure leave_viewport_focus
        integer::i,panel
        s%focused_surface=.false.
        do i=1,size(workspace_panels)
            panel=workspace_panels(i)
            if((panel==5.or.panel==6).and.(s%selected_multipatch>0.or.s%selected_mesh>0))cycle
            call set_panel_visibility(s,panel,s%saved_panels(panel))
        end do
        call s%columns%setSizes(s%normal_columns); call s%center_rows%setSizes(s%normal_center)
        call sync_assistant_layout(s)
    end procedure leave_viewport_focus

    module procedure toggle_canvas
        ! Canvas mode covers the docked panels without changing their requested
        ! state or which panel has priority on a compact window.
        if(.not.s%canvas_only)then
            if(.not.s%focused_surface)then
                s%normal_columns=s%columns%sizes()
                s%normal_center=s%center_rows%sizes()
            end if
            s%before_canvas_basis=s%panels(6)%isVisible()
            s%before_canvas_floating_chat=studio_assistant_is_visible(s).and..not.studio_assistant_is_docked(s)
            s%canvas_only=.true.
            call s%command_ribbon%hide()
            call s%tool_strip%hide()
            call s%widgets%leave_canvas_button%show()
            if(s%widgets%domain_requested)call cancel_ruler_extract(s)
            if(s%before_canvas_basis)call set_panel_visibility(s,6,.false.)
            if(s%before_canvas_floating_chat)call hide_studio_assistant(s)
        else
            s%canvas_only=.false.
            call s%command_ribbon%show()
            call s%tool_strip%show()
            call s%widgets%leave_canvas_button%hide()
            if(s%before_canvas_basis)call set_panel_visibility(s,6,.true.)
            if(s%before_canvas_floating_chat)call invoke_command(s,show_assistant_command)
        end if
        call sync_assistant_layout(s)
        if(.not.s%canvas_only.and..not.s%focused_surface)then
            call s%columns%setSizes(s%normal_columns)
            call s%center_rows%setSizes(s%normal_center)
        end if
        call s%surface%setFocus()
    end procedure toggle_canvas

    module procedure set_panel_visibility
        if(index==5)then
            s%widgets%domain_requested=visible
            if(.not.visible)then
                call cancel_ruler_extract(s)
                s%widgets%prefer_domain=.false.
            end if
        end if
        if(index==1)s%widgets%scene_requested=visible
        if(visible.and.(index==5.or.index==6).and..not.s%canvas_only)s%focused_surface=.false.
        if(index/=5.and.index/=8)call s%panels(index)%setVisible(visible)
        if(index==6)call s%lower_row%setVisible(visible)
        if(index==4)call s%panel_actions(index)%setChecked(visible)
        if(index==8)then
            s%widgets%inspector_requested=visible
            if(visible)then
                s%widgets%prefer_domain=.false.
                s%widgets%prefer_scene=.false.
            end if
        end if
        if(index==1.or.index==5.or.index==8)call sync_assistant_layout(s)
    end procedure set_panel_visibility

    module procedure hide_patch_plots
        ! Meshes and assemblies have no single knot domain. Leave the user's
        ! Scene, Inspector, Assistant and camera settings untouched.
        s%before_canvas_basis=.false.
        if(s%widgets%domain_requested)call set_panel_visibility(s,5,.false.)
        if(s%panels(6)%isVisible())call set_panel_visibility(s,6,.false.)
    end procedure hide_patch_plots
end submodule forcad_studio_ui_layout
