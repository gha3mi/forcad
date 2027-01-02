module forcad_studio_theme
    use qt, only: QAbstractButton,QColor,QHBoxLayout,QIcon,QLabel,QPalette,QPalette_Window,QPushButton,QVBoxLayout,QWidget
    use forcad_studio_icons, only: line_icon, stylesheet_icon, icon_chevron, icon_chevron_up, icon_chevron_right, icon_check, &
        icon_scene_branch_closed, icon_scene_branch_open, icon_close
    use forcad_studio_commands, only: canvas_command, restore_layout_command, toggle_patch_inspection_command, find_command, &
        home_command, new_project_command, open_project_command, save_project_command, save_as_command, project_folder_command, &
        import_project_command, import_iges_command, export_iges_command, export_vtk_command, export_fortran_command, &
        export_mesh_command, close_project_tab_command, screenshot_command, units_command, clean_display_command, &
        control_structure_command, primitive_command, add_patch_command, extrude_command, revolve_command, sweep_command, &
        loft_command, translate_geometry_command, rotate_geometry_command, scale_geometry_command, affine_geometry_command, &
        transform_command, edit_controls_command, edit_interval_command, insert_knot_command, remove_knot_command, &
        edit_knot_values_command, show_knots_command, domain_details_command, show_basis_command, elevate_degree_command, &
        reduce_degree_command, refine_command, split_patch_command, extract_patch_command, reverse_patch_command, &
        new_multipatch_command, edit_multipatch_command, validate_multipatch_command, interface_guides_command, &
        patch_colors_command, interface_issues_command, remove_multipatch_command, insert_assembly_knot_command, &
        elevate_assembly_degree_command, generate_mesh_command, mesh_sizing_command, mesh_pick_command, extract_section_command, &
        extract_face_command, geometry_display_command, meshes_display_command, render_display_command, mesh_shaded_command, &
        simulation_run_command, simulation_stop_command, simulation_accept_command, simulation_status_command, &
        simulation_manual_command, simulation_automatic_command, simulation_deferred_command, &
        mesh_sets_command, field_view_command, field_probe_command, &
        mesh_edges_command, fit_scene_command, fit_selection_command, fit_around_panels_command, select_tool_command, &
        orbit_tool_command, color_command, lighting_command, translucent_command, toggle_patch_visibility_command, &
        auto_fps_command, physical_knots_command, project_duplicate_command, project_remove_command, project_rename_command, &
        project_isolate_command, project_show_all_command, scene_exit_isolation_command, clear_selection_command, &
        measure_geometry_command, undo_patch_command, redo_patch_command, toggle_assistant_command, toggle_inspector_command, &
        reset_controls_command, reset_presentation_command, viewport_layer_base, parameter_lines_layer, &
        wireframe_display_command, geometry_edges_command, shaded_display_command, deform_command, project_expand_command, &
        project_collapse_command, basis_legend_command, basis_probe_command, pick_mode_base, pick_controls_command, &
        pick_multipatch_command, project_hide_selection_command, snap_command, snap_off_command, snap_vertex_command, &
        snap_closest_command, snap_grid_command, grid_spacing_command, control_drag_base, world_grid_command, &
        box_selection_command, lasso_selection_command
    use forcad_studio_core_primitives, only: point_shape, line_shape, circle_shape, arc_shape, rectangle_shape, box_shape, cylinder_shape, tube_shape


    implicit none(type, external)
    private

    public :: apply_studio_theme, studio_tooltip, studio_command_tooltip, studio_style_primary, build_opaque_panel
    public :: build_panel_header, style_panel_action
    public :: dialog_layout,size_dialog,confirm_dialog

    character(*), parameter, public :: studio_frame_edge='#34495a', studio_divider='#2a3c4c'
    character(*), parameter :: studio_primary_text='#edf5fc', studio_muted_text='#9fb7cb'
    character(*), parameter :: studio_field='#101b26', studio_field_edge='#445c70', studio_hover='#293e50'
    character(*), parameter :: studio_focus='#91eee4', studio_disabled='#8398ab'
    character(*), parameter, public :: studio_heading='#1e2d3b', studio_secondary_text='#b8ccdc'
    character(*), parameter, public :: studio_selected_fill='#1d444d', studio_active_edge='#65dfd2'
    character(*), parameter, public :: studio_panel_fill='#16222e', studio_ribbon_fill='#172431', studio_messages_fill='#15232e'
    character(*), parameter, public :: studio_viewport_controls_fill='#182735'
    character(*), parameter :: popup_fill='#1b2a37'

contains

    subroutine build_opaque_panel(panel,frame,fill,frame_name,parent)
        type(QWidget), intent(out) :: panel,frame
        character(*), intent(in) :: fill,frame_name
        class(QWidget), intent(in), optional :: parent
        type(QPalette) :: palette
        type(QVBoxLayout) :: layout

        panel=QWidget(parent)
        palette=panel%palette()
        call palette%setColor(QPalette_Window,QColor(fill))
        call panel%setPalette(palette)
        call palette%delete()
        call panel%setAutoFillBackground(.true.)
        frame=QWidget(panel)
        call frame%setObjectName(frame_name)
        layout=QVBoxLayout(panel)
        call layout%setContentsMargins(0,0,0,0)
        call layout%addWidget(frame)
    end subroutine build_opaque_panel

    subroutine build_panel_header(header,row,title,icon_kind,label)
        type(QWidget), intent(out) :: header
        type(QHBoxLayout), intent(out) :: row
        character(*), intent(in) :: title
        integer, intent(in) :: icon_kind
        type(QLabel), intent(out), optional :: label
        type(QLabel) :: glyph,caption
        type(QIcon) :: icon

        header=QWidget()
        call header%setObjectName('panelHeader')
        call header%setFixedHeight(32)
        row=QHBoxLayout(header)
        call row%setContentsMargins(10,0,5,0)
        call row%setSpacing(2)
        glyph=QLabel('')
        call glyph%setFixedSize(19,19)
        call glyph%setScaledContents(.true.)
        icon=line_icon(icon_kind,glyph)
        call icon%delete()
        call row%addWidget(glyph)
        call row%addSpacing(4)
        caption=QLabel(title)
        call caption%setObjectName('panelTitle')
        call row%addWidget(caption,1)
        if(present(label))label=caption
    end subroutine build_panel_header

    subroutine style_panel_action(button)
        class(QAbstractButton), intent(in) :: button

        call button%setFixedSize(26,26)
        call button%setIconSize(16,16)
    end subroutine style_panel_action

    subroutine dialog_layout(layout)
        use qt, only: QLayout
        class(QLayout),intent(inout) :: layout
        call layout%setContentsMargins(14,12,14,12)
        call layout%setSpacing(8)
    end subroutine

    ! Use logical Qt pixels on the parent's screen. The layout's minimum
    ! size still protects the controls on unusually small displays.
    subroutine size_dialog(dialog,parent,preferred_width,preferred_height)
        use qt, only: QDialog,QScreen,QRect,QSize
        class(QDialog),intent(inout) :: dialog
        class(QWidget),intent(in) :: parent
        integer,intent(in) :: preferred_width
        integer,optional,intent(in) :: preferred_height
        type(QScreen) :: screen
        type(QRect) :: area
        type(QSize) :: hint
        integer :: width,height

        screen=parent%screen()
        area=screen%availableGeometry()
        width=preferred_width
        if(present(preferred_height))then
            height=preferred_height
        else
            hint=dialog%sizeHint()
            height=hint%height
        end if
        if(parent%isVisible())then
            width=min(width,max(420,parent%width()-32))
            height=min(height,max(320,parent%height()-48))
        end if
        call dialog%resize(min(width,max(1,area%width-32)),min(height,max(1,area%height-64)))
    end subroutine

    logical function confirm_dialog(parent,title,question,detail,action,icon) result(confirmed)
        use qt, only: QMessageBox,QMessageBox_Icon_Question,QMessageBox_Yes,QMessageBox_Cancel
        class(QWidget),intent(in) :: parent
        character(*),intent(in) :: title,question,detail,action
        integer,optional,intent(in) :: icon
        type(QMessageBox) :: dialog
        type(QAbstractButton) :: button

        dialog=QMessageBox(parent)
        call dialog%setWindowTitle(title)
        call dialog%setIcon(QMessageBox_Icon_Question)
        call dialog%setProperty('textFormat',0)
        call dialog%setText(question)
        if(len(detail)>0)call dialog%setInformativeText(detail)
        call dialog%setStandardButtons(ior(QMessageBox_Yes,QMessageBox_Cancel))
        call dialog%setDefaultButton(QMessageBox_Cancel)
        button=dialog%button(QMessageBox_Yes)
        call button%setText(action)
        if(present(icon))call button%setIcon(line_icon(icon))
        confirmed=dialog%exec()==QMessageBox_Yes
        call dialog%delete()
    end function

    subroutine studio_style_primary(button,command)
        use forcad_studio_command_registry, only: command_visual
        class(QPushButton), intent(in) :: button
        integer,optional,intent(in) :: command

        if(present(command))then
            associate(visual=>command_visual(command,'',0))
                if(visual%glyph>0)then
                    call button%setIcon(line_icon(visual%glyph))
                    call button%setIconSize(16,16)
                end if
            end associate
        end if

        call button%setProperty('primary',.true.)
        call button%repolish()
    end subroutine studio_style_primary

    ! Keep the same underlying control metrics below the Studio stylesheet
    ! on all desktops. Qt keeps its platform style if Fusion is unavailable.
    subroutine apply_studio_theme(window)
        use qt, only: QApplication_setStyle
        class(QWidget),intent(inout) :: window
        logical,save :: installed=.false.

        if(.not.installed)installed=QApplication_setStyle('Fusion')
        call window%setStyleSheet(studio_style_sheet())
    end subroutine

    function studio_style_sheet() result(css)
        character(:), allocatable :: css,down_arrow,up_arrow,closed_branch,open_branch,check_mark
        character(:), allocatable :: closed_scene_branch,open_scene_branch,clear_button

        down_arrow=stylesheet_icon(icon_chevron,8,5,'image')
        up_arrow=stylesheet_icon(icon_chevron_up,8,5,'image')
        closed_branch=stylesheet_icon(icon_chevron_right,12,12,'image')
        open_branch=stylesheet_icon(icon_chevron,12,12,'image')
        closed_scene_branch=stylesheet_icon(icon_scene_branch_closed,9,9,'image')
        open_scene_branch=stylesheet_icon(icon_scene_branch_open,9,9,'image')
        check_mark=stylesheet_icon(icon_check,14,14,'image')
        clear_button=stylesheet_icon(icon_close,16,16,'lineedit-clear-button-icon')
        css = &
            'QWidget { color:'//studio_primary_text//'; font-family:"Inter","Segoe UI","Noto Sans","Adwaita Sans","Helvetica Neue","Sans Serif"; font-size:14px; }'// &
            'QMainWindow,QWidget#workspace,QWidget#root { background:#10161c; }'// &
            'QWidget#studioHome { background:qradialgradient(cx:.56,cy:.25,radius:.88,fx:.56,fy:.25,'// &
            'stop:0 #263f51,stop:.56 #132331,stop:1 #0e1821); }'// &
            'QLabel#studioHomeTitle { color:#f3f8fc; font-size:34px; font-weight:700; }'// &
            'QLabel#studioHomeSection { font-size:17px; font-weight:700; }'// &
            'QToolButton[sampleTile="true"] { padding:5px; background:#1b2934; border:1px solid #354c5a; '// &
            'color:'//studio_primary_text//'; font-size:14px; font-weight:600; }'// &
            'QToolButton[sampleTile="true"]:hover { background:#293d49; border-color:#698b9c; }'// &
            'QToolButton[sampleTile="true"]:focus { border-color:'//studio_focus//'; }'// &
            'QPushButton[welcomeAction="true"] { text-align:left; padding:10px 14px; '// &
            'background:#202f3a; border-color:#3b505e; color:'//studio_primary_text//'; font-size:14px; }'// &
            'QPushButton[welcomeAction="true"]:hover { background:#2b414e; border-color:#6a94aa; }'// &
            'QPushButton[primary="true"]:enabled { background:#146068; color:#f0ffff; font-weight:600;'// &
            'border-color:'//studio_active_edge//'; }'// &
            'QPushButton[primary="true"]:enabled:hover { background:#18747b; border-color:#a1e8e4; }'// &
            'QPushButton[welcomeAction="true"]:focus,QPushButton[primary="true"]:enabled:focus { border-color:'//studio_focus//'; }'// &
            'QDialog { background:'//studio_panel_fill//'; border:1px solid '//studio_frame_edge//'; }'// &
            'QDialogButtonBox,QMessageBox { dialogbuttonbox-buttons-have-icons:0; }'// &
            'QDialogButtonBox QPushButton,QMessageBox QPushButton { min-width:68px; min-height:24px; }'// &
            'QDialog QPushButton:default:enabled { border-color:'//studio_active_edge//'; }'// &
            'QDialog QPushButton:focus:enabled { border-color:'//studio_focus//'; }'// &
            'QDialog QTableWidget:focus,QDialog QListWidget:focus { border-color:'//studio_active_edge//'; }'// &
            'QDialog QHeaderView::section { color:#dbe9f3; font-weight:600; }'// &
            'QDialog QGroupBox { color:#dfebf4; font-weight:600; margin-top:10px; padding-top:5px;'// &
            'border:1px solid '//studio_divider//'; background:#1b2933; }'// &
            'QDialog QGroupBox::title { subcontrol-origin:margin; subcontrol-position:top left; left:8px; padding:0 4px; }'// &
            'QDialog QTabWidget::pane { border:1px solid '//studio_divider//'; background:#18232c; }'// &
            'QDialog QTabBar::tab:hover:!selected { background:#2a3b47; }'// &
            'QDialog QListWidget,QDialog QTableWidget {'// &
            'selection-background-color:'//studio_selected_fill//'; selection-color:#f5fbff; }'// &
            'QFileDialog QAbstractItemView { background:'//studio_field//'; alternate-background-color:#20303a; color:'//studio_primary_text//';'// &
            'selection-background-color:#396d82; selection-color:#f5fbff; border:1px solid '//studio_frame_edge//'; }'// &
            'QFileDialog QAbstractItemView:focus { border-color:'//studio_active_edge//'; }'// &
            'QLabel#studioAboutName { color:#f4f9fd; font-size:22px; font-weight:700; }'// &
            'QLabel#studioAboutVersion { color:#a0e3de; font-weight:600; }'// &
            'QTextBrowser#studioAboutInfo { background:transparent; color:#e4edf3; border:0; padding:0; }'// &
            'QDialog QLabel#studioDialogTitle,QDialog QLabel[dialogRole="title"] {'// &
            'color:#f4f9fd; font-size:17px; font-weight:650; padding:4px 8px;'// &
            'background:qlineargradient(x1:0,y1:0,x2:1,y2:0,stop:0 #233949,stop:1 '//studio_heading//');'// &
            'border:0; border-left:2px solid '//studio_active_edge//'; border-bottom:1px solid #354957; }'// &
            'QMessageBox QLabel#qt_msgbox_label { color:#f1f8fd; font-weight:600; }'// &
            'QLabel[dialogRole="detail"] { color:'//studio_secondary_text//'; }'// &
            'QLabel[dialogRole="context"] { color:#daedf6; background:#1f333e;'// &
            'border-left:2px solid '//studio_active_edge//'; padding:5px 8px; }'// &
            'QLabel[dialogRole="error"] { color:#ffd5ce; background:#382831; border:1px solid #69505a;'// &
            'border-left:2px solid #e49b9d; padding:6px 8px; }'// &
            'QWidget#brand { background:#111c27; border-bottom:1px solid '//studio_divider//'; }'// &
            'QLabel#brandTitle { font-size:17px; font-weight:650; background:transparent; }'// &
            'QLabel#studioDocumentTitle { color:'//studio_secondary_text//'; padding-left:8px; font-size:13px; font-weight:500; }'// &
            'QWidget#panel { border:1px solid '//studio_frame_edge//'; background:'//studio_panel_fill//'; }'// &
            'QWidget#panelHeader { font-weight:600; font-size:14px;'// &
            'border:0; border-bottom:1px solid '//studio_divider//'; background:'//studio_heading//'; }'// &
            'QLabel#panelTitle { color:'//studio_primary_text//'; font-size:14px; font-weight:600; border:0; background:transparent; }'// &
            'QWidget#studioToolStrip { background:'//studio_viewport_controls_fill//'; border:1px solid '//studio_frame_edge// &
            '; border-left:3px solid '//studio_active_edge//'; }'// &
            'QWidget[liveTool="true"],QWidget#studioFrameRow { background:transparent; border:0; }'// &
            'QScrollArea#studioToolScroll QComboBox { padding:2px 4px; min-height:20px; }'// &
            'QScrollArea#studioToolScroll QComboBox::drop-down { width:16px; }'// &
            'QScrollArea#studioToolScroll QScrollBar:horizontal { height:6px; }'// &
            'QScrollArea#studioToolScroll QLineEdit,QScrollArea#studioToolScroll QSpinBox,'// &
            'QScrollArea#studioToolScroll QDoubleSpinBox { padding:2px 4px; min-height:20px; }'// &
            'QScrollArea#studioToolScroll QPushButton { padding:2px 5px; min-height:20px; }'// &
            'QPushButton[toolExit="true"] { padding:0; background:transparent; border:1px solid transparent; }'// &
            'QPushButton[toolExit="true"]:hover { background:'//studio_hover//'; }'// &
            'QPushButton[toolExit="true"]:focus { border-color:'//studio_focus//'; }'// &
            'QLabel#studioToolCaption { font-weight:600; color:#daedf9; padding-right:2px; }'// &
            'QLabel#sectionHeader { font-size:14px; font-weight:600; padding:8px 12px;'// &
            'background:'//studio_heading//'; border:0; }'// &
            'QWidget#inspectorSection { background:'//studio_panel_fill//'; border:0; }'// &
            'QWidget#entityContext { background:'//studio_heading//'; border:0;'// &
            'border-left:3px solid '//studio_active_edge//'; }'// &
            'QLabel#contextIdentity { font-size:16px; font-weight:700; color:'//studio_primary_text//'; }'// &
            'QLabel#contextDimensions { font-size:12px; color:'//studio_secondary_text//'; }'// &
            'QLabel#studioNormalizedProbe { font-size:12px; color:'//studio_secondary_text//'; }'// &
            'QLabel[probeAxis] { font-size:12px; font-weight:700; }'// &
            'QLabel[probeAxis="U"],QPushButton[parameterAxis="U"] { color:#8ce0db; }'// &
            'QLabel[probeAxis="V"],QPushButton[parameterAxis="V"] { color:#a2c7fb; }'// &
            'QLabel[probeAxis="W"],QPushButton[parameterAxis="W"] { color:#eda9da; }'// &
            'QPushButton#sectionToggle { text-align:left; font-size:13px; font-weight:600;'// &
            'padding:3px 9px; min-height:20px; border:1px solid transparent; background:'//studio_heading//'; }'// &
            'QPushButton#sectionToggle:hover { background:'//studio_hover//'; }'// &
            'QPushButton#sectionToggle:checked { border:1px solid transparent; padding:3px 9px; background:'//studio_heading//'; }'// &
            'QPushButton#sectionToggle:focus { border-color:'//studio_focus//'; }'// &
            'QPushButton#probeReset { background:#22313d; padding:2px 6px; }'// &
            'QPushButton#probeReset:hover { background:'//studio_hover//'; }'// &
            'QPushButton#studioRepairDiagnostic { margin-bottom:7px; }'// &
            'QLabel { background:transparent; border:0; }'// &
            'QLabel#muted { color:'//studio_secondary_text//'; }'// &
            'QWidget#studioSelectedControl { background:#1c2f39; border-top:1px solid #345463; }'// &
            'QLabel#muted:disabled { color:'//studio_disabled//'; }'

        css = css//( &
            'QMenu { color:'//studio_primary_text//'; background:'//popup_fill//'; border:1px solid '//studio_frame_edge//'; padding:4px; }'// &
            'QMenu::item { padding:5px 27px 5px 10px; border-left:2px solid transparent; }'// &
            'QMenu::item:selected:enabled { color:#f5fbff; background:'//studio_selected_fill//';'// &
            'border-left-color:'//studio_active_edge//'; }'// &
            'QMenu#studioViewportContext::item:disabled, QMenu#studioProjectContextMenu::item:disabled {'// &
            'color:'//studio_secondary_text//'; }'// &
            'QMenu[viewportMenu="true"]::item { padding:4px 20px 4px 8px; }'// &
            'QMenu[viewportMenu="true"]::item:checked { color:#e5ffff; background:'//studio_selected_fill//';'// &
            'border-left-color:'//studio_active_edge//'; }'// &
            'QMenu[viewportMenu="true"]::item:selected:enabled { background:#315367; border-left-color:'//studio_focus//'; }'// &
            'QMenu[viewportMenu="true"]::indicator:checked { '//check_mark//' width:13px; height:13px; }'// &
            'QMenu::separator { background:'//studio_divider//'; height:1px; margin:3px 7px; }')

        css = css//( &
            'QTabWidget#studioRibbonTabs::pane { border:0; background:transparent; }'// &
            'QWidget#studioRibbonPage { background:'//studio_ribbon_fill//'; border:0; }'// &
            'QScrollArea#studioRibbonStrip { border-top:1px solid '//studio_divider//'; }'// &
            'QScrollArea#studioRibbonStrip QScrollBar:horizontal { height:7px; }'// &
            'QScrollArea#studioRibbonStrip QScrollBar::handle:horizontal:hover { background:#6f8e9e; }'// &
            'QTabWidget#studioRibbonTabs QTabBar { background:transparent; border:0; }'// &
            'QTabWidget#studioRibbonTabs QTabBar::tab { color:'//studio_muted_text//'; background:transparent;'// &
            'padding:5px 11px; margin-right:3px; min-height:19px; '// &
            'border:1px solid transparent; border-bottom-width:2px; font-size:13px; font-weight:600; }'// &
            'QTabWidget#studioRibbonTabs QTabBar::tab:hover { background:#223846; color:#edf8ff; }'// &
            'QTabWidget#studioRibbonTabs QTabBar::tab:selected { color:#edf8ff; background:#213847;'// &
            'border-bottom-color:'//studio_active_edge//'; }'// &
            'QTabWidget#studioRibbonTabs QTabBar::tab:selected:focus { border-color:'//studio_active_edge//'; }')

        css = css//( &
            'QWidget#studioViewportControlsFrame { background:'//studio_viewport_controls_fill// &
            '; border:1px solid '//studio_frame_edge//'; }'// &
            'QWidget#studioViewerDivider { background:'//studio_divider//'; }'// &
            'QLabel#studioCanvasMeshValue { color:#c5dbeb; font-weight:600; }'// &
            'QSlider[viewportSlider="true"] { background:transparent; border:0; }'// &
            'QSlider[viewportSlider="true"]::groove:horizontal { height:4px; background:#385061; }'// &
            'QSlider[viewportSlider="true"]::add-page:horizontal { background:#385061; }'// &
            'QSlider[viewportSlider="true"]::sub-page:horizontal { background:#629ca6; }'// &
            'QSlider[viewportSlider="true"]::handle:horizontal { width:9px; margin:-5px 0; background:#a6e9ea; }'// &
            'QSlider[viewportSlider="true"]::handle:horizontal:hover,QSlider[viewportSlider="true"]::handle:horizontal:focus {'// &
            'background:#defcff; }'// &
            'QWidget#studioPlotControls { border-bottom:1px solid '//studio_divider//'; }'// &
            'QToolButton { border:1px solid transparent; padding:3px;'// &
            'background:transparent; } QToolButton:hover { background:'//studio_hover//'; }'// &
            'QToolButton:checked { background:'//studio_selected_fill//'; border-color:'//studio_active_edge//'; }'// &
            'QToolButton#studioDomainKnotMenu { padding:0; }'// &
            'QToolButton#studioDomainKnotMenu::menu-indicator { image:none; width:0; }'// &
            'QToolButton#studioProjectActionsButton,QToolButton#studioSceneFilterButton { padding:0; }'// &
            'QToolButton#studioProjectActionsButton::menu-indicator,'// &
            'QToolButton#studioSceneFilterButton::menu-indicator { image:none; width:0; }'// &
            'QToolButton#studioSceneFilterButton { background:#202f3a; border-color:'//studio_field_edge//'; }'// &
            'QToolButton#studioSceneFilterButton:hover { background:'//studio_hover//'; border-color:#5f7f90; }'// &
            'QToolButton#studioSceneFilterButton:checked { background:'//studio_selected_fill//'; border-color:#62b6ba; }'// &
            'QToolButton#studioSceneFilterButton:focus { border-color:'//studio_focus//'; }'// &
            'QAbstractButton[panelScope="true"] { background:'//studio_selected_fill//'; color:'//studio_primary_text//';'// &
            'border:1px solid #47737c; padding:2px 6px; font-size:13px; }'// &
            'QAbstractButton[panelScope="true"]:hover { background:#29565e; border-color:'//studio_active_edge//'; }'// &
            'QAbstractButton[panelScope="true"]:focus { border-color:'//studio_focus//'; }'// &
            'QToolButton#studioSceneExitIsolation { color:#f7d8a4; background:#352e25;'// &
            'border-color:#6c5943; margin:0 8px 4px; }'// &
            'QToolButton#studioSceneExitIsolation:hover { background:#493b2b; border-color:#ac895b; }'// &
            'QLabel#studioSceneEmptyTitle { color:#c9d9e4; font-weight:600; padding-bottom:3px; }'// &
            'QToolButton[viewerSettings="true"] { padding:0; background:transparent; }'// &
            'QToolButton[viewerSettings="true"]:hover,QToolButton[viewerSettings="true"]:pressed { background:'//studio_hover//'; }'// &
            'QToolButton[viewerSettings="true"]::menu-indicator { image:none; width:0; }'// &
            'QToolButton[viewportMenu="true"] { padding:0 11px 0 1px; }'// &
            'QToolButton[viewportMenu="true"]::menu-indicator { '//down_arrow// &
            'subcontrol-origin:border; subcontrol-position:right center; right:3px; width:7px; height:5px; }'// &
            'QToolButton[viewportSplit="true"] { padding:0 12px 0 0; }'// &
            'QToolButton[viewportSplit="true"]::menu-button { width:11px; border-left:1px solid '//studio_divider//'; }'// &
            'QToolButton[viewportSplit="true"]::menu-button:hover { background:'//studio_hover//'; }'// &
            'QToolButton[viewportSplit="true"]::menu-arrow { '//down_arrow//' width:7px; height:5px; }'// &
            'QToolButton[viewportMenu="true"]:checked {'// &
            'background:'//studio_selected_fill//'; border-color:'//studio_active_edge//'; }'// &
            'QToolButton[viewportMenu="true"]:focus,QPushButton#studioExitCanvasOnly:focus {'// &
            'background:#315367; border-color:'//studio_focus//'; }'// &
            'QPushButton#studioExitCanvasOnly { padding:0; background:'//studio_heading//'; border-color:'//studio_frame_edge//'; }'// &
            'QPushButton#studioExitCanvasOnly:hover { background:'//studio_hover//'; border-color:'//studio_active_edge//'; }'// &
            'QWidget#studioDomainKnotTools { background:'//studio_panel_fill//'; border-top:1px solid '//studio_divider//'; }')

        css = css//( &
            'QToolButton:focus,QPushButton:focus { border-color:'//studio_focus//'; }'// &
            'QPushButton { border:1px solid '//studio_field_edge//'; min-height:22px;'// &
            'padding:2px 9px; background:#25323d; }'// &
            'QPushButton:hover { background:'//studio_hover//'; border-color:#6d8b9c; }'// &
            'QPushButton:pressed { background:#1d4b53; }'// &
            'QPushButton:checked { background:'//studio_selected_fill//'; border:1px solid '//studio_active_edge//'; }')

        css = css//( &
            'QWidget#studioRibbonFrame { background:'//studio_ribbon_fill//'; border:0; border-bottom:1px solid '//studio_frame_edge//'; }'// &
            'QWidget#ribbonGroup { background:transparent; border:0; border-left:1px solid '//studio_divider//'; }'// &
            'QWidget#ribbonGroup[firstRibbonGroup="true"] { border-left:0; }'// &
            'QWidget#ribbonGroup QComboBox { min-height:20px; padding:1px 18px 1px 6px; }'// &
            'QWidget#ribbonGroup QComboBox::drop-down { width:18px; }'// &
            'QPushButton#studioUpdateMeshes { min-height:20px; padding-top:1px; padding-bottom:1px; }'// &
            'QWidget#studioRibbonQuickDivider { background:'//studio_divider//'; }'// &
            'QToolButton[ribbonQuickAction="true"] { padding:3px 7px; font-size:13px;'// &
            ' color:#dce9f1; background:transparent; border:1px solid transparent; }'// &
            'QToolButton[ribbonQuickAction="true"]:hover { background:'//studio_hover//'; }'// &
            'QToolButton[ribbonQuickAction="true"]:checked { background:'//studio_selected_fill//'; border-color:'//studio_active_edge//'; }'// &
            'QToolButton[ribbonQuickAction="true"]:focus { border-color:'//studio_focus//'; }'// &
            'QToolButton[ribbonQuickAction="true"]:disabled { color:'//studio_disabled//'; }'// &
            'QLabel#ribbonCaption { color:'//studio_muted_text//'; font-size:12px; font-weight:500;'// &
            'padding:0 4px; background:transparent; }'// &
            'QToolButton[ribbonTile="true"] { padding:2px 4px; '// &
            'font-size:13px; font-weight:600; color:'//studio_primary_text//'; }'// &
            'QToolButton[ribbonStacked="true"] { padding:0 4px; }'// &
            'QScrollArea[compactCommandRibbon="true"] QToolButton[ribbonStacked="true"] { padding:0; }'// &
            'QToolButton[ribbonTile="true"]:hover { background:'//studio_hover//'; border-color:#537388; }'// &
            'QToolButton[ribbonTile="true"]:pressed { background:#203743; border-color:#76a5b7; }'// &
            'QToolButton[ribbonTile="true"]:checked { background:'//studio_selected_fill//'; border-color:'//studio_active_edge//'; }'// &
            'QToolButton[ribbonTile="true"]:focus { border-color:'//studio_focus//'; }'// &
            'QToolButton[ribbonTile="true"]:disabled { color:'//studio_disabled//'; background:transparent; border-color:transparent; }'// &
            'QToolButton[ribbonPrimary="true"] { background:#244b53; border-color:#447a80; }'// &
            'QToolButton[ribbonPrimary="true"]:hover { background:#2c5d65; border-color:#6fa5aa; }'// &
            'QToolButton[ribbonTile="true"]::menu-indicator { '//down_arrow// &
            'width:8px; height:5px; subcontrol-origin:padding; subcontrol-position:top right; top:4px; right:2px; }'// &
            'QToolButton[ribbonTile="true"]::menu-button { width:13px; border:0; border-left:1px solid #3a5366; }'// &
            'QToolButton[ribbonTile="true"]::menu-button:hover { background:'//studio_hover//'; }'// &
            'QToolButton[ribbonTile="true"]::menu-arrow { '//down_arrow//' width:8px; height:5px; }')

        css = css//( &
            'QPushButton#axisTab { min-height:26px; padding:1px 8px; font-size:13px;'// &
            'background:'//studio_heading//'; border-color:'//studio_frame_edge//'; }'// &
            'QPushButton#axisTab:hover { background:'//studio_hover//'; }'// &
            'QPushButton#axisTab:checked { background:'//studio_selected_fill//'; border-color:'//studio_active_edge//'; }'// &
            'QPushButton#axisTab:focus { border-color:'//studio_focus//'; }'// &
            'QPushButton#entity:checked { border-bottom:3px solid '//studio_active_edge//'; padding-bottom:0; font-weight:600; }'// &
            'QPushButton#titleControl,QWidget#panelHeader QAbstractButton { padding:0; border:1px solid transparent;'// &
            'background:transparent; }'// &
            'QPushButton#titleControl:hover,QWidget#panelHeader QAbstractButton:hover { background:'//studio_hover//'; }'// &
            'QWidget#panelHeader QAbstractButton:checked { background:'//studio_selected_fill//'; border-color:'//studio_active_edge//'; }'// &
            'QWidget#panelHeader QPushButton#panelClose:hover,QWidget#panelHeader QPushButton#studioAssistantClose:hover {'// &
            'background:#593844; border-color:#805160; }'// &
            'QPushButton#titleControl[windowClose="true"]:hover { background:#703744; }'// &
            'QPushButton#titleControl:focus,QWidget#panelHeader QAbstractButton:focus { border-color:'//studio_focus//'; }'// &
            'QPushButton#viewportTool,QPushButton[viewerTool="true"] {'// &
            'min-height:22px; padding:0; background:transparent; border:1px solid transparent; }'// &
            'QPushButton#viewportTool:hover,QPushButton[viewerTool="true"]:hover { background:'//studio_hover//'; }'// &
            'QPushButton#viewportTool:checked,QPushButton[viewerTool="true"]:checked {'// &
            'background:'//studio_selected_fill//'; border-color:'//studio_active_edge//'; }'// &
            'QPushButton#viewportTool:focus,QPushButton[viewerTool="true"]:focus { border-color:'//studio_focus//'; }'// &
            'QWidget:disabled,QPushButton:disabled { color:'//studio_disabled//'; }'// &
            'QDoubleSpinBox,QSpinBox,QLineEdit,QTextEdit,QPlainTextEdit { background:'//studio_field//'; border:1px solid '//studio_field_edge//';'// &
            'min-height:20px; padding:2px 7px; selection-background-color:#256176; }'// &
            'QDoubleSpinBox:hover,QSpinBox:hover,QLineEdit:hover { border-color:#6a8799; }'// &
            'QDoubleSpinBox:focus,QSpinBox:focus,QLineEdit:focus,QTextEdit:focus,QPlainTextEdit:focus { border-color:'//studio_focus//'; }'// &
            'QLineEdit { '//clear_button//' }')

        css = css//( &
            'QComboBox { background:'//studio_field//'; border:1px solid '//studio_field_edge//'; '// &
            'padding:3px 24px 3px 8px; min-height:22px; }'// &
            'QComboBox:hover,QComboBox:focus { border-color:'//studio_focus//'; }'// &
            'QComboBox::drop-down { width:22px; border:0; }'// &
            'QComboBox::down-arrow { '//down_arrow//' width:8px; height:5px; }'// &
            'QComboBox QAbstractItemView { background:'//popup_fill//'; border:1px solid '//studio_frame_edge//';'// &
            'selection-background-color:'//studio_selected_fill//'; selection-color:'//studio_primary_text//'; }'// &
            'QDoubleSpinBox::up-button,QSpinBox::up-button { width:14px; border:0; background:#1c2832; }'// &
            'QDoubleSpinBox::down-button,QSpinBox::down-button { width:14px; border:0; background:#1c2832; }'// &
            'QDoubleSpinBox::up-arrow,QSpinBox::up-arrow { '//up_arrow// &
            'width:7px; height:4px; }'// &
            'QDoubleSpinBox::down-arrow,QSpinBox::down-arrow { '//down_arrow// &
            'width:7px; height:4px; }'// &
            'QCheckBox { spacing:7px; background:transparent; min-height:19px; }'// &
            'QCheckBox::indicator { width:13px; height:13px; border:1px solid #bac8d4;'// &
            'background:#17212a; }'// &
            'QCheckBox::indicator:checked {'// &
            'background:#187f8b; border:1px solid '//studio_active_edge//';'// &
            check_mark//' }'// &
            'QCheckBox:focus::indicator { border-color:'//studio_focus//'; }')

        css = css//( &
            'QTreeWidget { background:transparent; border:0; padding:4px 2px; outline:0;'// &
            'show-decoration-selected:1; selection-background-color:'//studio_selected_fill//'; }'// &
            'QTreeWidget::item { height:23px; border:1px solid transparent; }'// &
            'QTreeWidget::item:selected { border:1px solid '//studio_active_edge//'; }'// &
            'QTreeWidget::branch { background:transparent; }'// &
            'QTreeWidget::branch:has-children:closed { '//closed_branch//' }'// &
            'QTreeWidget::branch:has-children:open { '//open_branch//' }'// &
            'QTreeWidget#studioProjectTree { border:1px solid transparent; padding:0 3px 2px;'// &
            'alternate-background-color:#1b2630; selection-background-color:'//studio_selected_fill//';'// &
            'qproperty-indentation:12; qproperty-textElideMode:ElideMiddle; qproperty-verticalScrollMode:ScrollPerPixel; }'// &
            'QTreeWidget#studioProjectTree:focus { border-color:'//studio_field_edge//'; }'// &
            'QTreeWidget#studioProjectTree::branch:has-children:closed { '//closed_scene_branch//' }'// &
            'QTreeWidget#studioProjectTree::branch:has-children:open { '//open_scene_branch//' }'// &
            'QTreeWidget#studioProjectTree::item { height:25px; border:0; padding:0 1px; }'// &
            'QTreeWidget#studioProjectTree::item:hover:!selected { background:'//studio_hover//'; }'// &
            'QTreeWidget#studioProjectTree::item:selected,QTreeWidget#studioProjectTree::branch:selected {'// &
            'background:'//studio_selected_fill//'; color:#f5fbff; border:0; }')

        css = css//( &
            'QTableWidget { background:'//studio_field//'; alternate-background-color:#1e2b36; gridline-color:#354653; border:1px solid #3d4f5c;'// &
            'selection-background-color:'//studio_selected_fill//'; }'// &
            'QTableWidget::item { padding:1px 3px; }'// &
            'QTableWidget#knotTable { color:#ecf4fa; font-size:13px; background:'//studio_field//'; alternate-background-color:#20303a;'// &
            'gridline-color:'//studio_divider//'; border-color:'//studio_frame_edge//'; qproperty-verticalScrollMode:ScrollPerItem;'// &
            'selection-background-color:'//studio_selected_fill//'; selection-color:#f5fbff; }'// &
            'QTableWidget#knotTable:focus { border-color:'//studio_active_edge//'; }'// &
            'QTableWidget#knotTable QHeaderView { font-size:12px; font-weight:600; }'// &
            'QTableWidget#knotTable QHeaderView::section { color:'//studio_secondary_text//'; background:'//studio_heading//'; padding:0 4px; }'// &
            'QTableWidget#knotTable::item { padding:0 4px; }'// &
            'QTableWidget#knotTable::item:hover:!selected { background:'//studio_hover//'; }'// &
            'QTableCornerButton::section,QAbstractScrollArea::corner { background:#26323d; border:0; }'// &
            'QHeaderView { background:#18232c; }'// &
            'QHeaderView::section { background:#26323d; border:0; border-right:1px solid #3a4855;'// &
            'border-bottom:1px solid #3a4855; padding:3px; }'// &
            'QTabWidget::pane { border:0; background:transparent; }'// &
            'QTabBar::tab { background:#222e39; border:1px solid #35424e; '// &
            'padding:6px 7px; margin:0; }'// &
            'QTabBar::tab:selected { background:'//studio_selected_fill//'; border-color:'//studio_active_edge//'; }'// &
            'QWidget#studioPanelResizeGuide { background:'//studio_active_edge//'; }'// &
            'QSplitterHandle { qproperty-autoFillBackground:true; }'// &
            'QSplitter::handle { background:#182735; }'// &
            'QSplitter::handle:horizontal { border-left:3px solid #182735; border-right:3px solid #182735;'// &
            'background:'//studio_divider//'; }'// &
            'QWidget#studioStatusContent { background:#151e27; border-top:1px solid '//studio_frame_edge//' }'// &
            'QWidget#studioStatusContent QLabel,QWidget#studioStatusContent QToolButton { font-size:13px; }'// &
            'QLabel#studioStatusScene,QLabel#studioViewportPerformance { color:'//studio_secondary_text//';'// &
            'border-left:1px solid '//studio_frame_edge//'; padding:0 6px; }'// &
            'QLabel#studioViewportPerformance { color:#80dcd3; }'// &
            'QProgressBar#studioStatusProgress { background:#314755; border:0; border-radius:3px; }'// &
            'QProgressBar#studioStatusProgress::chunk { background:'//studio_active_edge//'; border-radius:3px; }'// &
            'QLabel#studioProgressLabel { color:#d4e4ef; }QLabel#studioProgressValue { color:#80dcd3; }'// &
            'QLabel#studioStatusGuidance { color:#d4e4ef; }'// &
            'QLabel#studioStatusGuidance[warning="true"] { color:#ffcd89; }'// &
            'QWidget#studioStatusContent QToolButton { color:#c1d5e1; background:transparent; border:1px solid transparent;'// &
            'border-left-color:'//studio_frame_edge//'; padding:2px 5px; min-height:19px; }'// &
            'QWidget#studioStatusContent QToolButton#studioStatusAssistant { color:#b9e2e3; }'// &
            'QWidget#studioStatusContent QToolButton#studioStatusAssistant[approval="true"] { color:#ffcd89; background:#3b3026; }'// &
            'QWidget#studioStatusContent QToolButton:hover { background:'//studio_hover//'; border-left-color:'//studio_active_edge//'; }'// &
            'QWidget#studioStatusContent QToolButton:focus { background:'//studio_hover//'; border-color:'//studio_focus//'; }'// &
            'QWidget#studioMessagesFrame { background:'//studio_messages_fill//'; border:1px solid '//studio_frame_edge//'; }'// &
            'QPlainTextEdit#studioMessagesList { background:#14212b; border:1px solid #364b5b; padding:6px; }'// &
            'QScrollBar:vertical { width:8px; background:#17212a; }'// &
            'QScrollBar::handle:vertical { min-height:24px; background:#4c6474; }'// &
            'QScrollBar::add-line:vertical,QScrollBar::sub-line:vertical { height:0; }'// &
            'QScrollBar:horizontal { height:8px; background:#17212a; }'// &
            'QScrollBar::handle:horizontal { min-width:24px; background:#4c6474; }'// &
            'QScrollBar::add-line:horizontal,QScrollBar::sub-line:horizontal { width:0; }'// &
            'QScrollBar::add-page:horizontal,QScrollBar::sub-page:horizontal { background:#17212a; }'// &
            'QScrollArea { background:transparent; border:0; }'// &
            'QScrollArea>QWidget>QWidget { background:transparent; }')
    end function studio_style_sheet

    function studio_tooltip(title, description, shortcut) result(tip)
        character(*), intent(in) :: title
        character(*), intent(in), optional :: description, shortcut
        character(:), allocatable :: tip

        tip=trim(title)
        if(len(tip)==0)return
        if(present(shortcut))then
            if(len_trim(shortcut)>0)tip=tip//' · '//trim(shortcut)
        end if
        if(present(description))then
            if(len_trim(description)>0)tip=tip//' · '//trim(description)
        end if
    end function studio_tooltip

    function studio_command_tooltip(command, title, shortcut) result(tip)
        integer, intent(in) :: command
        character(*), intent(in) :: title
        character(*), intent(in), optional :: shortcut
        character(:), allocatable :: tip, description

        select case(command)
        case(0); description='This tool is planned for a later ForCAD Studio release.'
        case(home_command); description='Return to the start page. The current project remains available to resume.'
        case(new_project_command); description='Start an empty project and choose its working folder.'
        case(open_project_command); description='Open an existing ForCAD Studio project.'
        case(save_project_command); description='Save the current geometry, meshes, and project settings.'
        case(save_as_command); description='Save the current project under a new name or location.'
        case(close_project_tab_command); description='Close the active project tab. ForCAD Studio checks for unsaved changes.'
        case(project_folder_command); description='Choose where the project stores its inputs and generated files.'
        case(import_project_command); description='Add geometry and meshes from another ForCAD Studio project to this one.'
        case(import_iges_command); description='Add curves and surfaces from an IGES file to the current scene.'
        case(export_iges_command); description='Write the selected curve or surface to an IGES file.'
        case(export_vtk_command); description='Write the selected geometry or multipatch to a VTK file.'
        case(export_fortran_command); description='Export the project geometry, multipatches, and meshes as a standalone Fortran program.'
        case(export_mesh_command); description='Export the generated mesh nodes and cell connectivity as VTK.'
        case(screenshot_command); description='Save a workspace image in the project’s screenshot folder.'
        case(units_command); description='Choose the length unit used for dimensions and measurements.'
        case(primitive_command); description='Choose a basic shape and enter its dimensions and placement.'
        case(primitive_command+point_shape); description='Place a point at an exact XYZ position.'
        case(primitive_command+line_shape); description='Create a straight segment between two XYZ endpoints.'
        case(primitive_command+circle_shape); description='Create a circle in the placement plane from a center and radius.'
        case(primitive_command+arc_shape); description='Create a circular segment from a center, radius, start angle, and sweep.'
        case(primitive_command+rectangle_shape); description='Create a rectangular surface in the placement plane from a corner, width, and height.'
        case(primitive_command+box_shape); description='Create a box volume from a corner and its three side lengths.'
        case(primitive_command+cylinder_shape); description='Create a cylindrical surface along the placement normal from a base center, radius, and height.'
        case(primitive_command+tube_shape); description='Create a hollow volume along the placement normal from two radii and a height.'
        case(add_patch_command); description='Choose a source patch, name the copy and set its offset in the working frame.'
        case(extrude_command); description='Extend a curve or surface along a specified direction and distance.'
        case(revolve_command); description='Rotate a curve or surface profile around an axis through a specified angle.'
        case(sweep_command); description='Move a curve or surface profile along a guide curve.'
        case(loft_command); description='Build geometry through an ordered series of curves or surfaces.'
        case(translate_geometry_command); description='Move the selection using viewport handles or exact coordinates.'
        case(rotate_geometry_command); description='Rotate the selection with viewport handles or exact angles.'
        case(scale_geometry_command); description='Resize the selection using viewport handles or axis scale factors.'
        case(deform_command); description='Reshape the selection with a NURBS control lattice. Edit its handles, weights, knots and degree in the 3D view.'
        case(affine_geometry_command); description='Enter an exact affine matrix, offset, and optional pivot.'
        case(transform_command); description='Focus the active transform inputs or start Move.'
        case(edit_controls_command); description='Edit control-point coordinates and weights for a patch or multipatch.'
        case(edit_interval_command); description='Choose a direction and set its parameter bounds.'
        case(insert_knot_command); description='Choose a direction and insert a knot while preserving the patch shape.'
        case(remove_knot_command); description='Choose a direction and remove a knot or reduce its multiplicity within a tolerance.'
        case(edit_knot_values_command); description='Choose a direction and edit its interior knot values.'
        case(show_knots_command); description='Open Parameter Space with knot controls on the active axis.'
        case(domain_details_command); description='Show exact knot values and multiplicities for the active axis.'
        case(show_basis_command); description='Inspect basis functions and first derivatives along the active axis.'
        case(elevate_degree_command); description='Choose a direction and increase its degree while preserving the patch shape.'
        case(reduce_degree_command); description='Choose a direction and lower its degree within a specified tolerance.'
        case(refine_command); description='Choose one or all directions to split knot spans and optionally elevate degree.'
        case(split_patch_command); description='Choose a direction and divide the patch at an exact parameter value.'
        case(extract_patch_command); description='Create a patch from a range in a direction you choose.'
        case(reverse_patch_command); description='Choose a direction to reverse its parameter traversal.'
        case(new_multipatch_command); description='Connect existing patches by explicitly pairing their boundaries.'
        case(edit_multipatch_command); description='Change the selected multipatch members or interface definitions.'
        case(patch_colors_command); description='Distinguish neighboring patches without changing their saved colors.'
        case(interface_guides_command); description='Color joins by continuity. Hover to inspect or click to edit a join.'
        case(interface_issues_command); description='Find invalid, ambiguous and unjoined boundaries in this multipatch.'
        case(validate_multipatch_command); description='Check geometry matching and continuity across multipatch interfaces.'
        case(insert_assembly_knot_command); description='Insert knots in a starting direction and propagate to connected directions.'
        case(elevate_assembly_degree_command); description='Elevate a starting degree and propagate to connected directions.'
        case(remove_multipatch_command); description='Remove the assembly and keep its member patches.'
        case(generate_mesh_command); description='Generate or replace the selected geometry’s structured mesh.'
        case(mesh_sizing_command); description='Use axis handles or enter a target size. Existing meshes update after you pause.'
        case(extract_section_command); description='Create an exact native section at a literal U, V, or W value.'
        case(extract_face_command); description='Create an editable surface from a selected volume boundary.'
        case(mesh_sets_command); description='Group nodes, cells or cell sides on a mesh, or coefficients and elements on geometry.'
        case(simulation_run_command); description='Run the connected solver using the current inputs.'
        case(simulation_stop_command); description='Request cancellation and discard the unfinished result.'
        case(simulation_accept_command); description='Store the completed fields in the project as one undoable edit.'
        case(simulation_manual_command); description='Run the connected solver only on request.'
        case(simulation_automatic_command); description='Run the connected solver after each change to its inputs.'
        case(simulation_deferred_command); description='Wait for a pause in editing before running the connected solver.'
        case(simulation_status_command); description='Check the state of the external solver.'
        case(field_view_command); description='Display a result with color and deformation or play recorded steps.'
        case(field_probe_command); description='Read a result or plot its time history at one entity ID.'
        case(mesh_pick_command); description='Select individual cells in visible meshes. Press Esc to clear the selection.'
        case(geometry_display_command); description='Show or hide geometry and its guides.'
        case(meshes_display_command); description='Show or hide generated meshes. Individual visibility settings are retained.'
        case(render_display_command); description='Use project materials, textures and lighting. Switch off for simple shading.'
        case(mesh_shaded_command); description='Fill mesh faces where the source geometry is hidden or sectioned.'
        case(mesh_edges_command); description='Show or hide meshes that belong to the selection.'
        case(auto_fps_command); description='Adjust detail during navigation to target the requested frame rate.'
        case(clean_display_command); description='Show the shaded scene with CAD control guides turned off.'
        case(control_structure_command); description='Show the control net, control points, and parameter lines for the selection.'
        case(wireframe_display_command); description='Draw geometry and mesh edges without filled faces.'
        case(geometry_edges_command); description='Show or hide boundary edges on shaded geometry. Wireframe always shows edges.'
        case(shaded_display_command); description='Show filled geometry with the current edge and quality settings.'
        case(fit_scene_command); description='Frame visible geometry and meshes.'
        case(fit_selection_command); description='Frame the selected objects.'
        case(fit_around_panels_command); description='Fit the scene between open panels.'
        case(box_selection_command); description='Drag right to enclose or left to cross. Shift adds, Ctrl toggles, Esc cancels.'
        case(lasso_selection_command); description='Draw around or across objects. Shift adds, Ctrl toggles, Esc cancels.'
        case(select_tool_command); description='Pick objects or elements in the viewport.'
        case(pick_mode_base); description='Pick the feature under the pointer.'
        case(pick_mode_base+1); description='Pick faces on surfaces and volumes.'
        case(pick_mode_base+2); description='Pick a boundary edge.'
        case(pick_mode_base+3); description='Pick a corner or curve endpoint.'
        case(pick_controls_command); description='Select and drag control points.'
        case(pick_multipatch_command); description='Pick an entire multipatch through any member.'
        case(snap_command); description='Toggle snapping. Hold Shift to snap temporarily.'
        case(snap_off_command); description='Turn off snapping and keep the last target.'
        case(snap_vertex_command); description='Snap to a nearby corner or endpoint.'
        case(snap_closest_command); description='Snap to the nearest point on visible geometry.'
        case(snap_grid_command); description='Snap to the working grid at the chosen spacing.'
        case(grid_spacing_command); description='Set the snap interval in project display units.'
        case(control_drag_base); description='Drag a control point without an axis constraint.'
        case(control_drag_base+1:control_drag_base+3); description='Drag along this axis of the working frame.'
        case(control_drag_base+4); description='Drag in the working XY plane at constant local Z.'
        case(world_grid_command); description='Show or hide the working grid.'
        case(orbit_tool_command); description='Drag to rotate the camera around the displayed scene.'
        case(lighting_command); description='Edit project lights, exposure and display output.'
        case(color_command); description='Edit color, opacity, metallic and roughness for a patch or multipatch.'
        case(translucent_command); description='Toggle transparency to see geometry behind the selection.'
        case(toggle_patch_visibility_command); description='Show or hide the selected geometry in the scene.'
        case(physical_knots_command); description='Show knot locations on selected curves and knot-span boundaries on selected surfaces and volumes.'
        case(viewport_layer_base); description='Show filled faces on selected surfaces and volumes.'
        case(viewport_layer_base+1); description='Show a sampled grid across visible surface and volume faces.'
        case(viewport_layer_base+2); description='Connect the control points of the selected geometry.'
        case(viewport_layer_base+3); description='Show control points on the selected geometry.'
        case(viewport_layer_base+parameter_lines_layer-1)
            description='Show evenly sampled lines on the selected surface or volume, or sample marks and a direction arrow on the selected curve.'
        case(project_duplicate_command); description='Copy the selected patch in place, keeping its appearance.'
        case(project_rename_command); description='Change the selected scene object’s name.'
        case(project_remove_command); description='Remove the selected objects from the scene. Undo restores them.'
        case(project_isolate_command); description='Show only the selection until you exit isolation.'
        case(project_hide_selection_command); description='Hide the selected items without deleting them.'
        case(project_expand_command); description='Expand all branches in the Scene tree.'
        case(project_collapse_command); description='Collapse all branches without hiding objects.'
        case(basis_legend_command); description='Show or hide the series key in the basis plot.'
        case(basis_probe_command); description='Mark the probe position in the basis plot.'
        case(project_show_all_command); description='Show all scene objects and exit isolation.'
        case(scene_exit_isolation_command); description='Restore the visibility settings from before isolation.'
        case(clear_selection_command); description='Deselect every item in the scene and viewport.'
        case(measure_geometry_command); description='Measure geometry or two vertices. Choose Show on model to keep the result in the viewer.'
        case(undo_patch_command); description='Reverse the last ForCAD Studio edit.'
        case(redo_patch_command); description='Reapply the last undone edit.'
        case(find_command); description='Search ForCAD Studio commands and run them from the keyboard.'
        case(toggle_assistant_command); description='Show or hide the Assistant.'
        case(toggle_inspector_command); description='Show or hide geometry, mesh, and parameter details.'
        case(toggle_patch_inspection_command); description='Show or hide Parameter Space and the Basis Plot together.'
        case(canvas_command); description='Hide the ribbon and panels to focus on the viewport. Repeat to restore them.'
        case(restore_layout_command); description='Bring the workspace panels back to the default arrangement.'
        case(reset_controls_command); description='Reset the camera, display settings, and active tools.'
        case(reset_presentation_command); description='Reset the view and tools, restore the panel layout, and clear saved workspace preferences.'
        case default; description=''
        end select
        tip=studio_tooltip(title,description,shortcut)
    end function studio_command_tooltip
end module forcad_studio_theme
