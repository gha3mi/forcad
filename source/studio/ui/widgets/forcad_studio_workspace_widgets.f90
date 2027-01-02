module forcad_studio_workspace_widgets
    use, intrinsic :: iso_fortran_env, only: int64
    use, intrinsic :: iso_c_binding, only: c_double
    use qt, only: QObject, QWidget, QToolButton, QRegularExpressionValidator, QLineEdit, QPushButton, QAction, QLabel, &
        QCheckBox, QComboBox, QTimer, QSlider, QSpinBox, QDoubleSpinBox, QTabWidget, QTreeWidget, QTreeWidgetItem, QIcon, &
        QFontMetrics, Qt_ElideRight
    use forcad_studio_mesh,only: mesh_rule_t
    use forcad_studio_icons, only: line_icon
    use forcad_studio_status_hints, only: set_status_hint
    use forcad_studio_commands, only: viewport_style_count
    implicit none(type, external)
    private
    public :: set_menu_heading, workspace_action, set_action_icon

    type, public :: domain_knot_inputs
        type(QWidget) :: row
        type(QLineEdit) :: value
        type(QComboBox) :: groups
        type(QSpinBox) :: copies
        type(QPushButton) :: action
        integer :: context(4)=0,first_group=0
        integer(int64) :: revision=-1_int64,document=-1_int64
        logical :: loading=.false.
    end type

    type, public :: ribbon_item
        type(QToolButton) :: button
        integer :: priority
    end type

    type :: ribbon_layout
        type(ribbon_item),allocatable :: items(:)
        integer :: level=0,required(0:3)=0
    end type

    type, public :: studio_ribbon_controls
        type(ribbon_layout) :: pages(0:6)
        type(QAction) :: select_action,clear_selection_action,orbit_action,redo_action,offset_copy
        type(QComboBox) :: grid_plane,camera_reference,mesh_updates
        type(QPushButton) :: update_meshes
        type(QWidget) :: simulation_group
        type(QComboBox) :: simulation_updates
        type(QAction) :: simulation_run,simulation_stop,simulation_accept
        type(QAction) :: align_frames
        type(QAction) :: assistant_toggle_action,alternate_redo_action
        type(QAction) :: assembly_connect_action,interface_guides_action
        type(QAction) :: patch_colors_action,interface_issues_action
        type(QAction) :: assembly_refine_actions(2)
        type(QAction) :: mesh_generate_action,mesh_edges_action,mesh_export_action,mesh_pick_action
        type(QAction) :: mesh_sets,field_view,field_probe
        type(QAction) :: mesh_shaded_action,physical_knot_action
        type(QToolButton) :: volume_mesh_modes(3)
        type(QWidget) :: volume_mesh_controls
        type(QAction) :: transform_tools(3),pattern_tools(3),deform,affine
        type(QAction) :: boundary_tools(4),sketch_segment
        type(QAction) :: patch_tool_actions(9)
        type(QAction) :: refinement_action
        type(QAction) :: parameters_ribbon
        type(QAction) :: profile_actions(4),measure_action,view_visibility_action
        type(QAction) :: fit_all_action,view_fit_action,fit_area_action
        type(QCheckBox) :: adaptive
        type(QToolButton) :: quality_button,auto_fps
        type(QWidget) :: options_bar
        type(QComboBox) :: options_group
        type(QCheckBox) :: axis_labels,direct_nurbs
        type(QLabel) :: option_caption(4)
        type(QLineEdit) :: option_input(4)
        integer :: options_tab=-1
        logical :: syncing_options=.false.
        type(QWidget) :: quality_bar
        type(QLineEdit) :: spacing,tolerance,target_fps,refinement_mib
        type(QRegularExpressionValidator) :: quality_validator
        type(QComboBox) :: antialiasing,render_aa
        logical :: syncing_quality=.false.
        type(QAction) :: lens_action
        type(QWidget) :: lens_bar
        type(QComboBox) :: projection,lens_page
        type(QLabel) :: lens_label(3),lens_unit
        type(QLineEdit) :: lens_field(3)
        type(QPushButton) :: trace_button,trace_pause,orbit_play
        type(QComboBox) :: trace_filter
        type(QCheckBox) :: trace_hdr
        character(34) :: lens_text(3)=''
        logical :: lens_open=.false.,syncing_lens=.false.
    end type studio_ribbon_controls

    type, public :: project_tree_row
        type(QTreeWidgetItem) :: item
        character(:), allocatable :: key,search_key
        integer :: category=0, rank=0, id=0, branch=0, assembly=0
        integer :: mesh_cells=-1, next_alias=0
        logical :: stale=.false.
    end type project_tree_row

    type, public :: project_tree_state
        character(:), allocatable :: key
        logical :: expanded=.false., selected=.false., current=.false.
    end type project_tree_state

    type, public :: project_tree_view
        type(QTreeWidget) :: tree
        type(QWidget) :: viewport
        type(QTreeWidgetItem) :: geometry_branch, multipatch_branch, mesh_branch, entity_branches(3)
        type(project_tree_row), allocatable :: rows(:)
        integer,allocatable :: patch_rows(:)
        logical,allocatable :: field_sources(:)
        integer(int64) :: field_stamp=0,field_check=0
        integer :: patch_start(0:3)=0
        type(project_tree_state), allocatable :: expanded_before_filter(:)
        integer(int64) :: stamp=0_int64, document_revision=-1_int64
        integer :: row_count=0, filter_mode=0, applied_filter=0, scroll_before_filter=0
        character(:), allocatable :: search_text, applied_search, reveal_key
        logical :: changing_filter=.false., visibility_dirty=.true.
        type(QLineEdit) :: search,rename
        type(QWidget) :: rename_bar
        integer :: rename_rank=0,rename_id=0
        integer(int64) :: rename_stamp=-1_int64,rename_revision=-1_int64
        type(QAction) :: filters(9)
        type(QToolButton) :: filter_button, filter_clear, isolate
        type(QWidget) :: empty_state
        type(QLabel) :: empty_title
        type(QPushButton) :: empty_clear
        type(QIcon) :: visible_icon, hidden_icon, mixed_icon, stale_mesh_icon, reference_icon, assembly_icon, folder_icon
        type(QIcon) :: mesh_row_icon, feature_icon, geometry_icons(3)
    end type project_tree_view

    type, public :: mesh_sizing_t
        integer :: rank=0,assembly_id=0
        integer(int64) :: document_revision=-1_int64
        integer, allocatable :: members(:),cells(:,:)
        real(c_double) :: target_size=0.0_c_double
        logical :: per_patch=.false.,conforming=.false.,synchronize=.true.
        type(mesh_rule_t),allocatable :: rule
        integer(int64), allocatable :: preview_revisions(:)
    end type mesh_sizing_t

    type :: canvas_mesh_controls
        type(QWidget) :: panel, layer_controls, section_position
        type(QComboBox) :: layer_axis,section_axis
        type(QSpinBox) :: layer_number
        type(QSlider) :: layer_index, section_offset
        type(QLabel) :: layer_count, section_value, section_unit
        type(QPushButton) :: section_flip
        type(QLineEdit) :: section_distance
    end type canvas_mesh_controls

    type, public :: workspace_widgets_t
        type(QPushButton) :: maximize_button
        type(QAction) :: fullscreen_action
        logical :: restore_maximized=.false., window_restore_icon=.false.
        type(QPushButton) :: resume_button
        type(QPushButton) :: leave_canvas_button,viewport_switch(3)
        type(QLabel) :: project_caption
        type(QToolButton) :: find_command_button
        type(QTabWidget) :: ribbon_tabs
        type(studio_ribbon_controls) :: ribbon
        type(project_tree_view) :: project_browser
        type(QAction) :: multipatch_actions(3)
        logical :: syncing_volume_mesh_controls=.false.
        integer :: mesh_divisions(3,3)=reshape([32,1,1,12,12,1,8,8,8],[3,3])
        type(QAction) :: material_color_action, translucent_action, transform_action
        type(QWidget) :: transform_strip
        type(QLabel) :: transform_caption
        type(QDoubleSpinBox) :: transform_inputs(3),transform_pivot_inputs(3)
        type(QComboBox) :: transform_pivot
        type(QWidget) :: transform_pivot_row
        type(QAction) :: export_iges_action, export_vtk_action, canvas_action, pick_actions(6), snap_mode_actions(4),control_drag_actions(0:4),grid_step_action
        type(QPushButton) :: edit_frame
        type(QLineEdit) :: grid_input
        type(QLabel) :: grid_label
        type(QLabel) :: frame_title
        type(QComboBox) :: viewport_frame
        type(QToolButton) :: viewport_snap,viewport_pick,viewport_fit,viewport_orientation,viewport_visibility
        type(QAction) :: viewport_snap_action,camera_view_actions(7),free_orbit_action
        type(QAction) :: viewport_control_heading,viewport_orientation_heading
        type(QAction) :: viewport_hide_action,viewport_isolate_action,viewport_exit_isolation_action,viewport_show_all_action
        type(QAction) :: viewport_style_actions(viewport_style_count),geometry_edges_action
        logical :: displayed_working_views=.false.
        integer :: displayed_viewport_style=0,displayed_viewport_orientation=-1
        type(canvas_mesh_controls) :: canvas_mesh
        type(QAction) :: area_selection_actions(2)
        type(QAction) :: entity_menu_actions(3)
        type(QAction) :: edit_controls_action,undo_patch_action,insert_knot_action,remove_knot_action
        type(QAction) :: elevate_degree_action, reduce_degree_action
        type(QAction) :: edit_knot_values_action, edit_interval_action
        type(QPushButton) :: domain_probe_button,domain_knots_button,domain_groups_button
        type(QPushButton) :: domain_knot_buttons(4),domain_values_button,domain_refine_button
        type(QLineEdit) :: interval_lower,interval_upper
        type(QLabel) :: interval_label
        type(QRegularExpressionValidator) :: interval_validator
        integer :: interval_context(3)=0
        integer(int64) :: interval_revision=-1_int64,interval_document=-1_int64
        type(QWidget) :: domain_knot_tools,domain_groups
        type(QAction) :: project_duplicate_action,project_rename_action,project_remove_action
        type(domain_knot_inputs) :: knot_inputs
        logical :: scene_requested=.true., inspector_requested=.true.,domain_requested=.true.
        logical :: prefer_scene=.false.,prefer_inspector=.false.,prefer_domain=.false.,chat_covered=.false.
        type(QTimer) :: panel_layout_timer
        real(c_double) :: before_panel_bounds(4)=0.0_c_double
        real(c_double) :: before_panel_view(5)=0.0_c_double
        logical :: updating_assistant_layout=.false.
    end type workspace_widgets_t

contains

    function workspace_action(parent,title,glyph,hint,name,shortcut) result(action)
        class(QObject),intent(in) :: parent
        character(*),intent(in) :: title,hint
        integer,intent(in) :: glyph
        character(*),intent(in),optional :: name,shortcut
        type(QAction) :: action
        character(:),allocatable :: text

        text=title
        ! Use Qt's shortcut column on temporary menus without registering a second binding.
        if(present(shortcut))then
            if(len_trim(shortcut)>0)text=text//achar(9)//trim(shortcut)
        end if
        action=QAction(text,parent)
        if(present(name))call action%setObjectName(name)
        call set_action_icon(action,glyph)
        call set_status_hint(action,hint)
    end function workspace_action

    subroutine set_action_icon(action,glyph)
        type(QAction),intent(in) :: action
        integer,intent(in) :: glyph
        type(QIcon) :: icon

        if(glyph<=0)return
        icon=line_icon(glyph)
        call action%setIcon(icon)
        call icon%delete()
    end subroutine set_action_icon

    subroutine set_menu_heading(heading,widget,title)
        type(QAction),intent(in) :: heading
        class(QWidget),intent(in) :: widget
        character(*),intent(in) :: title
        type(QFontMetrics) :: metrics
        character(:),allocatable :: text,label
        integer :: i

        if(heading%stringProperty('studioHeading')==title)return
        call heading%setProperty('studioHeading',title)
        metrics=QFontMetrics(widget%font())
        text=metrics%elidedText(title,Qt_ElideRight,260)
        call metrics%delete()
        ! Object and frame names can include literal menu mnemonic characters.
        label=''
        do i=1,len(text)
            if(text(i:i)=='&')label=label//'&'
            label=label//text(i:i)
        end do
        call heading%setText(label)
    end subroutine set_menu_heading
end module forcad_studio_workspace_widgets
