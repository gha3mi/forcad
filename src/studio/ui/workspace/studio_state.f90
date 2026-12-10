module studio_state
    use studio_window_frame, only: window_frame
    use studio_workplane_frame, only: canvas_frame_t
    use studio_forcad_primitives, only: cylinder_shape,tube_shape
    use studio_deformation_edit, only: deformation_edit
    use qt, only: QSpinBox,QComboBox,QCheckBox,QLineEdit,QRegularExpressionValidator,QSlider
    use studio_document_tabs, only: studio_document_tabs_t
    use studio_review_views, only: review_view_t
    use studio_viewport_latency, only: viewport_latency_t
    use studio_display_cache, only: viewport_display_cache
    use studio_commands, only: viewport_layer_count, default_viewport_layers, &
        viewport_shaded,viewport_wireframe,quality_balanced,canvas_loft_command,canvas_sweep_command, &
        canvas_join_command,canvas_revolve_command,canvas_extrude_command,fill_surface_command,fill_volume_command, &
        fillet_command,chamfer_command
    use qt, only: QAction, QDoubleSpinBox, QImage, QLabel, QMainWindow, QPushButton, QSplitter, &
        QStackedWidget, QTableWidget, QTimer, QToolButton, QWidget, Qt_NoButton, QtfWidget, qt_string
    use, intrinsic :: iso_c_binding, only: c_double
    use, intrinsic :: iso_fortran_env, only: int64
    use studio_single_patch, only: single_patch_info, single_patch_scene, single_patch_plot, initialize_studio_patch_catalog
    use studio_scene, only: frame_studio_scene, studio_scene_count, studio_scene_is_visible,scene_has_entry
    use studio_construction_draft, only: construction_draft
    use studio_interface_preview, only: interface_review
    use studio_mesh, only: studio_mesh_t
    use studio_canvas_mesh_plan, only: canvas_mesh_plan_t
    use studio_construction, only: profile_dimension
    use studio_construction_transaction, only: canvas_join_max_members,canvas_loft_max_sections, &
        canvas_join_side,canvas_existing_seam
    use studio_presentation_text, only: integer_text
    use studio_multipatch_controls, only: multipatch_controls_t, multipatch_control_preview_t
    use studio_multipatch_collection, only: count_multipatches,multipatch_contains
    use studio_selection, only: selection_set_t, selection_target_t, selection_patch,selection_assembly,selection_mesh, &
        selection_control,pick_face,pick_vertex,pick_edge
    use studio_status_bar, only: studio_status_t
    use studio_bow_partition, only: bow_edit_t
    use studio_inspector, only: studio_inspector_t
    use studio_workspace_widgets, only: workspace_widgets_t
    use studio_document, only: studio_document_t, document_mesh_count, document_mesh_source_group, append_document_mesh, document_mesh_valid
    implicit none(type, external)
    private

    public :: studio_t, studio_action_binding_t, workspace_diagnostic_t, canvas_gesture_t, viewport_transform_t
    public :: callback_workspace
    public :: dp, knot_select_tool, knot_insert_tool, knot_remove_tool, mesh_exterior, mesh_lattice, mesh_layer
    public :: axis_rgb, viewport_world_axes
    public :: studio_mesh_count, append_studio_mesh, adjust_mesh_selection_after_removal
    public :: studio_mesh_source_group, studio_mesh_valid, studio_mesh_cell_label, clear_mesh_selection
    public :: scene_patch_drawn, scene_mesh_drawn, scene_drawn_patch_count
    public :: initialize_state, repaint_all, clear_control_dependency_preview, set_presentation_mode,sync_canvas_actions
    public :: area_click, area_box, area_lasso, canvas_face_pull_group,canvas_profile_target,canvas_build_ready
    public :: drawing_plane_editable,drawing_point_is_height
    public :: canvas_connected_group
    integer, parameter, public :: default_assistant_width=328
    integer, parameter :: dp = c_double
    integer, parameter :: knot_select_tool=0,knot_insert_tool=1,knot_remove_tool=2
    integer, parameter :: mesh_exterior=0,mesh_lattice=1,mesh_layer=2
    character(12),parameter, public :: mesh_presentation_names(mesh_exterior:mesh_layer)=[character(12):: &
        'Exterior','Full lattice','Cell layer']
    public :: viewport_shaded, viewport_wireframe
    integer, parameter :: area_click=0,area_box=1,area_lasso=2
    integer, parameter :: axis_rgb(3,3)=reshape([94,221,219, 135,181,247, 234,155,214],[3,3])
    real(dp), parameter :: viewport_world_axes(3,3)=reshape([1.0_dp,0.0_dp,0.0_dp,0.0_dp,1.0_dp,0.0_dp,0.0_dp,0.0_dp,1.0_dp],[3,3])

    type :: canvas_gesture_t
        integer :: pointer_button=Qt_NoButton
        logical :: pointer_displaced=.false., probe_dragging=.false., middle_orbit=.false., cycle_pick=.false.
        integer :: domain_pointer=0, domain_button=Qt_NoButton
        real(dp) :: domain_last(2)=0.0_dp, volume_probe_depth=0.0_dp
        integer :: area_count=0
        real(dp), allocatable :: area_points(:,:)
        integer :: viewport_hover(4)=0,viewport_mesh_hover(3)=0,viewport_shared_hover=0
        real(dp) :: hover_position(2)=0.0_dp,frame_time_ms=0.0_dp
    end type canvas_gesture_t

    type :: control_dependency_source_t
        type(multipatch_controls_t) :: member_controls
        integer :: assembly=0, point=0
        logical :: attempted=.false.
        real(dp) :: position(3)=0.0_dp
        character(:), allocatable :: error
    end type control_dependency_source_t

    type :: viewport_transform_t
        integer :: axis=0,mode=0,kind=0,group=0,viewport_size(2)=0
        integer,allocatable :: variants(:)
        integer(int64),allocatable :: revisions(:)
        real(dp) :: pivot(3)=0.0_dp,screen(2)=0.0_dp,start(2)=0.0_dp
        real(dp) :: linear(3,3)=viewport_world_axes,offset(3)=0.0_dp,view(5)=0.0_dp,basis(3,2)=0.0_dp
        real(dp) :: frame_basis(3,3)=viewport_world_axes
        real(dp) :: plane(2,2)=0.0_dp,spin_last=0.0_dp,spin_total=0.0_dp,amount=0.0_dp
        logical :: snapped=.false.
    end type viewport_transform_t

    type, public :: viewport_face_pull_t
        type(selection_target_t) :: target=selection_target_t()
        integer :: group=0
        integer(int64) :: stamp=0_int64,document=0_int64
        real(dp) :: corners(3,4)=0.0_dp,normal(3)=0.0_dp,start(2)=0.0_dp,axis(2)=0.0_dp
        real(dp) :: distance=0.0_dp,scale=0.0_dp,drag_distance=0.0_dp
        character(20) :: exact=''
        logical :: dragging=.false.
    end type viewport_face_pull_t

    type, public :: viewport_box_draw_t
        integer :: phase=0
        integer(int64) :: stamp=0_int64,document=0_int64
        real(dp) :: start(3)=0.0_dp,corner(3)=0.0_dp,height=0.0_dp,base_height=0.0_dp,reference(2)=0.0_dp
        integer :: dimension=3
        character(20) :: exact(3)=''
    end type viewport_box_draw_t

    type, public :: viewport_curve_sketch_t
        logical :: active=.false.,handle_set(2)=.false.
        integer :: handle_drag=0
        integer(int64) :: document=0,stamp=0
        real(dp),allocatable :: sites(:,:),spline(:,:)
        real(dp) :: handles(3,2)=0.0_dp
    end type viewport_curve_sketch_t

    type :: canvas_join_guide
        real(dp),allocatable :: wire(:,:,:)
    end type canvas_join_guide

    type, public :: canvas_build_intent_t
        integer :: command=0
        real(dp) :: sweep_angle=0.0_dp,operation_size=0.0_dp,operation_vector(3)=0.0_dp
        real(dp) :: operation_start(2)=0.0_dp,operation_base(3)=0.0_dp,operation_basis(3,2)=0.0_dp
        logical :: operation_drag=.false.,sync_operation_fields=.false.
        logical :: flip_last=.false.,smooth_join=.false.
        type(canvas_join_guide) :: join_guide(2)=canvas_join_guide()
        integer(int64) :: document=0,stamp=0
        type(selection_set_t) :: picks=selection_set_t()
        real(dp),allocatable :: anchors(:,:)
        logical :: axis_valid=.false.
        real(dp) :: axis_origin(3)=0.0_dp,axis_direction(3)=0.0_dp
    end type canvas_build_intent_t

    type, public :: canvas_nurbs_edit_t
        logical :: active=.false.,linked=.false.
        integer :: axis=1,step=500
        integer(int64) :: document=0,stamp=0
        type(selection_target_t) :: target=selection_target_t()
        real(dp),allocatable :: section_guide(:,:,:)
        logical :: knot_handle=.false.,knot_drag=.false.,direct=.false.
        real(dp) :: knot_point(3)=0.0_dp,knot_tangent(3)=0.0_dp,knot_neighbors(3)=0.0_dp,knot_bounds(2)=0.0_dp
        real(dp) :: knot_start(2)=0.0_dp,knot_axis_screen(2)=0.0_dp,knot_parameter_per_pixel=0.0_dp,knot_value=0.0_dp
    end type canvas_nurbs_edit_t

    type, public :: canvas_primitive_placement_t
        logical :: active=.false.,valid=.false.
        integer :: kind=0,stage=0
        integer(int64) :: document=0,stamp=0
        real(dp) :: first(3)=0.0_dp,pointer(3)=0.0_dp,origin(3)=0.0_dp,values(3)=0.0_dp
        real(dp) :: radial(3)=0.0_dp,reference(2)=0.0_dp,radius=0.0_dp,inner=0.0_dp
    end type canvas_primitive_placement_t

    type, public :: viewport_bow_t
        type(bow_edit_t) :: edit
        integer(int64) :: stamp=0_int64,document=0_int64
        real(dp) :: distance=0.0_dp,base=0.0_dp,start(2)=0.0_dp,axis(2)=0.0_dp,scale=0.0_dp
        logical :: dragging=.false.
    end type viewport_bow_t

    type, public :: studio_callback_t
        type(studio_t), pointer :: workspace => null()
    end type studio_callback_t

    type :: studio_action_binding_t
        type(studio_t), pointer :: state => null()
        integer :: command=0
    end type studio_action_binding_t

    type :: workspace_diagnostic_t
        character(:), allocatable :: message, selection_key
        integer(int64) :: document_revision=0_int64
    end type workspace_diagnostic_t

    type, extends(QtfWidget) :: studio_canvas_t
    contains
        procedure :: update => invalidate_canvas
    end type studio_canvas_t

    type, public :: viewport_deformation_editor
        type(deformation_edit), allocatable :: draft
        character(:),allocatable :: target
        type(QWidget) :: panel,pull_options
        type(QLineEdit) :: pull_radius,pull_vector(3)
        type(QLabel) :: title,degree
        type(QWidget) :: sections(3)
        type(QRegularExpressionValidator) :: decimal
        type(QComboBox) :: page,axis,knots,mode,grab_mode
        type(QSpinBox) :: index
        type(QLineEdit) :: field(4),knot,tolerance,bounds(2)
        type(QCheckBox) :: pin
        type(QPushButton) :: apply,pin_boundary
        real(dp), allocatable :: handles(:,:),weights(:),knot_values(:)
        real(dp) :: last(2),displayed(4),previous_view(5)
        real(dp),allocatable :: grab_weights(:),grab_baseline(:,:)
        real(dp) :: grab_start(2),grab_anchor(3),grab_delta(3),grab_radius,drag_basis(3,2)
        integer(int64) :: revision=0_int64
        integer :: active=1,unit=0
        logical :: sync=.false.,drag=.false.,restore_canvas=.false.,commit_on_release=.false.
        integer :: pull_member=0,pull_side=0,pull_mode=0
        logical :: pull_anchor_set=.false.,grab_sample_current=.false.
        real(dp) :: pull_point(3)=0.0_dp,pull_normal(3)=0.0_dp,pull_uv(3)=0.0_dp
        real(dp) :: pull_screen_axis(2)=0.0_dp,pull_pixels_per_unit=1.0_dp,pull_direction(3)=0.0_dp
    end type

    type :: studio_t
        type(studio_callback_t) :: callback
        type(construction_draft),allocatable :: construction
        type(QWidget) :: construction_bar
        type(QPushButton) :: construction_apply,construction_apply_linked,construction_flip
        type(QLabel) :: construction_summary,canvas_action_hint
        type(QWidget) :: canvas_action_strip,canvas_direct_view,canvas_expert_view
        type(QPushButton) :: canvas_sketch,canvas_box,canvas_move,canvas_shape,canvas_pull,canvas_review,canvas_cancel,canvas_back
        type(QPushButton) :: canvas_mesh,canvas_loft,canvas_sweep,canvas_join,canvas_focus,canvas_mesh_lock,canvas_isolate
        type(QPushButton) :: canvas_check_mesh,canvas_check_joins,canvas_mesh_connected
        type(QPushButton) :: canvas_nurbs_open,canvas_nurbs_axis(3),canvas_nurbs_extract,canvas_nurbs_link
        type(QPushButton) :: canvas_primitive_open,canvas_grab,canvas_face_deform
        type(QWidget) :: canvas_primitive_panel
        type(QLabel) :: canvas_primitive_hint
        type(QLabel) :: canvas_nurbs_readout
        type(QWidget) :: canvas_nurbs_panel
        type(QPushButton) :: canvas_extrude,canvas_fill_surface,canvas_fill_volume,canvas_fillet,canvas_chamfer
        type(QWidget) :: canvas_extrude_fields,canvas_corner_fields
        type(QLineEdit) :: canvas_extrude_xyz(3),canvas_corner_size
        type(QPushButton) :: canvas_control_edit,canvas_rotate,canvas_scale,canvas_extract_boundary,canvas_build_flip
        type(QPushButton) :: canvas_join_smooth,canvas_disconnect
        type(QWidget) :: canvas_control_panel,canvas_selection_panel,canvas_color_row,canvas_place_row
        type(QPushButton) :: canvas_whole,canvas_color,canvas_delete,canvas_place_toggle
        type(QLineEdit) :: canvas_color_hex,canvas_place_xyz(3)
        type(selection_target_t) :: canvas_color_target
        logical :: canvas_color_active=.false.
        integer(int64) :: canvas_color_document=0
        type(QLineEdit) :: canvas_control_field(4)
        type(QLabel) :: canvas_control_title
        logical :: canvas_control_active=.false.
        integer :: canvas_control_rank=0,canvas_control_patch=0,canvas_control_group=0,canvas_control_index=0
        integer(int64) :: canvas_control_document=0,canvas_control_stamp=0
        type(QSlider) :: canvas_nurbs_position
        type(QLineEdit) :: canvas_nurbs_tolerance
        type(QPushButton) :: canvas_revolve
        type(QSlider) :: canvas_revolve_angle
        type(QLineEdit) :: canvas_revolve_value
        logical :: sync_revolve_angle=.false.
        type(QSlider) :: canvas_mesh_slider
        type(QLabel) :: canvas_mesh_size
        type(QPushButton) :: canvas_direct_layer(4)
        type(interface_review),allocatable :: interfaces
        integer(int64) :: interface_serial=0
        integer(int64) :: construction_serial=0
        type(viewport_deformation_editor) :: deformation
        type(selection_set_t) :: selection
        type(selection_set_t) :: isolation
        type(qt_string), allocatable :: isolation_mesh_names(:)
        logical :: applying_selection=.false.
        type(workspace_widgets_t) :: widgets
        type(studio_action_binding_t) :: action_bindings(512)
        integer :: action_count=0
        type(studio_document_t) :: document
        type(studio_document_tabs_t) :: project_tabs
        type(review_view_t),allocatable :: previous_review_view
        character(:),allocatable :: previous_review_path
        integer(int64) :: previous_review_session=0_int64
        type(workspace_diagnostic_t) :: diagnostic
        type(studio_inspector_t) :: inspector
        type(QMainWindow) :: window
        type(window_frame) :: frame
        type(QStackedWidget) :: pages
        type(QWidget) :: home_page
        type(studio_canvas_t) :: surface
        type(QtfWidget) :: domain, basis, workspace
        logical :: viewport_frame_is_preview=.false., presenting=.false.
        type(QImage) :: viewport_frame
        real(dp) :: viewport_frame_scale=0.0_dp, viewport_frame_camera(3)=0.0_dp
        type(studio_status_t) :: status
        type(QDoubleSpinBox) :: probe_u, probe_v, probe_w
        type(QLabel) :: probe_label, diagnostic_label, basis_title
        type(QLabel) :: panel_titles(8)
        type(QTableWidget) :: knot_table
        type(QPushButton) :: basis_buttons(2), knot_buttons(3)
        type(QPushButton) :: close_buttons(8)
        type(QToolButton) :: viewport_display,domain_display,basis_display
        type(QAction) :: viewport_presets(2),viewport_layers(viewport_layer_count),domain_overlays(5),basis_options(2)
        type(QAction) :: visual_layers(4)
        type(QAction) :: viewport_grid
        type(QAction) :: toolbar_actions(17), panel_actions(8)
        type(QWidget) :: panels(8), left_column, lower_row, command_ribbon, viewport_controls
        type(QWidget) :: assistant_overlay, assistant_space, panel_resize_guide
        type(QtfWidget) :: viewport_aperture
        type(QSplitter) :: columns, center_rows, assistant_columns
        integer :: assistant_width=default_assistant_width
        real(dp) :: u = 0.35_dp, v = 0.70_dp, w = 0.45_dp
        real(dp) :: domain_yaw=0.0_dp, domain_pitch=0.0_dp
        real(dp) :: domain_zoom=1.0_dp,domain_pan_x=0.0_dp,domain_pan_y=0.0_dp
        logical :: domain_edit_knots=.false., domain_knot_details=.false.
        integer :: domain_knot_tool=knot_select_tool
        real(dp) :: yaw = 0.0_dp, pitch = 0.0_dp, zoom = 1.0_dp
        real(dp) :: pan_x = 0.0_dp, pan_y = 0.0_dp
        integer :: feature_pick_mode=0, viewport_feature(4)=0
        integer :: transform_mode=0
        logical :: transform_uses_drawing=.false.
        type(QPushButton) :: transform_frame_button
        type(QLabel) :: transform_axis_label(3)
        type(viewport_transform_t) :: transform_drag
        type(viewport_face_pull_t) :: face_pull
        type(viewport_box_draw_t) :: box_draw
        type(viewport_curve_sketch_t) :: curve_sketch
        type(canvas_frame_t) :: drawing_frame
        integer(int64) :: drawing_document=0,drawing_source_revision=0,drawing_reference_lineage=0
        real(dp) :: drawing_cursor(3)=0.0_dp
        logical :: drawing_cursor_valid=.false.,drawing_pick_face=.false.
        type(QWidget) :: drawing_panel
        type(QLabel) :: drawing_readout
        type(QPushButton) :: drawing_face,drawing_frame_button(3),drawing_add_point
        type(QLineEdit) :: drawing_coordinate(2),drawing_origin(3)
        type(QPushButton) :: drawing_set_origin
        type(canvas_build_intent_t) :: canvas_build
        type(construction_draft),allocatable :: canvas_build_live
        type(canvas_nurbs_edit_t) :: canvas_nurbs
        type(canvas_primitive_placement_t) :: canvas_primitive
        integer :: quality_mesh=0,quality_offset=0
        integer(int64) :: quality_document=0,quality_revision=0
        type(viewport_bow_t),allocatable :: bow
        type(canvas_mesh_plan_t),allocatable :: mesh_plan
        logical :: mesh_ruler_anchored=.false.,mesh_ruler_visible=.false.
        character(:),allocatable :: mesh_estimate_error
        real(dp) :: mesh_ruler_anchor(3)=0.0_dp,mesh_ruler_drag_x=0.0_dp
        type(canvas_gesture_t) :: canvas_gesture
        type(viewport_latency_t) :: viewport_latency
        type(viewport_display_cache) :: display_cache
        integer :: area_selection_tool=area_click
        logical :: snap_enabled=.false., control_snapped=.false.
        logical :: snap_closest=.false.
        logical :: canvas_only=.false., before_canvas_focus=.true., before_canvas_project=.true., before_canvas_ai=.true.
        logical :: start_canvas_pending=.false.
        real(dp) :: last_x = 0.0_dp, last_y = 0.0_dp
        logical :: dragging = .false., updating = .false., focused_surface = .false.
        integer :: selected_control = 0
        logical :: control_dragging = .false.
        real(dp) :: control_preview(3) = 0.0_dp, control_drag_basis(3,2) = 0.0_dp
        type(control_dependency_source_t) :: control_dependency_source
        type(multipatch_control_preview_t) :: control_dependency_preview
        logical :: saved_panels(8) = .true.
        integer :: normal_columns(3) = [264,1041,342], normal_center(2) = [488,293]
        logical :: remember_workspace = .false.
        logical :: home_active=.false., resume_assistant=.false.
        logical :: geometry_edges=.true.,geometry_layer_on=.true.,mesh_layer_on=.true.
        integer :: viewport_style=viewport_shaded,viewport_quality=quality_balanced
        logical :: layers(viewport_layer_count) = default_viewport_layers
        logical :: domain_layers(5) = [.true., .true., .true., .false., .false.]
        logical :: basis_legend=.true.,basis_probe_guide=.true.,basis_derivative=.false.
        logical :: world_grid=.true., interactive_quality=.true.
        type(QTimer) :: zoom_quality_timer,viewport_hover_timer,viewport_resize_timer,knot_cache_timer,recovery_timer
        type(QTimer) :: canvas_nurbs_timer,mesh_estimate_timer,canvas_build_timer
        integer :: recovery_tab=0
        logical :: recovery_warning=.false.
        integer(int64),allocatable :: knot_cache_plan(:,:)
        integer :: knot_cache_next=1
        ! Parameter Space, its knot editor and the basis plot share this direction.
        integer :: entity_kind = 2, knot_axis = 1, surface_tool = 2
        real(dp), allocatable :: live_knots(:), live_knot_groups(:)
        type(single_patch_scene) :: live_scene
        integer :: selected_multipatch=0
        integer :: refinement_preview_kind=0
        logical, allocatable :: refinement_preview_patches(:)
        type(multipatch_controls_t) :: shared_controls
        integer :: shared_controls_assembly=0
        integer, allocatable :: selected_shared_controls(:)
        integer :: selected_mesh=0, mesh_cell(3)=0
        logical :: mesh_pick=.false., mesh_only=.false.
        logical :: mesh_shaded=.true.
        integer :: mesh_view=mesh_exterior, mesh_layer_axis=3, mesh_layer_index=1
        integer :: mesh_section_axis=0
        real(dp) :: mesh_section_fraction=0.5_dp
        logical :: physical_knots=.false.
        type(single_patch_info) :: live_probe
        type(single_patch_plot) :: live_plot
        real(dp), allocatable :: live_slice(:,:)
        real(dp) :: live_normalized(3) = -1.0_dp, live_slice_w = -1.0_dp
        integer :: live_probe_axis = 0, live_plot_axis = 0
        logical :: live_plot_derivative=.false.
    end type studio_t
contains

    function callback_workspace(data) result(workspace)
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: workspace

        nullify(workspace)
        if(.not.present(data))return
        select type(data)
        type is(studio_callback_t)
            workspace=>data%workspace
        end select
    end function callback_workspace
    logical function scene_patch_drawn(s,kind,variant) result(drawn)
        type(studio_t), intent(in) :: s
        integer, intent(in) :: kind,variant

        drawn=.false.
        if(s%mesh_only)return
        if(.not.scene_has_entry(s%document%scene,kind,variant))return
        if(.not.studio_scene_is_visible(s%document%scene,kind,variant,s%document%patches))return
        if(.not.s%document%scene%catalog(kind)%entries(variant)%patch%valid)return
        drawn=s%isolation%count()==0.or.s%isolation%contains(selection_target_t(selection_patch,variant,kind))
    end function scene_patch_drawn

    logical function scene_mesh_drawn(s,id) result(drawn)
        type(studio_t), intent(in) :: s
        integer, intent(in) :: id
        integer :: i

        drawn=.false.
        if(.not.s%mesh_layer_on)return
        if(id<1.or.id>studio_mesh_count(s))return
        if(.not.s%document%meshes(id)%visible)return
        if(.not.studio_mesh_valid(s,id))return
        if(s%isolation%count()==0)then
            drawn=.true.
            return
        end if
        associate(mesh=>s%document%meshes(id))
            if(allocated(s%isolation_mesh_names).and.allocated(mesh%name))then
                do i=1,size(s%isolation_mesh_names)
                    if(s%isolation_mesh_names(i)%s/=mesh%name)cycle
                    drawn=.true.
                    return
                end do
            end if
            if(.not.allocated(mesh%parts))return
            if(size(mesh%parts)==0)return
            drawn=all([(s%isolation%contains(selection_target_t(selection_patch,mesh%parts(i)%variant,mesh%kind)),i=1,size(mesh%parts))])
        end associate
    end function scene_mesh_drawn

    integer function scene_drawn_patch_count(s) result(n)
        type(studio_t), intent(in) :: s
        integer :: i

        n=0
        if(s%mesh_only)return
        if(s%isolation%count()==0)then
            n=studio_scene_count(s%document%scene)
            return
        end if
        do i=1,s%isolation%count()
            associate(target=>s%isolation%items(i))
                if(target%category/=selection_patch)cycle
                if(scene_patch_drawn(s,target%rank,target%id))n=n+1
            end associate
        end do
    end function scene_drawn_patch_count

    integer function studio_mesh_count(s) result(n)
        type(studio_t), intent(in) :: s

        n=document_mesh_count(s%document)
    end function studio_mesh_count

    subroutine append_studio_mesh(s,mesh)
        type(studio_t), intent(inout) :: s
        type(studio_mesh_t), intent(inout) :: mesh

        call append_document_mesh(s%document,mesh)
    end subroutine append_studio_mesh

    subroutine adjust_mesh_selection_after_removal(s,id)
        type(studio_t), intent(inout) :: s
        integer, intent(in) :: id

        if(s%selected_mesh==id)call clear_mesh_selection(s)
        if(s%selected_mesh>id)s%selected_mesh=s%selected_mesh-1
    end subroutine adjust_mesh_selection_after_removal

    integer function studio_mesh_source_group(s,id) result(group)
        type(studio_t), intent(in) :: s
        integer, intent(in) :: id

        group=document_mesh_source_group(s%document,id)
    end function studio_mesh_source_group

    logical function studio_mesh_valid(s,id) result(valid)
        type(studio_t), intent(in) :: s
        integer, intent(in) :: id

        valid=document_mesh_valid(s%document,id)
    end function studio_mesh_valid

    function studio_mesh_cell_label(s,target) result(label)
        type(studio_t), intent(in) :: s
        type(selection_target_t), intent(in), optional :: target
        character(:), allocatable :: label
        character(48) :: number
        integer :: id,part,cell,i

        label=''
        id=s%selected_mesh
        part=s%mesh_cell(1)
        cell=s%mesh_cell(2)
        if(present(target))then
            id=target%id
            part=target%part
            cell=target%item
        end if
        if(.not.studio_mesh_valid(s,id))return
        if(.not.s%document%meshes(id)%visible)return
        associate(mesh=>s%document%meshes(id))
            if(part<1.or.part>size(mesh%parts).or.cell<1)return
            if(cell>size(mesh%parts(part)%cells,1))return
            do i=1,part-1
                cell=cell+size(mesh%parts(i)%cells,1)
            end do
            write(number,'(a,i0)') 'Cell ',cell
            label=trim(number)
            if(mesh%group>0)then
                write(number,'(a,i0)') ' · Patch ',part
                label=label//trim(number)
            end if
        end associate
    end function studio_mesh_cell_label

    subroutine clear_mesh_selection(s)
        type(studio_t), intent(inout) :: s
        s%selected_mesh=0
        s%mesh_cell=0
        s%mesh_pick=.false.
    end subroutine clear_mesh_selection

    subroutine initialize_state(s)
        type(studio_t), intent(inout) :: s
        call initialize_studio_patch_catalog(s%document%patches)
        ! Reset presentation controls while retaining native patches and Qt handles.
        s%u=0.35_dp; s%v=0.70_dp; s%w=0.45_dp
        s%domain_yaw=0.0_dp; s%domain_pitch=0.0_dp
        s%domain_zoom=1.0_dp; s%domain_pan_x=0.0_dp; s%domain_pan_y=0.0_dp
        s%domain_edit_knots=.false.; s%domain_knot_details=.false.
        s%domain_knot_tool=knot_select_tool
        s%yaw=0.0_dp; s%pitch=0.0_dp; s%zoom=1.0_dp
        s%pan_x=0.0_dp; s%pan_y=0.0_dp
        call frame_studio_scene(s%document%scene)
        s%last_x=0.0_dp; s%last_y=0.0_dp; s%dragging=.false.
        if(allocated(s%selection%items))deallocate(s%selection%items)
        s%selected_control=0; s%control_dragging=.false.
        call clear_control_dependency_preview(s)
        s%shared_controls=multipatch_controls_t()
        s%shared_controls_assembly=0
        if(allocated(s%selected_shared_controls))deallocate(s%selected_shared_controls)
        s%viewport_feature=0; s%control_snapped=.false.
        s%transform_mode=0
        s%transform_drag=viewport_transform_t(linear=viewport_world_axes,frame_basis=viewport_world_axes)
        s%face_pull=viewport_face_pull_t()
        s%box_draw=viewport_box_draw_t()
        s%curve_sketch=viewport_curve_sketch_t()
        s%canvas_build=canvas_build_intent_t()
        s%canvas_nurbs=canvas_nurbs_edit_t()
        s%canvas_primitive=canvas_primitive_placement_t()
        s%quality_mesh=0
        s%quality_offset=0
        if(allocated(s%bow))deallocate(s%bow)
        if(allocated(s%mesh_plan))deallocate(s%mesh_plan)
        if(allocated(s%knot_cache_plan))deallocate(s%knot_cache_plan)
        s%knot_cache_next=1
        s%canvas_gesture=canvas_gesture_t()
        s%area_selection_tool=area_click
        call clear_mesh_selection(s)
        s%mesh_only=.false.
        s%mesh_shaded=.true.
        s%mesh_view=mesh_exterior; s%mesh_layer_axis=3; s%mesh_layer_index=1
        s%mesh_section_axis=0; s%mesh_section_fraction=0.5_dp
        s%viewport_style=viewport_shaded
        s%geometry_edges=.true.
        s%presenting=.false.
        s%geometry_layer_on=.true.
        s%mesh_layer_on=.true.
        s%viewport_quality=quality_balanced
        s%physical_knots=.false.
        s%layers=default_viewport_layers
        s%domain_layers=[.true.,.true.,.true.,.false.,.false.]
        s%basis_legend=.true.; s%basis_probe_guide=.true.; s%basis_derivative=.false.
        s%world_grid=.true.
        s%interactive_quality=.true.
        if(.not.s%zoom_quality_timer%isNull())call s%zoom_quality_timer%stop()
        s%entity_kind=2; s%knot_axis=1; s%surface_tool=2
        s%live_scene%valid=.false.; s%live_probe%valid=.false.; s%live_plot%valid=.false.
    end subroutine initialize_state

    subroutine clear_control_dependency_preview(s)
        type(studio_t), intent(inout) :: s
        type(control_dependency_source_t) :: empty_source

        s%control_dependency_source=empty_source
        s%control_dependency_preview=multipatch_control_preview_t()
    end subroutine clear_control_dependency_preview
    subroutine invalidate_canvas(self)
        class(studio_canvas_t),intent(in) :: self

        call self%setProperty('studioSceneNeedsPaint',.true.)
        call self%QWidget%update()
    end subroutine invalidate_canvas

    integer function canvas_face_pull_group(s,id,side) result(group)
        type(studio_t),intent(in) :: s
        integer,intent(in) :: id,side
        integer :: i

        group=0
        if(side<1.or.side>6)return
        if(.not.scene_patch_drawn(s,3,id))return
        do i=1,count_multipatches(s%document%multipatches)
            if(.not.multipatch_contains(s%document%multipatches,i,3,id))cycle
            if(group>0)then
                group=0
                return
            end if
            group=i
        end do
        if(group==0)return
        associate(definition=>s%document%multipatches%groups(group)%definition)
            if(.not.allocated(definition%joins))return
            do i=1,size(definition%joins)
                associate(join=>definition%joins(i))
                    if((join%patch_a/=id.or.join%side_a/=side).and.(join%patch_b/=id.or.join%side_b/=side))cycle
                    group=-1
                    return
                end associate
            end do
        end associate
    end function canvas_face_pull_group

    pure function canvas_profile_target(s,selected) result(target)
        type(studio_t),intent(in) :: s
        type(selection_target_t),intent(in) :: selected
        type(selection_target_t) :: target

        target=selected
        if(s%canvas_only.or.target%category/=selection_patch.or.target%rank/=3.or.target%feature/=0)return
        if(any(s%viewport_feature(:2)/=[3,target%id]).or.s%viewport_feature(3)/=pick_face)return
        target%feature=pick_face
        target%item=s%viewport_feature(4)
    end function canvas_profile_target

    logical function canvas_build_ready(intent) result(ready)
        type(canvas_build_intent_t),intent(in) :: intent
        integer :: n

        n=intent%picks%count()
        ready=n>=2
        select case(intent%command)
        case(canvas_extrude_command)
            ready=n==1.and.any(intent%operation_vector/=0.0_dp)
        case(fill_surface_command)
            ready=n==4
        case(fill_volume_command)
            ready=n==6
        case(fillet_command,chamfer_command)
            ready=n==1.and.intent%operation_size>0.0_dp
        case default
            continue
        end select
        if(ready.and.intent%command==canvas_revolve_command)then
            if(intent%picks%items(2)%feature==pick_vertex)ready=n==3
            ready=ready.and.intent%axis_valid.and.intent%sweep_angle/=0.0_dp
        end if
    end function canvas_build_ready

    integer function canvas_connected_group(s,target) result(group)
        type(studio_t),intent(in) :: s
        type(selection_target_t),intent(in) :: target
        integer :: i

        group=0
        if(target%category/=selection_patch.or.target%id<1.or.target%rank<1.or.target%rank>3)return
        do i=1,count_multipatches(s%document%multipatches)
            associate(definition=>s%document%multipatches%groups(i)%definition)
                if(definition%kind/=target%rank.or..not.allocated(definition%joins))cycle
                if(.not.any(definition%joins%patch_a==target%id.or.definition%joins%patch_b==target%id))cycle
                if(group>0)then
                    group=0
                    return
                end if
                group=i
            end associate
        end do
    end function canvas_connected_group

    logical function drawing_plane_editable(s) result(ready)
        type(studio_t),intent(in) :: s

        ready=s%box_draw%phase==1.or.(s%canvas_primitive%active.and.s%canvas_primitive%stage==0)
        if(s%curve_sketch%active.and.allocated(s%curve_sketch%sites))ready=size(s%curve_sketch%sites,2)==0
    end function drawing_plane_editable

    logical function drawing_point_is_height(s) result(height)
        type(studio_t),intent(in) :: s

        height=s%box_draw%phase==3.or. &
            (s%canvas_primitive%kind==cylinder_shape.and.s%canvas_primitive%stage==2).or. &
            (s%canvas_primitive%kind==tube_shape.and.s%canvas_primitive%stage==3)
    end function drawing_point_is_height

    subroutine sync_canvas_actions(s)
        type(studio_t),intent(inout) :: s
        logical :: ready,simple_edit,face,reshape_face,gesture,hidden,mesh_stage,mesh_available,loft,sweep
        integer :: side,n,i,rank,taken,connected,seam_group,seam_index
        logical :: join,guided,revolve,angle_stage,corner_edit,model_tools
        character(2),parameter :: boundary_roles(6)=['U-','U+','V-','V+','W-','W+']
        character(:),allocatable :: hint,review_label


        if(s%canvas_action_strip%isNull())return
        if(.not.s%drawing_panel%isNull())then
            call s%drawing_panel%setVisible(s%canvas_only.and..not.s%presenting.and. &
                (s%curve_sketch%active.or.s%box_draw%phase>0.or.s%canvas_primitive%active))
            do i=1,3
                call s%drawing_frame_button(i)%setEnabled(drawing_plane_editable(s))
                call s%drawing_frame_button(i)%setChecked(s%drawing_frame%kind==i)
                call s%drawing_origin(i)%setEnabled(drawing_plane_editable(s))
            end do
            call s%drawing_face%setEnabled(drawing_plane_editable(s))
            call s%drawing_face%setChecked(s%drawing_pick_face)
            call s%drawing_set_origin%setEnabled(drawing_plane_editable(s))
            call s%drawing_add_point%setVisible(s%curve_sketch%active.or.s%box_draw%phase>0.or.s%canvas_primitive%kind>0)
            call s%drawing_add_point%setText('Place exact point')
            do i=1,2
                call s%drawing_coordinate(i)%setVisible(s%drawing_add_point%isVisible())
                call s%drawing_coordinate(i)%setPlaceholderText(s%drawing_frame%axes(i))
            end do
            if(drawing_point_is_height(s))then
                call s%drawing_add_point%setText('Place at height')
                call s%drawing_coordinate(1)%setPlaceholderText('Height')
                call s%drawing_coordinate(2)%hide()
            end if
        end if
        if(.not.s%canvas_direct_view%isNull())then
            call s%canvas_direct_view%setVisible(s%canvas_only.and..not.s%presenting)
            call s%canvas_direct_layer(1)%setChecked(s%geometry_layer_on.and..not.s%mesh_only)
            call s%canvas_direct_layer(2)%setChecked(s%physical_knots.and..not.s%mesh_only)
            call s%canvas_direct_layer(3)%setChecked(any(s%layers(3:4)).and..not.s%mesh_only)
            call s%canvas_direct_layer(4)%setChecked(s%mesh_layer_on)
        end if
        if(.not.s%canvas_expert_view%isNull())call s%canvas_expert_view%setVisible(.not.s%canvas_only)
        mesh_stage=allocated(s%mesh_plan)
        hidden=s%presenting.or.s%home_active.or.allocated(s%construction).or.allocated(s%deformation%draft).or. &
            allocated(s%bow).or.s%transform_mode>0
        if(.not.s%canvas_nurbs_panel%isNull())then
            call s%canvas_nurbs_panel%setVisible(.not.hidden.and.s%canvas_nurbs%active)
        end if
        if(.not.s%canvas_primitive_panel%isNull())then
            call s%canvas_primitive_panel%setVisible(.not.hidden.and.s%canvas_primitive%active)
        end if
        if(.not.s%canvas_selection_panel%isNull())then
            call s%canvas_selection_panel%setVisible(s%canvas_only.and..not.hidden.and..not.mesh_stage.and. &
                .not.(s%canvas_nurbs%active.or.s%canvas_primitive%active.or.s%canvas_control_active.or.s%curve_sketch%active).and. &
                s%box_draw%phase==0.and.s%face_pull%group==0.and.s%canvas_build%command==0.and.s%selection%count()>0)
        end if
        if(.not.s%canvas_control_panel%isNull())then
            if(hidden.or..not.s%canvas_only.or.s%canvas_control_document/=s%document%document_revision)then
                s%canvas_control_active=.false.
            end if
            call s%canvas_control_panel%setVisible(s%canvas_control_active)
        end if

        hidden=hidden.or.(mesh_stage.and.s%canvas_only.and.s%mesh_ruler_visible)
        call s%canvas_action_strip%setVisible(.not.hidden.and..not.s%canvas_nurbs%active.and..not.s%canvas_primitive%active.and. &
            .not.s%canvas_control_active)
        if(.not.s%canvas_extrude_fields%isNull())then
            call s%canvas_extrude_fields%setVisible(.not.hidden.and.s%canvas_build%command==canvas_extrude_command)
            call s%canvas_corner_fields%setVisible(.not.hidden.and.any(s%canvas_build%command==[fillet_command,chamfer_command]))
        end if
        if(hidden.or.s%canvas_nurbs%active.or.s%canvas_primitive%active.or.s%canvas_control_active)return
        guided=s%canvas_build%command/=0
        gesture=s%curve_sketch%active.or.s%box_draw%phase>0.or.s%face_pull%group>0.or.mesh_stage.or.guided
        ready=.false.
        review_label='Review'
        if(s%canvas_only)review_label='Finish'
        if(mesh_stage)then
            hint='Mesh'
            ready=allocated(s%mesh_plan%cells)
            review_label='Generate'
        else if(guided)then
            taken=s%canvas_build%picks%count()
            ready=canvas_build_ready(s%canvas_build)
            select case(s%canvas_build%command)
            case(canvas_loft_command)
                hint='Loft · Click section '//integer_text(taken+1)
            case(canvas_sweep_command)
                hint='Sweep · Click the path'
                if(taken==0)hint='Sweep · Click the profile'
                if(ready)hint='Sweep · Profile and path set'
            case(canvas_revolve_command)
                hint='Revolve · Click a straight axis'
                if(taken==2)then
                    if(s%canvas_build%picks%items(2)%feature==pick_vertex)hint='Revolve · Click the second axis point'
                end if
                if(s%canvas_build%axis_valid)hint='Revolve · Set angle'

            case(canvas_extrude_command)
                hint='Extrude · Drag the profile handle or set XYZ'
            case(fill_surface_command,fill_volume_command)
                hint='Fill · Pick boundary '//boundary_roles(min(taken+1,6))
                if(ready)hint='Fill · Check the ordered boundaries'
            case(fillet_command)
                hint='Fillet · Set corner radius'
            case(chamfer_command)
                hint='Chamfer · Set corner setback'
            case(canvas_join_command)
                hint='Join · Click patch '//integer_text(taken+1)
                if(taken>=canvas_join_max_members)hint='Join · Finish with the selected patches'
                if(taken>0)then
                    if(canvas_join_side(s%canvas_build%picks%items(1))>0)then
                        hint='Join · Pick the matching boundary'
                        if(taken==2)hint='Join these boundaries'
                        review_label='Join'
                        if(s%canvas_only.and.taken==2)then
                            ready=allocated(s%canvas_build_live)
                            if(ready)ready=s%canvas_build_live%ready
                        end if
                    end if
                end if
            case default
                hint='Finish with the selected geometry'
            end select
        else if(s%curve_sketch%active)then
            if(allocated(s%curve_sketch%sites))ready=size(s%curve_sketch%sites,2)>=2
            hint='Sketch · Click points'
        else if(s%box_draw%phase>0)then
            hint='Box · Drag the base'
            ready=s%box_draw%phase==3.and.s%box_draw%height>0.0_dp
            if(s%box_draw%phase==3)hint='Box · Set height'
        else if(s%face_pull%group>0)then
            hint='Pull · Drag the handle'
            ready=s%face_pull%distance>0.0_dp
        else
            hint='Create'
        end if
        simple_edit=.false.
        face=.false.
        reshape_face=.false.
        loft=.false.
        sweep=.false.
        join=.false.
        revolve=.false.
        mesh_available=.false.
        n=s%selection%count()
        rank=0
        connected=0
        seam_group=0
        seam_index=0
        if(.not.gesture.and.n==1)then
            connected=canvas_connected_group(s,s%selection%items(1))
            call canvas_existing_seam(s%document,s%selection%items(1),seam_group,seam_index)
            select case(s%selection%items(1)%category)
            case(selection_patch,selection_assembly,selection_mesh)
                mesh_available=.true.
            case default
                continue
            end select
        end if
        if(.not.gesture.and..not.s%mesh_only.and..not.s%mesh_pick.and.s%selected_mesh==0)then
            if(n==1)then
                associate(target=>s%selection%items(1))
                    simple_edit=target%category==selection_patch.or.target%category==selection_assembly
                    if(target%category==selection_patch.and.target%rank==2)reshape_face=.true.
                    if(target%category==selection_patch.and.target%rank==3)then
                        side=0
                        if(target%feature==pick_face)side=target%item
                        face=canvas_face_pull_group(s,target%id,side)>0
                        reshape_face=side>=1.and.side<=6
                    end if
                end associate
            end if
            if(n>=1)then
                rank=profile_dimension(s%selection%items(1))
                if(n==1)rank=profile_dimension(canvas_profile_target(s,s%selection%items(1)))
                loft=rank>=1.and.rank<=2.and.n<=canvas_loft_max_sections
                sweep=n==1.and.loft
                revolve=n==1.and.loft
                if(n==2.and.loft)sweep=profile_dimension(s%selection%items(2))==1
                join=n<=canvas_join_max_members.and.all(s%selection%items%category==selection_patch)
                join=join.and.all(s%selection%items%feature==0)
                join=join.and.all(s%selection%items%rank==s%selection%items(1)%rank)
                if(n==1.and.s%canvas_only)then
                    if(canvas_join_side(s%selection%items(1))>0)join=seam_index==0.and.seam_group>=0
                else if(n==2.and.s%canvas_only)then
                    if(canvas_join_side(s%selection%items(1))>0.and.canvas_join_side(s%selection%items(2))>0)join=.true.
                end if
                do i=2,n
                    if(.not.loft)exit
                    loft=profile_dimension(s%selection%items(i))==rank
                end do
            end if
            if(simple_edit)hint='Modify'
            if(n>1.and.(loft.or.sweep.or.join))hint='Build from picks'
            if(n==2.and.sweep.and..not.loft.and..not.join)hint='Profile → Path'
        end if
        if(s%canvas_action_hint%text()/=hint)call s%canvas_action_hint%setText(hint)
        call s%canvas_sketch%setVisible(.not.gesture.and..not.simple_edit.and..not.loft.and..not.sweep.and..not.s%mesh_only)
        call s%canvas_box%setVisible(.not.gesture.and..not.simple_edit.and..not.loft.and..not.sweep.and..not.s%mesh_only)
        call s%canvas_move%setVisible(simple_edit)
        if(.not.s%canvas_rotate%isNull())call s%canvas_rotate%setVisible(simple_edit)
        if(.not.s%canvas_scale%isNull())call s%canvas_scale%setVisible(simple_edit)
        if(.not.s%canvas_control_edit%isNull())call s%canvas_control_edit%setVisible( &
            s%canvas_only.and..not.gesture.and..not.s%mesh_only.and.s%selected_control>0)
        model_tools=s%canvas_only.and..not.gesture.and..not.s%mesh_only.and..not.s%mesh_pick.and.n==1
        corner_edit=.false.
        if(model_tools)then
            associate(target=>s%selection%items(1))
                corner_edit=target%category==selection_control.and.target%rank==1.and.target%item>1
                if(corner_edit)corner_edit=target%item<s%live_scene%control_counts(1).and.s%live_scene%degree(1)==1
            end associate
        end if
        if(.not.s%canvas_extrude%isNull())then
            call s%canvas_extrude%setVisible(model_tools.and.loft)
            call s%canvas_fill_surface%setVisible(model_tools.and.loft.and.rank==1)
            call s%canvas_fill_volume%setVisible(model_tools.and.loft.and.rank==2)
            call s%canvas_fillet%setVisible(corner_edit)
            call s%canvas_chamfer%setVisible(corner_edit)
        end if
        call s%canvas_shape%setVisible(simple_edit.and..not.face)
        call s%canvas_pull%setVisible(face)
        if(.not.s%canvas_face_deform%isNull())then
            call s%canvas_face_deform%setVisible(reshape_face)
            if(reshape_face)call s%canvas_face_deform%setText( &
                trim(merge('Pull surface','Pull face   ',s%selection%items(1)%rank==2)))
        end if
        call s%canvas_review%setVisible(gesture)
        call s%canvas_review%setEnabled(ready)
        call s%canvas_review%setText(review_label)
        call s%canvas_cancel%setVisible(gesture)
        if(.not.s%canvas_back%isNull())call s%canvas_back%setVisible(guided.and.s%canvas_build%picks%count()>1)
        if(.not.s%canvas_build_flip%isNull())then
            call s%canvas_build_flip%setVisible( &
                s%canvas_only.and.s%canvas_build%command==canvas_loft_command.and.s%canvas_build%picks%count()>1)
            call s%canvas_build_flip%setChecked(s%canvas_build%flip_last)
        end if
        if(.not.s%canvas_loft%isNull())call s%canvas_loft%setVisible(loft)
        if(.not.s%canvas_sweep%isNull())call s%canvas_sweep%setVisible(sweep)
        if(.not.s%canvas_join%isNull())then
            call s%canvas_join%setVisible(join)
            call s%canvas_join%setText('Join patches')
            if(join.and.n>0)then
                if(canvas_join_side(s%selection%items(1))>0)call s%canvas_join%setText('Join boundary')
            end if
        end if
        if(.not.s%canvas_disconnect%isNull())call s%canvas_disconnect%setVisible(s%canvas_only.and.seam_index>0)
        if(.not.s%canvas_join_smooth%isNull())then
            call s%canvas_join_smooth%hide()
            if(guided.and.s%canvas_build%command==canvas_join_command.and.s%canvas_build%picks%count()>0)then
                call s%canvas_join_smooth%setVisible(canvas_join_side(s%canvas_build%picks%items(1))>0)
            end if
            call s%canvas_join_smooth%setChecked(s%canvas_build%smooth_join)
        end if
        if(.not.s%canvas_nurbs_open%isNull())then
            call s%canvas_nurbs_open%hide()
            if(n==1.and..not.gesture.and..not.s%mesh_only.and..not.s%mesh_pick)then
                call s%canvas_nurbs_open%setVisible(s%selection%items(1)%category==selection_patch)
            end if
        end if
        if(.not.s%canvas_extract_boundary%isNull())then
            call s%canvas_extract_boundary%hide()
            if(n==1.and..not.gesture.and..not.s%mesh_only.and..not.s%mesh_pick)then
                associate(target=>s%selection%items(1))
                    if(target%category==selection_patch.and.target%item>0)then
                        if(target%feature==pick_vertex)then
                            call s%canvas_extract_boundary%setText('Extract vertex')
                            call s%canvas_extract_boundary%show()
                        else if(target%rank==3.and.target%feature==pick_face)then
                            call s%canvas_extract_boundary%setText('Extract face')
                            call s%canvas_extract_boundary%show()
                        else if(target%rank>=2.and.target%feature==pick_edge)then
                            call s%canvas_extract_boundary%setText('Extract edge')
                            call s%canvas_extract_boundary%show()
                        end if
                    end if
                end associate
            end if
        end if
        if(.not.s%canvas_revolve%isNull())call s%canvas_revolve%setVisible(revolve)
        if(.not.s%canvas_isolate%isNull())then
            call s%canvas_isolate%setVisible(.not.gesture.and.(n>0.or.s%isolation%count()>0))
            call s%canvas_isolate%setText(trim(merge('Exit isolate','Isolate     ',s%isolation%count()>0)))
        end if
        if(.not.s%canvas_mesh%isNull())then
            call s%canvas_mesh%setVisible(mesh_available)
            call s%canvas_mesh%setText(trim(merge('Mesh patch','Mesh      ',connected>0)))
        end if
        if(.not.s%canvas_mesh_connected%isNull())call s%canvas_mesh_connected%setVisible(connected>0)
        if(.not.s%canvas_primitive_open%isNull())then
            call s%canvas_primitive_open%setVisible(.not.gesture.and..not.simple_edit.and..not.loft.and..not.sweep.and. &
                .not.s%mesh_only)
        end if
        if(.not.s%canvas_grab%isNull())then
            call s%canvas_grab%hide()
            if(n==1.and..not.gesture.and..not.s%mesh_only.and..not.s%mesh_pick)then
                associate(target=>s%selection%items(1))
                    if(target%category==selection_patch.and.target%rank>=2)call s%canvas_grab%show()
                end associate
            end if
        end if
        if(.not.s%canvas_check_joins%isNull())call s%canvas_check_joins%setVisible( &
            .not.gesture.and.(s%selected_multipatch>0.or.connected>0))
        if(.not.s%canvas_check_mesh%isNull())then
            call s%canvas_check_mesh%setVisible(.not.gesture.and.s%selected_mesh>0)
            if(s%quality_mesh==s%selected_mesh.and.s%quality_offset>0)then
                call s%canvas_check_mesh%setText('Next check')
            else
                call s%canvas_check_mesh%setText('Check mesh')
            end if
        end if
        if(.not.s%canvas_focus%isNull())then
            call s%canvas_focus%setVisible(.not.gesture.and..not.s%canvas_only)
        end if
        if(.not.s%canvas_revolve_angle%isNull())then
            angle_stage=s%canvas_build%axis_valid
            call s%canvas_revolve_angle%setVisible(angle_stage)
            call s%canvas_revolve_value%setVisible(angle_stage)
            if(angle_stage)then
                s%sync_revolve_angle=.true.
                call s%canvas_revolve_angle%setValue(nint(s%canvas_build%sweep_angle))
                s%sync_revolve_angle=.false.
            else
                call s%canvas_revolve_value%setText('')
            end if
        end if
        if(.not.s%canvas_mesh_slider%isNull())then
            call s%canvas_mesh_slider%setVisible(mesh_stage)
            call s%canvas_mesh_size%setVisible(mesh_stage)
            call s%canvas_mesh_lock%hide()
            if(mesh_stage)then
                if(s%canvas_mesh_slider%value()/=s%mesh_plan%step)call s%canvas_mesh_slider%setValue(s%mesh_plan%step)
                call s%canvas_mesh_lock%setVisible(s%mesh_plan%can_lock)
                call s%canvas_mesh_lock%setChecked(s%mesh_plan%locked)
            end if
        end if
    end subroutine sync_canvas_actions

    logical function set_presentation_mode(s,enabled) result(changed)
        type(studio_t),intent(inout) :: s
        logical,intent(in) :: enabled

        changed=.false.
        if(enabled.eqv.s%presenting)return
        if(enabled)then
            if(s%dragging.or.s%control_dragging.or.s%face_pull%dragging.or.s%box_draw%phase>0.or.s%transform_mode>0)return
            if(s%curve_sketch%active.or.s%canvas_build%command/=0.or.s%canvas_nurbs%active.or.s%canvas_primitive%active)return
            if(allocated(s%construction).or.allocated(s%deformation%draft).or.allocated(s%mesh_plan).or.allocated(s%bow))return
        end if
        s%presenting=enabled
        call sync_canvas_actions(s)
        if(enabled)then
            if(.not.s%viewport_hover_timer%isNull())call s%viewport_hover_timer%stop()
            s%canvas_gesture%viewport_hover=0
            s%canvas_gesture%viewport_mesh_hover=0
            s%canvas_gesture%viewport_shared_hover=0
        end if
        changed=.true.
        if(s%surface%isNull())return
        call s%surface%update()
    end function set_presentation_mode

    subroutine repaint_all(s)
        type(studio_t), intent(inout) :: s
        call s%surface%update()
        call s%domain%update()
        call s%basis%update()
    end subroutine repaint_all
end module studio_state
