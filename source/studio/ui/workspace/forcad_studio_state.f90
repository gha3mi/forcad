module forcad_studio_state
    use forcad_studio_result_stream, only: result_stream
    use forcad_studio_project_view, only: viewport_settings, restore_project_view, mesh_exterior, mesh_lattice, mesh_layer
    use forcad_core, only: frame_t => frame, world_frame, plane_xy, volume_t => volume, analysis_data, simulation
    use forcad_studio_commands, only: vertex_snap, mesh_ribbon_tab, view_ribbon_tab, viewport_layer_count, &
        viewport_shaded, viewport_wireframe
    use forcad_studio_core_transforms, only: studio_native_patch
    use forcad_studio_core_assembly, only: multipatch_join
    use fordebug, only: debug
    use forcad_studio_document_tabs, only: studio_document_tabs_t
    use forcad_render, only: camera_t => camera, default_camera, render_settings, frame_plan, raster_t => raster
    use forcad_studio_window_frame, only: window_frame
    use forcad_studio_tool_style, only: tool_strip_controls,exit_copy,exit_fill,exit_construction,exit_transform,exit_deformation,exit_control, &
        exit_mesh,exit_join,exit_quality,exit_lens,exit_options,exit_fields
    use forcad_studio_deform_edit, only: deformation_edit
    use forcad_studio_coordinate_frames, only: frame_collection
    use qt_core, only: qt_slot
    use qt, only: QCompleter, QSlider, QSpinBox, QComboBox, QCheckBox, QLineEdit, QRegularExpressionValidator, QAction, QDoubleSpinBox, &
        QImage, QLabel, QMainWindow, QPushButton, QSplitter, QStackedWidget, QTableWidget, QTimer, QToolButton, QWidget, &
        Qt_NoButton, QtfWidget, qt_string, QThread
    use forcad_studio_display_cache, only: viewport_display_cache


    use, intrinsic :: iso_c_binding, only: c_double
    use, intrinsic :: iso_fortran_env, only: int64
    use forcad_studio_patch, only: single_patch_info, single_patch_scene, single_patch_plot
    use forcad_studio_scene, only: frame_studio_scene, studio_scene_count, studio_scene_is_visible,scene_has_entry
    use forcad_studio_create_draft, only: construction_draft
    use forcad_studio_interface_preview, only: interface_review
    use forcad_studio_interface_display, only: interface_display,interface_path
    use forcad_studio_textures, only: texture_import
    use forcad_studio_mesh_ops,only: mesh_source_t,document_mesh_job
    use forcad_studio_mesh_updates,only: mesh_update_batch
    use forcad_studio_multipatch_tools, only: multipatch_controls_t, multipatch_control_preview_t
    use forcad_studio_measurements, only: measurement_annotation
    use forcad_studio_selection, only: selection_set_t, selection_target_t, selection_patch, selection_control
    use forcad_studio_status_bar, only: studio_status_t
    use forcad_studio_inspector, only: studio_inspector_t
    use forcad_studio_workspace_widgets, only: workspace_widgets_t
    use forcad_studio_document, only: studio_document_t, project_document

    implicit none(type, external)
    private

    public :: studio_t, studio_action_binding_t, workspace_diagnostic_t, canvas_gesture_t, viewport_transform_t
    public :: callback_workspace,sync_tool_row,refinement_current,clear_refinement_marks
    public :: dp, knot_select_tool, knot_insert_tool, knot_remove_tool, knot_split_tool, mesh_exterior, mesh_lattice, mesh_layer
    public :: axis_rgb, viewport_world_axes
    public :: adjust_mesh_selection_after_removal
    public :: studio_mesh_cell_label, clear_mesh_selection
    public :: scene_patch_drawn, scene_mesh_drawn, scene_drawn_patch_count
    public :: initialize_state, repaint_all, repaint_interaction, clear_control_dependency_preview
    public :: selected_patch_controls
    public :: area_click, area_box, area_lasso
    integer, parameter, public :: default_assistant_width=328
    integer, parameter :: dp = c_double
    integer, parameter :: knot_select_tool=0,knot_insert_tool=1,knot_remove_tool=2,knot_split_tool=3
    character(8), parameter, public :: mesh_modes(mesh_exterior:mesh_layer)=[character(8)::'exterior','lattice','layer']
    character(5), parameter, public :: section_axes(0:5)=[character(5)::'off','X','Y','Z','grid','fixed']
    character(12),parameter, public :: mesh_presentation_names(mesh_exterior:mesh_layer)=[character(12):: &
        'Exterior','Full lattice','Cell layer']
    public :: viewport_shaded, viewport_wireframe
    integer, parameter :: area_click=0,area_box=1,area_lasso=2
    integer, parameter :: axis_rgb(3,3)=reshape([94,221,219, 135,181,247, 234,155,214],[3,3])
    real(dp), parameter :: viewport_world_axes(3,3)=world_frame%axes

    type,public :: viewport_workload_t
        integer(int64) :: projected_points=0_int64,display_quads=0_int64
        integer :: samples=1,pixel_step=1
    end type viewport_workload_t

    ! Optional benchmark counters in system clock ticks. Concurrent bands
    ! contribute worker time, separate from the elapsed raster time.
    type,public :: viewport_stages_t
        integer(int64) :: mesh=0,patches=0,geometry=0,raster=0,overlay=0,bands(6)=0
    end type viewport_stages_t

    ! Resolved samples for one shaded viewport. Never stored in the document or its history.
    type,public :: viewport_radiance_t
        type(raster_t) :: linear
        type(render_settings) :: light
        real(dp) :: projection(17)
        integer(int64) :: revisions(2),display_quads
        integer :: origin(2),step,samples
        logical :: valid=.false.,reused=.false.
    end type viewport_radiance_t

    type :: canvas_gesture_t
        integer :: pointer_button=Qt_NoButton
        logical :: pointer_displaced=.false., probe_dragging=.false., middle_orbit=.false.
        integer :: domain_pointer=0, domain_button=Qt_NoButton
        real(dp) :: domain_last(2)=0.0_dp, volume_probe_depth=0.0_dp
        integer :: area_count=0
        real(dp), allocatable :: area_points(:,:)
        integer :: viewport_hover(4)=0,viewport_mesh_hover(3)=0,viewport_shared_hover=0
        real(dp) :: hover_position(2)=0.0_dp,frame_time_ms=0.0_dp
    end type canvas_gesture_t

    type,public :: live_patch_grid
        integer :: id=0,counts(3)=1
        real(dp),allocatable :: points(:,:)
    end type

    type :: control_dependency_source_t
        type(live_patch_grid),allocatable :: grids(:)
        type(multipatch_controls_t) :: member_controls
        type(studio_native_patch) :: basis_patch
        type(single_patch_plot) :: basis_plot
        integer :: basis_axis=0,basis_member=0
        real(dp) :: basis_probe(3)=0
        logical :: derivative=.false.
        integer :: assembly=0, point=0
        logical :: attempted=.false.
        real(dp) :: position(3)=0.0_dp
        character(:), allocatable :: error
    end type control_dependency_source_t

    type :: control_drag_t
        type(camera_t) :: camera=default_camera
        character(:),allocatable :: frame_name
        type(frame_t) :: frame
        real(dp) :: origin(3)=0.0_dp,grid_spacing=1.0_dp,last_pointer(2)=0.0_dp
        integer :: grid_plane=plane_xy
        integer :: constraint=0,snap_target=vertex_snap,point=0,kind=0,patch=0,assembly=0
        integer(int64) :: stamps(3)=0_int64
        logical :: free_axes(3)=.true.,projection_visible=.true.,snap_rejected=.false.
        integer,allocatable :: points(:),member_points(:)
    end type

    type :: viewport_transform_t
        type(camera_t) :: camera=default_camera
        real(dp) :: typed_values(3)=0
        type(frame_t) :: frame=world_frame
        real(dp) :: grid_spacing=1.0_dp
        integer :: axis=0,mode=0,kind=0,group=0,viewport_size(2)=0
        integer,allocatable :: variants(:)
        integer(int64),allocatable :: revisions(:)
        real(dp) :: pivot(3)=0.0_dp,screen(2)=0.0_dp,start(2)=0.0_dp
        real(dp) :: linear(3,3)=viewport_world_axes,offset(3)=0.0_dp
        real(dp) :: plane(2,2)=0.0_dp,spin_last=0.0_dp,spin_total=0.0_dp,amount=0.0_dp
        logical :: snapped=.false.,numeric=.false.
    end type viewport_transform_t

    type,public :: texture_import_job
        character(:),allocatable :: path,error,name
        integer(int64) :: document,stamp
        integer :: slot,face,target(3)
        type(texture_import) :: image
        logical :: verifying=.false.,compressing=.false.
    end type

    type :: material_controls
        integer :: progress=0
        type(QWidget) :: bar,pages(11)
        type(QComboBox) :: detail_property,detail_channel
        type(QCheckBox) :: albedo
        type(QLineEdit) :: detail_value
        type(QLabel) :: detail_label
        integer :: detail_index=0
        character(40) :: detail_text=''
        type(QComboBox) :: sky_group,sky_map
        type(QPushButton) :: sky_import,sky_remove
        type(QCheckBox) :: sky_flags(6)
        type(QLabel) :: sky_label(3)
        type(QLineEdit) :: sky_field(3)
        integer :: sky_slots(3)=0
        character(257) :: sky_text(3)=''
        logical :: lighting=.false.
        type(QComboBox) :: source,source_kind,source_group,source_frame,source_mask
        type(QCheckBox) :: source_shadows
        type(QLineEdit) :: source_samples
        type(QLabel) :: source_samples_label
        type(QPushButton) :: source_add,source_remove,source_visible
        type(QLineEdit) :: source_name,source_field(3)
        type(QLabel) :: source_label(3)
        integer :: source_id=0,source_slots(3)=0
        character(257) :: source_text(3)=''
        character(64) :: source_title=''
        type(QLineEdit) :: formula,field_pixels
        character(256) :: formula_text=''
        type(QPushButton) :: import_image
        type(QComboBox) :: texture,projection,texture_frame,wrap,field_space
        type(QLabel) :: mapping_label(5)
        type(QLineEdit) :: mapping(5)
        character(40) :: mapping_text(5)=''
        type(QTimer) :: collect
        type(QThread) :: worker
        type(texture_import_job),pointer :: job=>null()
        logical :: cancelled=.false.
        type(QPushButton) :: reset_light
        type(QComboBox) :: light_type,display_output
        type(QLabel) :: light_label(12)
        type(QLineEdit) :: light(12)
        character(40) :: light_text(12)=''
        type(QPushButton) :: swatch,reset,create,rename,attach,detach,remove,link
        type(QComboBox) :: mode,face,choice,channel,parameter
        type(QLineEdit) :: field(4),name
        integer :: linked=0
        integer,allocatable :: parameter_ids(:)
        character(7) :: displayed(4)=''
        integer :: target(3)=0
        type(selection_set_t) :: batch
        integer(int64) :: document=-1
        logical :: active=.false.,syncing=.false.
    end type

    type :: field_controls
        type(QWidget) :: bar,sets,display,probe,playback
        type(QPushButton) :: timeline,play,loop,interpolate,follow,history
        type(QSlider) :: scrub
        type(QSpinBox) :: step
        type(QLineEdit) :: time,speed
        type(QComboBox) :: channel
        character(:),allocatable :: memberships,chart_title
        real(dp),allocatable :: chart_x(:),chart_y(:)
        real(dp) :: chart_limits(4)=0
        integer :: chart_count=0,probe_components=0
        type(QComboBox) :: names,location,component,palette,range,displacement
        type(QLineEdit) :: title,ids,sides,lower,upper,scale
        type(QPushButton) :: store,rename,remove
        type(QSpinBox) :: row
        type(QLabel) :: values,source,multiplier
        type(QRegularExpressionValidator) :: decimal
        type(selection_target_t) :: target
        integer(int64) :: document=-1,stamp=-1
        integer :: command=0
        logical :: syncing=.false.
    end type

    type :: unit_controls
        type(QWidget) :: bar
        type(QComboBox) :: model,display
        type(QPushButton) :: set
        integer(int64) :: document=-1
        integer :: initial(2)=0
        logical :: active=.false.
    end type

    type :: coordinate_fields
        type(QWidget) :: bar,rows(5)
        type(QComboBox) :: selector,pivot
        type(QLineEdit) :: title,field(3,5)
        type(QPushButton) :: apply
        type(QRegularExpressionValidator) :: decimal
        type(frame_t) :: initial
        integer(int64) :: document=-1,stamp=-1
        integer :: frame_id=0,model_unit=0,unit=0,kind=0,group=0
        integer,allocatable :: targets(:)
        logical :: active=.false.,affine=.false.,editing=.false.
    end type

    type :: frame_alignment
        type(QWidget) :: bar
        type(QLabel) :: caption
        type(QComboBox) :: source,destination
        type(QPushButton) :: align
        type(frame_collection) :: frames
        type(selection_target_t) :: target
        integer(int64) :: document=-1,stamp=-1
        logical :: active=.false.
    end type

    type :: interface_bar
        type(QWidget) :: row
        type(QLabel) :: sides,jet_label,order_label
        type(QComboBox) :: mode
        type(QLineEdit) :: order,jet
        type(QCheckBox) :: reverse,swap,flip(2)
        logical :: updating=.false.
    end type

    type, public :: studio_callback_t
        type(studio_t), pointer :: workspace => null()
    end type studio_callback_t

    type :: studio_action_binding_t
        type(studio_t), pointer :: state => null()
        integer :: command=0
    end type studio_action_binding_t

    type :: workspace_diagnostic_t
        type(debug) :: cause
        character(128) :: operation=""
        character(:), allocatable :: selection_key, detail
        integer(int64) :: document_revision=0_int64
    end type workspace_diagnostic_t

    integer,parameter,public :: paint_scene=1,paint_display=2
    type, extends(QtfWidget) :: studio_canvas_t
    contains
        procedure :: update => invalidate_canvas
        procedure :: update_display
    end type studio_canvas_t

    type, public :: viewport_deformation_editor
        type(deformation_edit), allocatable :: draft
        type(volume_t),allocatable :: drag_start
        procedure(qt_slot),pointer,nopass :: commit=>null()
        logical :: ready=.false.
        character(:),allocatable :: target
        type(QWidget) :: panel
        type(QTimer) :: frame_timer
        type(QLabel) :: degree
        type(QWidget) :: sections(3)
        type(QRegularExpressionValidator) :: decimal
        type(QComboBox) :: page,axis,knots,mode,coordinates,drag_constraint
        type(QSpinBox) :: index
        type(QLineEdit) :: field(4),knot,tolerance,bounds(2)
        type(QCheckBox) :: pin
        type(QPushButton) :: linked_copy
        real(dp), allocatable :: handles(:,:),weights(:),knot_values(:)
        real(dp) :: last(2),displayed(4)
        integer(int64) :: revision=0_int64
        integer :: active=1,unit=0
        logical :: sync=.false.,drag=.false.,evaluated=.false.,drag_changed=.false.
    end type

    type :: boundary_fill_tool
        type(QWidget) :: bar
        type(QComboBox) :: side,source
        integer :: picks(6)=0
        type(QCheckBox) :: automatic
        type(QLineEdit) :: name
        type(QPushButton) :: create
        type(selection_target_t),allocatable :: available(:)
        integer(int64) :: document=-1,stamp=-1
        integer :: mode=0,n=0
        logical :: active=.false.
    end type

    type :: offset_copy_tool
        type(QWidget) :: bar
        type(QLabel) :: axes
        type(QComboBox) :: geometry,source
        type(QLineEdit) :: name
        type(QDoubleSpinBox) :: offset(3)
        type(QPushButton) :: copy
        type(frame_t) :: frame
        integer,allocatable :: sources(:,:),variants(:)
        character(:),allocatable :: suggestion
        integer(int64) :: document=-1,stamp=-1
        integer :: ranks(3)=0,kind=0,unit=0
        logical :: active=.false.
    end type

    type :: viewport_control_fields
        integer :: dismissed=0
        character(:),allocatable :: frame_name
        logical :: ready=.false.
        type(QWidget) :: bar
        type(QLabel) :: label
        type(QLineEdit) :: field(4)
        type(QRegularExpressionValidator) :: validator
        type(frame_t) :: frame
        integer :: point=0,unit=0,target(3)=0
        integer(int64) :: stamp=-1,document=-1
        real(dp) :: values(4)=0,world(3)=0
        logical :: sync=.false.,editing=.false.
    end type

    type :: mesh_update_queue
        integer :: progress=0
        type(QTimer) :: idle,collect
        type(QThread) :: worker
        type(mesh_update_batch),pointer :: job=>null()
        integer(int64) :: observed(3)=-1
        logical :: requested=.false.,cancelled=.false.
    end type

    type :: canvas_mesh_sizing
        integer :: progress=0
        procedure(qt_slot),pointer,nopass :: leave=>null()
        type(QWidget) :: bar
        type(QLabel) :: axes(3),caption,counts_label
        type(QSpinBox) :: counts(3)
        type(QLineEdit) :: size,formulas(3)
        type(QPushButton) :: linked
        type(QRegularExpressionValidator) :: validator
        type(QCheckBox) :: conforming,match_joins
        type(QWidget) :: assembly_row
        type(QComboBox) :: member
        integer :: member_index=0
        type(QPushButton) :: physical,by_cells,coarser,finer
        type(QTimer) :: idle,collect
        type(QThread) :: worker
        type(document_mesh_job),pointer :: job=>null()
        type(mesh_source_t) :: source
        integer,allocatable :: cells(:,:),target_cells(:,:),edited_cells(:,:)
        integer :: count_range(2,3)=0
        integer :: handle_patch=0
        integer(int64) :: stamp=0,document=0,generation=0,serial=0,running=0
        integer :: unit=0
        logical :: sync=.false.,active=.false.,pending=.false.,synchronize=.true.
    end type

    type :: ruler_extraction
        type(QWidget) :: bar
        type(QLabel) :: title
        type(QLineEdit) :: field(2)
        logical :: ready=.false.,placed(2)=.false.
        type(studio_native_patch) :: source
        type(live_patch_grid) :: guides(2)
        integer :: handles=0,active=0,axis=0,kind=0,id=0
        integer(int64) :: stamp=0,document=0
        real(dp) :: values(2)=0
        logical :: sync=.false.
    end type

    type :: patch_refinement_tool
        type(QWidget) :: bar
        type(QPushButton) :: direction(0:3),action,source_action
        type(QLabel) :: divisions_label,value_label,steps_label,summary
        type(QSpinBox) :: divisions,steps
        type(QLineEdit) :: value,geometry_input
        type(QComboBox) :: member,affected
        type(QTimer) :: update_timer
        logical :: active=.false.,loading=.false.
        integer :: command=0,kind=0,patch=0,axis=0,assembly=0,input_frame=-1
        integer :: max_divisions(0:3)=1,max_steps(0:3)=-1
        integer(int64) :: revision=-1_int64,document=-1_int64
    end type

    type :: canvas_construction
        type(construction_draft),allocatable :: feature_draft
        type(QSpinBox) :: copies
        type(QLabel) :: copies_label
        type(QPushButton) :: reference,pick_points
        type(selection_target_t) :: references(3)
        integer :: point_count=0,points_needed=0
        type(QCheckBox) :: asymmetric
        type(QLineEdit) :: outgoing
        integer,allocatable :: corner_ids(:),chosen(:)
        real(dp),allocatable :: corner_points(:,:)
        logical :: picking_reference=.false.
        real(dp) :: reference_origin(3)=0
        type(QWidget) :: bar,dimensions,identity
        type(QComboBox) :: shape,plane,line_mode,coordinate_mode
        type(QLineEdit) :: object_name,coordinates(3)
        type(QLabel) :: origin_label,frame_label
        type(frame_t) :: picked_plane
        type(QWidget) :: parameters,origin_row,vector_row
        type(QLabel) :: parameter_frame,point_label,tolerance_label,degree_label
        type(QComboBox) :: axis,spacing,sweep_mode,section,orientation,assembly,profile_pick
        type(selection_target_t),allocatable :: profile_choices(:)
        type(QCheckBox) :: place_xy,attach,match_sections,custom_spacing,reverse
        type(QSpinBox) :: degree
        type(QLineEdit) :: axis_vector(3),axis_origin(3),tolerance,section_value
        type(QPushButton) :: remove_source,all_corners
        integer,allocatable :: assembly_ids(:),section_maps(:)
        real(dp),allocatable :: section_values(:)
        real(dp) :: default_axis(3)=0
        logical :: axis_valid=.true.
        type(QLabel) :: dimension_label(3)
        type(QLineEdit) :: dimension_input(3)
        integer :: dimension_count=0,dimension_drag=0
        real(dp) :: dimension_start=0,dimension_press=0,dimension_step=0
        logical :: exact=.false.
        type(QLabel) :: prompt
        type(QLineEdit) :: value
        logical :: ready=.false.
        type(frame_t) :: frame
        type(selection_target_t),allocatable :: sources(:)
        type(studio_native_patch) :: candidate
        type(multipatch_join) :: extension_join
        integer :: extension_group=0
        type(live_patch_grid) :: grid
        character(:),allocatable :: name
        integer(int64) :: stamp=0,document=0
        integer :: command=0,phase=0,kind=0,unit=0
        logical :: sync=.false.,drag=.false.
        real(dp) :: anchor(3)=0,point(3)=0,direction(3)=0,press(2)=0,amount=0,start_amount=0,radius=0,outer=0,start_angle=0
    end type

    type :: parameter_panel
        type(QWidget) :: inspector,page
        type(QPushButton) :: inspect,parameters,add,copy,remove,highlight,save,show_all,sweep,sensitivity
        type(QLineEdit) :: samples,drivers,responses
        type(QTableWidget) :: results
        type(QTableWidget) :: table
        type(QLineEdit) :: search
        type(QLabel) :: detail,caption
        type(QComboBox) :: scope,quantity,fx
        type(QCompleter) :: completion
        integer,allocatable :: ids(:)
        character(:),allocatable :: prefix,words(:)
        integer(int64) :: revision=-1,document=-1,state=-1
        integer :: selected=0,unit=-1,feature=0
        logical,allocatable :: inputs(:)
        logical :: active=.false.,binding=.false.,creating=.false.
    end type

    ! Preparation borrows the active project only on its owning thread.
    abstract interface
        subroutine prepare_simulation(project,item,inputs)
            import :: project_document,selection_target_t,analysis_data
            implicit none(type,external)
            type(project_document), target, intent(inout) :: project
            type(selection_target_t), intent(in) :: item
            type(analysis_data), intent(inout) :: inputs
        end subroutine
    end interface
    public :: prepare_simulation

    type :: required_region
        character(:),allocatable :: name,location
    end type

    type :: solver_input
        type(selection_target_t) :: item
        integer(int64) :: identity=0, revision=-1, sets=-1
        type(required_region),allocatable :: regions(:)
        integer,allocatable :: members(:)
        character(:),allocatable :: group_name
    end type

    type :: simulation_session
        type(simulation) :: solver
        type(result_stream) :: stream
        type(QTimer) :: timer
        procedure(prepare_simulation), pointer, nopass :: prepare=>null()
        type(solver_input), allocatable :: inputs(:)
        type(analysis_data) :: frame, result
        type(debug) :: err
        integer(int64) :: generation=0, observed(3)=-1, changed=0
        integer :: units=0, policy=0, capacity=1, job=0, live_index=0
        logical :: connected=.false., running=.false., available=.false., allow_assistant=.false.
        logical :: requested=.false., cancelling=.false., explicit=.false., missing=.false.
        character(16) :: status='Disconnected'
    end type

    type, extends(viewport_settings) :: studio_t
        type(parameter_panel), allocatable :: parameters
        type(studio_callback_t) :: callback
        type(construction_draft),allocatable :: construction
        type(QWidget) :: tool_strip,frame_row
        type(tool_strip_controls), allocatable :: strip
        type(frame_alignment), allocatable :: alignment
        type(coordinate_fields), allocatable :: coordinates
        type(unit_controls), allocatable :: unit_tool
        type(field_controls), allocatable :: field_tool
        type(material_controls), allocatable :: material
        logical :: transform_visible=.false.
        type(interface_review),allocatable :: interfaces
        integer(int64) :: interface_serial=0
        integer(int64) :: construction_serial=0
        type(viewport_deformation_editor), allocatable :: deformation
        type(canvas_mesh_sizing), allocatable :: mesh_tool
        type(mesh_update_queue) :: mesh_updates
        type(measurement_annotation) :: annotation
        type(ruler_extraction), allocatable :: extraction
        type(canvas_construction), allocatable :: tool
        type(patch_refinement_tool), allocatable :: refinement
        type(offset_copy_tool), allocatable :: copy_tool
        type(boundary_fill_tool), allocatable :: fill_tool
        type(viewport_control_fields), allocatable :: control_fields
        type(selection_set_t) :: selection
        type(selection_set_t) :: isolation
        type(selection_set_t) :: assistant_focus
        type(qt_string), allocatable :: isolation_mesh_names(:)
        logical :: applying_selection=.false.
        type(workspace_widgets_t), allocatable :: widgets
        type(studio_action_binding_t) :: action_bindings(384)
        integer :: action_count=0
        type(studio_document_t) :: document
        type(studio_document_tabs_t) :: project_tabs
        type(workspace_diagnostic_t) :: diagnostic
        type(studio_inspector_t), allocatable :: inspector
        type(QMainWindow) :: window
        type(window_frame) :: frame
        type(QStackedWidget) :: pages
        type(QWidget) :: home_page
        type(studio_canvas_t) :: surface
        type(QtfWidget) :: domain, basis, workspace
        logical :: viewport_frame_is_preview=.false.
        type(QImage) :: viewport_frame
        type(viewport_radiance_t),allocatable :: radiance
        real(dp) :: viewport_frame_scale=0.0_dp, viewport_frame_camera(3)=0.0_dp
        type(studio_status_t) :: status
        type(QDoubleSpinBox) :: probe_u, probe_v, probe_w
        type(QLabel) :: probe_label, diagnostic_label, basis_title
        type(QLabel) :: panel_titles(8)
        type(QTableWidget) :: knot_table
        type(QLineEdit) :: knot_exact
        type(QPushButton) :: basis_buttons(2), knot_buttons(3)
        type(QPushButton) :: close_buttons(8)
        type(QToolButton) :: viewport_display,domain_display,basis_display
        type(QAction) :: viewport_presets(2),viewport_layers(viewport_layer_count),domain_overlays(5),basis_options(2)
        type(QAction) :: viewport_grid
        type(QAction) :: panel_actions(8)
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
        type(render_settings) :: output_settings
        type(frame_plan) :: orbit=frame_plan(frames=24,rotation=acos(-1.0_dp)/2)
        logical :: orbit_relative=.true., output_temporal=.false.
        type(QTimer) :: output_timer,orbit_timer,result_timer
        type(result_stream) :: stream
        type(simulation_session) :: simulation
        type(debug) :: result_error
        integer(int64) :: orbit_started=0
        integer :: playhead=-1
        real(dp) :: fitted_view(5)=0.0_dp
        integer :: feature_pick_mode=0, viewport_feature(4)=0
        logical :: updating_transform_pivot=.false.
        integer :: transform_mode=0,transform_pivot_mode=0
        real(dp) :: transform_custom_pivot(3)=0.0_dp
        type(viewport_transform_t) :: transform_drag
        type(canvas_gesture_t) :: canvas_gesture
        type(viewport_display_cache) :: display_cache
        integer :: area_selection_tool=area_click
        logical :: snap_enabled=.false., control_snapped=.false.
        integer :: snap_target=vertex_snap,control_constraint=0
        type(control_drag_t) :: control_drag
        logical :: canvas_only=.false., before_canvas_basis=.false., before_canvas_floating_chat=.false.
        real(dp) :: last_x = 0.0_dp, last_y = 0.0_dp
        logical :: dragging = .false., updating = .false., focused_surface = .false.
        integer :: selected_control = 0
        logical :: control_dragging = .false.
        real(dp) :: control_preview(3) = 0.0_dp
        type(live_patch_grid) :: knot_drag_grid
        type(control_dependency_source_t) :: control_dependency_source
        type(multipatch_control_preview_t) :: control_dependency_preview
        logical :: saved_panels(8) = .true.
        integer :: normal_columns(3) = [264,1041,342], normal_center(2) = [488,293]
        logical :: remember_workspace = .false., layout_restored = .false.
        logical :: home_active=.false., resume_assistant=.false.
        logical :: project_io_busy=.false.
        type(QThread),pointer :: study_worker=>null()
        real(dp) :: navigation_scale=1.0_dp
        type(QTimer) :: performance_timer
        type(viewport_workload_t) :: frame_workload
        type(viewport_stages_t),allocatable :: frame_stages
        logical :: pending_knots=.false.
        integer(int64) :: first_frame=0_int64,last_frame=0_int64
        integer :: frames_drawn=0
        type(QTimer) :: zoom_quality_timer,viewport_hover_timer,viewport_resize_timer
        ! Parameter Space, its knot editor and the basis plot share this direction.
        integer :: entity_kind = 2, surface_tool = 2
        real(dp), allocatable :: live_knots(:), live_knot_groups(:)
        type(single_patch_scene) :: live_scene
        integer :: selected_multipatch=0
        integer :: refinement_preview_kind=0
        logical, allocatable :: refinement_preview_patches(:)
        type(multipatch_controls_t) :: shared_controls
        integer :: shared_controls_assembly=0
        integer, allocatable :: selected_shared_controls(:)
        integer :: selected_mesh=0, mesh_cell(3)=0
        type(interface_display) :: join_view
        type(interface_path),allocatable :: interface_paths(:)
        type(interface_bar), allocatable :: join_bar
        logical :: mesh_pick=.false.
        type(single_patch_info) :: live_probe
        type(single_patch_plot) :: live_plot,knot_drag_plot
        real(dp), allocatable :: live_slice(:,:)
        real(dp) :: live_normalized(3) = -1.0_dp
        integer :: fixed_axis=3, live_slice_axis=0
        integer :: live_probe_axis = 0, live_plot_axis = 0
        logical :: live_plot_derivative=.false.
    contains
        procedure :: slice_axes
        procedure :: project_busy
    end type studio_t
contains

    ! Project workers can process Qt events while borrowing the active
    ! document. A nested API call must wait until the workspace owns it again.
    pure function slice_axes(self) result(directions)
        class(studio_t), intent(in) :: self
        integer :: directions(2)
        directions=pack([1,2,3],[1,2,3]/=self%fixed_axis)
    end function slice_axes

    logical function project_busy(self, err, operation)
        use fordebug, only: debug_error
        class(studio_t), intent(in) :: self
        type(debug), optional, intent(inout) :: err
        character(*), optional, intent(in) :: operation
        character(:), allocatable :: location

        project_busy = self%project_io_busy .or. self%project_tabs%changing
        if (.not. project_busy .or. .not. present(err)) return
        location = 'project'
        if (present(operation)) location = operation
        call err%set(code=2264, category='application', location=location, severity=debug_error, &
            message='The project is busy.', suggestion='Wait for the project operation to finish.')
    end function project_busy

    function selected_patch_controls(s,kind,id,point) result(points)
        type(studio_t),intent(in) :: s
        integer,intent(in) :: kind,id,point
        integer,allocatable :: points(:)

        if(s%selection%contains(selection_target_t(selection_control,id,kind,item=point)))then
            associate(items=>s%selection%items())
                points=pack(items%item,items%category==selection_control.and.items%id==id.and.items%rank==kind)
            end associate
        else
            points=[point]
        end if
    end function selected_patch_controls

    function callback_workspace(data) result(workspace)
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: workspace

        nullify(workspace)
        if(.not.present(data))return
        select type(data)
        type is(studio_callback_t)
            workspace=>data%workspace
        type is(studio_t)
            ! Qt passes the workspace itself to controls that share shortcut handlers.
            workspace=>data%callback%workspace
        end select
    end function callback_workspace
    logical function scene_patch_drawn(s,kind,variant) result(drawn)
        type(studio_t), intent(in) :: s
        integer, intent(in) :: kind,variant

        drawn=.false.
        if(.not.s%display%geometry)return
        if(.not.scene_has_entry(s%document%scene,kind,variant))return
        if(.not.studio_scene_is_visible(s%document%scene,kind,variant,s%document%patches))return
        if(.not.s%document%scene%catalog(kind)%entries(variant)%patch%valid)return
        drawn=s%isolation%count()==0.or.s%isolation%contains(selection_target_t(selection_patch,variant,kind))
    end function scene_patch_drawn

    logical function scene_mesh_drawn(s,id,meshes) result(drawn)
        type(studio_t), intent(in) :: s
        integer, intent(in) :: id
        logical, optional, intent(in) :: meshes
        integer :: i

        drawn=.false.
        if(present(meshes))then
            if(.not.meshes)return
        else if(.not.s%display%meshes)then
            return
        end if
        if(id<1.or.id>s%document%mesh_count())return
        if(.not.s%document%meshes(id)%visible)return
        if(.not.s%document%mesh_valid(id))return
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
        if(.not.s%display%geometry)return
        if(s%isolation%count()==0)then
            n=studio_scene_count(s%document%scene)
            return
        end if
        do i=1,s%isolation%count()
            associate(target=>s%isolation%at(i))
                if(target%category/=selection_patch)cycle
                if(scene_patch_drawn(s,target%rank,target%id))n=n+1
            end associate
        end do
    end function scene_drawn_patch_count

    subroutine adjust_mesh_selection_after_removal(s,id)
        type(studio_t), intent(inout) :: s
        integer, intent(in) :: id

        if(s%selected_mesh==id)call clear_mesh_selection(s)
        if(s%selected_mesh>id)s%selected_mesh=s%selected_mesh-1
    end subroutine adjust_mesh_selection_after_removal

    function studio_mesh_cell_label(s,target) result(label)
        type(studio_t), intent(in) :: s
        type(selection_target_t), intent(in), optional :: target
        character(:), allocatable :: label
        character(48) :: number
        integer :: id,part,cell

        label=''
        id=s%selected_mesh
        part=s%mesh_cell(1)
        cell=s%mesh_cell(2)
        if(present(target))then
            id=target%id
            part=target%part
            cell=target%item
        end if
        if(.not.s%document%mesh_valid(id))return
        if(.not.s%document%meshes(id)%visible)return
        associate(mesh=>s%document%meshes(id))
            cell=mesh%global_cell(part,cell)
            if(cell<1)return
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
        ! Keep the Qt control trees out of the inline workspace layout. They belong
        ! to the window and must retain their handles when a project is reset.
        if(.not.allocated(s%widgets))then
            allocate(s%widgets,s%inspector,s%parameters,s%strip,s%material)
            allocate(s%alignment,s%coordinates,s%unit_tool,s%control_fields,s%field_tool)
            allocate(s%tool,s%copy_tool,s%fill_tool,s%extraction)
            allocate(s%deformation,s%mesh_tool,s%refinement,s%join_bar)
        end if
        call s%document%patches%initialize()
        ! Reset presentation controls while retaining native patches and Qt handles.
        s%u=0.35_dp; s%v=0.70_dp; s%w=0.45_dp
        s%domain_yaw=0.0_dp; s%domain_pitch=0.0_dp
        s%domain_zoom=1.0_dp; s%domain_pan_x=0.0_dp; s%domain_pan_y=0.0_dp
        s%domain_edit_knots=.false.; s%domain_knot_details=.false.
        s%domain_knot_tool=knot_select_tool
        s%knot_drag_grid=live_patch_grid()
        s%knot_drag_plot=single_patch_plot()
        call restore_project_view(s%viewport_settings)
        s%fitted_view=0.0_dp
        call frame_studio_scene(s%document%scene)
        s%last_x=0.0_dp; s%last_y=0.0_dp; s%dragging=.false.
        call s%selection%reset()
        s%selected_control=0; s%control_dragging=.false.
        call clear_control_dependency_preview(s)
        s%shared_controls=multipatch_controls_t()
        s%shared_controls_assembly=0
        if(allocated(s%selected_shared_controls))deallocate(s%selected_shared_controls)
        s%viewport_feature=0; s%control_snapped=.false.
        s%transform_mode=0
        s%transform_pivot_mode=0
        s%transform_custom_pivot=0.0_dp
        s%transform_drag=viewport_transform_t()
        s%annotation=measurement_annotation()
        s%canvas_gesture=canvas_gesture_t()
        s%area_selection_tool=area_click
        call clear_mesh_selection(s)
        s%join_view=interface_display()
        if(allocated(s%interface_paths))deallocate(s%interface_paths)
        s%widgets%ribbon%options_tab=-1
        s%navigation_scale=1.0_dp
        s%feature_pick_mode=0
        if(.not.s%zoom_quality_timer%isNull())call s%zoom_quality_timer%stop()
        s%entity_kind=2; s%surface_tool=2
        s%live_scene%valid=.false.; s%live_probe%valid=.false.; s%live_plot%valid=.false.
    end subroutine initialize_state

    subroutine clear_refinement_marks(s)
        type(studio_t),intent(inout) :: s
        call s%refinement%update_timer%stop()
        call s%refinement%affected%clear()
        if(.not.s%refinement%active)then
            call s%refinement%member%clear()
            if(s%refinement%input_frame>=0)call s%refinement%geometry_input%clear()
        end if
        if(.not.allocated(s%refinement_preview_patches))return
        deallocate(s%refinement_preview_patches)
        s%refinement_preview_kind=0
        call s%surface%update()
    end subroutine

    logical function refinement_current(s) result(current)
        use forcad_studio_edit_history,only: document_undo_stamp
        type(studio_t), intent(in) :: s

        current=.false.
        associate(r=>s%refinement)
            if(.not.r%active.or.s%home_active.or.s%document%document_revision/=r%document)return
            if(r%input_frame>=0)then
                if(s%document%frames%active/=r%input_frame)return
                if(r%kind==0)then
                    current=document_undo_stamp(s%document)==r%revision
                    return
                end if
            end if
            if(s%selected_mesh>0.or.s%selection%count()>1.or.r%assembly/=s%selected_multipatch)return
            if(r%assembly>0)then
                current=document_undo_stamp(s%document)==r%revision
                return
            end if
            if(.not.s%live_scene%valid.or.r%kind/=s%entity_kind.or.r%patch/=s%live_scene%variant)return
            current=s%document%patches%patch_revision(r%kind,r%patch)==r%revision
        end associate
    end function

    subroutine sync_tool_row(s)
        use forcad_studio_tool_style, only: exit_coordinates,exit_material
        use forcad_studio_commands, only: color_command,lighting_command
        use forcad_studio_commands, only: frame_create_command,affine_geometry_command
        use forcad_studio_tool_style, only: exit_refinement
        use forcad_studio_commands, only: frame_align_command,units_command
        use forcad_studio_tool_style, only: exit_align,exit_units
        use forcad_studio_edit_history, only: document_undo_stamp
        use forcad_studio_commands, only: fill_surface_command
        use forcad_studio_icons, only: icon_frame,icon_lens,icon_quality,icon_offset_copy,icon_interfaces,icon_generate_mesh,icon_free_form_deformation
        use forcad_studio_commands, only: translate_geometry_command,rotate_geometry_command,scale_geometry_command,edit_controls_command
        use forcad_studio_command_registry, only: command_visual
        type(studio_t),intent(inout) :: s
        integer,parameter :: transforms(*)=[translate_geometry_command,rotate_geometry_command,scale_geometry_command]
        integer :: active,command,glyph,tab

        if(s%tool_strip%isNull())return
        active=0
        command=0
        glyph=icon_frame
        tab=s%widgets%ribbon_tabs%currentIndex()
        ! A scene replacement clears the mode before the inspector refreshes.
        if(s%transform_mode==0)s%transform_visible=.false.
        if(s%material%active)s%material%active=.not.s%home_active.and.s%material%document==s%document%document_revision
        associate(f=>s%field_tool)
            if(f%command/=0)then
                if(s%home_active.or.f%document/=s%document%document_revision.or.f%stamp/=document_undo_stamp(s%document))f%command=0
            end if
        end associate
        if(s%unit_tool%active)then
            associate(d=>s%document,u=>s%unit_tool)
                u%active=.not.s%home_active.and.u%document==d%document_revision.and.all(u%initial==[d%model_unit,d%display_unit])
            end associate
        end if
        if(s%refinement%active)then
            s%refinement%active=refinement_current(s)
            if(.not.s%refinement%active)call clear_refinement_marks(s)
        end if
        if(allocated(s%deformation%draft))then
            active=exit_deformation
            glyph=icon_free_form_deformation
        else if(s%tool%command/=0)then
            active=exit_construction
            command=s%tool%command
        else if(s%mesh_tool%active)then
            active=exit_mesh
            glyph=icon_generate_mesh
        else if(s%transform_visible)then
            active=exit_transform
            command=transforms(s%transform_mode)
        else if(s%coordinates%active)then
            active=exit_coordinates
            command=merge(affine_geometry_command,frame_create_command,s%coordinates%affine)
        else if(s%alignment%active)then
            active=exit_align
            command=frame_align_command
        else if(s%material%active)then
            active=exit_material
            command=merge(lighting_command,color_command,s%material%lighting)
        else if(s%field_tool%command/=0)then
            active=exit_fields
            command=s%field_tool%command
        else if(s%unit_tool%active)then
            active=exit_units
            command=units_command
        else if(s%fill_tool%active)then
            active=exit_fill
            command=fill_surface_command+s%fill_tool%mode-1
        else if(s%copy_tool%active)then
            active=exit_copy
            glyph=icon_offset_copy
        else if(s%refinement%active)then
            active=exit_refinement
            command=s%refinement%command
        else if(s%control_fields%point>0)then
            active=exit_control
            command=edit_controls_command
        end if
        associate(ribbon=>s%widgets%ribbon)
            if(.not.ribbon%quality_bar%isNull())then
                call ribbon%quality_button%setEnabled(active==0)
                if(active/=0.or.tab/=view_ribbon_tab)call ribbon%quality_button%setChecked(.false.)
                if(ribbon%quality_button%isChecked())then
                    active=exit_quality
                    glyph=icon_quality
                end if
                call ribbon%quality_bar%setVisible(active==exit_quality)
            end if
            if(.not.ribbon%lens_bar%isNull())then
                call ribbon%lens_action%setEnabled(active==0.or.active==exit_quality)
                if(active/=0.or.tab/=view_ribbon_tab)ribbon%lens_open=.false.
                if(ribbon%lens_open)then
                    active=exit_lens
                    glyph=icon_lens
                end if
                call ribbon%lens_action%setChecked(ribbon%lens_open)
                call ribbon%lens_bar%setVisible(ribbon%lens_open)
            end if
            if(.not.ribbon%options_bar%isNull())then
                if(active/=0.or.tab/=ribbon%options_tab.or.s%home_active)ribbon%options_tab=-1
                if(ribbon%options_tab>=0)then
                    active=exit_options
                    glyph=icon_quality
                end if
                call ribbon%options_bar%setVisible(active==exit_options)
            end if
        end associate
        if(active==0.and.s%join_view%selected>0.and.s%join_view%group==s%selected_multipatch.and.s%display%geometry)then
            active=exit_join
            glyph=icon_interfaces
        end if
        if(command/=0)then
            associate(visual=>command_visual(command,'',glyph))
                glyph=visual%glyph
            end associate
        end if
        call s%strip%show_tool(active,glyph)
        call s%deformation%panel%setVisible(active==exit_deformation)
        call s%tool%bar%setVisible(active==exit_construction)
        call s%mesh_tool%bar%setVisible(active==exit_mesh)
        call s%widgets%transform_strip%setVisible(active==exit_transform)
        call s%coordinates%bar%setVisible(active==exit_coordinates)
        call s%alignment%bar%setVisible(active==exit_align)
        call s%unit_tool%bar%setVisible(active==exit_units)
        call s%field_tool%bar%setVisible(active==exit_fields)
        call s%material%bar%setVisible(active==exit_material)
        call s%fill_tool%bar%setVisible(active==exit_fill)
        call s%copy_tool%bar%setVisible(active==exit_copy)
        if(.not.s%refinement%bar%isNull())call s%refinement%bar%setVisible(active==exit_refinement)
        call s%control_fields%bar%setVisible(active==exit_control)
        if(.not.s%inspector%selected_control_detail%isNull())call s%inspector%selected_control_detail%setVisible(active/=exit_control)
        call s%join_bar%row%setVisible(active==exit_join)
        call s%frame_row%setVisible(active==0)
        call s%widgets%canvas_mesh%panel%setVisible(tab==mesh_ribbon_tab)
    end subroutine sync_tool_row

    subroutine clear_control_dependency_preview(s)
        type(studio_t), intent(inout) :: s
        type(control_dependency_source_t) :: empty_source

        if(allocated(s%control_dependency_source%basis_patch%geometry))then
            if(.not.s%basis%isNull())call s%basis%update()
        end if
        s%control_dependency_source=empty_source
        s%control_dependency_preview=multipatch_control_preview_t()
    end subroutine clear_control_dependency_preview
    subroutine invalidate_canvas(self)
        class(studio_canvas_t),intent(in) :: self

        call self%setProperty('studioSceneNeedsPaint',paint_scene)
        call self%QWidget%update()
    end subroutine invalidate_canvas

    subroutine update_display(self)
        class(studio_canvas_t),intent(in) :: self

        ! Qt coalesces updates. A full redraw always takes priority, in either order.
        if(.not.self%boolProperty('studioSceneNeedsPaint'))call self%setProperty('studioSceneNeedsPaint',paint_display)
        call self%QWidget%update()
    end subroutine update_display

    ! An interaction must never clear a queued scene or display change. The
    ! last published frame determines whether its selection is baked in.
    subroutine repaint_interaction(s,panels)
        use forcad_studio_edit_history,only: document_undo_stamp
        type(studio_t),intent(in) :: s
        logical,optional,intent(in) :: panels

        logical :: compatible
        integer(int64) :: revisions(3)

        revisions=[s%document%document_revision,document_undo_stamp(s%document),s%document%mesh_generation]
        associate(cache=>s%display_cache)
            if(allocated(cache%pass))then
                compatible=cache%pass%separate.and.all(cache%pass%revisions==revisions)
            else
                compatible=cache%separate.and.all(cache%published==revisions)
            end if
        end associate
        if(compatible.and.s%layers(1).and.s%viewport_style/=viewport_wireframe.and. &
            .not.(s%join_view%colors.and.s%selected_multipatch>0.and.s%join_view%group==s%selected_multipatch))then
            call s%surface%QWidget%update()
        else
            call s%surface%update()
        end if
        if(present(panels))then
            if(panels)then
                if(s%domain%isVisible())call s%domain%update()
                if(s%basis%isVisible())call s%basis%update()
            end if
        end if
    end subroutine repaint_interaction

    subroutine repaint_all(s)
        type(studio_t), intent(inout) :: s
        call s%surface%update()
        call s%domain%update()
        call s%basis%update()
    end subroutine repaint_all
end module forcad_studio_state
