module forcad_studio_document
    use, intrinsic :: iso_fortran_env, only: int64,iostat_end
    use forcad_core, only: rk, analysis_data, transform_t => transform, frame_t => frame, lattice_t => lattice, curve_t => curve, &
        surface_t => surface, volume_t => volume, model_t => model, feature_t => feature, response_t => response, sketch_constraint
    use forcad_studio_fields, only: field_store,field_edit,field_view_t,empty_like,initialize_analysis
    use forcad_studio_timeline, only: timeline_state
    use fordebug, only: debug, debug_error
    use forcad_studio_selection, only: selection_set_t, selection_target_t, selection_patch, selection_mesh, selection_assembly
    use forcad_render, only: render_settings, default_image
    use forcad_studio_patch, only: studio_patch_catalog, next_patch_revision, studio_patch_replay, studio_native_patch, &
        geometry_reader
    use forcad_studio_dimensions, only: dimension_edit,apply_design_change,read_design_geometry,store_design_change,frame_key
    use forcad_studio_textures, only: prepare_textures
    use forcad_studio_scene, only: studio_scene_t,release_unused_textures,project_patch_exists,project_geometry_targets,scene_patch_appearance, &
        studio_material_replay,record_appearance,clear_material_history,snapshot_scene_properties,restore_scene_properties,move_studio_scene
    use forcad_studio_patch_groups, only: multipatch_collection,multipatch_undo_stamp,count_multipatches,multipatch_contains, &
        multipatch_replay,release_multipatch_replay,clear_multipatch_history,append_multipatch_definitions,truncate_multipatches, &
        erase_multipatch_definitions,insert_multipatch_definitions,move_multipatch_collection
    use forcad_studio_multipatch, only: multipatch_draft
    use forcad_studio_multipatch_stream, only: save_group_history,load_group_history
    use forcad_studio_coordinate_frames, only: frame_collection
    use forcad_studio_property_stream, only: studio_property_values,save_property_history,load_property_history,appearance_fields
    use forcad_studio_lights, only: light_definition,light_set,light_slots,same_lights,driven_lights,resolve_lights, &
        environment_definition,environment_image,move_lights,stamp_panorama,move_panorama
    use forcad_studio_system_memory, only: operation_memory_budget,memory_limit_message
    use forcad_studio_materials, only: material_library,same_library,material_slots,same_light,refresh_data_maps, &
        distance_channel,first_mapping,resolve_materials
    use forcad_studio_mesh, only: studio_mesh_t, move_studio_mesh,mesh_rule_current,stop_requested
    use forcad_studio_project_view, only: viewport_settings, restore_project_view
    use forcad_studio_project_mesh, only: write_session_mesh,read_session_mesh
    use forcad_studio_history_storage, only: empty_history_blob,history_blob,create_history_blob,open_history_blob,release_history_blob
    use forcad_studio_units, only: unitless,valid_unit_id
    use forcad_studio_platform_files, only: last_path_separator

    implicit none(type, external)
    private

    ! Optional listener for synchronous regeneration. The document owns no UI
    ! state and never dispatches events while an edit is being validated.
    type,abstract,public :: regeneration_listener
    contains
        procedure(report_regeneration),deferred :: report
    end type

    abstract interface
        subroutine mesh_reader(points,cells,node_offset,cell_offset,revision)
            import rk,int64
            implicit none(type,external)
            real(rk), intent(in) :: points(:,:)
            integer, intent(in) :: cells(:,:),node_offset,cell_offset
            integer(int64), intent(in) :: revision
        end subroutine

        subroutine analysis_reader(data,revision)
            import analysis_data,int64
            implicit none(type,external)
            type(analysis_data), intent(in) :: data
            integer(int64), intent(in) :: revision
        end subroutine

        subroutine report_regeneration(self,completed,total)
            import regeneration_listener
            implicit none(type,external)
            class(regeneration_listener),intent(inout) :: self
            integer,intent(in) :: completed,total
        end subroutine
    end interface

    type, public :: studio_mesh_edit
        integer(int64) :: stamp=0_int64
        integer :: selection=0
        integer, allocatable :: prior_ids(:),published_ids(:)
        type(history_blob) :: payload=empty_history_blob
    end type studio_mesh_edit

    type, public :: studio_mesh_restore
        type(studio_mesh_t), allocatable, private :: meshes(:)
        integer, allocatable, private :: source_ids(:),target_ids(:)
    end type studio_mesh_restore

    type :: studio_merge_edit
        integer(int64) :: stamp=0_int64, patch_stamp=0_int64
        integer :: assemblies=0,meshes=0,materials=0,lights=0
        logical :: environment=.false.
        character(:),allocatable :: operation
    end type studio_merge_edit

    type :: studio_properties_edit
        integer(int64) :: stamp=0
        type(history_blob) :: payload=empty_history_blob
        character(:), allocatable :: operation
    end type studio_properties_edit

    type :: studio_merge_replay
        type(studio_merge_edit) :: edit
        type(studio_patch_replay) :: patches
        type(studio_mesh_edit) :: meshes
        type(history_blob) :: groups=empty_history_blob,materials=empty_history_blob
    end type studio_merge_replay

    type :: studio_deletion_edit
        integer(int64) :: stamp=0_int64,patch_stamp=0_int64
        integer, allocatable :: groups(:)
        type(history_blob) :: definitions=empty_history_blob
        type(studio_mesh_edit) :: meshes=studio_mesh_edit()
    end type studio_deletion_edit

    type :: studio_deletion_replay
        type(studio_deletion_edit) :: edit
        type(studio_patch_replay) :: patches
    end type studio_deletion_replay

    type :: saved_patch_state
        integer :: kind,id,appearance(appearance_fields)
        integer(int64) :: revision
        character(:), allocatable :: name
    end type saved_patch_state

    type :: saved_project_state
        type(frame_collection) :: frames
        type(material_library) :: library
        type(render_settings) :: light
        type(light_set) :: lights
        type(saved_patch_state), allocatable :: patches(:)
        integer(int64), allocatable :: mesh_revisions(:)
        logical, allocatable :: mesh_visibility(:)
        integer(int64) :: multipatch_stamp,deletion_stamp,design_stamp=0,field_stamp=0
        integer :: units(2),simulation_policy=0
    end type saved_project_state

    type, public :: studio_redo_entry_t
        type(field_edit), allocatable :: fields
        type(studio_patch_replay) :: patches
        type(studio_mesh_edit) :: meshes
        type(multipatch_replay) :: assembly
        type(studio_material_replay) :: material
        type(studio_merge_replay) :: merge
        type(studio_deletion_replay) :: deletion
        type(studio_properties_edit) :: properties
        type(history_blob) :: appearance=empty_history_blob
        type(studio_redo_entry_t), allocatable :: next
        integer(int64) :: undo_stamp=0
        integer :: source=0
        logical :: parameter_only=.false.
    end type studio_redo_entry_t

    type, public :: studio_document_t
        type(field_store) :: fields
        type(field_view_t) :: field_view
        type(timeline_state) :: timeline
        type(viewport_settings), allocatable :: view
        type(frame_collection) :: frames
        type(studio_patch_catalog) :: patches
        type(studio_scene_t) :: scene
        type(multipatch_collection) :: multipatches
        type(studio_mesh_t), allocatable :: meshes(:)
        type(studio_mesh_edit), allocatable, private :: mesh_history(:)
        integer, private :: mesh_undo_count=0
        type(studio_merge_edit), allocatable, private :: merge_history(:)
        type(studio_deletion_edit), allocatable, private :: deletion_history(:)
        type(studio_properties_edit), allocatable, private :: properties_history(:)
        integer(int64) :: mesh_generation=0
        type(studio_redo_entry_t), allocatable, private :: redo_stack
        character(:), allocatable :: project_path,project_directory,sample_title
        type(saved_project_state), allocatable, private :: saved_project
        integer(int64) :: document_revision=0
        integer :: model_unit=unitless,display_unit=unitless
        logical :: document_started=.false.,show_templates=.true.
    contains
        procedure :: field_index
        procedure :: field_visible
        procedure :: field_revision
        procedure :: set_revision
        procedure :: resample_field
        procedure :: mesh_count => document_mesh_count
        procedure :: mesh_source => document_mesh_source_group
        procedure :: mesh_valid => document_mesh_valid
        procedure :: has_patch => document_has_patch
        procedure :: in_multipatch => document_patch_in_assembly
        procedure :: name => document_display_name
        procedure :: modified => document_has_changes
        procedure :: append_mesh => append_document_mesh
        procedure :: mark_saved => mark_document_saved
        procedure :: set_directory => set_document_project_directory
        procedure :: clear_history => clear_document_history
        procedure :: change_units => change_document_units
        procedure :: activate_frame => activate_working_frame
        procedure :: commit_frames => commit_working_frames
        procedure :: exists => document_exists
        procedure :: selection_patch_list
        procedure :: expand_patches
    end type studio_document_t

    ! Standalone projects own their data. Application projects refer to the current
    ! tab. Both use the same edit services and history without copying the model.
    type, public :: project_document
        private
        type(studio_document_t) :: owned
        type(studio_document_t), pointer :: active => null()
        type(viewport_settings), pointer :: live_view => null()
        type(debug), public :: err
    contains
        procedure, private :: storage => project_storage
        procedure :: name => project_name
        procedure :: modified => project_modified
        procedure :: mesh_count => project_mesh_count
        procedure :: mesh_source => project_mesh_source
        procedure :: mesh_quality => project_mesh_quality
        procedure :: analysis => document_analysis
        procedure :: visit_analysis => document_visit_analysis
        procedure :: visit_mesh => document_visit_mesh
        procedure :: visit_geometry => document_visit_geometry
        procedure :: set_revision => project_set_revision
        procedure :: add_set => document_add_set
        procedure :: update_set => document_update_set
        procedure :: get_set => document_get_set
        procedure :: get_field => document_get_field
        procedure :: set_series => document_set_series
        procedure :: set_time => document_set_time
        procedure :: probe_field => document_probe_field
        procedure :: set_field_view => document_set_field_view
        procedure :: remove_field => document_remove_field
        procedure :: rename_field => document_rename_field
        procedure :: remove_set => document_remove_set
        procedure :: rename_set => document_rename_set
        procedure, private :: document_add_scalar
        procedure, private :: document_update_scalar
        procedure, private :: document_add_components
        procedure, private :: document_update_components
        generic :: add_field => document_add_scalar, document_add_components
        generic :: update_field => document_update_scalar, document_update_components
        procedure, private :: report => report_document
        procedure :: initialize => initialize_document
        procedure :: open => open_document
        procedure :: save => save_document
        procedure :: path => document_path
        procedure :: revision => project_revision
        procedure :: exists => project_has_target
        procedure :: count => count_patches
        procedure :: inspect => inspect_document
        procedure :: can_undo => has_undo
        procedure :: can_redo => has_redo
        procedure :: undo => undo_edit
        procedure :: redo => redo_edit
        procedure, private :: publish => publish_object
        procedure :: duplicate => duplicate_patch
        procedure :: rename => rename_patch
        procedure, private :: remove_item => remove_one
        procedure, private :: remove_selection => remove_many
        procedure, private :: members => resolve_members
        procedure, private :: transform_item => transform_object
        procedure, private :: transform_selection => transform_objects
        procedure, private :: set_object_visibility, set_selection_visibility
        generic :: set_visibility => set_object_visibility, set_selection_visibility
        procedure :: reverse => reverse_geometry
        procedure :: split => split_geometry
        procedure :: extract => extract_geometry
        procedure :: extract_edge => document_extract_edge
        procedure :: bezier => document_bezier
        procedure :: fit_bspline => document_fit_bspline
        procedure :: fit_nurbs => document_fit_nurbs
        procedure :: refine => refine_geometry
        procedure, private :: read_curve
        procedure, private :: read_surface
        procedure, private :: read_volume
        generic :: geometry => read_curve, read_surface, read_volume
        procedure :: insert_knots => document_insert_knots
        procedure :: remove_knots => document_remove_knots
        procedure :: set_knots => document_set_knots
        procedure :: reparameterize => document_reparameterize
        procedure :: control => document_control
        procedure :: set_control => document_set_control
        procedure :: fillet => document_fillet
        procedure :: chamfer => document_chamfer
        procedure :: fill_surface => document_fill_surface
        procedure :: fill_volume => document_fill_volume
        procedure :: radial => document_radial
        procedure :: member_count => document_member_count
        procedure :: connection_count => document_connection_count
        procedure :: member => document_member
        procedure :: set_members => document_set_members
        procedure :: connection => document_connection
        procedure :: add_connection => document_add_connection
        procedure :: set_connection => document_set_connection
        procedure :: extend_face => document_extend_face
        procedure :: fit_lattice => fit_edit_lattice
        procedure :: measure => measure_geometry
        procedure :: pattern => duplicate_pattern
        procedure :: deform => deform_geometry
        procedure, private :: add_model => document_add_model
        procedure, private :: add_curve => insert_curve
        procedure, private :: replace_curve => replace_native_curve
        procedure, private :: add_surface => insert_surface
        procedure, private :: replace_surface => replace_native_surface
        procedure, private :: add_volume => insert_volume
        procedure, private :: replace_volume => replace_native_volume
        procedure :: import => import_file
        procedure :: export => export_file
        procedure, private :: constructed => finish_construction
        procedure :: extrude => extrude_profile
        procedure :: revolve => revolve_profile
        procedure :: sweep => sweep_profile
        procedure :: loft => loft_profiles
        procedure :: generate_mesh => generate_mesh
        procedure :: update_meshes => update_meshes
        procedure :: add_parameter => add_parameter
        procedure :: set_expression => set_expression
        procedure :: units => document_units
        procedure :: set_units => document_set_units
        procedure :: frame_count => document_frame_count
        procedure :: frame => document_frame
        procedure :: add_frame => document_add_frame
        procedure :: activate_frame => document_activate_frame
        procedure :: rename_parameter => document_rename_parameter
        procedure :: duplicate_parameter => document_duplicate_parameter
        procedure :: delete_parameter => document_delete_parameter
        procedure :: export_fortran => document_export_fortran
        procedure :: measure_vertices => document_measure_vertices
        procedure :: closest_point => document_closest_point
        procedure :: probe => document_probe
        procedure :: mesh_sizing => document_mesh_sizing
        procedure :: feature => document_feature
        procedure :: add_feature => document_add_feature
        procedure :: sketch => document_sketch
        procedure :: sketch_data => document_sketch_data
        procedure :: sketch_edge => document_sketch_edge
        procedure :: design_sweep => document_design_sweep
        procedure :: sensitivity => document_sensitivity
        procedure :: dimension => read_dimension
        procedure :: dependencies => read_dependencies
        generic :: add => add_curve, add_surface, add_volume, add_model
        generic :: replace => replace_curve, replace_surface, replace_volume
        generic :: remove => remove_item, remove_selection
        generic :: transform => transform_item, transform_selection
        procedure, private :: document_assign_material, selection_assign_material
        generic :: assign_material => document_assign_material, selection_assign_material
        procedure, private :: document_reset_material, selection_reset_material
        generic :: reset_material => document_reset_material, selection_reset_material
        procedure, private :: document_set_material, selection_set_material
        generic :: set_material => document_set_material, selection_set_material
        procedure :: remove_texture => document_remove_texture
        procedure :: set_texture => document_set_texture
        procedure :: materials => document_materials
        procedure, private :: named_material, target_material
        generic :: material => named_material, target_material
        procedure :: rename_material => document_rename_material
        procedure :: texture => document_texture
        procedure :: lights => document_lights
        procedure :: light => document_light
        procedure :: environment => document_environment
        procedure :: lighting => document_lighting
        procedure :: remove_light => document_remove_light
        procedure :: set_light => document_set_light
        procedure :: set_environment => document_set_environment
        procedure :: join => document_join
        procedure :: disconnect => document_disconnect
        procedure :: validate => document_validate
        procedure :: continuity => document_continuity
    end type project_document

    interface

        module integer function field_index(self,item) result(index)
            implicit none(type,external)
            class(studio_document_t), intent(in) :: self
            type(selection_target_t), intent(in) :: item
        end function

        module integer(int64) function field_revision(self,item) result(stamp)
            implicit none(type,external)
            class(studio_document_t), intent(in) :: self
            type(selection_target_t), intent(in) :: item
        end function

        module integer(int64) function set_revision(self,item) result(stamp)
            implicit none(type,external)
            class(studio_document_t), intent(in) :: self
            type(selection_target_t), intent(in) :: item
        end function

        module subroutine resample_field(self)
            implicit none(type,external)
            class(studio_document_t), intent(inout) :: self
        end subroutine

        module logical function field_visible(self) result(visible)
            implicit none(type,external)
            class(studio_document_t), intent(in) :: self
        end function

        module subroutine document_analysis(self,item,data,revision,snapshot,fields)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            type(selection_target_t), intent(in) :: item
            type(analysis_data), intent(out) :: data
            integer(int64), optional, intent(out) :: revision
            logical, optional, intent(in) :: snapshot
            character(*), optional, intent(in) :: fields(:)
        end subroutine document_analysis

        module subroutine document_add_set(self,item,name,location,ids,sides,revision)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            type(selection_target_t), intent(in) :: item
            character(*), intent(in) :: name,location
            integer, intent(in) :: ids(:)
            integer, optional, intent(in) :: sides(:)
            integer(int64), optional, intent(in) :: revision
        end subroutine document_add_set

        module subroutine document_update_set(self,item,name,ids,sides,revision)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            type(selection_target_t), intent(in) :: item
            character(*), intent(in) :: name
            integer, intent(in) :: ids(:)
            integer, optional, intent(in) :: sides(:)
            integer(int64), optional, intent(in) :: revision
        end subroutine document_update_set

        module subroutine document_get_set(self,item,name,ids,sides)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            type(selection_target_t), intent(in) :: item
            character(*), intent(in) :: name
            integer, allocatable, intent(out) :: ids(:)
            integer, optional, allocatable, intent(out) :: sides(:)
        end subroutine document_get_set

        module subroutine document_set_series(self,item,data,revision)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            type(selection_target_t), intent(in) :: item
            type(analysis_data), intent(inout) :: data
            integer(int64), intent(in) :: revision
        end subroutine document_set_series

        module subroutine document_set_time(self,step,time,interpolate,global_range)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            integer, optional, intent(in) :: step
            real(rk), optional, intent(in) :: time
            logical, optional, intent(in) :: interpolate,global_range
        end subroutine document_set_time

        module subroutine document_get_field(self,item,name,values,step,time,interpolate)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            type(selection_target_t), intent(in) :: item
            character(*), intent(in) :: name
            real(rk), allocatable, intent(out) :: values(:,:)
            integer, optional, intent(in) :: step
            real(rk), optional, intent(in) :: time
            logical, optional, intent(in) :: interpolate
        end subroutine document_get_field

        module subroutine document_probe_field(self,item,name,row,values,step,time,interpolate)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            type(selection_target_t), intent(in) :: item
            character(*), intent(in) :: name
            integer, intent(in) :: row
            real(rk), allocatable, intent(out) :: values(:)
            integer, optional, intent(in) :: step
            real(rk), optional, intent(in) :: time
            logical, optional, intent(in) :: interpolate
        end subroutine document_probe_field

        module subroutine document_set_field_view(self,item,name,component,palette,lower,upper,deformation,scale,mesh,global_range)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            type(selection_target_t), intent(in) :: item
            character(*), intent(in) :: name
            integer, optional, intent(in) :: component
            character(*), optional, intent(in) :: palette,deformation
            real(rk), optional, intent(in) :: lower,upper,scale
            type(selection_target_t), optional, intent(in) :: mesh
            logical, optional, intent(in) :: global_range
        end subroutine document_set_field_view

        module subroutine document_remove_field(self,item,name)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            type(selection_target_t), intent(in) :: item
            character(*), intent(in) :: name
        end subroutine document_remove_field

        module subroutine document_rename_field(self,item,name,new_name)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            type(selection_target_t), intent(in) :: item
            character(*), intent(in) :: name,new_name
        end subroutine document_rename_field

        module subroutine document_remove_set(self,item,name)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            type(selection_target_t), intent(in) :: item
            character(*), intent(in) :: name
        end subroutine document_remove_set

        module subroutine document_rename_set(self,item,name,new_name)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            type(selection_target_t), intent(in) :: item
            character(*), intent(in) :: name,new_name
        end subroutine document_rename_set

        module subroutine document_add_scalar(self,item,name,location,values,unit,revision)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            type(selection_target_t), intent(in) :: item
            character(*), intent(in) :: name,location
            real(rk), intent(in) :: values(:)
            character(*), optional, intent(in) :: unit
            integer(int64), optional, intent(in) :: revision
        end subroutine document_add_scalar

        module subroutine document_update_scalar(self,item,name,values,revision)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            type(selection_target_t), intent(in) :: item
            character(*), intent(in) :: name
            real(rk), intent(in) :: values(:)
            integer(int64), optional, intent(in) :: revision
        end subroutine document_update_scalar

        module subroutine document_add_components(self,item,name,location,values,unit,revision)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            type(selection_target_t), intent(in) :: item
            character(*), intent(in) :: name,location
            real(rk), intent(in) :: values(:,:)
            character(*), optional, intent(in) :: unit
            integer(int64), optional, intent(in) :: revision
        end subroutine document_add_components

        module subroutine document_update_components(self,item,name,values,revision)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            type(selection_target_t), intent(in) :: item
            character(*), intent(in) :: name
            real(rk), intent(in) :: values(:,:)
            integer(int64), optional, intent(in) :: revision
        end subroutine document_update_components

        module subroutine report_document(self,method,error,issue)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            character(*), intent(in) :: method,error
            type(debug), optional, intent(in) :: issue
        end subroutine report_document

        module subroutine initialize_document(self,folder)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            character(*), optional, intent(in) :: folder
        end subroutine initialize_document

        module subroutine open_document(self,path)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            character(*), intent(in) :: path
        end subroutine open_document

        module subroutine save_document(self,path)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            character(*), optional, intent(in) :: path
        end subroutine save_document

        module function document_path(self) result(path)
            implicit none(type, external)
            class(project_document), intent(in) :: self
            character(:), allocatable :: path
        end function document_path

        module integer(int64) function project_revision(self,item) result(stamp)
            implicit none(type, external)
            class(project_document), intent(in) :: self
            type(selection_target_t), optional, intent(in) :: item
        end function project_revision

        module logical function document_exists(self,item,revision) result(found)
            implicit none(type, external)
            class(studio_document_t), intent(in) :: self
            type(selection_target_t), intent(in) :: item
            integer(int64), optional, intent(in) :: revision
        end function document_exists

        module integer function count_patches(self,rank) result(n)
            implicit none(type, external)
            class(project_document), intent(in) :: self
            integer, optional, intent(in) :: rank
        end function count_patches

        module subroutine inspect_document(self,item,name,degree,controls,bounds,wrap,coordinate_count,knot_counts,order)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            type(selection_target_t), intent(in) :: item
            character(:), optional, allocatable, intent(out) :: name
            integer, optional, intent(out) :: degree(3),controls(3)
            real(rk), optional, intent(out) :: bounds(2,3)
            logical, optional, intent(out) :: wrap(3)
            integer, optional, intent(out) :: coordinate_count,knot_counts(3),order(3)
        end subroutine inspect_document

        module logical function has_undo(self) result(available)
            implicit none(type, external)
            class(project_document), intent(in) :: self
        end function has_undo

        module logical function has_redo(self) result(available)
            implicit none(type, external)
            class(project_document), intent(in) :: self
        end function has_redo

        module subroutine undo_edit(self)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
        end subroutine undo_edit

        module subroutine redo_edit(self)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
        end subroutine redo_edit

        module subroutine publish_object(self,geometry,item,name,original)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            class(*), intent(in) :: geometry
            type(selection_target_t), intent(out) :: item
            character(*), intent(in) :: name
            type(selection_target_t), optional, intent(in) :: original
        end subroutine publish_object

        module subroutine duplicate_patch(self,source,item,name,offset)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            type(selection_target_t), intent(in) :: source
            type(selection_target_t), intent(out) :: item
            character(*), intent(in) :: name
            real(rk), optional, intent(in) :: offset(3)
        end subroutine duplicate_patch

        module subroutine rename_patch(self,item,name)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            type(selection_target_t), intent(in) :: item
            character(*), intent(in) :: name
        end subroutine rename_patch

        module subroutine remove_one(self,item)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            type(selection_target_t), intent(in) :: item
        end subroutine remove_one

        module subroutine remove_many(self,items)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            type(selection_set_t), intent(in) :: items
        end subroutine remove_many

        module subroutine resolve_members(self,item,kind,ids,group)
            implicit none(type, external)
            class(project_document), intent(in) :: self
            type(selection_target_t), intent(in) :: item
            integer, intent(out) :: kind,group
            integer, allocatable, intent(out) :: ids(:)
        end subroutine resolve_members

        module subroutine transform_object(self,item,change)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            type(selection_target_t), intent(in) :: item
            type(transform_t), intent(in) :: change
        end subroutine transform_object

        module subroutine transform_objects(self,items,change)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            type(selection_set_t), intent(in) :: items
            type(transform_t), intent(in) :: change
        end subroutine transform_objects

        module subroutine set_object_visibility(self,item,visible)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            type(selection_target_t), intent(in) :: item
            logical, intent(in) :: visible
        end subroutine set_object_visibility

        module subroutine set_selection_visibility(self,items,visible)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            type(selection_set_t), intent(in) :: items
            logical, intent(in) :: visible
        end subroutine set_selection_visibility

        module subroutine reverse_geometry(self,item,axis)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            type(selection_target_t), intent(in) :: item
            integer, intent(in) :: axis
        end subroutine reverse_geometry

        module subroutine split_geometry(self,source,axis,parameter,item)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            type(selection_target_t), intent(in) :: source
            integer, intent(in) :: axis
            real(rk), intent(in) :: parameter
            type(selection_target_t), intent(out) :: item
        end subroutine split_geometry

        module subroutine extract_geometry(self,source,axis,lower,item,upper)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            type(selection_target_t), intent(in) :: source
            integer, intent(in) :: axis
            real(rk), intent(in) :: lower
            type(selection_target_t), intent(out) :: item
            real(rk), optional, intent(in) :: upper
        end subroutine extract_geometry

        ! Publish named geometry outputs as one linked, undoable branch.
        module subroutine document_add_model(self,design,names,added)
            implicit none(type,external)
            class(project_document), target, intent(inout) :: self
            type(model_t), intent(in) :: design
            character(*), intent(in) :: names(:)
            type(selection_set_t), intent(out) :: added
        end subroutine document_add_model

        module subroutine document_bezier(self,source,added,element)
            implicit none(type,external)
            class(project_document), target, intent(inout) :: self
            type(selection_target_t), intent(in) :: source
            type(selection_set_t), intent(out) :: added
            integer, optional, intent(in) :: element
        end subroutine document_bezier

        module subroutine document_fit_bspline(self,source,parameters,points,counts,item,residual)
            implicit none(type,external)
            class(project_document), target, intent(inout) :: self
            type(selection_target_t), intent(in) :: source
            real(rk), contiguous, intent(in) :: parameters(:,:),points(:,:)
            integer, intent(in) :: counts(:)
            type(selection_target_t), intent(out) :: item
            real(rk), optional, intent(out) :: residual
        end subroutine document_fit_bspline

        module subroutine document_fit_nurbs(self,source,parameters,points,counts,item,residual, &
                max_iterations,tolerance,regularization,damping,weight_regularization)
            implicit none(type,external)
            class(project_document), target, intent(inout) :: self
            type(selection_target_t), intent(in) :: source
            real(rk), contiguous, intent(in) :: parameters(:,:),points(:,:)
            integer, intent(in) :: counts(:)
            type(selection_target_t), intent(out) :: item
            real(rk), optional, intent(out) :: residual
            integer, optional, intent(in) :: max_iterations
            real(rk), optional, intent(in) :: tolerance,regularization,damping,weight_regularization
        end subroutine document_fit_nurbs

        module subroutine document_extract_edge(self,source,item)
            implicit none(type,external)
            class(project_document), target, intent(inout) :: self
            type(selection_target_t), intent(in) :: source
            type(selection_target_t), intent(out) :: item
        end subroutine document_extract_edge

        module subroutine refine_geometry(self,item,directions,steps,divisions,tolerance,accepted,error_bound)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            type(selection_target_t), intent(in) :: item
            logical, intent(in) :: directions(3)
            integer, intent(in) :: steps
            integer, optional, intent(in) :: divisions
            real(rk), optional, intent(in) :: tolerance
            integer, optional, intent(out) :: accepted
            real(rk), optional, intent(out) :: error_bound
        end subroutine refine_geometry

        module subroutine read_curve(self,item,value)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            type(selection_target_t), intent(in) :: item
            type(curve_t), intent(out) :: value
        end subroutine read_curve

        module subroutine read_surface(self,item,value)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            type(selection_target_t), intent(in) :: item
            type(surface_t), intent(out) :: value
        end subroutine read_surface

        module subroutine read_volume(self,item,value)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            type(selection_target_t), intent(in) :: item
            type(volume_t), intent(out) :: value
        end subroutine read_volume

        module subroutine document_insert_knots(self,item,axis,parameter,count,accepted)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            type(selection_target_t), intent(in) :: item
            integer, intent(in) :: axis
            real(rk), intent(in) :: parameter
            integer, optional, intent(in) :: count
            integer, optional, intent(out) :: accepted
        end subroutine document_insert_knots

        module subroutine document_remove_knots(self,item,axis,parameter,count,accepted,tolerance,error_bound)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            type(selection_target_t), intent(in) :: item
            integer, intent(in) :: axis
            real(rk), intent(in) :: parameter
            integer, optional, intent(in) :: count
            integer, optional, intent(out) :: accepted
            real(rk), optional, intent(in) :: tolerance
            real(rk), optional, intent(out) :: error_bound
        end subroutine document_remove_knots

        module subroutine document_set_knots(self,item,axis,knots)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            type(selection_target_t), intent(in) :: item
            integer, intent(in) :: axis
            real(rk), intent(in) :: knots(:)
        end subroutine document_set_knots

        module subroutine document_reparameterize(self,item,axis,lower,upper)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            type(selection_target_t), intent(in) :: item
            integer, intent(in) :: axis
            real(rk), intent(in) :: lower,upper
        end subroutine document_reparameterize

        module subroutine document_control(self,item,index,position,weight,revision)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            type(selection_target_t), intent(in) :: item
            integer, intent(in) :: index
            real(rk), intent(out) :: position(3),weight
            integer(int64), optional, intent(out) :: revision
        end subroutine document_control

        module subroutine document_set_control(self,item,index,position,offset,weight,frame,revision)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            type(selection_target_t), intent(in) :: item
            integer, intent(in) :: index
            real(rk), optional, intent(in) :: position(3),offset(3),weight
            type(frame_t), optional, intent(in) :: frame
            integer(int64), optional, intent(in) :: revision
        end subroutine document_set_control

        module subroutine document_fillet(self,source,corners,radius,item,name)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            type(selection_target_t), intent(in) :: source
            integer, intent(in) :: corners(:)
            real(rk), intent(in) :: radius
            type(selection_target_t), intent(out) :: item
            character(*), intent(in) :: name
        end subroutine document_fillet

        module subroutine document_chamfer(self,source,corners,distance,item,name,second_distance)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            type(selection_target_t), intent(in) :: source
            integer, intent(in) :: corners(:)
            real(rk), intent(in) :: distance
            type(selection_target_t), intent(out) :: item
            character(*), intent(in) :: name
            real(rk), optional, intent(in) :: second_distance
        end subroutine document_chamfer

        module subroutine document_fill_surface(self,boundaries,item,name,auto_arrange,anchor)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            type(selection_target_t), intent(in) :: boundaries(:)
            type(selection_target_t), intent(out) :: item
            character(*), intent(in) :: name
            logical, optional, intent(in) :: auto_arrange
            integer, optional, intent(in) :: anchor
        end subroutine document_fill_surface

        module subroutine document_fill_volume(self,boundaries,item,name,auto_arrange,anchor)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            type(selection_target_t), intent(in) :: boundaries(:)
            type(selection_target_t), intent(out) :: item
            character(*), intent(in) :: name
            logical, optional, intent(in) :: auto_arrange
            integer, optional, intent(in) :: anchor
        end subroutine document_fill_volume

        module subroutine document_radial(self,levels,group,name,frame)
            use forcad_core, only: radial_station
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            type(radial_station), intent(in) :: levels(:)
            type(selection_target_t), intent(out) :: group
            character(*), intent(in) :: name
            type(frame_t), optional, intent(in) :: frame
        end subroutine document_radial

        module integer function document_member_count(self,group) result(n)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            type(selection_target_t), intent(in) :: group
        end function document_member_count

        module integer function document_connection_count(self,group) result(n)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            type(selection_target_t), intent(in) :: group
        end function document_connection_count

        module subroutine document_member(self,group,index,item)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            type(selection_target_t), intent(in) :: group
            integer, intent(in) :: index
            type(selection_target_t), intent(out) :: item
        end subroutine document_member

        module subroutine document_set_members(self,group,members)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            type(selection_target_t), intent(in) :: group
            type(selection_set_t), intent(in) :: members
        end subroutine document_set_members

        module subroutine document_connection(self,group,index,value,checked,valid)
            use forcad_core, only: connection
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            type(selection_target_t), intent(in) :: group
            integer, intent(in) :: index
            type(connection), intent(out) :: value
            logical, optional, intent(out) :: checked,valid
        end subroutine document_connection

        module subroutine document_add_connection(self,group,value)
            use forcad_core, only: connection
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            type(selection_target_t), intent(in) :: group
            type(connection), intent(in) :: value
        end subroutine document_add_connection

        module subroutine document_set_connection(self,group,index,value)
            use forcad_core, only: connection
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            type(selection_target_t), intent(in) :: group
            integer, intent(in) :: index
            type(connection), intent(in) :: value
        end subroutine document_set_connection

        module subroutine document_extend_face(self,group,source,side,vector,item,name)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            type(selection_target_t), intent(in) :: group,source
            integer, intent(in) :: side
            real(rk), intent(in) :: vector(3)
            type(selection_target_t), intent(out) :: item
            character(*), intent(in) :: name
        end subroutine document_extend_face

        module subroutine duplicate_pattern(self,items,rule,added,parameter)
            use forcad_core, only: pattern
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            type(selection_set_t), intent(in) :: items
            type(pattern), intent(in) :: rule
            type(selection_set_t), intent(out) :: added
            character(*), optional, intent(in) :: parameter
        end subroutine duplicate_pattern

        module subroutine fit_edit_lattice(self,item,lattice)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            type(selection_target_t), intent(in) :: item
            type(lattice_t), intent(out) :: lattice
        end subroutine fit_edit_lattice

        module subroutine measure_geometry(self,item,value,reversed)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            type(selection_target_t), intent(in) :: item
            real(rk), intent(out) :: value
            logical, optional, intent(out) :: reversed
        end subroutine measure_geometry

        module subroutine deform_geometry(self,item,lattice)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            type(selection_target_t), intent(in) :: item
            type(lattice_t), intent(in) :: lattice
        end subroutine deform_geometry

        module subroutine insert_curve(self,geometry,item,name)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            type(curve_t), intent(in) :: geometry
            type(selection_target_t), intent(out) :: item
            character(*), intent(in) :: name
        end subroutine insert_curve

        module subroutine replace_native_curve(self,item,geometry)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            type(selection_target_t), intent(in) :: item
            type(curve_t), intent(in) :: geometry
        end subroutine replace_native_curve

        module subroutine insert_surface(self,geometry,item,name)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            type(surface_t), intent(in) :: geometry
            type(selection_target_t), intent(out) :: item
            character(*), intent(in) :: name
        end subroutine insert_surface

        module subroutine replace_native_surface(self,item,geometry)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            type(selection_target_t), intent(in) :: item
            type(surface_t), intent(in) :: geometry
        end subroutine replace_native_surface

        module subroutine insert_volume(self,geometry,item,name)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            type(volume_t), intent(in) :: geometry
            type(selection_target_t), intent(out) :: item
            character(*), intent(in) :: name
        end subroutine insert_volume

        module subroutine replace_native_volume(self,item,geometry)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            type(selection_target_t), intent(in) :: item
            type(volume_t), intent(in) :: geometry
        end subroutine replace_native_volume

        module subroutine import_file(self,path,source_unit)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            character(*), intent(in) :: path
            integer, optional, intent(in) :: source_unit
        end subroutine import_file

        module subroutine export_file(self,item,path)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            type(selection_target_t), intent(in) :: item
            character(*), intent(in) :: path
        end subroutine export_file

        module subroutine finish_construction(self,kind,item,operation,error,issue)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            integer, intent(in) :: kind
            type(selection_target_t), intent(out) :: item
            character(*), intent(in) :: operation,error
            type(debug), intent(in) :: issue
        end subroutine finish_construction

        module subroutine extrude_profile(self,profile,vector,item,name)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            type(selection_target_t), intent(in) :: profile
            real(rk), intent(in) :: vector(3)
            type(selection_target_t), intent(out) :: item
            character(*), intent(in) :: name
        end subroutine extrude_profile

        module subroutine revolve_profile(self,profile,pivot,axis,angle,item,name)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            type(selection_target_t), intent(in) :: profile
            real(rk), intent(in) :: pivot(3),axis(3),angle
            type(selection_target_t), intent(out) :: item
            character(*), intent(in) :: name
        end subroutine revolve_profile

        module subroutine sweep_profile(self,profile,path,item,name,attachment,tolerance,reference,frame)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            type(selection_target_t), intent(in) :: profile,path
            type(selection_target_t), intent(out) :: item
            character(*), intent(in) :: name
            real(rk), optional, intent(in) :: attachment(3),tolerance,reference(3)
            type(frame_t), optional, intent(in) :: frame
        end subroutine sweep_profile

        module subroutine loft_profiles(self,profiles,item,name,degree,match_sections,orientations,parameters)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            type(selection_target_t), intent(in) :: profiles(:)
            type(selection_target_t), intent(out) :: item
            character(*), intent(in) :: name
            integer, optional, intent(in) :: degree,orientations(:,:)
            logical, optional, intent(in) :: match_sections
            real(rk), optional, contiguous, intent(in) :: parameters(:)
        end subroutine loft_profiles

        !> Supply one of cell_counts(direction), patch_cells(direction, member) or target_size in project units.
        module subroutine generate_mesh(self,item,cell_counts,mesh,conforming,synchronize,target_size,patch_cells, &
            cell_expressions,target_expression,reuse)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            type(selection_target_t), intent(in) :: item
            integer, optional, intent(in) :: cell_counts(:), patch_cells(:,:)
            type(selection_target_t), intent(out) :: mesh
            logical, optional, intent(in) :: conforming,synchronize
            real(rk), optional, intent(in) :: target_size
            character(*), optional, intent(in) :: cell_expressions(:),target_expression
            logical, optional, intent(in) :: reuse
        end subroutine generate_mesh

        module subroutine update_meshes(self)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
        end subroutine update_meshes

        module subroutine add_parameter(self,name,expression,quantity,id)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            character(*), intent(in) :: name,expression,quantity
            integer, intent(out) :: id
        end subroutine add_parameter

        module subroutine set_expression(self,id,expression)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            integer, intent(in) :: id
            character(*), intent(in) :: expression
        end subroutine set_expression

        module subroutine document_units(self,model,display)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            character(:), allocatable, optional, intent(out) :: model,display
        end subroutine document_units

        module subroutine document_set_units(self,model,display)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            character(*), optional, intent(in) :: model,display
        end subroutine document_set_units

        module function document_frame_count(self) result(count)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            integer :: count
        end function document_frame_count

        module subroutine document_frame(self,placement,name,index)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            type(frame_t), intent(out) :: placement
            character(:), optional, allocatable, intent(out) :: name
            integer, optional, intent(in) :: index
        end subroutine document_frame

        module subroutine document_add_frame(self,name,placement)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            character(*), intent(in) :: name
            type(frame_t), intent(in) :: placement
        end subroutine document_add_frame

        module subroutine document_activate_frame(self,name)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            character(*), intent(in) :: name
        end subroutine document_activate_frame

        module subroutine document_rename_parameter(self,id,name)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            integer, intent(in) :: id
            character(*), intent(in) :: name
        end subroutine document_rename_parameter

        module subroutine document_duplicate_parameter(self,id,name,copy)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            integer, intent(in) :: id
            character(*), intent(in) :: name
            integer, intent(out) :: copy
        end subroutine document_duplicate_parameter

        module subroutine document_delete_parameter(self,id)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            integer, intent(in) :: id
        end subroutine document_delete_parameter

        module subroutine document_export_fortran(self,path)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            character(*), intent(in) :: path
        end subroutine document_export_fortran

        module subroutine document_measure_vertices(self,first,last,distance,components,placement)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            type(selection_target_t), intent(in) :: first,last
            real(rk), intent(out) :: distance,components(3)
            type(frame_t), optional, intent(in) :: placement
        end subroutine document_measure_vertices

        module subroutine document_closest_point(self,item,query,position,components,interior,placement,parameters,face)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            type(selection_target_t), intent(in) :: item
            real(rk), intent(in) :: query(3)
            real(rk), intent(out) :: position(3),components(3)
            logical, optional, intent(in) :: interior
            type(frame_t), optional, intent(in) :: placement
            real(rk), optional, intent(out) :: parameters(3)
            integer, optional, intent(out) :: face
        end subroutine document_closest_point

        module subroutine document_probe(self,item,normalized,point,derivatives,parameters,placement)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            type(selection_target_t), intent(in) :: item
            real(rk), intent(in) :: normalized(:)
            real(rk), intent(out) :: point(3)
            real(rk), optional, intent(out) :: derivatives(3,3),parameters(3)
            type(frame_t), optional, intent(in) :: placement
        end subroutine document_probe

        module subroutine document_mesh_sizing(self,item,requested,resolved,target_size,conforming,synchronize,current,expressions)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            type(selection_target_t), intent(in) :: item
            integer, allocatable, optional, intent(out) :: requested(:,:),resolved(:,:)
            real(rk), optional, intent(out) :: target_size
            logical, optional, intent(out) :: conforming,synchronize,current
            character(:), allocatable, optional, intent(out) :: expressions(:)
        end subroutine document_mesh_sizing

        module subroutine document_feature(self,item,definition,name,id)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            type(selection_target_t), intent(in) :: item
            type(feature_t), intent(out) :: definition
            character(:), allocatable, optional, intent(out) :: name
            integer, optional, intent(out) :: id
        end subroutine document_feature

        module subroutine document_add_feature(self,operation,dimensions,item,name,origin,frame)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            character(*), intent(in) :: operation,dimensions(:),name
            type(selection_target_t), intent(out) :: item
            real(rk), optional, intent(in) :: origin(3)
            character(*), optional, intent(in) :: frame
        end subroutine document_add_feature

        module subroutine document_sketch(self,name,points,constraints,item,dimensions,closed,frame)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            character(*), intent(in) :: name
            real(rk), intent(in) :: points(:,:)
            type(sketch_constraint), intent(in) :: constraints(:)
            type(selection_target_t), intent(out) :: item
            character(*), optional, intent(in) :: dimensions(:),frame
            logical, optional, intent(in) :: closed
        end subroutine document_sketch

        module subroutine document_sketch_edge(self,name,source,index,item)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            character(*), intent(in) :: name
            type(selection_target_t), intent(in) :: source
            integer, intent(in) :: index
            type(selection_target_t), intent(out) :: item
        end subroutine document_sketch_edge

        module subroutine document_sketch_data(self,item,points,free_dof,redundant)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            type(selection_target_t), intent(in) :: item
            real(rk), allocatable, optional, intent(out) :: points(:,:)
            integer, optional, intent(out) :: free_dof
            integer, allocatable, optional, intent(out) :: redundant(:)
        end subroutine document_sketch_data

        module subroutine document_design_sweep(self,parameters,samples,targets,results, cancelled)
            implicit none(type, external)
            procedure(stop_requested), optional :: cancelled
            class(project_document), target, intent(inout) :: self
            character(*), intent(in) :: parameters(:)
            type(response_t), intent(in) :: targets(:)
            real(rk), intent(in) :: samples(:,:)
            real(rk), allocatable, intent(out) :: results(:,:)
        end subroutine document_design_sweep

        module subroutine document_sensitivity(self,parameters,targets,jacobian,steps, cancelled)
            implicit none(type, external)
            procedure(stop_requested), optional :: cancelled
            class(project_document), target, intent(inout) :: self
            character(*), intent(in) :: parameters(:)
            type(response_t), intent(in) :: targets(:)
            real(rk), optional, intent(in) :: steps(:)
            real(rk), allocatable, intent(out) :: jacobian(:,:)
        end subroutine document_sensitivity

        module subroutine read_dimension(self,id,name,expression,value,driving)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            integer, intent(in) :: id
            character(:), allocatable, intent(out) :: name,expression,value
            logical, intent(out) :: driving
        end subroutine read_dimension

        module subroutine read_dependencies(self,name,inputs,users)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            character(*), intent(in) :: name
            integer, optional, allocatable, intent(out) :: inputs(:),users(:)
        end subroutine read_dependencies

        module subroutine document_materials(self,names,ids)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            character(:), allocatable, intent(out) :: names(:)
            integer, optional, allocatable, intent(out) :: ids(:)
        end subroutine document_materials

        module subroutine named_material(self,name,value,id,channels,bindings)
            use forcad_render, only: material
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            character(*), intent(in) :: name
            type(material), intent(out) :: value
            integer, optional, intent(out) :: id
            character(:), optional, allocatable, intent(out) :: channels(:)
            integer, optional, allocatable, intent(out) :: bindings(:)
        end subroutine named_material

        module subroutine target_material(self,item,value,name,id,inherited,mixed)
            use forcad_render, only: material
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            type(selection_target_t), intent(in) :: item
            type(material), intent(out) :: value
            character(:), optional, allocatable, intent(out) :: name
            integer, optional, intent(out) :: id
            logical, optional, intent(out) :: inherited,mixed
        end subroutine target_material

        module subroutine document_rename_material(self,name,new_name)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            character(*), intent(in) :: name,new_name
        end subroutine document_rename_material

        module subroutine document_texture(self,name,mapping,source,pixels,field,anchor,channels,albedo)
            use forcad_render, only: texture_mapping
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            character(*), intent(in) :: name
            type(texture_mapping), intent(out) :: mapping
            character(:), optional, allocatable, intent(out) :: source,field
            integer, optional, intent(out) :: pixels(2),channels(6)
            type(selection_target_t), optional, intent(out) :: anchor
            logical, optional, intent(out) :: albedo
        end subroutine document_texture

        module subroutine document_lights(self,names,ids,enabled)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            character(:), allocatable, intent(out) :: names(:)
            integer, optional, allocatable, intent(out) :: ids(:)
            logical, optional, allocatable, intent(out) :: enabled(:)
        end subroutine document_lights

        module subroutine document_light(self,name,value,id,frame,world,fields,expressions)
            use forcad_render, only: light_t => light
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            character(*), intent(in) :: name
            type(light_t), intent(out) :: value
            integer, optional, intent(out) :: id,frame
            type(light_t), optional, intent(out) :: world
            character(:), optional, allocatable, intent(out) :: fields(:),expressions(:)
        end subroutine document_light

        module subroutine document_environment(self,value,image,pixels,fields,expressions)
            use forcad_render, only: environment
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            type(environment), intent(out) :: value
            integer, optional, intent(out) :: image,pixels(2)
            character(:), optional, allocatable, intent(out) :: fields(:),expressions(:)
        end subroutine document_environment

        module subroutine document_lighting(self,value)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            type(render_settings), intent(out) :: value
        end subroutine document_lighting

        module subroutine document_assign_material(self,item,name)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            type(selection_target_t), intent(in) :: item
            character(*), intent(in) :: name
        end subroutine document_assign_material

        module subroutine selection_assign_material(self,items,name)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            type(selection_set_t), intent(in) :: items
            character(*), intent(in) :: name
        end subroutine selection_assign_material

        module subroutine document_reset_material(self,item)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            type(selection_target_t), intent(in) :: item
        end subroutine document_reset_material

        module subroutine selection_reset_material(self,items)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            type(selection_set_t), intent(in) :: items
        end subroutine selection_reset_material

        module subroutine document_set_material(self,item,value,name)
            use forcad_render, only: material
            implicit none(type,external)
            class(project_document), target, intent(inout) :: self
            type(selection_target_t), intent(in) :: item
            type(material), intent(in) :: value
            character(*), optional, intent(in) :: name
        end subroutine document_set_material

        module subroutine selection_set_material(self,items,value,name)
            use forcad_render, only: material
            implicit none(type,external)
            class(project_document), target, intent(inout) :: self
            type(selection_set_t), intent(in) :: items
            type(material), intent(in) :: value
            character(*), optional, intent(in) :: name
        end subroutine selection_set_material

        module subroutine document_remove_texture(self,name)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            character(*), intent(in) :: name
        end subroutine document_remove_texture

        module subroutine document_set_texture(self,name,image,mapping,field,anchor,pixels)
            use forcad_render, only: texture, texture_mapping
            implicit none(type,external)
            class(project_document), target, intent(inout) :: self
            character(*), intent(in) :: name
            type(texture), optional, intent(inout) :: image
            type(texture_mapping), optional, intent(in) :: mapping
            character(*), optional, intent(in) :: field
            type(selection_target_t), optional, intent(in) :: anchor
            integer, optional, intent(in) :: pixels
        end subroutine

        module subroutine document_remove_light(self,name)
            implicit none(type, external)
            class(project_document), target, intent(inout) :: self
            character(*), intent(in) :: name
        end subroutine document_remove_light

        module subroutine document_set_light(self,name,value,frame)
            use forcad_render, only: light_t => light
            implicit none(type,external)
            class(project_document), target, intent(inout) :: self
            character(*), intent(in) :: name
            type(light_t), intent(in) :: value
            integer, optional, intent(in) :: frame
        end subroutine

        module subroutine document_set_environment(self,value,path,remove_image)
            use forcad_render, only: environment
            implicit none(type,external)
            class(project_document), target, intent(inout) :: self
            type(environment), intent(in) :: value
            character(*), optional, intent(in) :: path
            logical, optional, intent(in) :: remove_image
        end subroutine

        module subroutine document_join(self,members,group,name,connections)
            use forcad_core, only: connection
            implicit none(type,external)
            class(project_document), target, intent(inout) :: self
            type(selection_set_t), intent(in) :: members
            type(selection_target_t), intent(out) :: group
            character(*), intent(in) :: name
            type(connection), optional, intent(in) :: connections(:)
        end subroutine

        module subroutine document_disconnect(self,group,index)
            implicit none(type,external)
            class(project_document), target, intent(inout) :: self
            type(selection_target_t), intent(in) :: group
            integer, intent(in) :: index
        end subroutine

        module logical function document_validate(self,group) result(valid)
            implicit none(type,external)
            class(project_document), target, intent(inout) :: self
            type(selection_target_t), intent(in) :: group
        end function

        module integer function document_continuity(self,group,index,geometric) result(order)
            implicit none(type,external)
            class(project_document), target, intent(inout) :: self
            type(selection_target_t), intent(in) :: group
            integer, intent(in) :: index
            logical, optional, intent(out) :: geometric
        end function
    end interface

    public :: attach_project
    public :: reset_document_session, move_studio_document

    public :: texture_placement_warning

    public :: record_document_mesh_edit, remove_document_mesh
    public :: document_mesh_undo_stamp,undo_document_mesh_edit,redo_document_mesh_edit,remove_construction_mesh
    public :: capture_document_mesh_edit,stage_document_mesh_edit,apply_document_mesh_edit
    public :: record_mesh_updates,stage_linked_mesh_history,apply_linked_mesh_history
    public :: swap_document_mesh_edit,release_document_mesh_edit,clear_document_mesh_history
    public :: remember_document_redo, take_document_redo, release_document_redo
    public :: discard_stale_redo,can_restore_document_redo
    public :: record_document_merge,document_merge_undo_stamp,undo_document_merge,redo_document_merge
    public :: publish_changes
    public :: edit_light_source, edit_environment, commit_lights
    public :: record_document_properties,document_properties_undo_stamp,undo_document_properties,redo_document_properties
    public :: stage_document_mesh_removal
    public :: commit_document_deletion,document_deletion_undo_stamp,undo_document_deletion,redo_document_deletion

contains

    subroutine attach_project(project, data, view)
        type(project_document), intent(inout) :: project
        type(studio_document_t), target, intent(inout) :: data

        type(viewport_settings), optional, target, intent(inout) :: view

        project%active => data
        nullify(project%live_view)
        if (present(view)) project%live_view => view
    end subroutine attach_project

    ! A set revision is meaningful only together with the owner's revision.
    integer(int64) function project_set_revision(self,item) result(stamp)
        class(project_document), intent(in) :: self
        type(selection_target_t), intent(in) :: item

        if(associated(self%active))then
            stamp=self%active%set_revision(item)
        else
            stamp=self%owned%set_revision(item)
        end if
    end function

    ! Borrow the actual spline or joined owner, including its local-to-global
    ! numbering. No views into the owner may outlive this callback.
    subroutine document_visit_geometry(self,item,reader)
        class(project_document), target, intent(inout) :: self
        type(selection_target_t), intent(in) :: item
        procedure(geometry_reader) :: reader
        type(studio_document_t), pointer :: doc
        integer(int64) :: stamp

        doc=>self%storage()
        call self%err%reset()
        if(item%is_patch())then
            if(doc%has_patch(item%rank,item%id))then
                if(doc%patches%visit_geometry(item%rank,item%id,reader))return
            end if
        else if(item%is_multipatch())then
            stamp=doc%field_revision(item)
            if(stamp>=0)then
                call reader(doc%multipatches%groups(item%id)%native,stamp)
                return
            end if
        end if
        call self%report('visit_geometry','Choose a current patch or validated multipatch.')
    end subroutine

    ! Borrow the catalog, including the original numbering and retained steps.
    ! If nothing is stored yet, initialize only the owner's numbering.
    subroutine document_visit_analysis(self,item,reader)
        implicit none(type, external)
        class(project_document), target, intent(inout) :: self
        type(selection_target_t), intent(in) :: item
        procedure(analysis_reader) :: reader
        type(studio_document_t), pointer :: doc
        type(analysis_data) :: initial
        integer :: index
        integer(int64) :: stamp

        doc=>self%storage()
        index=doc%field_index(item)
        if(index>0)then
            call self%err%reset()
            call reader(doc%fields%entries(index)%data,doc%field_revision(item))
        else
            call self%analysis(item,initial,stamp)
            if(self%err%ok)call reader(initial,stamp)
        end if
    end subroutine document_visit_analysis

    ! Each callback borrows native arrays. Offsets translate local one-based
    ! node and cell IDs to the document numbering without assembling a copy.
    subroutine document_visit_mesh(self,item,reader)
        implicit none(type, external)
        class(project_document), target, intent(inout) :: self
        type(selection_target_t), intent(in) :: item
        procedure(mesh_reader) :: reader
        type(studio_document_t), pointer :: doc
        integer :: i,nodes,cells

        doc=>self%storage()
        if(.not.item%is_mesh().or..not.doc%mesh_valid(item%id))then
            call self%report('visit_mesh','Choose a current mesh.')
            return
        end if
        call self%err%reset()
        associate(grid=>doc%meshes(item%id))
            if(allocated(grid%connected_cells))then
                call reader(grid%connected_points,grid%connected_cells,0,0,grid%content_revision)
            else
                nodes=0
                cells=0
                do i=1,size(grid%parts)
                    associate(part=>grid%parts(i))
                        call reader(part%points,part%cells,nodes,cells,grid%content_revision)
                        nodes=nodes+size(part%points,1)
                        cells=cells+size(part%cells,1)
                    end associate
                end do
            end if
        end associate
    end subroutine

    function project_storage(self) result(data)
        class(project_document), target, intent(inout) :: self
        type(studio_document_t), pointer :: data

        data => self%active
        if (.not. associated(data)) data => self%owned
    end function project_storage

    logical function project_has_target(self,item,revision) result(value)
        class(project_document), intent(in) :: self
        type(selection_target_t), intent(in) :: item
        integer(int64), optional, intent(in) :: revision

        if (associated(self%active)) then
            value = document_exists(self%active,item,revision)
        else
            value = document_exists(self%owned,item,revision)
        end if
    end function project_has_target

    function project_name(self) result(value)
        class(project_document), intent(in) :: self
        character(:), allocatable :: value

        if (associated(self%active)) then
            value = document_display_name(self%active)
        else
            value = document_display_name(self%owned)
        end if
    end function project_name

    logical function project_modified(self) result(value)
        class(project_document), intent(in) :: self

        if (associated(self%active)) then
            value = document_has_changes(self%active)
        else
            value = document_has_changes(self%owned)
        end if
    end function project_modified

    integer function project_mesh_count(self) result(value)
        class(project_document), intent(in) :: self

        if (associated(self%active)) then
            value = document_mesh_count(self%active)
        else
            value = document_mesh_count(self%owned)
        end if
    end function project_mesh_count

    !> Scan a bounded range, starting after offset cells. Add scanned to
    !! offset for a disjoint next page. Metrics are scaled Jacobian and edge
    !! ratio per finding. next_finding_offset resumes omitted details only.
    subroutine project_mesh_quality(self,item,scanned,total,inverted,near_degenerate,findings,cells,metrics, &
            next_finding_offset,revision,offset,limit,threshold,expected_revision,next_offset,patch_ids,stop_on_full,cancelled)
        use forcad_studio_mesh, only: mesh_quality_page
        class(project_document), target, intent(inout) :: self
        type(selection_target_t), intent(in) :: item
        integer, intent(out) :: scanned,total,inverted,near_degenerate
        type(selection_target_t), optional, allocatable, intent(out) :: findings(:)
        integer, optional, allocatable, intent(out) :: cells(:)
        real(rk), optional, allocatable, intent(out) :: metrics(:,:)
        integer, optional, intent(out) :: next_finding_offset
        integer(int64), optional, intent(out) :: revision
        integer, optional, intent(in) :: offset,limit
        real(rk), optional, intent(in) :: threshold
        type(studio_document_t), pointer :: native
        integer(int64),optional,intent(in) :: expected_revision
        integer,optional,intent(out) :: next_offset
        integer,optional,allocatable,intent(out) :: patch_ids(:)
        logical,optional,intent(in) :: stop_on_full
        procedure(stop_requested),optional :: cancelled
        type(mesh_quality_page) :: page
        character(:),allocatable :: error
        integer :: i

        native=>self%storage()
        call self%err%reset()
        scanned=0
        total=0
        inverted=0
        near_degenerate=0
        if(present(next_offset))next_offset=0
        if(present(next_finding_offset))next_finding_offset=-1
        if(present(revision))revision=0
        error='Select a current mesh to inspect its quality.'
        if(item%is_mesh())then
            if(native%mesh_valid(item%id))call native%meshes(item%id)%quality_page(page,error,offset,limit,threshold, &
                stop_on_full,expected_revision,cancelled)
        end if
        if(len(error)>0)then
            call self%err%set(code=2250,category='workspace',location='document%mesh_quality',severity=debug_error, &
                message=error,suggestion='Verify the mesh source and scan settings.')
            return
        end if
        scanned=page%scanned
        total=page%total
        inverted=page%inverted
        near_degenerate=page%near
        if(present(next_offset))next_offset=page%next_offset
        if(present(patch_ids))patch_ids=page%patch(:page%shown)
        if(present(revision))revision=page%revision
        if(present(next_finding_offset))next_finding_offset=page%next_finding_offset
        if(present(cells))cells=page%cell(:page%shown)
        if(present(findings))then
            allocate(findings(page%shown))
            do i=1,page%shown
                call findings(i)%cell(item%id,page%part(i),page%local(i))
            end do
        end if
        if(present(metrics))then
            allocate(metrics(2,page%shown))
            metrics(1,:)=page%jacobian(:page%shown)
            metrics(2,:)=page%ratio(:page%shown)
        end if
    end subroutine project_mesh_quality

    function project_mesh_source(self, mesh) result(source)
        class(project_document), intent(in) :: self
        type(selection_target_t), intent(in) :: mesh
        type(selection_target_t) :: source

        if (.not. mesh%is_mesh()) return
        if (associated(self%active)) then
            source = mesh_origin(self%active, mesh%id)
        else
            source = mesh_origin(self%owned, mesh%id)
        end if
    end function project_mesh_source

    function mesh_origin(native, id) result(source)
        type(studio_document_t), intent(in) :: native
        integer, intent(in) :: id
        type(selection_target_t) :: source
        integer :: group

        if (.not. native%mesh_valid(id)) return
        group = native%mesh_source(id)
        if (group > 0) then
            call source%multipatch(group)
        else
            associate(grid => native%meshes(id))
                if (size(grid%parts) == 1) call source%patch(grid%kind, grid%parts(1)%variant)
            end associate
        end if
    end function mesh_origin

    ! Inspect stored Core join diagnostics only at edit/inspection time. No
    ! assumptions about member order, edge direction or matching UV axes.
    function texture_placement_warning(document,slot,anchor_valid) result(warning)
        use forcad_core, only: frame_t => frame
        use forcad_render, only: projection_uv, projection_uvw, projection_box, projection_triplanar
        use forcad_studio_scene, only: texture_anchor_frame,effective_material_id
        type(studio_document_t),intent(in) :: document
        integer,intent(in) :: slot
        logical,optional,intent(out) :: anchor_valid
        character(:),allocatable :: warning
        type(frame_t) :: placement
        logical :: valid,independent,normal_based
        integer :: i,j

        warning=''
        if(present(anchor_valid))anchor_valid=.false.
        if(slot<1.or.slot>material_slots(document%scene%library))return
        associate(item=>document%scene%library%items(slot))
            if(item%texture<=0)return
            if(item%anchor(1)>0)then
                call texture_anchor_frame(document%scene,document%patches,item%anchor,placement,valid)
                if(present(anchor_valid))anchor_valid=valid
                if(.not.valid)then
                    warning='Texture anchor missing or degenerate. Showing the base finish. Choose a new texture frame.'
                    return
                end if
            end if
            independent=(item%mapping%patch_local.and.item%anchor(1)==0).or. &
                any(item%mapping%projection==[projection_uv,projection_uvw])
            normal_based=any(item%mapping%projection==[projection_box,projection_triplanar])
        end associate
        do i=1,count_multipatches(document%multipatches)
            associate(group=>document%multipatches%groups(i))
                if(.not.allocated(group%definition%joins))cycle
                if(group%validation%valid.and..not.(independent.or.normal_based))cycle
                do j=1,size(group%definition%joins)
                    associate(join=>group%definition%joins(j),kind=>group%definition%kind)
                        if(effective_material_id(document%scene,kind,join%patch_a)/=slot)cycle
                        if(effective_material_id(document%scene,kind,join%patch_b)/=slot)cycle
                        if(.not.group%validation%valid)then
                            warning='Unverified texture seam. Check the multipatch interfaces.'
                            return
                        end if
                        if(independent)then
                            warning='Separate patch coordinates can leave seams. Choose a shared spatial frame.'
                            return
                        end if
                        if(normal_based.and.join%continuity==0)then
                            warning='Box or triplanar textures can change at a crease. Use planar mapping for a common projection.'
                        end if
                    end associate
                end do
            end associate
        end do
    end function

    logical function document_has_patch(document,kind,variant) result(available)
        class(studio_document_t),intent(in)::document
        integer,intent(in)::kind,variant

        available=project_patch_exists(document%show_templates,kind,variant,patches=document%patches)
    end function document_has_patch

    logical function document_patch_in_assembly(document,kind,variant) result(member)
        class(studio_document_t), intent(in) :: document
        integer, intent(in) :: kind,variant
        integer :: id

        member=.true.
        do id=1,count_multipatches(document%multipatches)
            if(multipatch_contains(document%multipatches,id,kind,variant))return
        end do
        member=.false.
    end function document_patch_in_assembly

    ! Return one ordered set of whole patches for an edit and its approval.
    ! Visibility also accepts whole meshes. Unallocated targets signal a rejected selection.
    ! Reject an incompatible selection as a unit, never silently skip items.
    subroutine selection_patch_list(self,items,targets,meshes)
        class(studio_document_t),intent(in) :: self
        type(selection_target_t),intent(in) :: items(:)
        integer,allocatable,intent(out) :: targets(:,:)
        integer,allocatable,optional,intent(out) :: meshes(:)
        type(selection_target_t),allocatable :: expanded(:)
        integer :: i

        if(size(items)==0.or.any(items%id<1))return
        if(all(items%is_patch()))then
            do i=1,size(items)
                if(.not.self%has_patch(items(i)%rank,items(i)%id))return
            end do
            allocate(targets(2,size(items)))
            targets(1,:)=items%rank
            targets(2,:)=items%id
            return
        end if
        if (present(meshes)) then
            if (.not. all(items%is_whole())) return
            meshes = pack(items%id, items%is_mesh())
            do i = 1, size(meshes)
                if (.not. self%mesh_valid(meshes(i))) return
            end do
            if (size(meshes) == size(items)) then
                allocate(targets(2,0))
                return
            end if
        else if (.not. all(items%is_patch().or.items%is_multipatch())) then
            return
        end if
        call self%expand_patches(items,expanded)
        if(size(expanded)==0)return
        do i=1,size(expanded)
            if(.not.self%has_patch(expanded(i)%rank,expanded(i)%id))return
        end do
        allocate(targets(2,size(expanded)))
        targets(1,:)=expanded%rank
        targets(2,:)=expanded%id
    end subroutine selection_patch_list

    subroutine expand_patches(self,items,patches)
        class(studio_document_t),intent(in) :: self
        type(selection_target_t),intent(in) :: items(:)
        type(selection_target_t),allocatable,intent(out) :: patches(:)
        type(selection_set_t) :: unique
        integer :: i,j,n,id

        n=count(items%category==selection_patch)
        do i=1,size(items)
            if(items(i)%category/=selection_assembly)cycle
            id=items(i)%id
            if(id<1.or.id>count_multipatches(self%multipatches))then
                allocate(patches(0))
                return
            end if
            associate(group=>self%multipatches%groups(id)%definition)
                if(.not.allocated(group%members))then
                    allocate(patches(0))
                    return
                end if
                if(size(group%members)==0.or.any(group%members<1))then
                    allocate(patches(0))
                    return
                end if
                n=n+size(group%members)
            end associate
        end do
        allocate(patches(n))
        n=0
        do i=1,size(items)
            select case(items(i)%category)
            case(selection_patch)
                n=n+1
                patches(n)=items(i)
            case(selection_assembly)
                associate(group=>self%multipatches%groups(items(i)%id)%definition)
                    do j=1,size(group%members)
                        n=n+1
                        patches(n)=selection_target_t(selection_patch,group%members(j),group%kind)
                    end do
                end associate
            case default
                cycle
            end select
        end do
        ! Only an expanded group can overlap another already unique selection item.
        if(size(items)>1.and.any(items%category==selection_assembly))then
            call unique%replace(patches)
            call unique%move_to(patches)
        end if
    end subroutine expand_patches

    subroutine set_document_project_directory(document,folder)
        class(studio_document_t), intent(inout) :: document
        character(*), intent(in), optional :: folder
        character(:), allocatable :: assigned

        if(present(folder))then
            if(len_trim(folder)>0)assigned=folder
        end if
        call move_alloc(assigned,document%project_directory)
        call document%patches%set_history_project(document%project_directory)
    end subroutine set_document_project_directory

    subroutine reset_document_session(document)
        type(studio_document_t), intent(inout) :: document

        document%document_revision=document%document_revision+1
        call document%clear_history()
        document%fields%simulation_policy=0
        if(allocated(document%fields%entries))deallocate(document%fields%entries)
        call document%field_view%clear()
        call document%timeline%clear()
        if(allocated(document%view))deallocate(document%view)
        if(allocated(document%meshes))deallocate(document%meshes)
        if(allocated(document%sample_title))deallocate(document%sample_title)
        if(allocated(document%saved_project))deallocate(document%saved_project)
    end subroutine reset_document_session

    subroutine move_studio_document(source,destination)
        type(studio_document_t),intent(inout) :: source
        type(studio_document_t),intent(out) :: destination

        call source%patches%move_to(destination%patches)
        call move_studio_scene(source%scene,destination%scene)
        call move_multipatch_collection(source%multipatches,destination%multipatches)
        destination%frames%active=source%frames%active
        call move_alloc(source%frames%entries,destination%frames%entries)
        source%frames%active=0
        call move_alloc(source%view,destination%view)
        call source%fields%move_to(destination%fields)
        if(source%timeline%ready)call source%field_view%clear()
        call source%timeline%clear()
        call source%field_view%move_to(destination%field_view)
        call move_alloc(source%meshes,destination%meshes)
        call move_alloc(source%mesh_history,destination%mesh_history)
        call move_alloc(source%merge_history,destination%merge_history)
        call move_alloc(source%deletion_history,destination%deletion_history)
        call move_alloc(source%properties_history,destination%properties_history)
        destination%mesh_undo_count=source%mesh_undo_count
        destination%mesh_generation=source%mesh_generation
        source%mesh_undo_count=0
        source%mesh_generation=0
        call move_alloc(source%redo_stack,destination%redo_stack)
        call move_alloc(source%sample_title,destination%sample_title)
        call move_alloc(source%project_path,destination%project_path)
        call move_alloc(source%project_directory,destination%project_directory)
        call move_alloc(source%saved_project,destination%saved_project)
        destination%document_revision=source%document_revision
        destination%model_unit=source%model_unit
        destination%display_unit=source%display_unit
        destination%document_started=source%document_started
        destination%show_templates=source%show_templates
        source%model_unit=unitless
        source%display_unit=unitless
        source%document_started=.false.
        source%show_templates=.true.
    end subroutine move_studio_document

    subroutine remember_document_redo(document,entry,undo_stamp)
        type(studio_document_t), intent(inout) :: document
        type(studio_redo_entry_t), allocatable, intent(inout) :: entry
        integer(int64), intent(in) :: undo_stamp

        call move_alloc(document%redo_stack,entry%next)
        entry%undo_stamp=undo_stamp
        call move_alloc(entry,document%redo_stack)
    end subroutine remember_document_redo

    subroutine take_document_redo(document,entry)
        type(studio_document_t), intent(inout) :: document
        type(studio_redo_entry_t), allocatable, intent(out) :: entry

        call move_alloc(document%redo_stack,entry)
        if(allocated(entry))call move_alloc(entry%next,document%redo_stack)
    end subroutine take_document_redo

    logical function can_restore_document_redo(document,undo_stamp) result(available)
        type(studio_document_t), intent(in) :: document
        integer(int64), intent(in) :: undo_stamp

        available=.false.
        if(allocated(document%redo_stack))available=undo_stamp==document%redo_stack%undo_stamp
    end function can_restore_document_redo

    subroutine discard_stale_redo(document,undo_stamp)
        type(studio_document_t), intent(inout) :: document
        integer(int64), intent(in) :: undo_stamp

        if(.not.can_restore_document_redo(document,undo_stamp))call clear_document_redo(document)
    end subroutine discard_stale_redo

    subroutine clear_document_redo(document)
        type(studio_document_t), intent(inout) :: document
        type(studio_redo_entry_t), allocatable :: entry

        do while(allocated(document%redo_stack))
            call take_document_redo(document,entry)
            call release_document_redo(entry)
        end do
    end subroutine clear_document_redo

    subroutine release_document_redo(entry)
        type(studio_redo_entry_t), allocatable, intent(inout) :: entry

        if(.not.allocated(entry))return
        call entry%patches%release()
        call release_document_mesh_edit(entry%meshes)
        call release_multipatch_replay(entry%assembly)
        call release_history_blob(entry%material%payload)
        call entry%merge%patches%release()
        call release_document_mesh_edit(entry%merge%meshes)
        call release_history_blob(entry%merge%groups)
        call release_history_blob(entry%merge%materials)
        call entry%deletion%patches%release()
        call release_deletion_edit(entry%deletion%edit)
        call release_history_blob(entry%properties%payload)
        call release_history_blob(entry%appearance)
        deallocate(entry)
    end subroutine release_document_redo

    subroutine clear_document_history(document)
        class(studio_document_t), intent(inout) :: document
        integer :: i

        call clear_document_redo(document)
        call document%fields%clear_history()
        call document%patches%clear_history()
        call clear_material_history(document%scene)
        call clear_multipatch_history(document%multipatches)
        call clear_document_mesh_history(document)
        if(allocated(document%merge_history))deallocate(document%merge_history)
        if(allocated(document%deletion_history))then
            do i=1,size(document%deletion_history)
                call release_deletion_edit(document%deletion_history(i))
            end do
            deallocate(document%deletion_history)
        end if
        if(.not.allocated(document%properties_history))return
        do i=1,size(document%properties_history)
            call release_history_blob(document%properties_history(i)%payload)
        end do
        deallocate(document%properties_history)
    end subroutine clear_document_history

    subroutine publish_changes(document,edit,error,listener)
        use forcad_studio_patch_groups, only: validate_multipatch_patch_edits,refresh_multipatch
        class(regeneration_listener),optional,intent(inout) :: listener
        type(studio_document_t),intent(inout) :: document
        type(dimension_edit),intent(in) :: edit
        character(:),allocatable,intent(out) :: error
        type(history_blob) :: blob
        type(studio_native_patch),allocatable :: objects(:)
        integer :: i,j,n,kind,id,selection(3)
        integer,allocatable :: targets(:),resolutions(:,:),indices(:)
        logical,allocatable :: affected(:)
        character(1),allocatable :: names(:)

        n=size(edit%outputs)
        allocate(objects(n),targets(n),resolutions(3,n),names(n))
        names=''
        associate(c=>document%patches)
            selection=[(c%active_id(i),i=1,3)]
            do i=1,n
                if(present(listener))call listener%report(i-1,n)
                j=edit%outputs(i)
                associate(link=>c%design%links(j))
                    kind=link%kind
                    id=link%variant
                end associate
                error='A linked patch was edited independently or removed. Undo that change first.'
                if(c%linked_feature(kind,id)/=j)return
                targets(i)=id
                resolutions(:,i)=c%patch_resolution(kind,id)
                call read_design_geometry(c%design,j,kind,objects(i),error)
                if(len(error)>0)return
            end do
            ! Validate all affected interfaces before sharing the same Undo
            ! record across ranks. A failed join leaves every member intact.
            allocate(affected(count_multipatches(document%multipatches)),source=.false.)
            if(size(affected)>0.and.n>0)then
                do kind=1,3
                    indices=pack([(i,i=1,n)],c%design%links(edit%outputs)%kind==kind)
                    if(size(indices)==0)cycle
                    do j=1,size(affected)
                        associate(group=>document%multipatches%groups(j)%definition)
                            if(group%kind/=kind)cycle
                            affected(j)=any([(any(group%members==targets(indices(i))),i=1,size(indices))])
                        end associate
                    end do
                    if(.not.any(affected))cycle
                    call validate_multipatch_patch_edits(document%multipatches,0,kind,targets(indices),objects(indices),c,error)
                    if(len(error)>0)return
                end do
            end if
            if(present(listener))call listener%report(0,0)
            call store_design_change(edit,c%history_path(),blob,error)
            if(len(error)>0)return
            if(n==0)then
                call c%record_dimensions(edit,blob,error)
                return
            end if
            call c%publish(objects,names,kind,id,error,resolutions=resolutions,operation='dimension',replace_ids=targets)
            if(len(error)>0)then
                call release_history_blob(blob)
                return
            end if
            call c%bind_dimensions(edit,blob)
            do j=1,size(affected)
                if(affected(j))call refresh_multipatch(document%multipatches,j,.false.,c)
            end do
            do i=1,3
                if(selection(i)>0)call c%set_active(i,selection(i))
            end do
        end associate
    end subroutine

    logical function commit_working_frames(document,frames,operation,reason) result(ok)
        class(studio_document_t),intent(inout) :: document
        type(frame_collection),intent(in) :: frames
        character(*),intent(in) :: operation
        character(:),allocatable,optional,intent(out) :: reason
        type(dimension_edit) :: edit
        integer,allocatable :: nodes(:)
        character(:),allocatable :: error,detail
        integer :: i
        ok=.true.
        if(present(reason))reason=''
        if(document%frames%equivalent(frames))return
        ok=.false.
        if(present(reason))reason='Edit one working frame at a time.'
        if(frames%count()<document%frames%count())return
        do i=1,document%frames%count()
            if(frames%name_at(i)/=document%frames%name_at(i))return
            if(document%frames%matches_placement(frames,i))cycle
            if(edit%frame_index/=0)return
            if(frames%count()/=document%frames%count().or.frames%active/=document%frames%active)return
            edit%frame_index=i
        end do
        if(allocated(document%patches%design).and.edit%frame_index>0)then
            associate(d=>document%patches%design)
                i=edit%frame_index
                if(d%model%id(frame_key(i))>0)then
                    if(present(reason))reason='Restore the original model units before moving this linked frame.'
                    if(d%unit/=document%model_unit)return
                    edit%move_frame=.true.
                    edit%base=frames%placement_at(i)
                    edit%old_frame=document%frames%placement_at(i)
                    call apply_design_change(d,edit,.true.,error,nodes)
                    if(len(error)==0)then
                        edit%outputs=pack(nodes,d%links(nodes)%kind>0.and.d%links(nodes)%variant>0)
                        call publish_changes(document,edit,error)
                        if(len(error)>0)call apply_design_change(d,edit,.false.,detail)
                    end if
                    ok=len(error)==0
                    if(ok)document%frames=frames
                    if(present(reason))reason=error
                    return
                end if
            end associate
        end if
        ok=record_document_properties(document,operation,frames=.true.)
        if(ok)document%frames=frames
        if(present(reason))then
            reason=''
            if(.not.ok)reason='Could not save frame Undo history.'
        end if
    end function commit_working_frames

    logical function activate_working_frame(document,index) result(ok)
        class(studio_document_t),intent(inout) :: document
        integer,intent(in) :: index
        ok=index>=0.and.index<=document%frames%count()
        if(.not.ok.or.index==document%frames%active)return
        ok=record_document_properties(document,'Set working frame',frames=.true.)
        if(ok)document%frames%active=index
    end function activate_working_frame

    ! The UI and Assistant validate exactly the same staged definition.
    ! Deleting a slot never changes a surviving light's identity.
    logical function edit_light_source(document,id,item,remove,error,validate_only) result(changed)
        type(studio_document_t),intent(inout) :: document
        integer,intent(in) :: id
        type(light_definition),intent(in) :: item
        logical,intent(in) :: remove
        character(:),allocatable,intent(out) :: error
        logical,optional,intent(in) :: validate_only
        type(light_set) :: pending
        integer :: n

        changed=.false.
        n=light_slots(document%scene%lights)
        error='Choose an existing project light.'
        if(id<0.or.id>n.or.(id==0.and.remove))return
        if(id>0)then
            if(document%scene%lights%items(id)%name=='')return
        end if
        error='Enter a name for the light.'
        if(.not.remove.and.item%name=='')return
        if(id==0)then
            pending%environment=document%scene%lights%environment
            pending%asset=document%scene%lights%asset
            allocate(pending%items(n+1))
            if(n>0)pending%items(:n)=document%scene%lights%items
            pending%items(n+1)=item
        else
            pending=document%scene%lights
            if(remove)then
                pending%items(id)=light_definition()
            else
                pending%items(id)=item
            end if
        end if
        changed=commit_lights(document,pending,error,validate_only)
    end function

    ! Only a local user import supplies a path. Automation selects the
    ! project image by ID, never by file name. Keep the prior sky on error.
    logical function edit_environment(document,item,error,validate_only,path,remove_image) result(changed)
        type(studio_document_t),intent(inout) :: document
        type(environment_definition),intent(in) :: item
        character(:),allocatable,intent(out) :: error
        logical,optional,intent(in) :: validate_only,remove_image
        character(*),optional,intent(in) :: path
        type(light_set) :: pending
        type(environment_image) :: image
        integer(int64) :: budget,needed
        logical :: remove

        changed=.false.
        remove=.false.
        if(present(remove_image))remove=remove_image
        pending=document%scene%lights
        pending%environment=item
        if(present(path))then
            error='Choose either Import or Remove for the panorama.'
            if(remove)return
            budget=operation_memory_budget()
            call default_image%read_hdr(path,image%pixels,error,budget,needed)
            if(needed>budget)error=memory_limit_message('HDR image',needed,budget)
            if(len(error)>0)return
            error='No project image ID is available.'
            if(document%scene%radiance%last_id==huge(0))return
            call stamp_panorama(image,document%scene%radiance%last_id+1)
            pending%asset=image%id
            pending%environment%image=image%id
        else if(remove)then
            pending%asset=0
            pending%environment%image=0
        end if
        changed=commit_lights(document,pending,error,validate_only,image)
    end function

    logical function commit_lights(document,pending,error,validate_only,image) result(changed)
        type(studio_document_t),intent(inout) :: document
        type(light_set),intent(inout) :: pending
        character(:),allocatable,intent(out) :: error
        logical,optional,intent(in) :: validate_only
        type(environment_image),optional,intent(inout) :: image
        type(studio_property_values) :: before
        logical :: replace

        changed=.false.
        call resolve_lights(pending,document%patches%design,document%model_unit,document%frames,error)
        if(len(error)>0)return
        changed=.not.same_lights(document%scene%lights,pending)
        if(.not.changed)return
        if(present(validate_only))then
            if(validate_only)return
        end if
        before%lights=document%scene%lights
        replace=pending%asset/=document%scene%radiance%id
        if(replace)then
            changed=.false.
            error='An environment image is missing.'
            if(.not.present(image))return
            if(image%id/=pending%asset)return
            error=''
        end if
        changed=record_appearance(document%scene,document%patches,before,replace)
        if(.not.changed)then
            error='Could not save the lighting edit for Undo.'
            return
        end if
        call move_lights(pending,document%scene%lights)
        if(replace)call move_panorama(image,document%scene%radiance)
        call clear_document_redo(document)
    end function

    ! A Length link keeps its physical size when the project coordinates are
    ! reinterpreted. Literal distances stay in model coordinates like geometry.
    subroutine stage_material_units(document,model_unit,pending,error)
        type(studio_document_t),intent(in) :: document
        integer,intent(in) :: model_unit
        type(material_library),intent(out) :: pending
        character(:),allocatable,intent(out) :: error

        error=''
        if(document%model_unit==model_unit)return
        if(.not.allocated(document%scene%library%items))return
        associate(items=>document%scene%library%items)
            if(all(items%bindings(distance_channel)==0).and.all(items%bindings(first_mapping)==0).and. &
                all(items%bindings(first_mapping+1)==0))return
        end associate
        pending=document%scene%library
        call resolve_materials(pending,document%patches%design,error,model_unit=model_unit)
    end subroutine

    logical function change_document_units(document,model_unit,display_unit,error) result(changed)
        class(studio_document_t),intent(inout) :: document
        integer,intent(in) :: model_unit,display_unit
        character(:),allocatable,intent(out) :: error
        type(light_set) :: pending
        type(material_library) :: materials
        logical :: linked

        changed=.false.
        error='Choose valid project and display units.'
        if(.not.valid_unit_id(model_unit).or..not.valid_unit_id(display_unit))return
        error=''
        if(document%model_unit==model_unit.and.document%display_unit==display_unit)return
        call stage_material_units(document,model_unit,materials,error)
        if(len(error)>0)return
        linked=.false.
        if(model_unit/=document%model_unit.and.driven_lights(document%scene%lights))then
            pending=document%scene%lights
            call resolve_lights(pending,document%patches%design,model_unit,document%frames,error)
            if(len(error)>0)return
            linked=.not.same_lights(document%scene%lights,pending)
        end if
        changed=record_document_properties(document,'Project units',units=.true.,lights=linked)
        if(.not.changed)then
            error='Could not record the project units in the edit history.'
            return
        end if
        document%model_unit=model_unit
        document%display_unit=display_unit
        if(allocated(materials%items))call move_alloc(materials%items,document%scene%library%items)
        if(linked)call move_lights(pending,document%scene%lights)
    end function

    logical function record_document_properties(document,operation,patches,meshes,units,frames,lights) result(saved)
        type(studio_document_t), intent(inout) :: document
        character(*), intent(in) :: operation
        integer, intent(in), optional :: patches(:,:),meshes(:)
        logical, intent(in), optional :: units,frames,lights
        type(studio_properties_edit) :: edit
        type(studio_property_values) :: values

        call collect_properties(document,values,patches,meshes,units,frames,lights)
        saved=save_property_history(values,edit%payload,document%project_directory)
        if(.not.saved)return
        edit%stamp=next_patch_revision()
        edit%operation=operation
        call append_property_edit(document,edit)
        call clear_document_redo(document)
    end function record_document_properties

    subroutine collect_properties(document,values,patches,meshes,units,frames,lights)
        type(studio_document_t), intent(in) :: document
        type(studio_property_values), intent(out) :: values
        integer, intent(in), optional :: patches(:,:),meshes(:)
        logical, intent(in), optional :: units,frames,lights
        integer :: i

        if(present(lights))then
            if(lights)values%lights=document%scene%lights
        end if
        if(present(frames))then
            if(frames)values%frames=document%frames
        end if
        if(present(units))then
            if(units)values%units=[document%model_unit,document%display_unit]
        end if
        if(present(patches))values%patches=snapshot_scene_properties(document%scene,patches)
        if(present(meshes))then
            allocate(values%meshes(2,size(meshes)))
            do i=1,size(meshes)
                values%meshes(:,i)=[meshes(i),merge(1,0,document%meshes(meshes(i))%visible)]
            end do
        end if
    end subroutine collect_properties

    subroutine append_property_edit(document,edit)
        type(studio_document_t), intent(inout) :: document
        type(studio_properties_edit), intent(in) :: edit

        if(.not.allocated(document%properties_history))allocate(document%properties_history(0))
        document%properties_history=[document%properties_history,edit]
    end subroutine append_property_edit

    integer(int64) function document_properties_undo_stamp(document) result(stamp)
        type(studio_document_t), intent(in) :: document
        integer :: n

        stamp=0
        if(.not.allocated(document%properties_history))return
        n=size(document%properties_history)
        if(n>0)stamp=document%patches%usable_undo_stamp(document%properties_history(n)%stamp)
    end function document_properties_undo_stamp

    subroutine undo_document_properties(document,inverse,changed,message)
        type(studio_document_t), intent(inout) :: document
        type(studio_properties_edit), intent(out) :: inverse
        logical, intent(out) :: changed
        character(:), allocatable, intent(out) :: message
        type(studio_properties_edit) :: edit
        integer :: n

        n=size(document%properties_history)
        edit=document%properties_history(n)
        call swap_properties(document,edit,inverse,changed,message)
        if(.not.changed)return
        call release_history_blob(edit%payload)
        document%properties_history=document%properties_history(:n-1)
        message=edit%operation//' undone'
    end subroutine undo_document_properties

    subroutine redo_document_properties(document,edit,changed,message)
        type(studio_document_t), intent(inout) :: document
        type(studio_properties_edit), intent(inout) :: edit
        logical, intent(out) :: changed
        character(:), allocatable, intent(out) :: message
        type(studio_properties_edit) :: inverse

        call swap_properties(document,edit,inverse,changed,message)
        if(.not.changed)return
        call append_property_edit(document,inverse)
        call release_history_blob(edit%payload)
        message=edit%operation//' redone'
    end subroutine redo_document_properties

    subroutine swap_properties(document,edit,inverse,changed,message)
        type(studio_document_t), intent(inout) :: document
        type(studio_properties_edit), intent(in) :: edit
        type(studio_properties_edit), intent(out) :: inverse
        logical, intent(out) :: changed
        character(:), allocatable, intent(out) :: message
        type(studio_property_values) :: values,current
        type(material_library) :: materials
        integer :: i

        changed=.false.
        message='Could not read the project property history.'
        if(.not.load_property_history(edit%payload,values))return
        if(any(values%meshes(1,:)<1).or.any(values%meshes(1,:)>document%mesh_count()))return
        if(all(values%units>=0))then
            call stage_material_units(document,values%units(1),materials,message)
            if(len(message)>0)return
        end if
        call collect_properties(document,current,values%patches(:2,:),values%meshes(1,:),all(values%units>=0), &
            allocated(values%frames),allocated(values%lights))
        message='Could not write the project property history.'
        if(.not.save_property_history(current,inverse%payload,document%project_directory))return
        inverse%stamp=edit%stamp
        inverse%operation=edit%operation
        if(allocated(values%frames))document%frames=values%frames
        if(allocated(values%lights))call move_lights(values%lights,document%scene%lights)
        if(all(values%units>=0))then
            document%model_unit=values%units(1)
            document%display_unit=values%units(2)
            if(allocated(materials%items))call move_alloc(materials%items,document%scene%library%items)
        end if
        call restore_scene_properties(document%scene,values%patches,document%patches)
        do i=1,size(values%meshes,2)
            document%meshes(values%meshes(1,i))%visible=values%meshes(2,i)==1
        end do
        changed=.true.
        message=''
    end subroutine swap_properties

    subroutine mark_document_saved(document)
        class(studio_document_t), intent(inout) :: document
        integer, allocatable :: targets(:,:)
        integer :: i,meshes

        if(allocated(document%saved_project))deallocate(document%saved_project)
        allocate(document%saved_project)
        targets=project_geometry_targets(document%show_templates,document%patches)
        meshes=document%mesh_count()
        associate(saved=>document%saved_project)
            saved%field_stamp=document%fields%stamp()
            saved%simulation_policy=document%fields%simulation_policy
            saved%frames=document%frames
            saved%library=document%scene%library
            saved%light=document%scene%light
            saved%lights=document%scene%lights
            if(allocated(document%patches%design))saved%design_stamp=document%patches%design%state
            saved%units=[document%model_unit,document%display_unit]
            saved%multipatch_stamp=multipatch_undo_stamp(document%multipatches,document%patches)
            saved%deletion_stamp=document_deletion_undo_stamp(document)
            allocate(saved%patches(size(targets,2)),saved%mesh_revisions(meshes),saved%mesh_visibility(meshes))
            do i=1,size(targets,2)
                call read_patch_save_state(document,targets(1,i),targets(2,i),saved%patches(i))
            end do
            do i=1,meshes
                saved%mesh_revisions(i)=document%meshes(i)%content_revision
                saved%mesh_visibility(i)=document%meshes(i)%visible
            end do
        end associate
    end subroutine mark_document_saved

    logical function document_has_changes(document) result(changed)
        class(studio_document_t), intent(in) :: document
        type(saved_patch_state) :: current
        integer, allocatable :: targets(:,:)
        integer :: i,meshes

        changed=.false.
        if(.not.allocated(document%saved_project))return
        changed=.true.
        associate(saved=>document%saved_project)
            if(allocated(document%patches%design))then
                if(saved%design_stamp/=document%patches%design%state)return
            else if(saved%design_stamp/=0)then
                return
            end if
            if(saved%field_stamp/=document%fields%stamp())return
            if(saved%simulation_policy/=document%fields%simulation_policy)return
            if(.not.saved%frames%equivalent(document%frames))return
            if(.not.same_light(saved%light,document%scene%light))return
            if(.not.same_lights(saved%lights,document%scene%lights))return
            if(.not.same_library(saved%library,document%scene%library))return
            if(any(saved%units/=[document%model_unit,document%display_unit]))return
            if(saved%multipatch_stamp/=multipatch_undo_stamp(document%multipatches,document%patches))return
            if(saved%deletion_stamp/=document_deletion_undo_stamp(document))return
            meshes=document%mesh_count()
            if(meshes/=size(saved%mesh_revisions))return
            do i=1,meshes
                if(saved%mesh_revisions(i)/=document%meshes(i)%content_revision)return
                if(saved%mesh_visibility(i).neqv.document%meshes(i)%visible)return
            end do

            targets=project_geometry_targets(document%show_templates,document%patches)
            if(size(targets,2)/=size(saved%patches))return
            do i=1,size(targets,2)
                call read_patch_save_state(document,targets(1,i),targets(2,i),current)
                associate(previous=>saved%patches(i))
                    if(current%kind/=previous%kind.or.current%id/=previous%id.or.current%revision/=previous%revision)return
                    if(any(current%appearance/=previous%appearance))return
                    if(len(current%name)/=len(previous%name).or.current%name/=previous%name)return
                end associate
            end do
        end associate
        changed=.false.
    end function document_has_changes

    subroutine read_patch_save_state(document,kind,id,state)
        type(studio_document_t), intent(in) :: document
        integer, intent(in) :: kind,id
        type(saved_patch_state), intent(out) :: state

        state%kind=kind
        state%id=id
        state%revision=document%patches%patch_revision(kind,id)
        state%name=document%patches%patch_name(kind,id)
        state%appearance=scene_patch_appearance(document%scene,kind,id)
    end subroutine read_patch_save_state

    function document_display_name(document) result(name)
        class(studio_document_t),intent(in) :: document
        character(:),allocatable :: name

        name='Untitled project'
        if(allocated(document%project_path))then
            name=document%project_path(last_path_separator(document%project_path)+1:)
        else if(allocated(document%sample_title))then
            name=document%sample_title
        end if
    end function document_display_name

    subroutine record_document_merge(document,assemblies,meshes,operation,environment)
        type(studio_document_t), intent(inout) :: document
        integer, intent(in) :: assemblies,meshes
        character(*), intent(in) :: operation
        logical,optional,intent(in) :: environment
        type(studio_merge_edit) :: edit

        if(present(environment))edit%environment=environment
        edit%stamp=next_patch_revision()
        edit%patch_stamp=document%patches%undo_stamp()
        edit%assemblies=assemblies
        edit%meshes=meshes
        edit%materials=material_slots(document%scene%library)
        edit%lights=light_slots(document%scene%lights)
        edit%operation=operation
        call append_merge_edit(document,edit)
        call clear_document_redo(document)
    end subroutine record_document_merge

    subroutine append_merge_edit(document,edit)
        type(studio_document_t), intent(inout) :: document
        type(studio_merge_edit), intent(in) :: edit

        if(.not.allocated(document%merge_history))allocate(document%merge_history(0))
        document%merge_history=[document%merge_history,edit]
    end subroutine append_merge_edit

    integer(int64) function document_merge_undo_stamp(document) result(stamp)
        type(studio_document_t), intent(in) :: document
        integer :: n

        stamp=0
        if(.not.allocated(document%merge_history))return
        n=size(document%merge_history)
        if(n==0)return
        associate(edit=>document%merge_history(n))
            if(document%patches%usable_undo_stamp(edit%patch_stamp)==0)return
            stamp=document%patches%usable_undo_stamp(edit%stamp)
        end associate
    end function document_merge_undo_stamp

    subroutine stage_document_mesh_removal(document,ids,inverse,staged,saved)
        type(studio_document_t), intent(in) :: document
        integer, intent(in) :: ids(:)
        type(studio_mesh_edit), intent(out) :: inverse
        type(studio_mesh_restore), intent(out) :: staged
        logical, intent(out) :: saved
        type(studio_mesh_edit) :: removal

        saved=.true.
        if(size(ids)==0)return
        call capture_document_mesh_edit(document,ids,[integer::],inverse,saved)
        if(.not.saved)return
        call capture_document_mesh_edit(document,[integer::],ids,removal,saved)
        if(saved)call stage_document_mesh_edit(document,removal,staged,saved)
        if(.not.saved)call release_document_mesh_edit(inverse)
    end subroutine stage_document_mesh_removal

    subroutine undo_document_merge(document,message,replay)
        type(studio_document_t), intent(inout) :: document
        character(:), allocatable, intent(out) :: message
        type(studio_merge_replay), intent(out) :: replay
        type(studio_mesh_restore) :: staged
        type(studio_merge_edit) :: edit
        type(studio_property_values) :: imported
        integer :: n,rank,group_count,mesh_count,i,slots,sources
        logical :: saved

        message=''
        if(document_merge_undo_stamp(document)==0_int64)return
        n=size(document%merge_history)
        edit=document%merge_history(n)
        if(document%patches%undo_stamp()/=edit%patch_stamp)return
        group_count=count_multipatches(document%multipatches)
        mesh_count=document%mesh_count()
        slots=material_slots(document%scene%library)
        sources=light_slots(document%scene%lights)
        if(sources<edit%lights)return
        if(group_count<edit%assemblies.or.mesh_count<edit%meshes.or.slots<edit%materials)return
        ! Only the definitions appended by this merge belong to its Redo entry.
        if(slots>edit%materials)then
            allocate(imported%library)
            imported%library%items=document%scene%library%items(edit%materials+1:)
        end if
        if(sources>edit%lights.or.edit%environment)then
            allocate(imported%lights)
            if(sources>edit%lights)imported%lights%items=document%scene%lights%items(edit%lights+1:)
            if(edit%environment)then
                imported%lights%environment=document%scene%lights%environment
                imported%lights%asset=document%scene%lights%asset
            end if
        end if
        if(allocated(imported%library).or.allocated(imported%lights))then
            if(edit%environment)then
                saved=save_property_history(imported,replay%materials,document%project_directory,document%scene%radiance)
            else
                saved=save_property_history(imported,replay%materials,document%project_directory)
            end if
            if(.not.saved)then
                message='Could not record the imported appearance for Redo.'
                return
            end if
        end if
        if(group_count>edit%assemblies)then
            if(.not.save_group_history(document%multipatches%groups(edit%assemblies+1:)%definition,replay%groups,document%project_directory))then
                message='Could not record the imported assemblies for Redo.'
                return
            end if
        end if
        call stage_document_mesh_removal(document,[(i,i=edit%meshes+1,mesh_count)],replay%meshes,staged,saved)
        if(.not.saved)then
            message='Could not record the imported meshes for Redo.'
            return
        end if
        call document%patches%undo(rank,message,replay=replay%patches)
        if(len(message)>0.or.rank==0)return
        call truncate_multipatches(document%multipatches,edit%assemblies)
        if(sources>edit%lights)document%scene%lights%items=document%scene%lights%items(:edit%lights)
        if(edit%environment)then
            document%scene%lights%environment=environment_definition()
            document%scene%lights%asset=0
            document%scene%radiance%id=0
            document%scene%radiance%revision=0
            if(allocated(document%scene%radiance%pixels))deallocate(document%scene%radiance%pixels)
        end if
        if(mesh_count>edit%meshes)call apply_document_mesh_edit(document,staged)
        if(slots>edit%materials)then
            document%scene%library%items=document%scene%library%items(:edit%materials)
            call release_unused_textures(document%scene)
        end if
        document%merge_history=document%merge_history(:n-1)
        replay%edit=edit
        message=edit%operation//' undone'
    end subroutine undo_document_merge

    subroutine redo_document_merge(document,replay,changed,message)
        type(studio_document_t), intent(inout) :: document
        type(studio_merge_replay), intent(inout) :: replay
        logical, intent(out) :: changed
        character(:), allocatable, intent(out) :: message
        type(multipatch_draft), allocatable :: definitions(:)
        type(studio_mesh_restore) :: staged
        logical :: saved
        type(studio_property_values) :: imported

        changed=.false.
        message='Could not read the project import history.'
        if(material_slots(document%scene%library)/=replay%edit%materials)return
        if(light_slots(document%scene%lights)/=replay%edit%lights)return
        if(replay%materials%recorded())then
            if(.not.load_property_history(replay%materials,imported))return
            if(.not.allocated(imported%library).and..not.allocated(imported%lights))return
        end if
        if(replay%edit%environment.and..not.allocated(imported%radiance))return
        if(replay%groups%recorded())then
            if(.not.load_group_history(replay%groups,definitions))return
        end if
        if(allocated(replay%meshes%prior_ids))then
            call stage_document_mesh_edit(document,replay%meshes,staged,saved)
            if(.not.saved)return
        end if
        if(allocated(imported%library))then
            if(.not.allocated(imported%library%items))return
            call prepare_textures(document%scene%textures,imported%library%items%texture,message)
            if(len(message)>0)return
        end if
        call document%patches%redo(replay%patches,message)
        if(len(message)>0)then
            if(allocated(imported%library))call release_unused_textures(document%scene)
            return
        end if
        if(allocated(definitions))call append_multipatch_definitions(document%multipatches,definitions,document%patches,document%meshes)
        if(allocated(replay%meshes%prior_ids))call apply_document_mesh_edit(document,staged)
        if(allocated(imported%library))then
            if(replay%edit%materials==0)then
                call move_alloc(imported%library%items,document%scene%library%items)
            else
                document%scene%library%items=[document%scene%library%items,imported%library%items]
            end if
            call refresh_data_maps(document%scene%library,document%scene%textures)
        end if
        if(allocated(imported%lights))then
            if(replay%edit%environment)then
                document%scene%lights%environment=imported%lights%environment
                document%scene%lights%asset=imported%lights%asset
                call move_panorama(imported%radiance,document%scene%radiance)
            end if
            if(replay%edit%lights==0)then
                call move_alloc(imported%lights%items,document%scene%lights%items)
            else
                document%scene%lights%items=[document%scene%lights%items,imported%lights%items]
            end if
        end if
        call append_merge_edit(document,replay%edit)
        message=replay%edit%operation//' redone'
        changed=.true.
    end subroutine redo_document_merge

    subroutine commit_document_deletion(document,patches,groups,meshes,error)
        type(studio_document_t), intent(inout) :: document
        integer, intent(in) :: patches(:,:),groups(:),meshes(:)
        character(:), allocatable, intent(out) :: error
        type(studio_deletion_edit) :: edit
        type(studio_mesh_restore) :: removal
        type(multipatch_draft), allocatable :: definitions(:)
        integer :: i
        logical :: saved

        edit%groups=groups
        if(size(groups)>0)then
            allocate(definitions(size(groups)))
            do i=1,size(groups)
                definitions(i)=document%multipatches%groups(groups(i))%definition
            end do
            if(.not.save_group_history(definitions,edit%definitions,document%project_directory))then
                error='Could not record the selected multipatches for Undo.'
                return
            end if
        end if
        call stage_document_mesh_removal(document,meshes,edit%meshes,removal,saved)
        if(.not.saved)then
            call release_deletion_edit(edit)
            error='Could not record the affected meshes for Undo.'
            return
        end if
        call document%patches%remove_many(patches,error)
        if(len(error)>0)then
            call release_deletion_edit(edit)
            return
        end if
        if(size(patches,2)>0)edit%patch_stamp=document%patches%undo_stamp()
        call erase_multipatch_definitions(document%multipatches,groups)
        if(size(meshes)>0)call apply_document_mesh_edit(document,removal)
        edit%stamp=next_patch_revision()
        call append_deletion_edit(document,edit)
        call clear_document_redo(document)
    end subroutine commit_document_deletion

    subroutine append_deletion_edit(document,edit)
        type(studio_document_t), intent(inout) :: document
        type(studio_deletion_edit), intent(inout) :: edit

        if(.not.allocated(document%deletion_history))allocate(document%deletion_history(0))
        document%deletion_history=[document%deletion_history,edit]
        edit=studio_deletion_edit()
    end subroutine append_deletion_edit

    subroutine release_deletion_edit(edit)
        type(studio_deletion_edit), intent(inout) :: edit

        call release_history_blob(edit%definitions)
        call release_document_mesh_edit(edit%meshes)
        edit=studio_deletion_edit()
    end subroutine release_deletion_edit

    integer(int64) function document_deletion_undo_stamp(document) result(stamp)
        type(studio_document_t), intent(in) :: document
        integer :: n

        stamp=0_int64
        if(.not.allocated(document%deletion_history))return
        n=size(document%deletion_history)
        if(n==0)return
        associate(edit=>document%deletion_history(n))
            if(edit%patch_stamp>0.and.document%patches%usable_undo_stamp(edit%patch_stamp)==0)return
            stamp=document%patches%usable_undo_stamp(edit%stamp)
        end associate
    end function document_deletion_undo_stamp

    subroutine undo_document_deletion(document,message,replay)
        type(studio_document_t), intent(inout) :: document
        character(:), allocatable, intent(out) :: message
        type(studio_deletion_replay), intent(out) :: replay
        type(studio_deletion_edit) :: edit
        type(studio_mesh_restore) :: staged
        type(multipatch_draft), allocatable :: definitions(:)
        integer :: n,rank
        logical :: saved

        message='Could not read the deletion history.'
        if(document_deletion_undo_stamp(document)==0_int64)return
        n=size(document%deletion_history)
        edit=document%deletion_history(n)
        if(edit%definitions%recorded())then
            if(.not.load_group_history(edit%definitions,definitions))return
            if(size(definitions)/=size(edit%groups))return
        end if
        if(allocated(edit%meshes%prior_ids))then
            call stage_document_mesh_edit(document,edit%meshes,staged,saved)
            if(.not.saved)return
        end if
        if(edit%patch_stamp>0)then
            if(document%patches%undo_stamp()/=edit%patch_stamp)return
            call document%patches%undo(rank,message,replay=replay%patches)
            if(len(message)>0.or.rank==0)return
        end if
        if(allocated(definitions))call insert_multipatch_definitions(document%multipatches,edit%groups,definitions,document%patches,document%meshes)
        if(allocated(edit%meshes%prior_ids))call apply_document_mesh_edit(document,staged)
        document%deletion_history=document%deletion_history(:n-1)
        replay%edit=edit
        message='Deleted objects restored'
    end subroutine undo_document_deletion

    subroutine redo_document_deletion(document,replay,changed,message)
        type(studio_document_t), intent(inout) :: document
        type(studio_deletion_replay), intent(inout) :: replay
        logical, intent(out) :: changed
        character(:), allocatable, intent(out) :: message
        type(studio_mesh_restore) :: staged
        type(studio_mesh_edit) :: removal
        logical :: saved

        changed=.false.
        message='Could not read the deletion history.'
        associate(edit=>replay%edit)
            if(allocated(edit%meshes%prior_ids))then
                removal%prior_ids=[integer::]
                removal%published_ids=edit%meshes%prior_ids
                call stage_document_mesh_edit(document,removal,staged,saved)
                if(.not.saved)return
            end if
            if(edit%patch_stamp>0)then
                call document%patches%redo(replay%patches,message)
                if(len(message)>0)return
            end if
            call erase_multipatch_definitions(document%multipatches,edit%groups)
            if(allocated(edit%meshes%prior_ids))call apply_document_mesh_edit(document,staged)
            call append_deletion_edit(document,edit)
        end associate
        changed=.true.
        message='Deletion redone'
    end subroutine redo_document_deletion

    integer function document_mesh_count(document) result(n)
        class(studio_document_t), intent(in) :: document
        n=0
        if(allocated(document%meshes))n=size(document%meshes)
    end function document_mesh_count

    subroutine append_document_mesh(document,mesh)
        class(studio_document_t), intent(inout) :: document
        type(studio_mesh_t), intent(inout) :: mesh
        type(studio_mesh_t), allocatable :: grown(:)
        integer :: i,n

        n=document%mesh_count()
        mesh%content_revision=next_patch_revision()
        mesh%identity=mesh%content_revision
        allocate(grown(n+1))
        do i=1,n
            call move_studio_mesh(document%meshes(i),grown(i))
        end do
        call move_studio_mesh(mesh,grown(n+1))
        call move_alloc(grown,document%meshes)
    end subroutine append_document_mesh

    subroutine remove_document_mesh(document,id)
        type(studio_document_t), intent(inout) :: document
        integer, intent(in) :: id
        type(studio_mesh_t), allocatable :: retained(:)
        integer :: i,j

        if(id<1.or.id>document%mesh_count())return
        allocate(retained(size(document%meshes)-1))
        j=0
        do i=1,size(document%meshes)
            if(i==id)cycle
            j=j+1
            call move_studio_mesh(document%meshes(i),retained(j))
        end do
        call move_alloc(retained,document%meshes)
        call reindex_mesh_fields(document)
    end subroutine remove_document_mesh

    ! Mesh slots can compact after a deletion. Content revisions travel with
    ! the surviving arrays, including when a history record restores a mesh.
    subroutine reindex_mesh_fields(document)
        type(studio_document_t), intent(inout) :: document
        integer :: i,j

        do i=1,document%fields%count()
            associate(entry=>document%fields%entries(i))
                if(.not.entry%target%is_mesh())cycle
                do j=1,document%mesh_count()
                    if(document%meshes(j)%content_revision/=entry%revision)cycle
                    entry%target%id=j
                    exit
                end do
            end associate
        end do
        associate(view=>document%field_view)
            if(view%mesh==0)return
            do j=1,document%mesh_count()
                if(document%meshes(j)%content_revision/=view%mesh_revision)cycle
                view%mesh=j
                if(view%target%is_mesh())view%target%id=j
                return
            end do
        end associate
    end subroutine

    subroutine record_document_mesh_edit(document,prior_ids,published_id,selection,saved)
        type(studio_document_t), intent(inout) :: document
        integer, intent(in) :: prior_ids(:),published_id,selection
        logical, intent(out), optional :: saved
        type(studio_mesh_edit) :: edit
        logical :: recorded

        call capture_document_mesh_edit(document,prior_ids,pack([published_id],[published_id>0]),edit,recorded)
        if(present(saved))saved=recorded
        if(.not.recorded)return
        edit%stamp=next_patch_revision()
        edit%selection=selection
        call push_mesh_edit(document,edit)
        call clear_document_redo(document)
    end subroutine record_document_mesh_edit

    ! A rebuild replaces the same slots. Automatic updates share the parent
    ! geometry stamp. An explicit Update is one independent mesh edit.
    subroutine record_mesh_updates(document,ids,parent,selection,saved)
        type(studio_document_t),intent(inout) :: document
        integer,intent(in) :: ids(:),selection
        integer(int64),intent(in) :: parent
        logical,intent(out) :: saved
        type(studio_mesh_edit) :: edit

        call capture_document_mesh_edit(document,ids,ids,edit,saved)
        if(.not.saved)return
        edit%stamp=parent
        if(parent==0)edit%stamp=next_patch_revision()
        edit%selection=selection
        call push_mesh_edit(document,edit)
        call clear_document_redo(document)
    end subroutine

    ! Stage both directions before touching geometry. If the geometry edit
    ! fails, neither stack nor any displayed mesh has changed.
    subroutine stage_linked_mesh_history(document,replay,forward,staged,inverse,ok)
        type(studio_document_t),intent(in) :: document
        type(studio_mesh_edit),intent(in) :: replay
        logical,intent(in) :: forward
        type(studio_mesh_restore),intent(out) :: staged
        type(studio_mesh_edit),intent(out) :: inverse
        logical,intent(out) :: ok

        if(forward)then
            call prepare(replay)
        else
            call prepare(document%mesh_history(document%mesh_undo_count))
        end if
    contains
        subroutine prepare(edit)
            type(studio_mesh_edit),intent(in) :: edit
            call stage_document_mesh_edit(document,edit,staged,ok)
            if(.not.ok)return
            call capture_document_mesh_edit(document,edit%published_ids,edit%prior_ids,inverse,ok)
            inverse%stamp=edit%stamp
        end subroutine
    end subroutine

    subroutine apply_linked_mesh_history(document,replay,forward,staged,inverse)
        type(studio_document_t),intent(inout) :: document
        type(studio_mesh_edit),intent(inout) :: replay,inverse
        logical,intent(in) :: forward
        type(studio_mesh_restore),intent(inout) :: staged

        call apply_document_mesh_edit(document,staged)
        if(forward)then
            call push_mesh_edit(document,inverse)
        else
            call release_document_mesh_edit(document%mesh_history(document%mesh_undo_count))
            document%mesh_undo_count=document%mesh_undo_count-1
            replay=inverse
        end if
    end subroutine

    subroutine push_mesh_edit(document,edit)
        type(studio_document_t), intent(inout) :: document
        type(studio_mesh_edit), intent(inout) :: edit
        type(studio_mesh_edit), allocatable :: grown(:)
        integer :: count,capacity

        count=document%mesh_undo_count
        capacity=0
        if(allocated(document%mesh_history))capacity=size(document%mesh_history)
        if(count==capacity)then
            allocate(grown(max(8,2*capacity)))
            if(count>0)grown(:count)=document%mesh_history(:count)
            call move_alloc(grown,document%mesh_history)
        end if
        document%mesh_undo_count=count+1
        document%mesh_history(count+1)=edit
        edit=studio_mesh_edit()
    end subroutine push_mesh_edit

    subroutine clear_document_mesh_history(document)
        type(studio_document_t), intent(inout) :: document
        integer :: i

        do i=1,document%mesh_undo_count
            call release_document_mesh_edit(document%mesh_history(i))
        end do
        if(allocated(document%mesh_history))deallocate(document%mesh_history)
        document%mesh_undo_count=0
    end subroutine clear_document_mesh_history

    subroutine release_document_mesh_edit(edit)
        type(studio_mesh_edit), intent(inout) :: edit

        call release_history_blob(edit%payload)
        edit=studio_mesh_edit()
    end subroutine release_document_mesh_edit

    subroutine capture_document_mesh_edit(document,prior_ids,published_ids,edit,saved)
        type(studio_document_t), intent(in) :: document
        integer, intent(in) :: prior_ids(:),published_ids(:)
        type(studio_mesh_edit), intent(out) :: edit
        logical, intent(out) :: saved
        integer :: unit,status,closed,i

        saved=.false.
        if(.not.valid_mesh_slots(prior_ids,document%mesh_count()))return
        edit%prior_ids=prior_ids
        edit%published_ids=published_ids
        if(size(prior_ids)==0)then
            saved=.true.
            return
        end if
        call create_history_blob(edit%payload,unit,status,document%project_directory)
        if(status/=0)return
        do i=1,size(prior_ids)
            call write_session_mesh(unit,document%meshes(prior_ids(i)),status)
            if(status/=0)exit
        end do
        close(unit,iostat=closed)
        saved=status==0.and.closed==0
        if(.not.saved)call release_document_mesh_edit(edit)
    end subroutine capture_document_mesh_edit

    subroutine stage_document_mesh_edit(document,edit,staged,saved)
        type(studio_document_t), intent(in) :: document
        type(studio_mesh_edit), intent(in) :: edit
        type(studio_mesh_restore), intent(out) :: staged
        logical, intent(out) :: saved
        integer :: unit,status,closed,i,mesh_count,retained,total,trailer_status
        character :: extra

        saved=.false.
        if(.not.allocated(edit%prior_ids).or..not.allocated(edit%published_ids))return
        mesh_count=document%mesh_count()
        if(.not.valid_mesh_slots(edit%published_ids,mesh_count))return
        retained=mesh_count-size(edit%published_ids)
        if(size(edit%prior_ids)>huge(total)-retained)return
        total=retained+size(edit%prior_ids)
        if(.not.valid_mesh_slots(edit%prior_ids,total))return
        allocate(staged%meshes(total),stat=status)
        if(status/=0)return
        allocate(staged%source_ids(retained),stat=status)
        if(status/=0)return
        allocate(staged%target_ids(retained),stat=status)
        if(status/=0)return
        call available_mesh_slots(mesh_count,edit%published_ids,staged%source_ids)
        call available_mesh_slots(total,edit%prior_ids,staged%target_ids)
        if(size(edit%prior_ids)==0)then
            saved=.true.
            return
        end if
        call open_history_blob(edit%payload,unit,status)
        if(status/=0)return
        do i=1,size(edit%prior_ids)
            call read_session_mesh(unit,staged%meshes(edit%prior_ids(i)),status)
            if(status/=0)exit
        end do
        if(status==0)then
            read(unit,iostat=trailer_status)extra
            status=merge(0,1,trailer_status==iostat_end)
        end if
        close(unit,iostat=closed)
        saved=status==0.and.closed==0
    end subroutine stage_document_mesh_edit

    subroutine apply_document_mesh_edit(document,staged)
        type(studio_document_t), intent(inout) :: document
        type(studio_mesh_restore), intent(inout) :: staged
        integer :: i

        do i=1,size(staged%source_ids)
            call move_studio_mesh(document%meshes(staged%source_ids(i)),staged%meshes(staged%target_ids(i)))
        end do
        call move_alloc(staged%meshes,document%meshes)
        call reindex_mesh_fields(document)
        call document%resample_field()
        document%mesh_generation=document%mesh_generation+1
    end subroutine apply_document_mesh_edit

    logical function valid_mesh_slots(slots,last) result(valid)
        integer, intent(in) :: slots(:),last
        integer :: i,previous

        valid=.false.
        previous=0
        do i=1,size(slots)
            if(slots(i)<=previous.or.slots(i)>last)return
            previous=slots(i)
        end do
        valid=.true.
    end function valid_mesh_slots

    subroutine available_mesh_slots(count,excluded,remaining)
        integer, intent(in) :: count,excluded(:)
        integer, intent(out) :: remaining(:)
        integer :: id,i,next

        next=1
        i=0
        do id=1,count
            if(next<=size(excluded))then
                if(id==excluded(next))then
                    next=next+1
                    cycle
                end if
            end if
            i=i+1
            remaining(i)=id
        end do
    end subroutine available_mesh_slots

    subroutine swap_document_mesh_edit(document,edit,inverse,changed,message)
        type(studio_document_t), intent(inout) :: document
        type(studio_mesh_edit), intent(in) :: edit
        type(studio_mesh_edit), intent(out) :: inverse
        logical, intent(out) :: changed
        character(:), allocatable, intent(out) :: message
        type(studio_mesh_restore) :: staged

        message='Could not read the mesh history.'
        call stage_document_mesh_edit(document,edit,staged,changed)
        if(.not.changed)return
        message='Could not write the mesh history.'
        call capture_document_mesh_edit(document,edit%published_ids,edit%prior_ids,inverse,changed)
        if(.not.changed)return
        inverse%stamp=edit%stamp
        inverse%selection=edit%selection
        call apply_document_mesh_edit(document,staged)
        message=''
    end subroutine swap_document_mesh_edit

    integer function document_mesh_source_group(document,id) result(group)
        class(studio_document_t), intent(in) :: document
        integer, intent(in) :: id
        integer :: i

        group=0
        if(id<1.or.id>document%mesh_count())return
        if(.not.allocated(document%meshes(id)%source_group))return
        ! A deletion can shift group indices. Validate the cached slot before
        ! falling back to the stable source name.
        i=document%meshes(id)%group
        if(i>0.and.i<=count_multipatches(document%multipatches))then
            if(document%multipatches%groups(i)%definition%name==document%meshes(id)%source_group)then
                group=i
                return
            end if
        end if
        do i=1,count_multipatches(document%multipatches)
            if(document%multipatches%groups(i)%definition%name/=document%meshes(id)%source_group)cycle
            group=i
            return
        end do
    end function document_mesh_source_group

    integer(int64) function document_mesh_undo_stamp(document) result(stamp)
        type(studio_document_t), intent(in) :: document

        stamp=0_int64
        if(document%mesh_undo_count==0)return
        stamp=document%patches%usable_undo_stamp(document%mesh_history(document%mesh_undo_count)%stamp)
    end function document_mesh_undo_stamp

    subroutine undo_document_mesh_edit(document,changed,selection,message,inverse)
        type(studio_document_t), intent(inout) :: document
        logical, intent(out) :: changed
        integer, intent(out) :: selection
        character(:), allocatable, intent(out) :: message
        type(studio_mesh_edit), intent(out), optional :: inverse
        type(studio_mesh_edit) :: edit
        type(studio_mesh_restore) :: staged
        integer :: index

        changed=.false.
        selection=0
        message=''
        if(document_mesh_undo_stamp(document)==0_int64)return
        index=document%mesh_undo_count
        edit=document%mesh_history(index)
        if(present(inverse))then
            call swap_document_mesh_edit(document,edit,inverse,changed,message)
            if(.not.changed)return
        else
            call stage_document_mesh_edit(document,edit,staged,changed)
            if(.not.changed)then
                message='Could not read the mesh history.'
                return
            end if
            call apply_document_mesh_edit(document,staged)
        end if

        selection=edit%selection
        if(size(edit%published_ids)==0)then
            message='Mesh deletion undone'
            if(selection==0)selection=edit%prior_ids(1)
        else if(size(edit%prior_ids)==0)then
            message='Mesh generation undone'
        else
            message='Remeshing undone'
        end if
        call release_document_mesh_edit(document%mesh_history(index))
        document%mesh_undo_count=index-1
    end subroutine undo_document_mesh_edit

    subroutine redo_document_mesh_edit(document,edit,changed,message)
        type(studio_document_t), intent(inout) :: document
        type(studio_mesh_edit), intent(inout) :: edit
        logical, intent(out) :: changed
        character(:), allocatable, intent(out) :: message
        type(studio_mesh_edit) :: inverse

        call swap_document_mesh_edit(document,edit,inverse,changed,message)
        if(.not.changed)return
        call push_mesh_edit(document,inverse)
        call release_document_mesh_edit(edit)
    end subroutine redo_document_mesh_edit

    subroutine remove_construction_mesh(document,stamp,id)
        type(studio_document_t), intent(inout) :: document
        integer(int64), intent(in) :: stamp
        integer, intent(out) :: id

        id=0

        if(stamp<=0.or..not.allocated(document%meshes))return
        id=findloc(document%meshes%construction_stamp,stamp,dim=1)
        call remove_document_mesh(document,id)
    end subroutine remove_construction_mesh

    logical function document_mesh_valid(document,id) result(valid)
        class(studio_document_t), intent(in) :: document
        integer, intent(in) :: id
        integer :: i,group

        valid=.false.
        if(id<1.or.id>document%mesh_count())return
        associate(mesh=>document%meshes(id))
            if(.not.allocated(mesh%parts).or..not.mesh%joins_current)return
            if(allocated(mesh%rule))then
                if(.not.mesh_rule_current(mesh%rule,document%patches%design,document%model_unit))return
            end if
            if(mesh%group>0)then
                group=document%mesh_source(id)
                if(group==0)return
                associate(source=>document%multipatches%groups(group))
                    if(.not.source%validation%valid.or.source%definition%kind/=mesh%kind)return
                    if(size(source%definition%members)/=size(mesh%parts))return
                    if(any(source%definition%members/=mesh%parts%variant))return
                end associate
            end if
            do i=1,size(mesh%parts)
                if(document%patches%patch_revision(mesh%kind,mesh%parts(i)%variant,mesh=.true.)/=mesh%parts(i)%revision)return
            end do
        end associate
        valid=.true.
    end function document_mesh_valid

end module forcad_studio_document
