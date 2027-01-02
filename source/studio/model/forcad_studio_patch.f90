module forcad_studio_patch
    use, intrinsic :: iso_c_binding, only: c_double
    use, intrinsic :: iso_fortran_env, only: int64
    use fordebug, only: debug
    use forcad_core, only: rk, transform_t => transform
    use forcad_studio_core_transforms, only: studio_native_patch, native_patch_kind
    use forcad_studio_core_data, only: native_knot_axis
    use forcad_studio_core_codec, only: native_patch_data
    use forcad_studio_core_evaluation, only: studio_native_problem
    use forcad_studio_units, only: unitless
    use forcad_studio_dimensions, only: studio_design_t,dimension_edit,apply_design_change, &
        replay_design_change,store_design_change,store_design_branch
    use forcad_studio_coordinate_frames, only: frame_collection
    use forcad_studio_history_storage, only: release_history_blob, empty_history_blob, history_blob

    implicit none(type, external)
    private
    public :: single_patch_info, single_patch_axis, single_patch_scene, single_patch_plot, single_patch_controls
    public :: studio_patch_catalog, studio_patch_replay, scene_transform_step
    public :: studio_native_problem, studio_native_patch, native_patch_kind
    public :: next_patch_revision, sample_basis_plot, control_snap_tolerance

    integer, parameter, public :: scene_rotate=1, scene_translate=2, scene_scale=3

    type :: scene_transform_step
        integer :: op=0, axis=0
        real(c_double) :: value=0.0_c_double
        integer :: unit=unitless
    end type scene_transform_step

    type :: single_patch_info
        logical :: valid=.false.
        integer :: dimension=0, degree(3)=0, controls(3)=0
        real(c_double) :: bounds(2,3)=0.0_c_double, parameters(3)=0.0_c_double
        real(c_double) :: point(3)=0.0_c_double, jacobian(3,3)=0.0_c_double
        real(c_double) :: cell(2,3)=0.0_c_double, support(2,3)=0.0_c_double
        real(c_double), allocatable :: knots(:)
        character(:), allocatable :: name
        type(debug), allocatable :: diagnostic
    end type single_patch_info

    type :: single_patch_axis
        real(c_double), allocatable :: knots(:)
    end type single_patch_axis

    type, public :: patch_projection
        real(c_double) :: position(3)=0, parameters(3)=0, distance=0
        integer :: face=0
    end type patch_projection

    type, public :: patch_inspection
        logical :: wrap(3)=.false.
        integer :: coordinate_count=0
        logical :: valid=.false.
        integer :: degree(3)=0, control_counts(3)=1, knot_counts(3)=0
        real(c_double) :: bounds(2,3)=0.0_c_double
        type(single_patch_axis) :: axes(3)
        integer(int64) :: control_count=0_int64
        real(rk), allocatable :: points(:,:),weights(:)
    end type patch_inspection

    type :: single_patch_scene
        logical :: valid=.false.
        integer :: dimension=0, variant=0, degree(3)=0, sample_counts(3)=1, control_counts(3)=1
        real(c_double) :: bounds(2,3)=0.0_c_double, world_bounds(3,2)=0.0_c_double
        ! Coordinate rows, with the first parameter direction varying fastest.
        real(c_double), allocatable :: points(:,:), controls(:,:)
        type(single_patch_axis) :: axes(3)=single_patch_axis()
        type(debug), allocatable :: diagnostic
    end type single_patch_scene

    type :: single_patch_plot
        logical :: valid=.false.
        real(c_double), allocatable :: parameters(:), values(:,:)
    end type single_patch_plot

    type :: single_patch_controls
        logical :: valid=.false.
        integer :: dimension=0, counts(3)=1
        real(c_double), allocatable :: points(:,:), weights(:)
        character(:), allocatable :: name
    end type single_patch_controls

    integer, parameter :: tensor_intervals=16,curve_intervals=80
    public :: reference_grid_counts, geometry_reader
    integer, parameter :: plot_samples=curve_intervals+1

    abstract interface
        subroutine geometry_reader(owner,revision)
            import int64
            implicit none(type,external)
            class(*), intent(in) :: owner
            integer(int64), intent(in) :: revision
        end subroutine
    end interface

    type :: patch_entry
        class(*), allocatable :: geometry
        character(:), allocatable :: name
        integer :: dimension=0, patch_id=0, degree(3)=0, controls(3)=1
        integer :: resolution(3)=0
        integer(int64) :: revision=0_int64, mesh_revision=0_int64
        logical :: removed=.false.
        real(rk) :: bounds(2,3)=0.0_rk
        type(native_knot_axis) :: axes(3)=native_knot_axis()
    end type patch_entry
    ! ForCAD Studio takes query copies on the GUI thread so native diagnostics and
    ! sample caches stay local to each operation.
    integer, parameter :: builtin_samples=2
    type :: patch_catalog
        type(patch_entry), allocatable :: entries(:)
    end type patch_catalog
    type :: patch_edit
        type(history_blob) :: dimensions=empty_history_blob
        integer(int64) :: prior_design=0
        integer :: kind=0, axis=0, created_patch_id=0, previous_selection=0
        integer :: multipatch_id=0
        integer(int64) :: stamp=0_int64
        character(:), allocatable :: operation
        integer :: batch_counts(3)=-1, batch_selection(3)=0
        integer, allocatable :: targets(:,:),prior_appearance(:,:)
        logical :: select_restored=.false.
        type(history_blob) :: before=empty_history_blob
    end type patch_edit

    type :: studio_patch_replay
        private
        type(patch_edit) :: edit
        type(history_blob) :: after=empty_history_blob
        integer, allocatable :: targets(:,:)
        integer :: counts(3)=0,selection(3)=0
    contains
        procedure :: release => replay_release
    end type studio_patch_replay

    type :: studio_patch_catalog
        private
        class(studio_design_t),allocatable,public :: design
        type(patch_catalog) :: catalogs(3)
        integer :: selection(3)=builtin_samples
        type(patch_edit), allocatable :: undo_history(:)
        character(:), allocatable :: history_project
        integer :: undo_count=0
        integer(int64) :: undo_floor=0_int64, template_revision=0_int64
    contains
        procedure :: initialize => catalog_initialize
        procedure :: allocate_entries => catalog_allocate_entries
        procedure :: move_to => catalog_move_to
        procedure :: stage => catalog_stage
        procedure :: is_staged => catalog_is_staged
        procedure :: install => catalog_install
        procedure :: patch_resolution => catalog_patch_resolution
        procedure :: set_active => catalog_set_active
        procedure :: active_id => catalog_active_id
        procedure :: patch_count => catalog_patch_count
        procedure :: patch_available => catalog_patch_available
        procedure :: patch_name => catalog_patch_name
        procedure :: patch_revision => catalog_patch_revision

        procedure :: add => catalog_add
        procedure :: rename => catalog_rename
        procedure :: remove => catalog_remove
        procedure :: remove_many => catalog_remove_many
        procedure, private :: catalog_publish, publish_geometry
        generic :: publish => catalog_publish, publish_geometry
        procedure :: copy_geometry => catalog_copy_geometry
        procedure :: geometry => catalog_geometry
        procedure :: visit_geometry => catalog_visit_geometry
        procedure :: analysis => catalog_analysis
        procedure :: sample_field => catalog_sample_field
        procedure :: snapshot => catalog_snapshot

        procedure :: read_info => catalog_read_info
        procedure :: read_scene => catalog_read_scene
        procedure :: read_plot => catalog_read_plot
        procedure :: read_slice => catalog_read_slice
        procedure :: read_controls => catalog_read_controls
        procedure :: inspect => catalog_inspect
        procedure :: read_bounds => catalog_read_bounds
        procedure :: project => catalog_project

        procedure :: commit_controls => catalog_commit_controls
        procedure :: commit_knot => catalog_commit_knot
        procedure :: stage_knot => catalog_stage_knot
        procedure :: refinement_limits => catalog_refinement_limits
        procedure :: commit_interval => catalog_commit_interval
        procedure :: commit_knot_values => catalog_commit_knot_values
        procedure :: stage_knot_values => catalog_stage_knot_values
        procedure :: split => catalog_split
        procedure :: extract => catalog_extract
        procedure :: reverse => catalog_reverse
        procedure :: transform => catalog_transform
        procedure :: transform_scene => catalog_transform_scene
        procedure :: stage_refinement => catalog_stage_refinement
        procedure :: commit_edits => catalog_commit_edits

        procedure :: history_path => catalog_history_path
        procedure :: can_undo => catalog_can_undo
        procedure :: undo_stamp => catalog_undo_stamp
        procedure :: usable_undo_stamp => catalog_usable_undo_stamp
        procedure :: discard_undo_through => catalog_discard_undo_through
        procedure :: undo => catalog_undo
        procedure :: redo => catalog_redo
        procedure :: clear_history => catalog_clear_history
        procedure :: undo_targets => catalog_undo_targets
        procedure :: set_history_project
        procedure :: bind_dimensions,record_dimensions,detach_feature,import_dimensions,bind_appearance
        procedure :: linked_feature, live_outputs
    end type studio_patch_catalog

    ! Revisions must be unique across open projects and newly installed catalogs.
    integer(int64) :: revision_clock=0_int64

    interface
        module subroutine catalog_initialize(catalog)
            implicit none(type, external)
            class(studio_patch_catalog), intent(inout) :: catalog
        end subroutine catalog_initialize

        module subroutine catalog_allocate_entries(staged,counts,selection,status)
            implicit none(type, external)
            ! The project reader owns initialization of the fresh catalog.
            class(studio_patch_catalog), intent(inout) :: staged
            integer, intent(in) :: counts(3),selection(3)
            integer, intent(out) :: status
        end subroutine catalog_allocate_entries

        module subroutine catalog_move_to(source,destination)
            implicit none(type, external)
            class(studio_patch_catalog), intent(inout) :: source
            type(studio_patch_catalog), intent(out) :: destination
        end subroutine catalog_move_to

        module subroutine catalog_stage(staged,kind,variant,name,geometry,resolution,error,sampled)
            implicit none(type, external)
            class(studio_patch_catalog), intent(inout) :: staged
            integer, intent(in) :: kind,variant,resolution(3)
            character(*), intent(in) :: name
            class(*), allocatable, intent(inout) :: geometry
            character(:), allocatable, intent(out) :: error
            type(single_patch_scene), optional, intent(out) :: sampled
        end subroutine catalog_stage

        module logical function catalog_is_staged(staged,kind,variant) result(available)
            implicit none(type, external)
            class(studio_patch_catalog), intent(in) :: staged
            integer, intent(in) :: kind,variant
        end function catalog_is_staged

        module subroutine catalog_install(catalog,staged)
            implicit none(type, external)
            class(studio_patch_catalog), intent(inout) :: catalog
            type(studio_patch_catalog), intent(inout) :: staged
        end subroutine catalog_install

        module function catalog_patch_resolution(catalog,kind,variant) result(resolution)
            implicit none(type, external)
            class(studio_patch_catalog), intent(in) :: catalog
            integer, intent(in) :: kind,variant
            integer :: resolution(3)
        end function catalog_patch_resolution

        module subroutine catalog_set_active(catalog,kind,patch_id)
            implicit none(type, external)
            class(studio_patch_catalog), intent(inout) :: catalog
            integer, intent(in) :: kind,patch_id
        end subroutine catalog_set_active

        module pure integer function catalog_patch_count(catalog,kind) result(number)
            implicit none(type, external)
            class(studio_patch_catalog), intent(in) :: catalog
            integer, intent(in) :: kind
        end function catalog_patch_count

        module pure logical function catalog_patch_available(catalog,kind,variant) result(available)
            implicit none(type, external)
            class(studio_patch_catalog), intent(in) :: catalog
            integer, intent(in) :: kind,variant
        end function catalog_patch_available

        module integer(int64) function catalog_patch_revision(catalog,kind,variant,mesh) result(revision)
            implicit none(type, external)
            class(studio_patch_catalog), intent(in) :: catalog
            integer, intent(in) :: kind,variant
            logical, intent(in), optional :: mesh
        end function catalog_patch_revision

        module function catalog_patch_name(catalog,kind,variant) result(name)
            implicit none(type, external)
            class(studio_patch_catalog), intent(in) :: catalog
            integer, intent(in) :: kind,variant
            character(:), allocatable :: name
        end function catalog_patch_name

        module subroutine catalog_rename(catalog,kind,variant,name,error)
            implicit none(type, external)
            class(studio_patch_catalog), intent(inout) :: catalog
            integer, intent(in) :: kind,variant
            character(*), intent(in) :: name
            character(:), allocatable, intent(out) :: error
        end subroutine catalog_rename

        module subroutine catalog_remove(catalog,kind,variant,error)
            implicit none(type, external)
            class(studio_patch_catalog), intent(inout) :: catalog
            integer, intent(in) :: kind,variant
            character(:), allocatable, intent(out) :: error
        end subroutine catalog_remove

        module subroutine catalog_remove_many(catalog,targets,error)
            implicit none(type, external)
            class(studio_patch_catalog), intent(inout) :: catalog
            integer, intent(in) :: targets(:,:)
            character(:), allocatable, intent(out) :: error
        end subroutine catalog_remove_many

        module subroutine catalog_add(catalog,kind,source_variant,name,variant,error,offset)
            implicit none(type, external)
            class(studio_patch_catalog), intent(inout) :: catalog
            integer, intent(in) :: kind,source_variant
            character(*), intent(in) :: name
            integer, intent(out) :: variant
            character(:), allocatable, intent(out) :: error
            real(c_double), intent(in), optional :: offset(3)
        end subroutine catalog_add

        module subroutine publish_geometry(catalog,geometry,name,kind,variant,error)
            implicit none(type, external)
            class(studio_patch_catalog), intent(inout) :: catalog
            class(*), intent(in) :: geometry
            character(*), intent(in) :: name
            integer, intent(out) :: kind,variant
            character(:), allocatable, intent(out) :: error
        end subroutine publish_geometry

        module subroutine catalog_publish(catalog,geometries,names,kind,variant,error,record,resolutions,operation,replace_ids)
            implicit none(type, external)
            class(studio_patch_catalog), intent(inout) :: catalog
            type(studio_native_patch), intent(in) :: geometries(:)
            character(*), intent(in) :: names(:)
            integer, intent(out) :: kind,variant
            character(:), allocatable, intent(out) :: error
            integer, intent(in),optional :: replace_ids(:)
            logical, intent(in), optional :: record
            integer,intent(in),optional :: resolutions(:,:)
            character(*),intent(in),optional :: operation
        end subroutine catalog_publish

        module function available_patch_name(requested,batch,catalog) result(name)
            implicit none(type, external)
            character(*), intent(in) :: requested
            type(patch_entry), intent(in) :: batch(:)
            type(studio_patch_catalog), intent(in) :: catalog
            character(:), allocatable :: name
        end function available_patch_name

        module logical function resolve_patch_snapshot(kind,patch,patch_id,catalog) result(valid)
            implicit none(type, external)
            integer,intent(in)::kind
            type(patch_entry),intent(out)::patch
            integer,intent(in),optional::patch_id
            type(studio_patch_catalog), intent(in) :: catalog
        end function resolve_patch_snapshot

        module logical function read_catalog_patch(kind,variant,patch,catalog) result(valid)
            implicit none(type, external)
            integer, intent(in) :: kind,variant
            type(patch_entry), intent(out) :: patch
            type(studio_patch_catalog), intent(in) :: catalog
        end function read_catalog_patch

        module subroutine store_patch_template(patch,catalog)
            implicit none(type, external)
            type(patch_entry), intent(in) :: patch
            type(studio_patch_catalog), intent(inout) :: catalog
        end subroutine store_patch_template

        module subroutine catalog_copy_geometry(catalog,kind,variant,geometry)
            implicit none(type, external)
            class(studio_patch_catalog), intent(in) :: catalog
            integer, intent(in) :: kind,variant
            class(*), allocatable, intent(out) :: geometry
        end subroutine catalog_copy_geometry

        module subroutine lookup_patch(catalog,kind,variant,fallback,entry)
            implicit none(type,external)
            class(studio_patch_catalog), target, intent(in) :: catalog
            integer, intent(in) :: kind,variant
            type(patch_entry), target, intent(out) :: fallback
            type(patch_entry), pointer, intent(out) :: entry
        end subroutine

        module subroutine catalog_analysis(catalog,kind,variant,data)
            use forcad_core, only: analysis_data
            implicit none(type,external)
            class(studio_patch_catalog), target, intent(in) :: catalog
            integer, intent(in) :: kind,variant
            type(analysis_data), intent(out) :: data
        end subroutine

        module subroutine catalog_sample_field(catalog,kind,variant,data,id,samples,values,ok)
            use forcad_core, only: analysis_data
            implicit none(type,external)
            class(studio_patch_catalog), intent(in) :: catalog
            integer, intent(in) :: kind,variant,id,samples(:)
            type(analysis_data), intent(in) :: data
            real(rk), intent(out) :: values(:,:)
            logical, intent(out) :: ok
        end subroutine

        module logical function catalog_geometry(catalog,kind,variant,value) result(ok)
            implicit none(type, external)
            class(studio_patch_catalog), target, intent(in) :: catalog
            integer, intent(in) :: kind,variant
            class(*), intent(out) :: value
        end function catalog_geometry

        module logical function catalog_snapshot(catalog,kind,variant,data) result(ok)
            implicit none(type, external)
            class(studio_patch_catalog), intent(in) :: catalog
            integer, intent(in) :: kind,variant
            type(native_patch_data), intent(out) :: data
        end function catalog_snapshot

        module logical function refresh_patch_metadata(patch) result(valid)
            implicit none(type, external)
            type(patch_entry), intent(inout) :: patch
        end function refresh_patch_metadata

    end interface

    interface
        module subroutine catalog_read_info(catalog,kind,normalized,axis,info,patch_id)
            implicit none(type, external)
            class(studio_patch_catalog), intent(in) :: catalog
            integer, intent(in) :: kind,axis
            real(c_double), intent(in) :: normalized(3)
            type(single_patch_info), intent(out) :: info
            integer, intent(in), optional :: patch_id
        end subroutine catalog_read_info

        module subroutine catalog_read_scene(catalog,kind,scene,variant)
            implicit none(type, external)
            class(studio_patch_catalog), intent(in) :: catalog
            integer, intent(in) :: kind
            type(single_patch_scene), intent(out) :: scene
            integer, intent(in), optional :: variant
        end subroutine catalog_read_scene

        module subroutine catalog_read_plot(catalog,kind,normalized,axis,derivative,plot,patch_id)
            implicit none(type, external)
            class(studio_patch_catalog), intent(in) :: catalog
            integer, intent(in) :: kind,axis
            real(c_double), intent(in) :: normalized(3)
            logical, intent(in) :: derivative
            type(single_patch_plot), intent(out) :: plot
            integer, intent(in), optional :: patch_id
        end subroutine catalog_read_plot

        module subroutine sample_basis_plot(geometry,parameters,axis,bounds,controls,derivative,plot)
            implicit none(type, external)
            class(*),intent(inout) :: geometry
            real(rk),intent(in) :: parameters(3),bounds(2)
            integer,intent(in) :: axis,controls(3)
            logical,intent(in) :: derivative
            type(single_patch_plot),intent(out) :: plot
        end subroutine sample_basis_plot

        module subroutine catalog_read_slice(catalog,normalized,scene,points,direction)
            implicit none(type, external)
            class(studio_patch_catalog), intent(in) :: catalog
            real(c_double), intent(in) :: normalized(3)
            type(single_patch_scene), intent(in) :: scene
            real(c_double), allocatable, intent(out) :: points(:,:)
            integer, intent(in) :: direction
        end subroutine catalog_read_slice

        module subroutine catalog_read_controls(catalog,kind,controls,variant)
            implicit none(type, external)
            class(studio_patch_catalog), intent(in) :: catalog
            integer, intent(in) :: kind
            type(single_patch_controls), intent(out) :: controls
            integer, intent(in), optional :: variant
        end subroutine catalog_read_controls

        module logical function can_sample_patch(candidate,scene) result(valid)
            implicit none(type, external)
            type(patch_entry), intent(in) :: candidate
            type(single_patch_scene), optional, intent(out) :: scene
        end function can_sample_patch

    end interface

    interface
        module subroutine catalog_commit_controls(catalog,kind,controls,changed,error,patch_id,diagnostic)
            implicit none(type, external)
            class(studio_patch_catalog), intent(inout) :: catalog
            integer, intent(in) :: kind
            type(single_patch_controls), intent(in) :: controls
            logical, intent(out) :: changed
            character(:), allocatable, intent(out) :: error
            integer, intent(in), optional :: patch_id
            type(debug), optional, intent(out) :: diagnostic
        end subroutine catalog_commit_controls

        module subroutine catalog_commit_knot(catalog,kind,axis,knot,repeats,remove,accepted,error,patch_id,diagnostic,tolerance,error_bound)
            implicit none(type, external)
            class(studio_patch_catalog), intent(inout) :: catalog
            type(debug), optional, intent(out) :: diagnostic
            integer, intent(in) :: kind,axis,repeats
            real(c_double), intent(in) :: knot
            logical, intent(in) :: remove
            integer, intent(out) :: accepted
            character(:), allocatable, intent(out) :: error
            integer, intent(in), optional :: patch_id
            real(rk),optional,intent(in) :: tolerance
            real(rk),optional,intent(out) :: error_bound
        end subroutine catalog_commit_knot

        module subroutine catalog_stage_knot(catalog,kind,axis,knot,repeats,remove,accepted,patch,error,patch_id,diagnostic,tolerance,error_bound)
            implicit none(type, external)
            class(studio_patch_catalog), intent(in) :: catalog
            type(debug), optional, intent(out) :: diagnostic
            integer, intent(in) :: kind,axis,repeats
            real(c_double), intent(in) :: knot
            logical, intent(in) :: remove
            type(studio_native_patch),intent(out) :: patch
            integer, intent(out) :: accepted
            character(:), allocatable, intent(out) :: error
            integer, intent(in), optional :: patch_id
            real(rk),optional,intent(in) :: tolerance
            real(rk),optional,intent(out) :: error_bound
        end subroutine catalog_stage_knot

        module subroutine catalog_refinement_limits(catalog,kind,axis,max_divisions,max_steps,patch_id)
            implicit none(type, external)
            class(studio_patch_catalog), intent(in) :: catalog
            integer, intent(in) :: kind,axis
            integer, intent(out), optional :: max_divisions,max_steps
            integer, intent(in), optional :: patch_id
        end subroutine catalog_refinement_limits

        module subroutine catalog_commit_interval(catalog,kind,axis,lower,upper,changed,error,patch_id,diagnostic)
            implicit none(type, external)
            class(studio_patch_catalog), intent(inout) :: catalog
            type(debug), optional, intent(out) :: diagnostic
            integer, intent(in) :: kind,axis
            real(c_double), intent(in) :: lower,upper
            logical, intent(out) :: changed
            character(:), allocatable, intent(out) :: error
            integer, intent(in), optional :: patch_id
        end subroutine catalog_commit_interval

        module subroutine catalog_commit_knot_values(catalog,kind,axis,knots,changed,error,patch_id,diagnostic)
            implicit none(type, external)
            class(studio_patch_catalog), intent(inout) :: catalog
            type(debug), optional, intent(out) :: diagnostic
            integer, intent(in) :: kind,axis
            real(c_double), intent(in) :: knots(:)
            logical, intent(out) :: changed
            character(:), allocatable, intent(out) :: error
            integer, intent(in), optional :: patch_id
        end subroutine catalog_commit_knot_values

        module subroutine catalog_stage_knot_values(catalog,kind,axis,knots,patch,error,patch_id,diagnostic)
            implicit none(type, external)
            class(studio_patch_catalog), intent(in) :: catalog
            type(debug), optional, intent(out) :: diagnostic
            integer, intent(in) :: kind,axis
            real(c_double), intent(in) :: knots(:)
            type(studio_native_patch), intent(out) :: patch
            character(:), allocatable, intent(out) :: error
            integer, intent(in), optional :: patch_id
        end subroutine catalog_stage_knot_values

        module subroutine catalog_split(catalog,kind,axis,value,created,error,patch_id,diagnostic)
            implicit none(type, external)
            class(studio_patch_catalog), intent(inout) :: catalog
            type(debug), optional, intent(out) :: diagnostic
            integer,intent(in) :: kind,axis
            real(c_double),intent(in) :: value
            integer,intent(out) :: created
            character(:),allocatable,intent(out) :: error
            integer, intent(in), optional :: patch_id
        end subroutine catalog_split

        module subroutine catalog_extract(catalog,kind,axis,lower,upper,created,error,patch_id,diagnostic)
            implicit none(type, external)
            class(studio_patch_catalog), intent(inout) :: catalog
            type(debug), optional, intent(out) :: diagnostic
            integer,intent(in) :: kind,axis
            real(c_double),intent(in) :: lower,upper
            integer,intent(out) :: created
            character(:),allocatable,intent(out) :: error
            integer, intent(in), optional :: patch_id
        end subroutine catalog_extract

        module subroutine catalog_reverse(catalog,kind,axis,changed,error,patch_id)
            implicit none(type, external)
            class(studio_patch_catalog), intent(inout) :: catalog
            integer,intent(in) :: kind,axis
            logical,intent(out) :: changed
            character(:),allocatable,intent(out) :: error
            integer, intent(in), optional :: patch_id
        end subroutine catalog_reverse

    end interface

    interface
        module subroutine catalog_transform(catalog,kind,variants,transform,changed,error,native_model,multipatch_id,diagnostic)
            implicit none(type, external)
            class(studio_patch_catalog), intent(inout) :: catalog
            integer, intent(in) :: kind,variants(:)
            type(transform_t), intent(in) :: transform
            logical, intent(out) :: changed
            character(:), allocatable, intent(out) :: error
            class(*), intent(in), optional :: native_model
            integer, intent(in), optional :: multipatch_id
            type(debug), optional, intent(out) :: diagnostic
        end subroutine catalog_transform

        module subroutine catalog_project(catalog,kind,id,face,query,projection,error,vertex,normalized,include_interior,diagnostic,edge)
            implicit none(type, external)
            class(studio_patch_catalog), intent(inout) :: catalog
            integer, intent(in) :: kind,id,face
            real(c_double), intent(in) :: query(3)
            type(patch_projection), intent(out) :: projection
            character(:), allocatable, intent(out) :: error
            integer, optional, intent(in) :: vertex
            logical, optional, intent(in) :: include_interior
            real(c_double), optional, intent(in) :: normalized(3)
            type(debug), optional, intent(out) :: diagnostic
            integer, optional, intent(in) :: edge
        end subroutine catalog_project

        module subroutine catalog_inspect(catalog,kind,id,data,knot_offset,knot_limit,control_offset,control_limit)
            implicit none(type, external)
            class(studio_patch_catalog), intent(in) :: catalog
            integer, intent(in) :: kind,id,knot_offset,knot_limit,control_offset,control_limit
            type(patch_inspection), intent(out) :: data
        end subroutine catalog_inspect

        module logical function catalog_read_bounds(catalog,kind,variant,bounds) result(valid)
            implicit none(type, external)
            class(studio_patch_catalog), intent(in) :: catalog
            integer, intent(in) :: kind,variant
            real(rk), intent(out) :: bounds(2,3)
        end function catalog_read_bounds

        module subroutine catalog_stage_refinement(catalog,kind,variant,directions,steps,staged,error,knot_values,mapped,diagnostic, &
                                                     divisions,tolerance,accepted,error_bound)
            implicit none(type, external)
            class(studio_patch_catalog), intent(in) :: catalog
            type(debug), optional, intent(out) :: diagnostic
            integer, intent(in) :: kind,variant,steps
            logical, intent(in) :: directions(3),mapped(3)
            integer, optional, intent(in) :: divisions
            real(rk), optional, intent(in) :: tolerance
            integer, optional, intent(out) :: accepted
            real(rk), optional, intent(out) :: error_bound
            type(studio_native_patch), intent(out) :: staged
            character(:), allocatable, intent(out) :: error
            real(rk), intent(inout), optional :: knot_values(3)
        end subroutine catalog_stage_refinement

        module subroutine catalog_commit_edits(catalog,kind,variants,patches,multipatch_id,changed,error,operation,preserve_mesh)
            implicit none(type, external)
            class(studio_patch_catalog), intent(inout) :: catalog
            integer, intent(in) :: kind,variants(:),multipatch_id
            type(studio_native_patch), intent(inout) :: patches(:)
            logical, intent(out) :: changed
            character(:), allocatable, intent(out) :: error
            character(*), intent(in) :: operation
            logical, intent(in), optional :: preserve_mesh
        end subroutine catalog_commit_edits

        module subroutine catalog_transform_scene(catalog,targets,steps,model_unit,changed,error,frame,world_pivot,diagnostic)
            use forcad_core, only: frame_t => frame
            implicit none(type, external)
            class(studio_patch_catalog), intent(inout) :: catalog
            integer, intent(in) :: targets(:,:),model_unit
            type(scene_transform_step), intent(in) :: steps(:)
            real(c_double),optional,intent(in) :: world_pivot(3)
            type(frame_t), optional,intent(in) :: frame
            logical, intent(out) :: changed
            character(:), allocatable, intent(out) :: error
            type(debug), optional, intent(out) :: diagnostic
        end subroutine catalog_transform_scene

    end interface

    interface
        module subroutine advance_patch_revision(patch,mesh_revision)
            implicit none(type, external)
            type(patch_entry), intent(inout) :: patch
            integer(int64), intent(in), optional :: mesh_revision
        end subroutine advance_patch_revision

        module logical function catalog_can_undo(catalog)
            implicit none(type, external)
            class(studio_patch_catalog), intent(in) :: catalog
        end function catalog_can_undo

        module integer(int64) function catalog_undo_stamp(catalog) result(stamp)
            implicit none(type, external)
            class(studio_patch_catalog), intent(in) :: catalog
        end function catalog_undo_stamp

        module integer(int64) function catalog_usable_undo_stamp(catalog,stamp) result(usable)
            implicit none(type, external)
            class(studio_patch_catalog), intent(in) :: catalog
            integer(int64), intent(in) :: stamp
        end function catalog_usable_undo_stamp

        module subroutine catalog_discard_undo_through(catalog,stamp)
            implicit none(type, external)
            class(studio_patch_catalog), intent(inout) :: catalog
            integer(int64), intent(in) :: stamp
        end subroutine catalog_discard_undo_through

        module subroutine catalog_undo(catalog,kind,error,operation,axis,multipatch_id,replay,frames)
            implicit none(type, external)
            class(studio_patch_catalog), intent(inout) :: catalog
            integer, intent(out) :: kind
            character(:), allocatable, intent(out) :: error
            character(:), allocatable, optional, intent(out) :: operation
            integer, optional, intent(out) :: axis,multipatch_id
            type(studio_patch_replay), intent(out), optional :: replay
            type(frame_collection),optional,intent(inout) :: frames
        end subroutine catalog_undo

        module subroutine catalog_redo(catalog,replay,error,frames)
            implicit none(type, external)
            class(studio_patch_catalog), intent(inout) :: catalog
            type(studio_patch_replay), intent(inout) :: replay
            character(:), allocatable, intent(out) :: error
            type(frame_collection),optional,intent(inout) :: frames
        end subroutine catalog_redo

        module subroutine replay_release(replay)
            implicit none(type, external)
            class(studio_patch_replay), intent(inout) :: replay
        end subroutine replay_release

        module subroutine catalog_clear_history(catalog)
            implicit none(type, external)
            class(studio_patch_catalog), intent(inout) :: catalog
        end subroutine catalog_clear_history

        module subroutine catalog_undo_targets(catalog,targets,prior_appearance)
            implicit none(type, external)
            class(studio_patch_catalog), intent(in) :: catalog
            integer, allocatable, intent(out) :: targets(:,:)
            integer, allocatable, optional, intent(out) :: prior_appearance(:,:)
        end subroutine catalog_undo_targets

        module subroutine record_undo(edit,catalog,error,previous)
            implicit none(type, external)
            type(patch_edit), intent(in) :: edit
            type(studio_patch_catalog), intent(inout) :: catalog
            character(:), allocatable, intent(out) :: error
            type(patch_entry), intent(in), optional :: previous
        end subroutine record_undo

        module subroutine prepare_patch_set_undo(edit,catalog,targets,stored,error)
            implicit none(type, external)
            type(patch_edit), intent(in) :: edit
            type(studio_patch_catalog), intent(in) :: catalog
            integer, intent(in) :: targets(:,:)
            type(patch_edit), intent(out) :: stored
            character(:), allocatable, intent(out) :: error
        end subroutine prepare_patch_set_undo

        module subroutine prepare_patch_snapshot_undo(edit,entries,targets,stored,error,catalog)
            implicit none(type, external)
            type(patch_edit), intent(in) :: edit
            type(studio_patch_catalog), intent(in) :: catalog
            type(patch_entry), intent(in) :: entries(:)
            integer, intent(in) :: targets(:,:)
            type(patch_edit), intent(out) :: stored
            character(:), allocatable, intent(out) :: error
        end subroutine prepare_patch_snapshot_undo

        module subroutine move_patch_entry(source,destination)
            implicit none(type, external)
            type(patch_entry), intent(inout) :: source
            type(patch_entry), intent(out) :: destination
        end subroutine move_patch_entry

        module subroutine append_patch_undo(catalog,edit)
            implicit none(type, external)
            type(studio_patch_catalog), intent(inout) :: catalog
            type(patch_edit), intent(inout) :: edit
        end subroutine append_patch_undo

        module subroutine release_patch_undo(edit)
            implicit none(type, external)
            type(patch_edit), intent(inout) :: edit
        end subroutine release_patch_undo

    end interface

contains

    logical function catalog_visit_geometry(catalog,kind,variant,reader) result(ok)
        implicit none(type,external)
        class(studio_patch_catalog), target, intent(in) :: catalog
        integer, intent(in) :: kind,variant
        procedure(geometry_reader) :: reader
        type(patch_entry), target :: fallback
        type(patch_entry), pointer :: entry

        call lookup_patch(catalog,kind,variant,fallback,entry)
        ok=associated(entry)
        if(ok)call reader(entry%geometry,catalog%patch_revision(kind,variant))
    end function

    ! Reference grid for stable hit testing and for respecting explicit sampling
    ! requests. The resident display grid can use fewer points on straight axes.
    pure function reference_grid_counts(rank,resolution) result(counts)
        integer,intent(in) :: rank,resolution(3)
        integer :: counts(3)
        counts=1
        counts(:rank)=tensor_intervals+1
        if(rank==1)counts(1)=curve_intervals+1
        where(resolution(:rank)>=2)counts(:rank)=resolution(:rank)
    end function

    pure real(c_double) function control_snap_tolerance(origin,target) result(tolerance)
        real(c_double),intent(in) :: origin(3),target(3)
        real(c_double) :: magnitude,half_span
        magnitude=max(maxval(abs(origin)),maxval(abs(target)))
        half_span=maxval(abs(0.5_c_double*target-0.5_c_double*origin))
        tolerance=max(4*spacing(magnitude),64*epsilon(magnitude)*half_span)
    end function control_snap_tolerance

    integer function catalog_active_id(catalog,kind) result(patch_id)
        class(studio_patch_catalog), intent(in) :: catalog
        integer, intent(in) :: kind

        patch_id=0
        if (kind<1.or.kind>size(catalog%selection)) return
        patch_id=catalog%selection(kind)
    end function catalog_active_id

    integer(int64) function next_patch_revision() result(revision)
        implicit none(type, external)
        revision_clock=revision_clock+1_int64
        revision=revision_clock
    end function next_patch_revision

    ! Refuse to overwrite a patch that has since been directly edited,
    ! deleted or replaced. Renames and display changes preserve the link.
    integer function feature_handle(catalog,kind,variant) result(id)
        class(studio_patch_catalog),intent(in) :: catalog
        integer,intent(in) :: kind,variant
        id=0
        if(.not.allocated(catalog%design))return
        associate(d=>catalog%design)
            if(.not.allocated(d%handles))return
            if(kind<1.or.kind>3.or.variant<1.or.variant>size(d%handles,2))return
            id=d%handles(kind,variant)
            if(id==0)return
            if(id>d%model%feature_count())then
                id=0
                return
            end if
            associate(link=>d%links(id))
                if(link%kind/=kind.or.link%variant/=variant.or.link%frozen)id=0
            end associate
        end associate
    end function

    integer function linked_feature(catalog,kind,variant) result(id)
        class(studio_patch_catalog),intent(in) :: catalog
        integer,intent(in) :: kind,variant
        integer :: parent
        logical,allocatable :: current(:)
        id=feature_handle(catalog,kind,variant)
        parent=id
        do while(parent>0)
            associate(link=>catalog%design%links(parent))
                if(link%frozen)exit
                if(link%variant>0)then
                    if(link%stamp/=catalog%patch_revision(link%kind,link%variant,mesh=.true.))then
                        id=0
                        return
                    end if
                end if
                if(link%multiple)then
                    call current_features(catalog,parent,current)
                    if(.not.current(parent))id=0
                    return
                end if
                parent=link%source
            end associate
        end do
    end function

    ! Identify current outputs in definition order. A profile precedes its
    ! consumers, so a stale branch can be skipped in one pass on large projects.
    subroutine live_outputs(catalog,roots)
        class(studio_patch_catalog),intent(in) :: catalog
        integer,allocatable,intent(out) :: roots(:)
        logical,allocatable :: current(:)
        integer :: i,n

        n=0
        if(allocated(catalog%design))n=catalog%design%model%feature_count()
        if(n==0)then
            allocate(roots(0))
            return
        end if
        call current_features(catalog,n,current)
        associate(links=>catalog%design%links)
            roots=pack([(i,i=1,n)],current.and.links(:n)%variant>0.and..not.links(:n)%frozen)
        end associate
    end subroutine

    subroutine current_features(catalog,n,current)
        use forcad_core,only: feature
        class(studio_patch_catalog),intent(in) :: catalog
        integer,intent(in) :: n
        logical,allocatable,intent(out) :: current(:)
        type(feature) :: definition
        integer,allocatable :: operands(:)
        integer :: i
        allocate(current(n),source=.false.)
        associate(links=>catalog%design%links)
            do i=1,n
                associate(b=>links(i))
                    if(b%kind<1)cycle
                    if(b%frozen.or.b%variant==0)then
                        current(i)=.true.
                        if(b%frozen)cycle
                    else
                        if(feature_handle(catalog,b%kind,b%variant)/=i)cycle
                        current(i)=b%stamp==catalog%patch_revision(b%kind,b%variant,mesh=.true.)
                    end if
                    if(b%multiple)then
                        call catalog%design%model%feature(i,definition)
                        operands=definition%sources()
                        current(i)=current(i).and.all(current(operands))
                    else if(b%source>0)then
                        current(i)=current(i).and.current(b%source)
                    end if
                end associate
            end do
        end associate
    end subroutine

    ! A topology change can also move an existing patch's face assignments.
    subroutine bind_appearance(catalog,values)
        class(studio_patch_catalog),intent(inout) :: catalog
        integer,intent(in) :: values(:,:)

        catalog%undo_history(catalog%undo_count)%prior_appearance=values
    end subroutine bind_appearance

    subroutine bind_dimensions(catalog,edit,blob)
        class(studio_patch_catalog),intent(inout) :: catalog
        type(dimension_edit),intent(in) :: edit
        type(history_blob),intent(in) :: blob
        associate(top=>catalog%undo_history(catalog%undo_count))
            top%dimensions=blob
            top%prior_design=catalog%design%state
            catalog%design%state=top%stamp
        end associate
        call sync_dimension_stamps(catalog,edit)
    end subroutine

    subroutine sync_dimension_stamps(catalog,edit)
        class(studio_patch_catalog),intent(inout) :: catalog
        type(dimension_edit),intent(in) :: edit
        integer :: i,n,capacity
        integer,allocatable :: handles(:,:)
        if(edit%freeze.or.size(edit%outputs)==0)return
        associate(d=>catalog%design)
            n=maxval(d%links(edit%outputs)%variant)
            capacity=0
            if(allocated(d%handles))capacity=size(d%handles,2)
            if(n>capacity)then
                allocate(handles(3,max(n,2*capacity,16)),source=0)
                if(capacity>0)handles(:,:capacity)=d%handles
                call move_alloc(handles,d%handles)
            end if
            do i=1,size(edit%outputs)
                associate(link=>d%links(edit%outputs(i)))
                    d%handles(link%kind,link%variant)=edit%outputs(i)
                    link%stamp=catalog%patch_revision(link%kind,link%variant,mesh=.true.)
                end associate
            end do
        end associate
    end subroutine

    subroutine record_dimensions(catalog,edit,blob,error)
        class(studio_patch_catalog),intent(inout) :: catalog
        type(dimension_edit),intent(in) :: edit
        type(history_blob),intent(in) :: blob
        character(:),allocatable,intent(out) :: error
        call record_undo(patch_edit(operation='dimension'),catalog,error)
        if(len(error)==0)call catalog%bind_dimensions(edit,blob)
    end subroutine

    subroutine detach_feature(catalog,kind,variant,error)
        class(studio_patch_catalog),intent(inout) :: catalog
        integer,intent(in) :: kind,variant
        character(:),allocatable,intent(out) :: error
        type(dimension_edit) :: edit
        type(history_blob) :: blob
        integer :: id
        error='Choose a linked feature.'
        id=catalog%linked_feature(kind,variant)
        if(id==0)return
        edit%freeze=.true.
        edit%outputs=[id]
        call store_design_change(edit,catalog%history_path(),blob,error)
        if(len(error)>0)return
        call apply_design_change(catalog%design,edit,.true.,error)
        if(len(error)>0)then
            call release_history_blob(blob)
            return
        end if
        call catalog%record_dimensions(edit,blob,error)
    end subroutine

    ! Validate the whole deletion set before changing either graph or catalog.
    subroutine freeze_removed(catalog,targets,stored,error)
        type(studio_patch_catalog),intent(inout) :: catalog
        integer,intent(in) :: targets(:,:)
        type(patch_edit),intent(inout) :: stored
        character(:),allocatable,intent(out) :: error
        type(dimension_edit) :: edit
        integer,allocatable :: ids(:),users(:)
        logical,allocatable :: selected(:)
        integer :: id,i,j,n
        integer,allocatable :: instances(:)
        error=''
        if(.not.allocated(catalog%design))return
        ids=[(feature_handle(catalog,targets(1,i),targets(2,i)),i=1,size(targets,2))]
        if(all(ids==0))return
        associate(d=>catalog%design)
            allocate(selected(d%model%feature_count()),source=.false.)
            n=0
            do i=1,size(ids)
                id=ids(i)
                if(id==0)cycle
                if(selected(id))cycle
                selected(id)=.true.
                n=n+1
                ids(n)=id
            end do
            do i=1,n
                call d%model%dependencies(d%model%name(ids(i)),users=users)
                do j=1,size(users)
                    if(selected(users(j)))cycle
                    if(d%links(users(j))%pattern)then
                        ! A private pattern has no selectable geometry itself.
                        call d%model%dependencies(d%model%name(users(j)),users=instances)
                        if(all(selected(instances)))cycle
                    end if
                    error='This profile drives other geometry. Detach the dependent feature or delete both together.'
                    return
                end do
            end do
            edit%freeze=.true.
            edit%outputs=ids(:n)
            call store_design_change(edit,catalog%history_path(),stored%dimensions,error)
            if(len(error)>0)return
            call apply_design_change(d,edit,.true.,error)
            if(len(error)>0)return
            stored%prior_design=d%state
            stored%stamp=next_patch_revision()
            d%state=stored%stamp
        end associate
    end subroutine

    subroutine import_dimensions(catalog,source,patch_ids,units,error)
        class(studio_patch_catalog),intent(inout) :: catalog
        type(studio_patch_catalog),intent(in) :: source
        integer,intent(in) :: patch_ids(:,:),units
        character(:),allocatable,intent(out) :: error
        type(dimension_edit) :: edit
        type(history_blob) :: blob
        integer,allocatable :: roots(:),variants(:)
        integer :: i,k,n,id,keep
        error=''
        if(.not.allocated(source%design))return
        if(source%design%unit/=units)return
        keep=0
        if(allocated(catalog%design))then
            keep=catalog%design%model%feature_count()
            if(keep>0.and.catalog%design%unit/=units)return
        end if
        allocate(roots(count(patch_ids>0)),variants(count(patch_ids>0)))
        n=0
        do k=1,3
            do i=1,size(patch_ids,1)
                if(patch_ids(i,k)==0)cycle
                id=source%linked_feature(k,i)
                if(id==0)cycle
                n=n+1
                roots(n)=id
                variants(n)=patch_ids(i,k)
            end do
        end do
        if(n==0)return
        call store_design_branch(source%design,roots(:n),variants(:n),keep,catalog%history_path(),blob,error)
        if(len(error)>0)return
        if(.not.allocated(catalog%design))allocate(studio_design_t::catalog%design)
        call replay_design_change(catalog%design,blob,.true.,edit,error)
        if(len(error)>0)then
            call release_history_blob(blob)
            return
        end if
        call catalog%bind_dimensions(edit,blob)
    end subroutine

    subroutine set_history_project(catalog,project)
        class(studio_patch_catalog), intent(inout) :: catalog
        character(*), intent(in), optional :: project

        if(allocated(catalog%history_project))deallocate(catalog%history_project)
        if(present(project))then
            if(len_trim(project)>0)catalog%history_project=project
        end if
    end subroutine set_history_project

    function catalog_history_path(catalog) result(project)
        class(studio_patch_catalog), intent(in) :: catalog
        character(:), allocatable :: project

        project=''
        if(allocated(catalog%history_project))project=catalog%history_project
    end function catalog_history_path

end module forcad_studio_patch
