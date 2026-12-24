module studio_single_patch
    use, intrinsic :: iso_c_binding, only: c_double
    use, intrinsic :: iso_fortran_env, only: int64
    use fordebug, only: debug
    use studio_forcad, only: rk, affine_transform_t, studio_native_patch, native_patch_kind, native_knot_axis, studio_native_problem
    use studio_units, only: unitless
    use studio_dimensions, only: studio_design_t,dimension_edit,apply_design_change, &
        replay_design_change,store_design_change,store_design_branch
    use studio_coordinate_frames, only: frame_collection
    use studio_history_storage, only: release_history_blob
    use studio_history_storage, only: empty_history_blob,history_blob
    implicit none(type, external)
    private
    public :: single_patch_info, read_single_patch
    public :: single_patch_axis, single_patch_scene, single_patch_plot
    public :: read_single_patch_scene, read_single_patch_plot, read_single_patch_slice, sample_basis_plot
    public :: studio_native_problem
    public :: single_patch_controls, read_single_patch_controls, commit_single_patch_controls
    public :: commit_single_patch_knot, stage_single_patch_knot
    public :: single_patch_refinement_limits
    public :: commit_single_patch_interval, commit_single_patch_knot_values, stage_single_patch_knot_values
    public :: commit_single_patch_split, commit_single_patch_extract, commit_single_patch_reverse
    public :: set_active_patch, active_patch_id
    public :: single_patch_count, single_patch_name, add_single_patch, single_patch_available
    public :: rename_single_patch, remove_single_patch, remove_single_patches
    public :: single_patch_can_undo, undo_single_patch, single_patch_undo_stamp
    public :: studio_patch_replay, redo_single_patch, release_patch_replay, clear_patch_history, get_patch_undo_targets
    public :: usable_undo_stamp, discard_undo_through
    public :: single_patch_revision, single_patch_mesh_revision, next_patch_revision, copy_single_patch_geometry
    public :: studio_native_patch, publish_native_patches, native_patch_kind, commit_patch_transform
    public :: commit_scene_transforms, scene_transform_step, commit_native_patch_edits
    public :: read_patch_inspection, project_single_patch, control_snap_tolerance
    public :: read_single_patch_bounds, stage_native_patch_refinement

    integer, parameter, public :: scene_rotate=1, scene_translate=2, scene_scale=3

    type :: scene_transform_step
        integer :: op=0, axis=0
        real(c_double) :: value=0.0_c_double
        integer :: unit=unitless
    end type scene_transform_step

    public :: studio_patch_catalog,allocate_studio_patch_catalog,stage_studio_patch,studio_patch_is_staged,move_studio_patch_catalog
    public :: initialize_studio_patch_catalog,install_studio_patch_catalog,studio_patch_resolution,patch_history_project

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
    public :: reference_grid_counts
    integer, parameter :: plot_samples=curve_intervals+1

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
        procedure :: patch_count => catalog_patch_count
        procedure :: patch_available => catalog_patch_available
        procedure :: patch_revision => catalog_patch_revision
        procedure :: patch_name => catalog_patch_name
        procedure :: set_history_project
        procedure :: bind_dimensions,record_dimensions,detach_feature,import_dimensions,bind_appearance
        procedure :: linked_feature, live_outputs
    end type studio_patch_catalog

    type(studio_patch_catalog) :: default_catalog
    integer(int64) :: revision_clock=0_int64

    interface
        module subroutine initialize_studio_patch_catalog(catalog)
            implicit none(type, external)
            type(studio_patch_catalog), intent(inout) :: catalog
        end subroutine initialize_studio_patch_catalog

        module subroutine allocate_studio_patch_catalog(staged,counts,selection,status)
            implicit none(type, external)
            type(studio_patch_catalog), intent(out) :: staged
            integer, intent(in) :: counts(3),selection(3)
            integer, intent(out) :: status
        end subroutine allocate_studio_patch_catalog

        module subroutine move_studio_patch_catalog(source,destination)
            implicit none(type, external)
            type(studio_patch_catalog), intent(inout) :: source
            type(studio_patch_catalog), intent(out) :: destination
        end subroutine move_studio_patch_catalog

        module subroutine stage_studio_patch(staged,kind,variant,name,geometry,resolution,error,sampled)
            implicit none(type, external)
            type(studio_patch_catalog), intent(inout) :: staged
            integer, intent(in) :: kind,variant,resolution(3)
            character(*), intent(in) :: name
            class(*), allocatable, intent(inout) :: geometry
            character(:), allocatable, intent(out) :: error
            type(single_patch_scene), optional, intent(out) :: sampled
        end subroutine stage_studio_patch

        module logical function studio_patch_is_staged(staged,kind,variant) result(available)
            implicit none(type, external)
            type(studio_patch_catalog), intent(in) :: staged
            integer, intent(in) :: kind,variant
        end function studio_patch_is_staged

        module subroutine install_studio_patch_catalog(staged,catalog)
            implicit none(type, external)
            type(studio_patch_catalog), intent(inout) :: staged
            type(studio_patch_catalog), intent(inout), optional :: catalog
        end subroutine install_studio_patch_catalog

        module function studio_patch_resolution(kind,variant,catalog) result(resolution)
            implicit none(type, external)
            integer, intent(in) :: kind,variant
            type(studio_patch_catalog), intent(in), optional :: catalog
            integer :: resolution(3)
        end function studio_patch_resolution

        module subroutine set_active_patch(kind,patch_id,catalog)
            implicit none(type, external)
            integer, intent(in) :: kind,patch_id
            type(studio_patch_catalog), intent(inout), optional :: catalog
        end subroutine set_active_patch

        module pure integer function single_patch_count(kind,catalog) result(number)
            implicit none(type, external)
            integer, intent(in) :: kind
            type(studio_patch_catalog), intent(in), optional :: catalog
        end function single_patch_count

        module pure integer function catalog_patch_count(catalog,kind) result(number)
            implicit none(type, external)
            class(studio_patch_catalog), intent(in) :: catalog
            integer, intent(in) :: kind
        end function catalog_patch_count

        module pure logical function single_patch_available(kind,variant,catalog) result(available)
            implicit none(type, external)
            integer, intent(in) :: kind,variant
            type(studio_patch_catalog), intent(in), optional :: catalog
        end function single_patch_available

        module pure logical function catalog_patch_available(catalog,kind,variant) result(available)
            implicit none(type, external)
            class(studio_patch_catalog), intent(in) :: catalog
            integer, intent(in) :: kind,variant
        end function catalog_patch_available

        module integer(int64) function single_patch_revision(kind,variant,catalog) result(revision)
            implicit none(type, external)
            integer, intent(in) :: kind,variant
            type(studio_patch_catalog), intent(in), optional :: catalog
        end function single_patch_revision

        module integer(int64) function single_patch_mesh_revision(kind,variant,catalog) result(revision)
            implicit none(type, external)
            integer, intent(in) :: kind,variant
            type(studio_patch_catalog), intent(in), optional :: catalog
        end function single_patch_mesh_revision

        module integer(int64) function catalog_patch_revision(catalog,kind,variant,mesh) result(revision)
            implicit none(type, external)
            class(studio_patch_catalog), intent(in) :: catalog
            integer, intent(in) :: kind,variant
            logical, intent(in), optional :: mesh
        end function catalog_patch_revision

        module function single_patch_name(kind,variant,catalog) result(name)
            implicit none(type, external)
            integer, intent(in) :: kind,variant
            type(studio_patch_catalog), intent(in), optional :: catalog
            character(:), allocatable :: name
        end function single_patch_name

        module function catalog_patch_name(catalog,kind,variant) result(name)
            implicit none(type, external)
            class(studio_patch_catalog), intent(in) :: catalog
            integer, intent(in) :: kind,variant
            character(:), allocatable :: name
        end function catalog_patch_name

        module subroutine rename_single_patch(kind,variant,name,error,catalog)
            implicit none(type, external)
            integer, intent(in) :: kind,variant
            character(*), intent(in) :: name
            character(:), allocatable, intent(out) :: error
            type(studio_patch_catalog), intent(inout), optional :: catalog
        end subroutine rename_single_patch

        module subroutine remove_single_patch(kind,variant,error,catalog)
            implicit none(type, external)
            integer, intent(in) :: kind,variant
            character(:), allocatable, intent(out) :: error
            type(studio_patch_catalog), intent(inout), optional :: catalog
        end subroutine remove_single_patch

        module subroutine remove_single_patches(targets,error,catalog)
            implicit none(type, external)
            integer, intent(in) :: targets(:,:)
            character(:), allocatable, intent(out) :: error
            type(studio_patch_catalog), intent(inout) :: catalog
        end subroutine remove_single_patches

        module subroutine add_single_patch(kind,source_variant,name,variant,error,offset,catalog)
            implicit none(type, external)
            integer, intent(in) :: kind,source_variant
            character(*), intent(in) :: name
            integer, intent(out) :: variant
            character(:), allocatable, intent(out) :: error
            real(c_double), intent(in), optional :: offset(3)
            type(studio_patch_catalog), intent(inout), optional :: catalog
        end subroutine add_single_patch

        module subroutine publish_native_patches(geometries,names,kind,variant,error,record,resolutions,operation,catalog,replace_ids)
            implicit none(type, external)
            type(studio_native_patch), intent(in) :: geometries(:)
            character(*), intent(in) :: names(:)
            integer, intent(out) :: kind,variant
            character(:), allocatable, intent(out) :: error
            integer, intent(in),optional :: replace_ids(:)
            logical, intent(in), optional :: record
            integer,intent(in),optional :: resolutions(:,:)
            character(*),intent(in),optional :: operation
            type(studio_patch_catalog), intent(inout), optional :: catalog
        end subroutine publish_native_patches

        module function available_patch_name(requested,batch,catalog) result(name)
            implicit none(type, external)
            character(*), intent(in) :: requested
            type(patch_entry), intent(in) :: batch(:)
            type(studio_patch_catalog), intent(in), optional :: catalog
            character(:), allocatable :: name
        end function available_patch_name

        module logical function resolve_patch_snapshot(kind,patch,patch_id,catalog) result(valid)
            implicit none(type, external)
            integer,intent(in)::kind
            type(patch_entry),intent(out)::patch
            integer,intent(in),optional::patch_id
            type(studio_patch_catalog), intent(in), optional :: catalog
        end function resolve_patch_snapshot

        module logical function copy_patch_snapshot(kind,variant,patch,catalog) result(valid)
            implicit none(type, external)
            integer, intent(in) :: kind,variant
            type(patch_entry), intent(out) :: patch
            type(studio_patch_catalog), intent(in), optional :: catalog
        end function copy_patch_snapshot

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

        module subroutine copy_single_patch_geometry(kind,variant,geometry,catalog)
            implicit none(type, external)
            integer, intent(in) :: kind,variant
            class(*), allocatable, intent(out) :: geometry
            type(studio_patch_catalog), intent(in), optional :: catalog
        end subroutine copy_single_patch_geometry

        module logical function refresh_patch_metadata(patch) result(valid)
            implicit none(type, external)
            type(patch_entry), intent(inout) :: patch
        end function refresh_patch_metadata

    end interface

    interface
        module subroutine read_single_patch(kind,normalized,axis,info,patch_id,catalog)
            implicit none(type, external)
            integer, intent(in) :: kind,axis
            real(c_double), intent(in) :: normalized(3)
            type(single_patch_info), intent(out) :: info
            integer, intent(in), optional :: patch_id
            type(studio_patch_catalog), intent(in), optional :: catalog
        end subroutine read_single_patch

        module subroutine read_single_patch_scene(kind,scene,variant,catalog)
            implicit none(type, external)
            integer, intent(in) :: kind
            type(single_patch_scene), intent(out) :: scene
            integer, intent(in), optional :: variant
            type(studio_patch_catalog), intent(in), optional :: catalog
        end subroutine read_single_patch_scene

        module subroutine read_single_patch_plot(kind,normalized,axis,derivative,plot,patch_id,catalog)
            implicit none(type, external)
            integer, intent(in) :: kind,axis
            real(c_double), intent(in) :: normalized(3)
            logical, intent(in) :: derivative
            type(single_patch_plot), intent(out) :: plot
            integer, intent(in), optional :: patch_id
            type(studio_patch_catalog), intent(in), optional :: catalog
        end subroutine read_single_patch_plot

        module subroutine sample_basis_plot(geometry,parameters,axis,bounds,controls,derivative,plot)
            implicit none(type, external)
            class(*),intent(inout) :: geometry
            real(rk),intent(in) :: parameters(3),bounds(2)
            integer,intent(in) :: axis,controls(3)
            logical,intent(in) :: derivative
            type(single_patch_plot),intent(out) :: plot
        end subroutine sample_basis_plot

        module subroutine read_single_patch_slice(normalized,scene,points,catalog)
            implicit none(type, external)
            real(c_double), intent(in) :: normalized(3)
            type(single_patch_scene), intent(in) :: scene
            real(c_double), allocatable, intent(out) :: points(:,:)
            type(studio_patch_catalog), intent(in), optional :: catalog
        end subroutine read_single_patch_slice

        module subroutine read_single_patch_controls(kind,controls,variant,catalog)
            implicit none(type, external)
            integer, intent(in) :: kind
            type(single_patch_controls), intent(out) :: controls
            integer, intent(in), optional :: variant
            type(studio_patch_catalog), intent(in), optional :: catalog
        end subroutine read_single_patch_controls

        module logical function can_sample_patch(candidate,scene) result(valid)
            implicit none(type, external)
            type(patch_entry), intent(in) :: candidate
            type(single_patch_scene), optional, intent(out) :: scene
        end function can_sample_patch

    end interface

    interface
        module subroutine commit_single_patch_controls(kind,controls,changed,error,catalog,patch_id,diagnostic)
            implicit none(type, external)
            integer, intent(in) :: kind
            type(single_patch_controls), intent(in) :: controls
            logical, intent(out) :: changed
            character(:), allocatable, intent(out) :: error
            type(studio_patch_catalog), intent(inout), optional :: catalog
            integer, intent(in), optional :: patch_id
            type(debug), optional, intent(out) :: diagnostic
        end subroutine commit_single_patch_controls

        module subroutine commit_single_patch_knot(kind,axis,knot,repeats,remove,accepted,error,catalog,patch_id,diagnostic)
            implicit none(type, external)
            type(debug), optional, intent(out) :: diagnostic
            integer, intent(in) :: kind,axis,repeats
            real(c_double), intent(in) :: knot
            logical, intent(in) :: remove
            integer, intent(out) :: accepted
            character(:), allocatable, intent(out) :: error
            type(studio_patch_catalog), intent(inout), optional :: catalog
            integer, intent(in), optional :: patch_id
        end subroutine commit_single_patch_knot

        module subroutine stage_single_patch_knot(kind,axis,knot,repeats,remove,accepted,patch,error,catalog,patch_id,diagnostic)
            implicit none(type, external)
            type(debug), optional, intent(out) :: diagnostic
            integer, intent(in) :: kind,axis,repeats
            real(c_double), intent(in) :: knot
            logical, intent(in) :: remove
            type(studio_native_patch),intent(out) :: patch
            integer, intent(out) :: accepted
            character(:), allocatable, intent(out) :: error
            type(studio_patch_catalog), intent(in), optional :: catalog
            integer, intent(in), optional :: patch_id
        end subroutine stage_single_patch_knot

        module subroutine single_patch_refinement_limits(kind,axis,max_divisions,max_steps,catalog,patch_id)
            implicit none(type, external)
            integer, intent(in) :: kind,axis
            integer, intent(out), optional :: max_divisions,max_steps
            type(studio_patch_catalog), intent(in), optional :: catalog
            integer, intent(in), optional :: patch_id
        end subroutine single_patch_refinement_limits

        module subroutine commit_single_patch_interval(kind,axis,lower,upper,changed,error,catalog,patch_id,diagnostic)
            implicit none(type, external)
            type(debug), optional, intent(out) :: diagnostic
            integer, intent(in) :: kind,axis
            real(c_double), intent(in) :: lower,upper
            logical, intent(out) :: changed
            character(:), allocatable, intent(out) :: error
            type(studio_patch_catalog), intent(inout), optional :: catalog
            integer, intent(in), optional :: patch_id
        end subroutine commit_single_patch_interval

        module subroutine commit_single_patch_knot_values(kind,axis,knots,changed,error,catalog,patch_id,diagnostic)
            implicit none(type, external)
            type(debug), optional, intent(out) :: diagnostic
            integer, intent(in) :: kind,axis
            real(c_double), intent(in) :: knots(:)
            logical, intent(out) :: changed
            character(:), allocatable, intent(out) :: error
            type(studio_patch_catalog), intent(inout), optional :: catalog
            integer, intent(in), optional :: patch_id
        end subroutine commit_single_patch_knot_values

        module subroutine stage_single_patch_knot_values(kind,axis,knots,patch,error,catalog,patch_id,diagnostic)
            implicit none(type, external)
            type(debug), optional, intent(out) :: diagnostic
            integer, intent(in) :: kind,axis
            real(c_double), intent(in) :: knots(:)
            type(studio_native_patch), intent(out) :: patch
            character(:), allocatable, intent(out) :: error
            type(studio_patch_catalog), intent(in), optional :: catalog
            integer, intent(in), optional :: patch_id
        end subroutine stage_single_patch_knot_values

        module subroutine commit_single_patch_split(kind,axis,value,created,error,catalog,patch_id,diagnostic)
            implicit none(type, external)
            type(debug), optional, intent(out) :: diagnostic
            integer,intent(in) :: kind,axis
            real(c_double),intent(in) :: value
            integer,intent(out) :: created
            character(:),allocatable,intent(out) :: error
            type(studio_patch_catalog), intent(inout), optional :: catalog
            integer, intent(in), optional :: patch_id
        end subroutine commit_single_patch_split

        module subroutine commit_single_patch_extract(kind,axis,lower,upper,created,error,catalog,patch_id,diagnostic)
            implicit none(type, external)
            type(debug), optional, intent(out) :: diagnostic
            integer,intent(in) :: kind,axis
            real(c_double),intent(in) :: lower,upper
            integer,intent(out) :: created
            character(:),allocatable,intent(out) :: error
            type(studio_patch_catalog), intent(inout), optional :: catalog
            integer, intent(in), optional :: patch_id
        end subroutine commit_single_patch_extract

        module subroutine commit_single_patch_reverse(kind,axis,changed,error,catalog,patch_id)
            implicit none(type, external)
            integer,intent(in) :: kind,axis
            logical,intent(out) :: changed
            character(:),allocatable,intent(out) :: error
            type(studio_patch_catalog), intent(inout), optional :: catalog
            integer, intent(in), optional :: patch_id
        end subroutine commit_single_patch_reverse

    end interface

    interface
        module subroutine commit_patch_transform(kind,variants,transform,changed,error,native_model,multipatch_id,catalog,diagnostic)
            implicit none(type, external)
            integer, intent(in) :: kind,variants(:)
            type(affine_transform_t), intent(in) :: transform
            logical, intent(out) :: changed
            character(:), allocatable, intent(out) :: error
            class(*), intent(in), optional :: native_model
            integer, intent(in), optional :: multipatch_id
            type(studio_patch_catalog), intent(inout), optional :: catalog
            type(debug), optional, intent(out) :: diagnostic
        end subroutine commit_patch_transform

        module subroutine project_single_patch(kind,id,face,query,catalog,projection,error,vertex,normalized,include_interior,diagnostic)
            implicit none(type, external)
            integer, intent(in) :: kind,id,face
            real(c_double), intent(in) :: query(3)
            type(studio_patch_catalog), intent(inout) :: catalog
            type(patch_projection), intent(out) :: projection
            character(:), allocatable, intent(out) :: error
            integer, optional, intent(in) :: vertex
            logical, optional, intent(in) :: include_interior
            real(c_double), optional, intent(in) :: normalized(3)
            type(debug), optional, intent(out) :: diagnostic
        end subroutine project_single_patch

        module subroutine read_patch_inspection(kind,id,catalog,data,knot_offset,knot_limit,control_offset,control_limit)
            implicit none(type, external)
            integer, intent(in) :: kind,id,knot_offset,knot_limit,control_offset,control_limit
            type(studio_patch_catalog), intent(in) :: catalog
            type(patch_inspection), intent(out) :: data
        end subroutine read_patch_inspection

        module logical function read_single_patch_bounds(kind,variant,catalog,bounds) result(valid)
            implicit none(type, external)
            integer, intent(in) :: kind,variant
            type(studio_patch_catalog), intent(in) :: catalog
            real(rk), intent(out) :: bounds(2,3)
        end function read_single_patch_bounds

        module subroutine stage_native_patch_refinement(kind,variant,directions,steps,catalog,staged,error,knot_values,mapped,diagnostic, &
                                                     divisions,tolerance,accepted,error_bound)
            implicit none(type, external)
            type(debug), optional, intent(out) :: diagnostic
            integer, intent(in) :: kind,variant,steps
            logical, intent(in) :: directions(3),mapped(3)
            integer, optional, intent(in) :: divisions
            real(rk), optional, intent(in) :: tolerance
            integer, optional, intent(out) :: accepted
            real(rk), optional, intent(out) :: error_bound
            type(studio_patch_catalog), intent(in) :: catalog
            type(studio_native_patch), intent(out) :: staged
            character(:), allocatable, intent(out) :: error
            real(rk), intent(inout), optional :: knot_values(3)
        end subroutine stage_native_patch_refinement

        module subroutine commit_native_patch_edits(kind,variants,patches,multipatch_id,changed,error,catalog,operation,preserve_mesh)
            implicit none(type, external)
            integer, intent(in) :: kind,variants(:),multipatch_id
            type(studio_native_patch), intent(inout) :: patches(:)
            logical, intent(out) :: changed
            character(:), allocatable, intent(out) :: error
            type(studio_patch_catalog), intent(inout) :: catalog
            character(*), intent(in) :: operation
            logical, intent(in), optional :: preserve_mesh
        end subroutine commit_native_patch_edits

        module subroutine commit_scene_transforms(targets,steps,model_unit,changed,error,catalog,frame,world_pivot,diagnostic)
            use forcad, only: coordinate_frame
            implicit none(type, external)
            integer, intent(in) :: targets(:,:),model_unit
            type(scene_transform_step), intent(in) :: steps(:)
            real(c_double),optional,intent(in) :: world_pivot(3)
            type(coordinate_frame), optional,intent(in) :: frame
            logical, intent(out) :: changed
            character(:), allocatable, intent(out) :: error
            type(studio_patch_catalog), intent(inout), optional :: catalog
            type(debug), optional, intent(out) :: diagnostic
        end subroutine commit_scene_transforms

    end interface

    interface
        module subroutine advance_patch_revision(patch,mesh_revision)
            implicit none(type, external)
            type(patch_entry), intent(inout) :: patch
            integer(int64), intent(in), optional :: mesh_revision
        end subroutine advance_patch_revision

        module logical function single_patch_can_undo(catalog)
            implicit none(type, external)
            type(studio_patch_catalog), intent(in), optional :: catalog
        end function single_patch_can_undo

        module integer(int64) function single_patch_undo_stamp(catalog) result(stamp)
            implicit none(type, external)
            type(studio_patch_catalog), intent(in), optional :: catalog
        end function single_patch_undo_stamp

        module integer(int64) function usable_undo_stamp(stamp,catalog) result(usable)
            implicit none(type, external)
            integer(int64), intent(in) :: stamp
            type(studio_patch_catalog), intent(in), optional :: catalog
        end function usable_undo_stamp

        module subroutine discard_undo_through(stamp,catalog)
            implicit none(type, external)
            integer(int64), intent(in) :: stamp
            type(studio_patch_catalog), intent(inout), optional :: catalog
        end subroutine discard_undo_through

        module subroutine undo_single_patch(kind,error,operation,axis,multipatch_id,catalog,replay,frames)
            implicit none(type, external)
            integer, intent(out) :: kind
            character(:), allocatable, intent(out) :: error
            character(:), allocatable, optional, intent(out) :: operation
            integer, optional, intent(out) :: axis,multipatch_id
            type(studio_patch_catalog), intent(inout), optional :: catalog
            type(studio_patch_replay), intent(out), optional :: replay
            type(frame_collection),optional,intent(inout) :: frames
        end subroutine undo_single_patch

        module subroutine redo_single_patch(replay,error,catalog,frames)
            implicit none(type, external)
            type(studio_patch_replay), intent(inout) :: replay
            character(:), allocatable, intent(out) :: error
            type(studio_patch_catalog), intent(inout), optional :: catalog
            type(frame_collection),optional,intent(inout) :: frames
        end subroutine redo_single_patch

        module subroutine release_patch_replay(replay)
            implicit none(type, external)
            type(studio_patch_replay), intent(inout) :: replay
        end subroutine release_patch_replay

        module subroutine clear_patch_history(catalog)
            implicit none(type, external)
            type(studio_patch_catalog), intent(inout) :: catalog
        end subroutine clear_patch_history

        module subroutine get_patch_undo_targets(catalog,targets,prior_appearance)
            implicit none(type, external)
            type(studio_patch_catalog), intent(in) :: catalog
            integer, allocatable, intent(out) :: targets(:,:)
            integer, allocatable, optional, intent(out) :: prior_appearance(:,:)
        end subroutine get_patch_undo_targets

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
            type(studio_patch_catalog), intent(in), optional :: catalog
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

    integer function active_patch_id(kind,catalog) result(patch_id)
        integer, intent(in) :: kind
        type(studio_patch_catalog), intent(in), optional :: catalog

        patch_id=0
        if (kind<1.or.kind>size(default_catalog%selection)) return
        if(present(catalog))then
            patch_id=catalog%selection(kind)
        else
            patch_id=default_catalog%selection(kind)
        end if
    end function active_patch_id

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
            if(id>d%model%definition_count())then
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
        if(allocated(catalog%design))n=catalog%design%model%definition_count()
        if(n==0)then
            allocate(roots(0))
            return
        end if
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
                    if(b%source>0)current(i)=current(i).and.current(b%source)
                end associate
            end do
            roots=pack([(i,i=1,n)],current.and.links(:n)%variant>0.and..not.links(:n)%frozen)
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
        call store_design_change(edit,patch_history_project(catalog),blob,error)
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
            allocate(selected(d%model%definition_count()),source=.false.)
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
            call store_design_change(edit,patch_history_project(catalog),stored%dimensions,error)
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
            keep=catalog%design%model%definition_count()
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
        call store_design_branch(source%design,roots(:n),variants(:n),keep,patch_history_project(catalog),blob,error)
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

    function patch_history_project(catalog) result(project)
        type(studio_patch_catalog), intent(in), optional :: catalog
        character(:), allocatable :: project

        project=''
        if(.not.present(catalog))return
        if(allocated(catalog%history_project))project=catalog%history_project
    end function patch_history_project

end module studio_single_patch
