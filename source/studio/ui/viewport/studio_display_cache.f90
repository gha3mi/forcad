module studio_display_cache
    use, intrinsic :: iso_c_binding, only: c_double
    use, intrinsic :: iso_fortran_env, only: int64
    use qt, only: QThread,QTimer,QImage
    use forcad_camera, only: viewport_camera
    use forcad_raster, only: ray_scene,raster_light
    use forcad_progressive, only: progressive_image
    use forcad_environment, only: environment_cache
    use forcad_lights, only: prepared_lights,light_source
    use forcad_visibility, only: visibility_index,visibility_quad
    use studio_selection, only: selection_set_t
    use studio_materials,only: studio_material
    use studio_mesh_section,only: mesh_section_face
    implicit none(type,external)
    private

    public :: display_grid,display_cache_entry,display_sample_job,display_sample_batch,display_view,viewport_display_cache

    type :: display_grid
        real(c_double),allocatable :: points(:,:)
    end type display_grid

    type :: display_cache_entry
        integer(int64) :: revision=-1_int64
        integer :: base(3)=1,counts(3)=1,attempted(3)=0
        real(c_double) :: error(3)=0.0_c_double
        logical :: needs_pilot=.false.
        type(display_grid) :: grids(6)=display_grid()
    end type display_cache_entry

    type :: display_cache_rank
        type(display_cache_entry),allocatable :: entries(:)
    end type display_cache_rank

    type :: display_sample_job
        integer :: kind=0,variant=0,counts(3)=1,base(3)=1,reuse_axis=0
        integer(int64) :: revision=-1_int64,document=-1_int64
        logical :: valid=.false.,pilot=.false.
        real(c_double) :: bounds(2,3)=0.0_c_double,error(3)=0.0_c_double
        class(*),allocatable :: geometry
        type(display_grid) :: grids(6)=display_grid()
    end type display_sample_job

    type :: display_sample_batch
        type(display_sample_job) :: jobs(32)
        integer :: count=0
    end type display_sample_batch

    type :: display_view
        integer(int64) :: revisions(3)=-1_int64
        integer :: visible_count=-1,point_limit=0
        logical :: mesh_interior=.false.
        real(c_double) :: tolerance=0.0_c_double
        real(c_double) :: projection(17)=0.0_c_double, clip(4)=0.0_c_double
        type(selection_set_t) :: isolation=selection_set_t()
    end type display_view

    ! A pose-independent key for the visible world grids, including offscreen casters.
    type,public :: shadow_patch
        integer(int64) :: revision=0
        integer :: kind=0,variant=0,counts(3)=1,slot=0
        logical :: refined=.false.,casts(6)=.false.
    end type

    type,public :: visibility_sources
        type(shadow_patch),allocatable :: patches(:)
        logical,allocatable :: meshes(:)
        integer(int64) :: document=-1,mesh_generation=-1
        integer :: count=0,layer(2)=0,section=0
        logical :: live=.false.,positive=.false.,exact=.false.
        real(c_double) :: plane(3,2)=0,cut=0
    end type

    type,public :: viewport_shadow_cache
        type(visibility_index) :: index
        type(visibility_sources) :: sources
        type(visibility_quad),allocatable :: pending(:)
        character(:),allocatable :: error
    contains
        procedure :: resolve => resolve_visibility
    end type

    ! Own the detached native faces until the GUI thread joins the worker.
    type,public :: visibility_job
        type(viewport_shadow_cache),allocatable :: shadows
    end type

    type,public :: render_job
        type(ray_scene),allocatable :: scene
        type(viewport_camera) :: camera
        type(raster_light) :: key
        type(progressive_image) :: image
        integer(int64) :: started=0,published=0,revision=0,stamp=0
        integer :: packet=512,rows=0,progress=0
    end type

    ! Project lights are prepared once for a camera pose, never inside a raster band.
    type,public :: viewport_light_cache
        type(render_job),allocatable :: output
        type(environment_cache),allocatable :: environment
        logical :: sky_failed=.false.,background=.false.
        type(viewport_shadow_cache),allocatable :: shadows
        character(:),allocatable :: visibility_warning
        logical :: unsupported_boundary=.false.
        type(light_source),allocatable :: inputs(:)
        type(prepared_lights) :: prepared
        real(c_double) :: basis(3,3)=0,center(3)=0
        integer :: unit=-1
    end type

    type :: vertex_colors
        real(c_double),allocatable :: rgb(:,:)
    end type

    type,public :: projected_patch
        real(c_double), allocatable :: points(:,:)
        type(display_grid) :: boundary(6)
        integer :: boundary_counts(3)=1,source_counts(3)=1
        integer :: kind, variant, counts(3)
        type(studio_material) :: material
        type(studio_material),allocatable :: faces(:)
        logical :: opaque=.true.,diagnostic=.false.,moving=.false.
        integer :: feature,feature_number
        integer :: selected_features(3)=0
        logical :: selected, selection_marked, group_member, is_point
    end type projected_patch

    type,public :: projected_mesh_part
        real(c_double), allocatable :: points(:,:)
        type(mesh_section_face), allocatable :: section_faces(:)
        integer :: mesh, part, counts(3), lower(3), upper(3), source_rgb(3)=-1
        logical :: overlay=.false.,exterior=.false.
    end type projected_mesh_part

    ! Only owned data survives a yield to Qt. In particular,
    ! no borrowed texture, grid, painter or document pointer survives a paint.
    type,public :: viewport_pass
        type(QImage) :: layer
        logical,allocatable :: done(:)
        type(vertex_colors),allocatable :: colors(:)
        type(projected_patch),allocatable :: objects(:)
        type(projected_mesh_part),allocatable :: meshes(:)
        logical,allocatable :: coverage(:,:)
        integer(int64) :: patch_points=0
        integer(int64) :: started=0,work(6)=0,ticks(4)=0,revisions(3)=0
        logical :: preview=.false.
        integer :: origin(2)=0,step=0,rows=0
        logical :: unsupported=.false.
    end type

    ! Camera-independent data. Boundary faces retain the original cell and side.
    type,public :: exterior_quad
        integer :: vertices(4),cell,side
        real(c_double) :: normal(3)
    end type

    type,public :: mesh_display_part
        real(c_double) :: lower(3)=0,upper(3)=0
        integer,allocatable :: nodes(:)
        type(exterior_quad),allocatable :: faces(:)
    end type

    type,public :: mesh_display_buffer
        integer(int64) :: revision=-1,bytes=0
        type(mesh_display_part),allocatable :: parts(:)
    end type

    type,public :: display_cluster
        real(c_double) :: lower(3),upper(3)
        logical :: bounded=.false.
    end type

    integer,parameter,public :: cluster_width=32
    type,public :: display_index
        type(display_cluster),allocatable :: groups(:)
    end type

    type :: viewport_display_cache
        integer :: frame_job=0,light_job=0,refine_job=0
        type(mesh_display_buffer),allocatable :: meshes(:)
        type(display_index) :: catalog(3)
        integer(int64) :: catalog_key(2)=-1,mesh_document=-1,mesh_bytes=0
        type(viewport_pass),allocatable :: pass
        logical :: capturing=.false.
        type(viewport_light_cache),allocatable :: lights
        integer(int64) :: document=-1_int64
        integer :: next_rank=1,next_variant=1
        integer(int64) :: last_preview_redraw=0_int64,grid_bytes=0_int64
        logical :: dirty=.false.
        type(display_view) :: view
        type(display_cache_rank) :: ranks(3)
        logical :: redraw_requested=.false.
        type(QTimer) :: timer,panel_scroll_timer
        type(QThread) :: worker,ray_worker
        type(visibility_job),pointer :: rays=>null()
        integer(int64) :: ray_bytes=0
        type(display_sample_batch),pointer :: batch=>null()
    contains
        procedure :: discard_pass
    end type viewport_display_cache
contains

    subroutine discard_pass(self,status)
        use studio_status_bar, only: studio_status_t
        class(viewport_display_cache),intent(inout) :: self

        type(studio_status_t),intent(inout) :: status

        call status%endProgress(self%frame_job)
        if(.not.allocated(self%pass))return
        call self%pass%layer%delete()
        deallocate(self%pass)
    end subroutine

    subroutine resolve_visibility(cache)
        class(viewport_shadow_cache),intent(inout) :: cache
        integer :: status
        logical :: ok

        status=0
        if(cache%index%bytes()>0)then
            call cache%index%refit(cache%pending,ok)
        else
            call cache%index%build(cache%pending,ok,status)
        end if
        if(ok)return
        if(allocated(cache%pending))deallocate(cache%pending)
        call cache%index%clear()
        if(status/=0)then
            cache%error='Could not allocate the ray index. Free memory or hide objects.'
        else
            cache%error='Invalid ray geometry. Check faces and coordinates.'
        end if
    end subroutine
end module studio_display_cache
