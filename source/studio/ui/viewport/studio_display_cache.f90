module studio_display_cache
    use, intrinsic :: iso_c_binding, only: c_double
    use, intrinsic :: iso_fortran_env, only: int64
    use qt, only: QThread,QTimer
    use forcad_environment, only: environment_cache
    use forcad_lights, only: prepared_lights,light_source
    use forcad_visibility, only: visibility_index
    use studio_selection, only: selection_set_t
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
        integer :: kind=0,variant=0,counts(3)=1,base(3)=1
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
        integer :: mesh_options(3)=0,visible_count=-1,quality=0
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
    end type

    ! Project lights are prepared once for a camera pose, never inside a raster band.
    type,public :: viewport_light_cache
        type(environment_cache),allocatable :: environment
        logical :: sky_failed=.false.
        type(viewport_shadow_cache),allocatable :: shadows
        logical :: limited=.false.,unsupported_boundary=.false.
        type(light_source),allocatable :: inputs(:)
        type(prepared_lights) :: prepared
        real(c_double) :: basis(3,3)=0,center(3)=0
        integer :: unit=-1
    end type

    type :: viewport_display_cache
        type(viewport_light_cache),allocatable :: lights
        integer(int64) :: document=-1_int64
        integer :: next_rank=1,next_variant=1
        integer(int64) :: last_preview_redraw=0_int64,grid_bytes=0_int64
        logical :: dirty=.false.
        type(display_view) :: view
        type(display_cache_rank) :: ranks(3)
        logical :: redraw_requested=.false.
        type(QTimer) :: timer,panel_scroll_timer
        type(QThread) :: worker
        type(display_sample_batch),pointer :: batch=>null()
    end type viewport_display_cache
end module studio_display_cache
