module forcad_studio_display_cache
    use, intrinsic :: iso_c_binding, only: c_double
    use, intrinsic :: iso_fortran_env, only: int32, int64, real32
    use qt, only: QThread,QTimer,QImage,QThread_isInterruptionRequested
    use forcad_core, only: topology, surface_t => surface,volume_t => volume
    use forcad_studio_core_codec, only: native_patch_data,restore_native_patch_data
    use forcad_studio_system_memory, only: memory_limit_message
    use forcad_render, only: render_context, render_patch, texture_transfer, camera_t => camera, scene_t => scene, render_settings, &
        texture_t => texture, image_t => image, renderer_t => renderer, light_t => light, render_quad_t => render_quad
    use forcad_studio_frame_output, only: frame_queue
    use forcad_studio_selection, only: selection_set_t
    use forcad_studio_materials,only: studio_material
    use forcad_studio_mesh_section,only: mesh_section_face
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
        integer :: visible_count=-1,point_limit=0,refinement_mib=0
        logical :: mesh_interior=.false.
        real(c_double) :: tolerance=0.0_c_double
        real(c_double) :: projection(17)=0.0_c_double, clip(4)=0.0_c_double
        type(selection_set_t) :: isolation=selection_set_t()
    end type display_view

    ! A pose-independent key for the visible world grids, including offscreen casters.
    type,public :: shadow_patch
        integer(int64) :: revision=0
        integer :: kind=0,variant=0,counts(3)=1,slot=0,member=0
        logical :: refined=.false.,casts(6)=.false.
    end type

    type,public :: visibility_sources
        type(shadow_patch),allocatable :: patches(:)
        logical,allocatable :: meshes(:)
        integer(int64) :: document=-1,mesh_generation=-1,stamp=-1,field_revision=-1
        integer :: count=0,layer(2)=0,section=0
        logical :: live=.false.,positive=.false.,exact=.false.,direct=.false.
        real(c_double) :: plane(3,2)=0,cut=0
    end type

    ! Enabled only for a measured session. Workers report completed index work
    ! through their detached shadow cache rather than touching a Qt workspace.
    type,public :: viewport_events
        integer(int64) :: painted=0,scenes=0,discarded=0,resets=0,overlays=0,guide_ticks=0
        integer(int64) :: shading=0,fallback=0,coverage_bytes=0,allocations=0,builds=0,refits=0
    end type

    type,public :: viewport_shadow_cache
        integer :: builds=0,refits=0
        type(scene_t) :: index
        type(visibility_sources) :: sources
        type(render_quad_t),allocatable :: pending(:)
        type(native_patch_data),allocatable :: native(:)
        integer(int64) :: budget=0,snapshot_bytes=0
        integer :: first_changed=0
        character(:),allocatable :: error
    contains
        procedure :: resolve => resolve_visibility
    end type

    ! Own the detached native faces until the GUI thread joins the worker.
    type,public :: visibility_job
        type(viewport_shadow_cache),allocatable :: shadows
    end type

    ! QThread owns this separate allocation. Its only live shared state is
    ! the atomic handoff protocol. In particular there is no document pointer.
    type,public :: sampling_work
        type(image_t) :: image
        type(render_context) :: light
        type(scene_t),allocatable :: scene
        type(viewport_shadow_cache),allocatable :: shadows
        type(scene_t) :: illumination
        type(texture_t),allocatable :: textures(:)
        character(:),allocatable :: error
        integer(int64) :: started=0,ticks=0
        integer :: packet=512
        logical :: ready=.false.,yield=.false.
    end type

    type,public :: trace_sampler
        type(sampling_work),pointer :: work=>null()
        type(QThread) :: thread
        integer(int64) :: cache_bytes=0,workspace_bytes=0
        integer :: extent(2)=0
    contains
        procedure :: join => join_sampler
        final :: release_sampler
    end type

    type,extends(renderer_t),public :: render_job
        type(scene_t),allocatable :: scene
        type(render_settings) :: key
        type(camera_t) :: prior_camera
        type(scene_t) :: illumination
        type(frame_queue) :: queue
        type(trace_sampler) :: sampler
        type(texture_transfer) :: staging
        type(render_settings) :: settings
        type(image_t) :: previous
        real(real32),allocatable :: filtered(:,:,:)
        character(:),allocatable :: folder
        logical :: temporal=.false.,direct=.false.
        integer(int64) :: started=0,published=0,origin=0,paused_at=0,work_ticks=0
        integer :: packet=512,rows=0,progress_id=0
    end type

    ! Project lights are prepared once for a camera pose, never inside a raster band.
    type,public :: viewport_light_cache
        type(render_job),allocatable :: output
        logical :: sky_failed=.false.,background=.false.
        type(viewport_shadow_cache),allocatable :: shadows
        character(:),allocatable :: visibility_warning
        logical :: unsupported_boundary=.false.
        type(light_t),allocatable :: inputs(:)
        type(scene_t) :: illumination
        real(c_double) :: basis(3,3)=0,center(3)=0
        integer :: unit=-1
    end type

    type :: vertex_colors
        real(c_double),allocatable :: rgb(:,:)
    end type

    type,public :: projected_patch
        real(c_double), allocatable :: points(:,:)
        ! Six contiguous face grids, in face order. Offsets count columns
        ! before each grid. Keeping ownership here also permits a suspended frame.
        real(c_double),allocatable :: boundary(:,:)
        integer(int64) :: offset(0:6)=0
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
        real(c_double), allocatable :: section_values(:,:)
        integer :: mesh, part, counts(3), lower(3), upper(3), source_rgb(3)=-1, hidden_sides=0
        logical :: overlay=.false.,exterior=.false.,field=.false.
    end type projected_mesh_part

    ! Per-sample opaque coverage belongs to the published view, never to a worker.
    type,public :: viewport_coverage
        real(c_double),allocatable :: depth(:,:,:)
        integer :: origin(2)=0
    end type

    ! Only owned data survives a yield to Qt. In particular,
    ! no borrowed texture, grid, painter or document pointer survives a paint.
    type,public :: viewport_pass
        type(QImage) :: layer
        logical :: shaded=.false.
        integer(int32),allocatable :: sky_pixels(:,:)
        type(viewport_coverage) :: visible
        logical :: separate=.false., transparent_base=.false.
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
        type(viewport_events),allocatable :: events
        integer(int64) :: published(3)=-1
        integer(int32),allocatable :: sky_pixels(:,:)
        type(viewport_coverage) :: visible
        logical :: separate=.false., transparent_base=.false.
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

    subroutine join_sampler(self)
        class(trace_sampler),intent(inout) :: self
        if(self%thread%isNull())return
        call self%thread%requestInterruption()
        call self%thread%wait()
        call self%thread%delete()
    end subroutine

    subroutine release_sampler(self)
        type(trace_sampler),intent(inout) :: self
        call self%join()
        if(associated(self%work))deallocate(self%work)
    end subroutine

    subroutine discard_pass(self,status)
        use forcad_studio_status_bar, only: studio_status_t
        class(viewport_display_cache),intent(inout) :: self

        type(studio_status_t),intent(inout) :: status

        call status%endProgress(self%frame_job)
        if(.not.allocated(self%pass))return
        if(allocated(self%events))self%events%discarded=self%events%discarded+1
        call self%pass%layer%delete()
        deallocate(self%pass)
    end subroutine

    subroutine resolve_visibility(cache)
        class(viewport_shadow_cache),intent(inout) :: cache
        integer :: status
        logical :: ok

        status=0
        if(allocated(cache%native))then
            call resolve_native(cache,ok,status)
            if(allocated(cache%native))deallocate(cache%native)
            cache%snapshot_bytes=0
        else if(cache%first_changed>0)then
            cache%refits=cache%refits+1
            call cache%index%refit_range(cache%first_changed,cache%pending,ok)
            deallocate(cache%pending)
            cache%first_changed=0
        else if(cache%index%bytes()>0)then
            cache%refits=cache%refits+1
            call cache%index%refit(cache%pending,ok)
        else
            cache%builds=cache%builds+1
            call cache%index%build(cache%pending,ok,status)
        end if
        if(ok)return
        if(allocated(cache%pending))deallocate(cache%pending)
        call cache%index%clear()
        if(allocated(cache%error))return
        if(status/=0)then
            cache%error='Could not allocate the ray index. Free memory or hide objects.'
        else
            cache%error='Invalid ray geometry. Check faces and coordinates.'
        end if
    end subroutine
    ! Run only against detached source data. Neither Qt widgets nor live
    ! document storage are touched while extracting spans and building the BVH.
    subroutine resolve_native(cache,ok,status)
        use fordebug, only: debug
        class(viewport_shadow_cache),intent(inout) :: cache
        type(debug) :: issue
        logical,intent(out) :: ok
        integer,intent(out) :: status
        type(render_patch),allocatable :: patches(:)
        type(native_patch_data) :: empty_snapshot
        class(*),allocatable :: geometry
        integer :: i,n,side
        integer(int64) :: needed,quads
        logical :: active(6),prepared

        ok=.false.
        status=0
        n=0
        do i=1,size(cache%native)
            n=n+count(active_faces(i))
        end do
        quads=size(cache%pending,kind=int64)
        needed=cache%snapshot_bytes+cache%index%storage(quads,patch_count=n)
        if(over_budget())return
        allocate(patches(n),stat=status)
        if(status/=0)return
        n=0
        do i=1,size(cache%native)
            active=active_faces(i)
            if(.not.any(active))cycle
            associate(p=>cache%sources%patches(i))
                ! The codec serializes polynomial patches with zero weights.
                ! As in read_patch, an absent optional argument restores them.
                if(allocated(cache%native(i)%weights))then
                    if(size(cache%native(i)%weights)==0)deallocate(cache%native(i)%weights)
                end if
                call restore_native_patch_data(p%kind,cache%native(i),geometry,issue)
                cache%native(i)=empty_snapshot
                if(issue%has_error())then
                    cache%error='Could not restore CAD geometry. '//issue%get_message()
                    return
                end if
                if(.not.allocated(geometry))return
                do side=1,6
                    if(.not.active(side))cycle
                    if(cancelled())return
                    n=n+1
                    select type(geometry)
                    type is(surface_t)
                        call patches(n)%prepare(geometry,p%variant,prepared,member=p%member)
                    type is(volume_t)
                        call patches(n)%prepare(geometry,p%variant,side,prepared,member=p%member)
                    class default
                        return
                    end select
                    if(.not.prepared)then
                        cache%error='Could not prepare the CAD surface. Check geometry and available memory.'
                        return
                    end if
                    needed=needed+patches(n)%bytes(payload_only=.true.)
                    if(over_budget())return
                end do
                deallocate(geometry)
            end associate
        end do
        deallocate(cache%native)
        if(cancelled())return
        needed=cache%index%storage(quads,patches)
        if(over_budget())return
        if(cache%index%bytes()>0)then
            cache%refits=cache%refits+1
            call cache%index%refit(cache%pending,ok,patches=patches)
        end if
        if(.not.ok)then
            cache%builds=cache%builds+1
            call cache%index%build(cache%pending,ok,status,patches=patches)
        end if
        if(cancelled())ok=.false.
    contains
        logical function cancelled()
            cancelled=QThread_isInterruptionRequested()
            if(cancelled)cache%error='Direct NURBS preparation was cancelled.'
        end function

        function active_faces(index) result(faces)
            integer,intent(in) :: index
            logical :: faces(6)
            faces=cache%sources%patches(index)%casts
            if(cache%sources%patches(index)%kind/=3)return
            faces=faces.and.topology%exterior_faces(cache%native(index)%wrap)
        end function

        logical function over_budget() result(exceeded)
            exceeded=needed>cache%budget.or.needed==huge(needed)
            if(exceeded)cache%error=memory_limit_message('NURBS ray index',needed,cache%budget)//' Hide objects or free memory.'
        end function
    end subroutine
end module forcad_studio_display_cache
