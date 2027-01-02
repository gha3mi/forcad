module forcad_studio_refinement
    use forcad_studio_status_bar, only: progress_refine,progress_lights
    use, intrinsic :: iso_fortran_env, only: int64
    use qt, only: QTimer,QAbstractScrollArea,QScrollArea,QScrollBar,QWidget,QtfEventFilter,QThread_create,QThread_isInterruptionRequested
    use forcad_studio_state, only: callback_workspace,studio_t,dp,scene_patch_drawn
    use forcad_studio_signals, only: connect_notification
    use forcad_studio_display_cache, only: visibility_job,display_cache_entry,display_sample_job,display_sample_batch,display_view
    use forcad_studio_edit_history, only: document_undo_stamp
    use forcad_studio_scene, only: studio_scene_count
    use forcad_studio_sampling_policy, only: display_sampling_error,display_sample_counts,display_point_count,refinement_point_limit
    use forcad_studio_system_memory, only: operation_memory_budget
    use forcad_core, only: rk
    use forcad_studio_core_data, only: sample_display_grid
    use forcad_studio_viewport_camera, only: viewport_thread_count,prepare_camera,viewport_zoom_active,project_viewport_box,viewport_clip_intersects
    use forcad_studio_viewport_mesh, only: mesh_covered_patches,mesh_exposes_interior
    use forcad_render, only: camera_t => camera, &
        empty_scene
    implicit none(type,external)
    private

    public :: schedule_visibility,prepare_viewport_capture,reuse_samples,reusable_face_pair
    public :: connect_display_refinement,request_display_refinement,finish_display_refinement
    public :: display_refinement_pending,display_grid_current,watch_panel_scroll,refined_frame_ready

    integer,parameter :: settle_ms=90,worker_poll_ms=24,assessment_yield_ms=4,panel_scroll_idle_ms=160
    integer,parameter :: batch_point_budget=131072,assessment_count=64

contains

    subroutine connect_display_refinement(s)
        type(studio_t),intent(inout),target :: s

        type(QScrollArea) :: scroll
        type(QWidget) :: page
        integer :: index

        if(.not.s%display_cache%timer%isNull())return
        s%callback%workspace=>s
        s%display_cache%timer=QTimer(s%surface)
        call s%display_cache%timer%setSingleShot(.true.)
        call s%display_cache%timer%timeout%connect(refine_display,s%callback)
        s%display_cache%panel_scroll_timer=QTimer(s%surface)
        call s%display_cache%panel_scroll_timer%setSingleShot(.true.)
        call s%display_cache%panel_scroll_timer%timeout%connect(on_panel_scroll_idle,s)
        call watch_panel_scroll(s,s%widgets%project_browser%tree)
        call watch_panel_scroll(s,s%knot_table)
        call s%window%findChild('studioInspectorScroll',scroll)
        call watch_panel_scroll(s,scroll)
        do index=0,s%widgets%ribbon_tabs%count()-1
            page=s%widgets%ribbon_tabs%widget(index)
            call scroll%attach(page%ptr)
            call watch_panel_scroll(s,scroll)
        end do
    end subroutine connect_display_refinement

    subroutine watch_panel_scroll(s,panel)
        type(studio_t),intent(inout),target :: s
        class(QAbstractScrollArea),intent(in) :: panel
        type(QScrollBar) :: bar
        type(QtfEventFilter) :: events

        if(panel%isNull())return
        events=QtfEventFilter(panel%viewport())
        call connect_notification(events%wheelEvent,on_panel_scroll,s)
        bar=panel%verticalScrollBar()
        call connect_notification(bar%valueChanged,on_panel_scroll,s)
        bar=panel%horizontalScrollBar()
        call connect_notification(bar%valueChanged,on_panel_scroll,s)
    end subroutine watch_panel_scroll

    subroutine on_panel_scroll(data)
        class(*),intent(inout),optional :: data

        select type(s=>data)
        type is(studio_t)
            if(s%display_cache%panel_scroll_timer%isNull())return
            call s%display_cache%panel_scroll_timer%start(panel_scroll_idle_ms)
        end select
    end subroutine on_panel_scroll

    subroutine on_panel_scroll_idle(data)
        class(*),intent(inout),optional :: data

        select type(s=>data)
        type is(studio_t)
            if(s%display_cache%redraw_requested)call s%surface%QWidget%update()
        end select
    end subroutine on_panel_scroll_idle

    logical function panel_scrolling(s) result(active)
        type(studio_t),intent(in) :: s

        active=.false.
        if(s%display_cache%panel_scroll_timer%isNull())return
        active=s%display_cache%panel_scroll_timer%isActive()
    end function panel_scrolling

    logical function refined_frame_ready(s) result(ready)
        type(studio_t),intent(in) :: s

        ready=s%display_cache%redraw_requested.and..not.panel_scrolling(s)
    end function refined_frame_ready

    subroutine queue_refined_frame(s)
        type(studio_t),intent(inout) :: s

        s%display_cache%redraw_requested=.true.
        s%display_cache%dirty=.false.
        if(.not.panel_scrolling(s))call s%surface%QWidget%update()
    end subroutine queue_refined_frame

    subroutine request_display_refinement(s)
        type(studio_t),intent(inout) :: s
        type(camera_t) :: camera

        if(s%display_cache%timer%isNull())return
        if(refinement_paused(s))then
            call s%status%endProgress(s%display_cache%refine_job)
            call s%status%endProgress(s%display_cache%light_job)
            if(refinement_available(s).and.viewport_zoom_active(s).and..not.s%display_cache%timer%isActive())then
                call s%display_cache%timer%start(settle_ms)
            end if
            return
        end if
        if(.not.prepare_refinement_view(s,camera))return
        if(.not.update_display_view(s,camera))return
        call s%display_cache%timer%start(settle_ms)
    end subroutine request_display_refinement

    logical function refinement_available(s) result(available)
        type(studio_t),intent(in) :: s

        available=s%display%geometry.and..not.s%home_active.and.s%viewport_quality%adaptive
        if(s%options%nurbs().and.allocated(s%display_cache%lights))then
            if(allocated(s%display_cache%lights%output))available=.false.
        end if
    end function refinement_available

    logical function prepare_refinement_view(s,camera) result(ready)
        type(studio_t),intent(inout) :: s
        type(camera_t),intent(out) :: camera

        ready=refinement_available(s)
        if(ready)ready=prepare_camera(s,camera)
        if(.not.ready)then
            call s%status%endProgress(s%display_cache%refine_job)
            s%display_cache%view=display_view()
        end if
    end function prepare_refinement_view

    logical function refinement_paused(s) result(paused)
        type(studio_t),intent(in) :: s

        paused=s%dragging.or.s%control_dragging.or.s%updating.or.viewport_zoom_active(s)
    end function refinement_paused

    logical function update_display_view(s,camera) result(changed)
        type(studio_t),intent(inout) :: s
        type(camera_t),intent(in) :: camera
        type(display_view) :: incoming

        incoming%revisions=[s%document%document_revision,document_undo_stamp(s%document),s%document%mesh_generation]
        incoming%projection=[camera%center,camera%screen,camera%scale, &
            reshape(camera%basis,[9]),camera%distance,camera%near]
        incoming%clip=[0.0_dp,0.0_dp,real(s%surface%width(),dp),real(s%surface%height(),dp)]
        ! Exterior grid overlays reuse the settled CAD sampling.
        incoming%mesh_interior=mesh_exposes_interior(s,3)
        incoming%tolerance=s%viewport_quality%tolerance
        incoming%refinement_mib=s%viewport_quality%refinement_mib
        incoming%visible_count=studio_scene_count(s%document%scene)

        associate(cache=>s%display_cache,view=>s%display_cache%view)
            changed=view%tolerance/=incoming%tolerance.or.view%refinement_mib/=incoming%refinement_mib.or. &
                any(view%revisions/=incoming%revisions).or.any(view%projection/=incoming%projection).or. &
                any(view%clip/=incoming%clip).or.(view%mesh_interior.neqv.incoming%mesh_interior).or. &
                view%visible_count/=incoming%visible_count
            if(.not.changed)changed=.not.view%isolation%matches(s%isolation)
            if(.not.changed)return
            incoming%isolation=s%isolation
            view=incoming
            cache%next_rank=1
            cache%next_variant=1
        end associate
    end function update_display_view

    logical function display_refinement_pending(s) result(pending)
        type(studio_t),intent(in) :: s

        pending=allocated(s%display_cache%pass).or.associated(s%display_cache%rays).or. &
            associated(s%display_cache%batch).or.s%display_cache%redraw_requested
        if(.not.s%display_cache%timer%isNull())pending=pending.or.s%display_cache%timer%isActive()
    end function display_refinement_pending

    logical function display_grid_current(s,kind,variant) result(current)
        type(studio_t),intent(in) :: s
        integer,intent(in) :: kind,variant

        current=.false.
        if(.not.refinement_available(s).or.s%display_cache%document/=s%document%document_revision)return
        associate(rank=>s%display_cache%ranks(kind))
            if(.not.allocated(rank%entries))return
            if(variant>size(rank%entries))return
            associate(entry=>rank%entries(variant))
                if(.not.allocated(entry%grids(1)%points))return
                current=entry%revision==s%document%patches%patch_revision(kind,variant)
                if(current)current=all(entry%base==s%document%scene%catalog(kind)%entries(variant)%patch%sample_counts)
            end associate
        end associate
    end function display_grid_current

    subroutine schedule_visibility(s)
        type(studio_t),intent(inout),target :: s
        logical :: direct

        associate(cache=>s%display_cache)
            if(associated(cache%rays).or..not.allocated(cache%lights))return
            if(.not.allocated(cache%lights%shadows))return
            if(.not.allocated(cache%lights%shadows%pending))return
            allocate(cache%rays)
            associate(shadow=>cache%lights%shadows)
                direct=allocated(shadow%native)
                if(direct)then
                    cache%ray_bytes=shadow%index%bytes()+shadow%snapshot_bytes+empty_scene%storage(size(shadow%pending,kind=int64))
                else if(shadow%first_changed>0)then
                    cache%ray_bytes=shadow%index%bytes()+size(shadow%pending,kind=int64)*(storage_size(shadow%pending)/8)
                else
                    cache%ray_bytes=empty_scene%storage(size(shadow%pending,kind=int64))
                end if
            end associate
            call move_alloc(cache%lights%shadows,cache%rays%shadows)
            cache%ray_worker=QThread_create(build_visibility,cache%rays)
            if(cache%ray_worker%isNull())then
                call cache%rays%shadows%resolve()
                call collect_visibility(s)
            else
                call cache%ray_worker%finished%connect(on_samples_finished,s)
                call cache%ray_worker%start()
                if(.not.refinement_paused(s))then
                    if(direct)then
                        call s%status%beginProgress(progress_lights,'Preparing NURBS',cache%light_job,cancellable=.true.)
                    else
                        call s%status%beginProgress(progress_lights,'Computing lighting',cache%light_job)
                    end if
                end if
            end if
        end associate
    end subroutine

    subroutine build_visibility(data)
        class(*),intent(inout),optional :: data

        ! No Qt objects, document references or display grids cross threads.
        select type(job=>data)
        type is(visibility_job)
            call job%shadows%resolve()
        end select
    end subroutine

    subroutine collect_visibility(s,discard,coalesce)
        type(studio_t),intent(inout) :: s
        logical,optional,intent(in) :: discard,coalesce
        logical :: publish

        associate(cache=>s%display_cache)
            if(.not.associated(cache%rays))return
            if(.not.cache%ray_worker%isNull())then
                if(present(discard))then
                    if(discard)call cache%ray_worker%requestInterruption()
                end if
                call cache%ray_worker%wait()
                call cache%ray_worker%delete()
            end if
            call s%status%endProgress(cache%light_job)
            publish=allocated(cache%lights)
            if(present(discard))publish=publish.and..not.discard
            if(publish)then
                associate(shadow=>cache%rays%shadows)
                    if(allocated(shadow%pending))then
                        ! A worker that never entered its callback has no result.
                        deallocate(shadow%pending)
                        if(allocated(shadow%native))deallocate(shadow%native)
                        shadow%snapshot_bytes=0
                        call shadow%index%clear()
                        shadow%error='The visibility worker stopped before preparing the scene.'
                    end if
                end associate
                call move_alloc(cache%rays%shadows,cache%lights%shadows)
            end if
            deallocate(cache%rays)
            cache%ray_bytes=0
            ! Repainting partially refined grids would immediately rebuild the
            ! ray index for geometry that the next batch is about to replace.
            ! A synchronous capture or a paused view still needs its frame now.
            if(.not.publish)return
            if(present(coalesce))then
                if(coalesce.and.cache%dirty)return
            end if
            call queue_refined_frame(s)
        end associate
    end subroutine

    subroutine prepare_viewport_capture(s)
        type(studio_t),intent(inout) :: s

        ! Flush only this widget, never dispatch another Assistant request or
        ! edit from a nested event loop. The first paint may start a new build.
        s%display_cache%capturing=.true.
        call collect_visibility(s)
        if(s%display_cache%redraw_requested.and.panel_scrolling(s))call s%surface%update()
        if(s%surface%boolProperty('studioSceneNeedsPaint').or.s%display_cache%redraw_requested.or. &
           allocated(s%display_cache%pass))call s%surface%repaint()
        if(associated(s%display_cache%rays))then
            call collect_visibility(s)
            if(panel_scrolling(s))call s%surface%update()
            call s%surface%repaint()
        end if
        s%display_cache%capturing=.false.
    end subroutine

    subroutine refine_display(data)
        class(*),intent(inout),optional :: data
        type(studio_t), pointer :: s
        type(camera_t) :: camera
        integer(int64) :: now,rate
        logical :: changed,deferred

        s=>callback_workspace(data)
        if(.not.associated(s))return
        if(associated(s%display_cache%rays))then
            ! A finished signal can arrive before the thread fully exits.
            if(s%display_cache%ray_worker%isRunning())then
                call s%display_cache%timer%start(worker_poll_ms)
            else
                call collect_visibility(s,coalesce=refinement_available(s).and..not.refinement_paused(s))
            end if
        end if
        if(panel_scrolling(s))then
            call s%display_cache%timer%start(panel_scroll_idle_ms)
            return
        end if
        if(refinement_paused(s))then
            call s%status%endProgress(s%display_cache%refine_job)
            call s%display_cache%timer%start(worker_poll_ms)
            return
        end if
        if(associated(s%display_cache%batch))then
            if(s%display_cache%worker%isRunning())then
                call s%display_cache%timer%start(worker_poll_ms)
                return
            end if
            call collect_samples(s,changed)
            if(changed)then
                ! A batch may replace grids between two raster packets.
                call s%display_cache%discard_pass(s%status)
                s%display_cache%dirty=.true.
                if(s%canvas_gesture%frame_time_ms<settle_ms)then
                    call system_clock(now,rate)
                    if(now-s%display_cache%last_preview_redraw>=max(0.25_dp,0.004_dp*s%canvas_gesture%frame_time_ms)*rate)then
                        call queue_refined_frame(s)
                        s%display_cache%last_preview_redraw=now
                    end if
                end if
            end if
        end if
        if(.not.prepare_refinement_view(s,camera))return
        if(update_display_view(s,camera))then
            call s%display_cache%timer%start(settle_ms)
            return
        end if
        call schedule_samples(s,camera,deferred)
        associate(cache=>s%display_cache)
            if(associated(cache%batch).or.deferred)then
                if(cache%refine_job==0)call s%status%beginProgress(progress_refine,'Refining view',cache%refine_job)
                if(deferred.and..not.associated(cache%batch))call cache%timer%start(assessment_yield_ms)
            else
                call s%status%endProgress(cache%refine_job)
                if(cache%dirty)call queue_refined_frame(s)
            end if
        end associate
    end subroutine refine_display

    pure integer(int64) function grid_bytes(entry) result(bytes)
        type(display_cache_entry),intent(in) :: entry
        integer :: side

        bytes=0
        do side=1,size(entry%grids)
            if(.not.allocated(entry%grids(side)%points))cycle
            bytes=bytes+size(entry%grids(side)%points,kind=int64)*(storage_size(0.0_dp)/8)
        end do
    end function grid_bytes

    pure real(dp) function sampling_scale(camera,controls) result(scale)
        type(camera_t),intent(in) :: camera
        real(dp),intent(in) :: controls(:,:)
        integer :: i
        real(dp) :: front
        scale=camera%scale
        if(camera%distance==0.or.size(controls,2)==0)return
        front=-huge(1.0_dp)
        do i=1,size(controls,2)
            front=max(front,dot_product(camera%basis(3,:),controls(:,i)-camera%center))
        end do
        scale=scale/camera%projection_weight(front)
    end function

    subroutine assess_range(s,camera,rank,covered,first,count,through,eligible)
        ! Group independent error measurements into a bounded slice. The UI
        ! owns the cache and job order. Workers only read immutable grids.
        type(studio_t),intent(inout) :: s
        type(camera_t),intent(in) :: camera
        integer,intent(in) :: rank,first,count
        logical,intent(in) :: covered(:)
        integer,intent(out) :: through
        logical,intent(out) :: eligible(:)
        integer :: pending(assessment_count),n,id,i,threads
        integer(int64) :: revision,points

        n=0
        points=0
        through=first-1
        eligible=.false.
        associate(cache=>s%display_cache)
            do id=first,first+min(count-first,size(eligible)-1)
                through=id
                if(covered(id).or..not.scene_patch_drawn(s,rank,id))cycle
                associate(patch=>s%document%scene%catalog(rank)%entries(id)%patch,entry=>cache%ranks(rank)%entries(id))
                    if(rank==1.and.patch%degree(1)<2.and.patch%control_counts(1)<=2)cycle
                    if(any(patch%sample_counts(:rank)<2))cycle
                    if(.not.viewport_clip_intersects(project_viewport_box(camera,patch%world_bounds(:,1), &
                        patch%world_bounds(:,2)),cache%view%clip))cycle
                    eligible(id-first+1)=.true.
                    revision=s%document%patches%patch_revision(rank,id)
                    if(entry%revision==revision.and.all(entry%base==patch%sample_counts))cycle
                    cache%grid_bytes=cache%grid_bytes-grid_bytes(entry)
                    entry=display_cache_entry()
                    entry%revision=revision
                    entry%base=patch%sample_counts
                    entry%counts=entry%base
                    ! Automatic two-point axes are already proven affine. Only
                    ! explicitly sparse grids need a pilot to reveal hidden curvature.
                    if(any(entry%base(:rank)==2))entry%needs_pilot=any(s%document%patches%patch_resolution(rank,id)==2)
                    n=n+1
                    pending(n)=id
                    points=points+size(patch%points,2,kind=int64)
                    if(points>=batch_point_budget)exit
                end associate
            end do
        end associate
        if(n==0)return
        threads=viewport_thread_count(n,2)
        !$omp parallel do default(none) if(threads>1.and.points>=4096) num_threads(threads) schedule(dynamic,1) &
        !$omp shared(s,rank,pending,n) private(id)
        do i=1,n
            id=pending(i)
            associate(patch=>s%document%scene%catalog(rank)%entries(id)%patch,entry=>s%display_cache%ranks(rank)%entries(id))
                entry%error=display_sampling_error(patch%points,entry%base,rank)
            end associate
        end do
        !$omp end parallel do
    end subroutine assess_range

    ! Screen-space tolerance and hysteresis choose the counts. Nested parameter
    ! grids already contain exactly the required samples, including both ends.
    ! When only U changes, both constant-U faces keep exactly the same V/W
    ! grid. The same holds for V and W. Leave those grids in the GUI cache.
    pure integer function reusable_face_pair(entry,counts) result(axis)
        type(display_cache_entry),intent(in) :: entry
        integer,intent(in) :: counts(3)
        integer :: side

        axis=0
        if(count(counts/=entry%counts)/=1)return
        axis=findloc(counts/=entry%counts,.true.,dim=1)
        do side=2*axis-1,2*axis
            if(.not.allocated(entry%grids(side)%points))axis=0
        end do
    end function reusable_face_pair

    logical function reuse_samples(entry,rank,counts) result(reused)
        type(display_cache_entry),intent(inout) :: entry
        integer,intent(in) :: rank,counts(3)
        integer :: side,normal,u,v,i,j,width,du,dv,offset,status
        type(display_cache_entry) :: reduced

        reused=.false.
        if(rank<1.or.rank>3)return
        if(any(counts(rank+1:)/=1))return
        if(.not.allocated(entry%grids(1)%points))return
        if(any(counts(:rank)<2).or.any(counts>entry%counts))return
        if(any(mod(entry%counts-1,max(1,counts-1))/=0))return
        ! Large requests must still yield to the background sampler.
        if(display_point_count(counts,rank)>batch_point_budget)return
        do side=1,merge(6,1,rank==3)
            normal=3
            if(rank==3)normal=(side+1)/2
            u=mod(normal,3)+1
            v=mod(normal+1,3)+1
            width=entry%counts(u)
            du=(width-1)/(counts(u)-1)
            dv=(entry%counts(v)-1)/max(1,counts(v)-1)
            if(.not.allocated(entry%grids(side)%points))return
            if(size(entry%grids(side)%points,2,kind=int64)/=int(width,int64)*entry%counts(v))return
            allocate(reduced%grids(side)%points(3,counts(u)*counts(v)),stat=status)
            if(status/=0)return
            associate(dst=>reduced%grids(side)%points,src=>entry%grids(side)%points)
                do j=0,counts(v)-1
                    offset=1+j*dv*width
                    do i=0,counts(u)-1
                        dst(:,1+j*counts(u)+i)=src(:,offset+i*du)
                    end do
                end do
            end associate
        end do
        do side=1,merge(6,1,rank==3)
            call move_alloc(reduced%grids(side)%points,entry%grids(side)%points)
        end do
        entry%counts=counts
        entry%attempted=counts
        reused=.true.
    end function

    subroutine schedule_samples(s,camera,deferred)
        type(studio_t),intent(inout),target :: s
        type(camera_t),intent(in) :: camera
        logical,intent(out) :: deferred
        integer :: rank,id,count,grid,first,counts(3),range_start,through
        logical :: eligible(assessment_count)
        real(dp) :: points,patch_points
        integer(int64) :: started,now,rate,previous_bytes,budget
        type(display_cache_entry),allocatable :: resized(:)
        logical,allocatable :: covered(:,:)

        points=0.0_dp
        range_start=0
        deferred=.false.
        call mesh_covered_patches(s,covered)
        call system_clock(started,rate)
        associate(cache=>s%display_cache)
            if(cache%document/=s%document%document_revision)then
                do rank=1,3
                    if(allocated(cache%ranks(rank)%entries))deallocate(cache%ranks(rank)%entries)
                end do
                cache%grid_bytes=0
                cache%document=s%document%document_revision
            end if
            ! Snapshot only when a settled view actually requests work. Share
            ! the same budget with the asynchronous completion check.
            if(cache%view%point_limit==0)then
                budget=operation_memory_budget()
                if(cache%view%refinement_mib>0)budget=min(budget,cache%view%refinement_mib*1048576_int64)
                cache%view%point_limit=refinement_point_limit(int(cache%view%clip(3:4)),cache%view%visible_count,budget)
            end if
            scan: do rank=cache%next_rank,3
                if(.not.allocated(s%document%scene%catalog(rank)%entries))cycle scan
                count=size(s%document%scene%catalog(rank)%entries)
                first=1
                if(rank==cache%next_rank)first=cache%next_variant
                associate(list=>cache%ranks(rank))
                    if(.not.allocated(list%entries))allocate(list%entries(count))
                    if(size(list%entries)<count)then
                        allocate(resized(count))
                        do id=1,size(list%entries)
                            resized(id)%revision=list%entries(id)%revision
                            resized(id)%base=list%entries(id)%base
                            resized(id)%counts=list%entries(id)%counts
                            resized(id)%attempted=list%entries(id)%attempted
                            resized(id)%error=list%entries(id)%error
                            resized(id)%needs_pilot=list%entries(id)%needs_pilot
                            do grid=1,6
                                call move_alloc(list%entries(id)%grids(grid)%points,resized(id)%grids(grid)%points)
                            end do
                        end do
                        call move_alloc(resized,list%entries)
                    end if
                    through=first-1
                    do id=first,count
                        cache%next_rank=rank
                        cache%next_variant=id
                        if(id>through)then
                            if(range_start>0)then
                                call system_clock(now)
                                if(now-started>=assessment_yield_ms*real(rate,dp)/1000.0_dp)then
                                    deferred=.true.
                                    exit scan
                                end if
                            end if
                            range_start=id
                            call assess_range(s,camera,rank,covered(:,rank),range_start,count,through,eligible)
                        end if
                        if(.not.eligible(id-range_start+1))cycle
                        associate(patch=>s%document%scene%catalog(rank)%entries(id)%patch,entry=>list%entries(id))
                            if(entry%needs_pilot)then
                                counts=1
                                ! Probe sparse axes at a density informed by their
                                ! control net without allocating a dense volume.
                                counts(:rank)=1+2*max(2,min(8,patch%control_counts(:rank)))
                            else
                                counts=display_sample_counts(entry%base,rank,entry%error, &
                                    sampling_scale(camera,patch%controls),entry%counts, &
                                    max_points=cache%view%point_limit,quality=s%viewport_quality)
                                if(all(counts==entry%base))then
                                    if(allocated(entry%grids(1)%points))then
                                        cache%grid_bytes=cache%grid_bytes-grid_bytes(entry)
                                        do grid=1,6
                                            if(allocated(entry%grids(grid)%points))deallocate(entry%grids(grid)%points)
                                        end do
                                        entry%counts=entry%base
                                        cache%dirty=.true.
                                    end if
                                    entry%attempted=0
                                    cycle
                                end if
                                if(all(counts==entry%counts).or.all(counts==entry%attempted))cycle
                                if(all(counts<=entry%counts))then
                                    previous_bytes=grid_bytes(entry)
                                    if(reuse_samples(entry,rank,counts))then
                                        cache%grid_bytes=cache%grid_bytes-previous_bytes+grid_bytes(entry)
                                        cache%dirty=.true.
                                        cycle
                                    end if
                                end if
                            end if
                            patch_points=max(display_point_count(counts,rank),real(size(patch%points,2),dp))+size(patch%controls,2)
                            if(associated(cache%batch))then
                                if(points+patch_points>batch_point_budget)exit scan
                            else
                                allocate(cache%batch)
                            end if
                            cache%batch%count=cache%batch%count+1
                            associate(job=>cache%batch%jobs(cache%batch%count))
                                job%kind=rank
                                job%variant=id
                                job%base=entry%base
                                job%counts=counts
                                job%document=cache%document
                                job%revision=entry%revision
                                job%bounds=patch%bounds
                                job%pilot=entry%needs_pilot
                                if(rank==3.and..not.job%pilot)job%reuse_axis=reusable_face_pair(entry,counts)
                                call s%document%patches%copy_geometry(rank,id,job%geometry)
                            end associate
                            points=points+patch_points
                            if(cache%batch%count==size(cache%batch%jobs).or.points>=batch_point_budget)exit scan
                        end associate
                    end do
                end associate
            end do scan
            if(.not.associated(cache%batch))return
            cache%next_rank=cache%batch%jobs(1)%kind
            cache%next_variant=cache%batch%jobs(1)%variant
            cache%worker=QThread_create(sample_display,cache%batch)
            if(cache%worker%isNull())then
                deallocate(cache%batch)
                deferred=.true.
                return
            end if
            call cache%worker%finished%connect(on_samples_finished,s)
            call cache%worker%start()
        end associate
    end subroutine schedule_samples

    subroutine on_samples_finished(data)
        class(*),intent(inout),optional :: data

        select type(s=>data)
        type is(studio_t)
            if(s%display_cache%timer%isNull())return
            ! A completed sample should not wait for the ray worker's fallback
            ! poll. Preserve the input and scrolling debounce timers.
            if(s%display_cache%timer%isActive())then
                if(s%display_cache%timer%interval()/=worker_poll_ms)return
            end if
            call s%display_cache%timer%start(0)
        end select
    end subroutine on_samples_finished

    subroutine sample_display(data)
        class(*),intent(inout),optional :: data
        integer :: i

        select type(batch=>data)
        type is(display_sample_batch)
            do i=1,batch%count
                if(QThread_isInterruptionRequested())return
                call sample_patch(batch%jobs(i))
            end do
        end select
    end subroutine sample_display

    subroutine sample_patch(job)
        type(display_sample_job),intent(inout) :: job
        real(rk),allocatable :: points(:,:)
        integer :: side

        if(.not.allocated(job%geometry))return
        do side=1,merge(6,1,job%kind==3)
            if(QThread_isInterruptionRequested())return
            if((side+1)/2==job%reuse_axis)cycle
            if(.not.sample_display_grid(job%geometry,job%counts,real(job%bounds,rk),side,points))return
            job%grids(side)%points=real(points,dp)
            deallocate(points)
        end do
        if(job%pilot)call measure_pilot_grid(job)
        job%valid=.true.
    end subroutine sample_patch

    subroutine measure_pilot_grid(job)
        type(display_sample_job),intent(inout) :: job
        real(dp) :: deviation(3),spacing_ratio(3)
        integer :: axes(2),counts(3),side,axis

        if(job%kind==3)then
            do side=1,6
                axis=(side+1)/2
                axes=[mod(axis,3)+1,mod(axis+1,3)+1]
                counts=[job%counts(axes),1]
                deviation=display_sampling_error(job%grids(side)%points,counts,2)
                job%error(axes)=max(job%error(axes),deviation(:2))
            end do
        else
            job%error=display_sampling_error(job%grids(1)%points,job%counts,job%kind)
        end if
        spacing_ratio=real(job%counts-1,dp)/real(max(1,job%base-1),dp)
        job%error=job%error*spacing_ratio**2
    end subroutine measure_pilot_grid

    logical function display_source_matches(s,job) result(matches)
        type(studio_t),intent(in) :: s
        type(display_sample_job),intent(in) :: job

        matches=.false.
        if(job%document/=s%document%document_revision.or.job%document/=s%display_cache%document)return
        associate(patches=>s%document%scene%catalog(job%kind))
            if(.not.allocated(patches%entries))return
            if(job%variant>size(patches%entries))return
            if(s%document%patches%patch_revision(job%kind,job%variant)/=job%revision)return
            matches=all(job%base==patches%entries(job%variant)%patch%sample_counts)
        end associate
    end function display_source_matches

    subroutine collect_samples(s,changed)
        type(studio_t),intent(inout) :: s
        logical,intent(out) :: changed
        integer :: i,side,wanted(3)
        logical :: ready
        type(camera_t) :: camera

        changed=.false.
        associate(cache=>s%display_cache)
            call cache%worker%wait()
            call cache%worker%delete()
            ready=refinement_available(s)
            if(ready)ready=prepare_camera(s,camera)
            do i=1,cache%batch%count
                associate(job=>cache%batch%jobs(i))
                    if(.not.display_source_matches(s,job))cycle
                    associate(entry=>cache%ranks(job%kind)%entries(job%variant))
                        if(job%pilot)then
                            entry%needs_pilot=.false.
                            if(job%valid)entry%error=max(entry%error,job%error)
                        else if(ready)then
                            wanted=display_sample_counts(entry%base,job%kind,entry%error, &
                                sampling_scale(camera,s%document%scene%catalog(job%kind)%entries(job%variant)%patch%controls),entry%counts, &
                                max_points=cache%view%point_limit,quality=s%viewport_quality)
                            if(job%reuse_axis>0)then
                                if(reusable_face_pair(entry,job%counts)/=job%reuse_axis)then
                                    entry%attempted=0
                                    cycle
                                end if
                            end if
                            if(all(wanted==job%counts))then
                                entry%attempted=job%counts
                                if(job%valid)then
                                    cache%grid_bytes=cache%grid_bytes-grid_bytes(entry)
                                    do side=1,merge(6,1,job%kind==3)
                                        if((side+1)/2==job%reuse_axis)cycle
                                        call move_alloc(job%grids(side)%points,entry%grids(side)%points)
                                    end do
                                    cache%grid_bytes=cache%grid_bytes+grid_bytes(entry)
                                    entry%counts=job%counts
                                    changed=.true.
                                end if
                            else
                                entry%attempted=0
                            end if
                        else
                            entry%attempted=0
                        end if
                    end associate
                end associate
            end do
            deallocate(cache%batch)
        end associate
    end subroutine collect_samples

    subroutine finish_display_refinement(s)
        use forcad_studio_progressive, only: stop_output
        type(studio_t),intent(inout) :: s

        associate(cache=>s%display_cache)
            call stop_output(s,redraw=.false.)
            if(.not.s%output_timer%isNull())call s%output_timer%delete()
            if(.not.s%orbit_timer%isNull())call s%orbit_timer%delete()
            if(.not.cache%timer%isNull())then
                call cache%timer%stop()
                call cache%timer%delete()
            end if
            if(.not.cache%panel_scroll_timer%isNull())call cache%panel_scroll_timer%delete()
            call s%status%endProgress(cache%refine_job)
            call cache%discard_pass(s%status)
            cache%redraw_requested=.false.
            call collect_visibility(s,discard=.true.)
            if(.not.associated(cache%batch))return
            if(.not.cache%worker%isNull())then
                call cache%worker%requestInterruption()
                call cache%worker%wait()
                call cache%worker%delete()
            end if
            deallocate(cache%batch)
        end associate
    end subroutine finish_display_refinement

end module forcad_studio_refinement
