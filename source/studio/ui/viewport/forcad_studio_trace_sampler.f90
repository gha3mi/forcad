! A Studio trace owns one numerical thread between frame preparation and
! reconstruction. It checks interruption between bounded Render packets.
! GUI work, including all display images, stays on the caller's thread.
module forcad_studio_trace_sampler
    use, intrinsic :: iso_fortran_env, only: int64,dp=>real64
    use qt, only: QThread_create,QThread_isInterruptionRequested,QThread_msleep
    use forcad_render, only: image_t => image, render_context, texture_t => texture, texture_transfer
    use forcad_studio_display_cache, only: sampling_work,trace_sampler,viewport_light_cache
    use forcad_studio_viewport_camera, only: viewport_thread_count
    implicit none(type,external)
    private
    public :: begin_sampling,end_sampling,receive_samples,resume_sampling,request_samples,advance_packet,worker_image_ready

contains

    subroutine begin_sampling(cache,images,lit,budget)
        type(viewport_light_cache),intent(inout) :: cache
        type(texture_t),allocatable,intent(in) :: images(:)
        logical,intent(in) :: lit
        integer(int64),intent(in) :: budget
        integer(int64) :: required,prior
        integer :: stat
        logical :: concurrent,ok
        ! Without OpenMP synchronization, keep advancing on the GUI thread.
        concurrent=.false.
        !$ concurrent=.true.
        if(.not.concurrent)return
        associate(job=>cache%output,q=>cache%output%sampler)
            if(.not.job%staging%pending())then
                q%extent=[size(job%image%rgb,2),size(job%image%rgb,3)]
                required=product(int(q%extent,int64))*job%settings%bytes_per_pixel()
                job%staging%remaining=min(required,budget-required)
            end if
            prior=job%staging%remaining
            call job%staging%advance(job%scene,images,ok)
            if(.not.ok)then
                job%staging=texture_transfer()
                q%cache_bytes=0
                return
            end if
            q%cache_bytes=q%cache_bytes+(prior-job%staging%remaining)
            if(job%staging%pending())return
            allocate(q%work,stat=stat)
            if(stat/=0)then
                job%staging=texture_transfer()
                q%cache_bytes=0
                return
            end if
            associate(w=>q%work)
                call move_alloc(job%staging%images,w%textures)
                q%thread=QThread_create(sample_loop,q%work)
                if(q%thread%isNull())then
                    q%cache_bytes=0
                    deallocate(q%work)
                    return
                end if
                w%light%camera=job%camera
                call w%light%set_display(job%key)
                if(job%key%point)w%light%position=job%camera%project(job%key%position)
                w%started=job%started
                w%packet=job%packet
                if(lit)then
                    if(job%frame==0)then
                        call cache%illumination%lights%move_to(w%illumination%lights)
                    else
                        call job%illumination%lights%move_to(w%illumination%lights)
                    end if
                end if
                call move_alloc(cache%shadows,w%shadows)
                call move_alloc(cache%illumination%sky,w%illumination%sky)
                call move_alloc(job%scene,w%scene)
                ! The allocated work object is stable through join. Establish
                ! its internal references here, before entering the Qt callback.
                w%light%visibility=>w%shadows%index
                w%light%scene=>w%scene
                if(allocated(w%illumination%sky))w%light%environment=>w%illumination%sky
                if(w%illumination%lights%count()>0)w%light%sources=>w%illumination%lights
                q%cache_bytes=q%cache_bytes+w%shadows%index%bytes()
                if(allocated(w%illumination%sky))q%cache_bytes=q%cache_bytes+w%illumination%sky%bytes()
                q%workspace_bytes=job%image%workspace_bytes()
                call job%image%handoff(w%image)
                call q%thread%start()
            end associate
        end associate
    end subroutine

    subroutine end_sampling(cache)
        type(viewport_light_cache),intent(inout) :: cache
        associate(job=>cache%output,q=>cache%output%sampler)
            if(.not.associated(q%work))return
            call q%join()
            associate(w=>q%work)
                nullify(w%light%visibility,w%light%scene,w%light%environment,w%light%sources)
                call move_alloc(w%shadows,cache%shadows)
                call move_alloc(w%illumination%sky,cache%illumination%sky)
                call move_alloc(w%scene,job%scene)
                if(job%frame==0.and.allocated(w%illumination%lights%items))call w%illumination%lights%move_to(cache%illumination%lights)
                q%workspace_bytes=0
                job%packet=w%packet
                job%work_ticks=job%work_ticks+w%ticks
                q%cache_bytes=0
            end associate
            deallocate(q%work)
        end associate
    end subroutine

    ! The ready bit transfers exclusive access to the image and counters.
    ! Sequential consistency publishes the payload before ownership changes.
    logical function published(w)
        type(sampling_work),intent(in) :: w
        !$omp atomic read seq_cst
        published=w%ready
    end function

    subroutine request_samples(q)
        type(trace_sampler),intent(in) :: q
        if(.not.associated(q%work))return
        !$omp atomic write seq_cst
        q%work%yield=.true.
    end subroutine

    ! Screenshot and display changes can request a synchronous handoff.
    ! The GUI is the only consumer. The timer will resume the waiting worker.
    logical function worker_image_ready(q) result(ready)
        type(trace_sampler),intent(in) :: q
        ready=.false.
        if(.not.associated(q%work))return
        call request_samples(q)
        do while(.not.published(q%work))
            if(.not.q%thread%isRunning())return
            call QThread_msleep(1)
        end do
        ready=.true.
    end function

    subroutine receive_samples(q,image,ready)
        type(trace_sampler),intent(inout) :: q
        type(image_t),intent(inout) :: image
        logical,intent(out) :: ready
        ready=published(q%work)
        if(ready)then
            q%workspace_bytes=0
            call q%work%image%handoff(image)
        end if
    end subroutine

    subroutine resume_sampling(q,image)
        type(trace_sampler),intent(inout) :: q
        type(image_t),intent(inout) :: image
        if(.not.associated(q%work))return
        q%workspace_bytes=image%workspace_bytes()
        call image%handoff(q%work%image)
        !$omp atomic write seq_cst
        q%work%yield=.false.
        !$omp atomic write seq_cst
        q%work%ready=.false.
    end subroutine

    subroutine sample_loop(data)
        class(*),optional,intent(inout) :: data
        select type(w=>data)
        type is(sampling_work)
            call sample_frame(w)
        end select
    end subroutine

    subroutine sample_frame(w)
        type(sampling_work),intent(inout) :: w
        integer(int64) :: since,finish,rate
        integer :: passes
        logical :: requested

        call system_clock(since,rate)
        do while(.not.QThread_isInterruptionRequested())
            passes=w%image%passes
            call advance_packet(w%image,w%light,w%textures,w%started,w%packet,w%ticks,finish,rate,w%error)
            !$omp atomic read seq_cst
            requested=w%yield
            if(.not.allocated(w%error).and..not.requested.and..not.w%image%finished.and. &
                w%image%passes==passes.and.finish-since<rate/10)cycle
            !$omp atomic write seq_cst
            w%ready=.true.
            do while(published(w))
                if(QThread_isInterruptionRequested())return
                call QThread_msleep(1)
            end do
            call system_clock(since)
        end do
    end subroutine

    subroutine advance_packet(image,light,images,started,packet,ticks,finish,rate,error)
        use fordebug, only: debug
        character(:),allocatable,intent(out) :: error
        type(debug) :: status
        type(image_t),intent(inout) :: image
        type(render_context),intent(in) :: light
        type(texture_t),allocatable,intent(in) :: images(:)
        integer(int64),intent(in) :: started
        integer,intent(inout) :: packet
        integer(int64),intent(inout) :: ticks
        integer(int64),intent(out) :: finish,rate
        integer(int64) :: now
        integer :: threads

        threads=viewport_thread_count(packet,64)
        call system_clock(now,rate)
        call image%advance(light,images,packet,threads,real(now-started,dp)/rate,status)
        if(status%has_error())error=status%get_message()
        call system_clock(finish)
        ticks=ticks+(finish-now)
        ! Keep cancellation responsive even when the per-ray cost changes.
        packet=max(1,min(65536,2*packet,nint(packet*min(2.0_dp,0.008_dp*rate/max(1_int64,finish-now)))))
    end subroutine
end module forcad_studio_trace_sampler
