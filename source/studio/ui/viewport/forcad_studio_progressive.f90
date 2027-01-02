module forcad_studio_progressive
    use, intrinsic :: iso_fortran_env, only: int64
    use, intrinsic :: iso_c_binding, only: c_int
    use forcad_studio_platform_files, only: create_private_child, open_directory, current_directory, remove_child
    use forcad_studio_status_bar, only: progress_trace
    use qt, only: QTimer,QPainter,QPainter_SmoothPixmapTransform
    use forcad_render, only: render_context, frame_plan, render_settings, image_t => image, default_raster, default_image
    use forcad_studio_units, only: display_length,unit_m
    use forcad_studio_frame_output, only: sequence_folder,commit_frame
    use forcad_studio_materials, only: same_illumination
    use forcad_studio_trace_sampler, only: begin_sampling,end_sampling,receive_samples,resume_sampling,request_samples, &
        advance_packet,worker_image_ready
    use forcad_studio_lights, only: light_slots
    use forcad_studio_state, only: studio_t,callback_workspace,dp,viewport_wireframe,paint_scene
    use forcad_studio_display_cache, only: render_job,viewport_light_cache
    use forcad_studio_system_memory, only: operation_memory_budget
    use forcad_studio_viewport_depth, only: viewport_image_t
    use forcad_studio_viewport_camera, only: viewport_thread_count,viewport_navigation_active
    use forcad_studio_labels, only: integer_text
    use forcad_studio_edit_history, only: document_undo_stamp

    implicit none(type,external)
    private
    public :: pause_output, set_output_paused, output_filter, output_motion, check_output_plan
    public :: set_output_settings,start_output,stop_output,output_active,save_output,output_state,output_changed,redisplay_output

contains

    logical function output_active(s)
        type(studio_t),intent(in) :: s
        output_active=allocated(s%display_cache%lights)
        if(output_active)output_active=allocated(s%display_cache%lights%output)
    end function

    function output_state(s) result(state)
        type(studio_t),intent(in) :: s
        character(:),allocatable :: state
        state='idle'
        if(.not.output_active(s))return
        associate(image=>s%display_cache%lights%output%image)
            state='preparing'
            if(allocated(image%rgb).or.associated(s%display_cache%lights%output%sampler%work))state='sampling'
            if(s%display_cache%lights%output%queue%pending())state='finishing'
            if(image%finished)state='finished'
            if(s%display_cache%lights%output%paused)state='paused'
        end associate
    end function

    function output_filter(s,applied) result(name)
        type(studio_t), intent(in) :: s
        logical, optional, intent(in) :: applied
        character(:), allocatable :: name
        logical :: effective

        effective=.false.
        if(present(applied))effective=applied
        name='raw'
        if(.not.output_active(s))then
            if(s%output_settings%guides.and..not.effective)name='spatial'
            if(s%output_temporal.and..not.effective)name='temporal'
            return
        end if
        associate(job=>s%display_cache%lights%output)
            if(effective)then
                name=trim(job%queue%applied_filter)
            else if(job%temporal)then
                name='temporal'
            else if(job%settings%guides)then
                name='spatial'
            end if
        end associate
    end function output_filter

    ! Resolve camera-relative defaults only for the native and Assistant orbit shortcuts.
    ! Explicit Render plans already contain the complete world transform.
    function output_motion(s,relative,up,target) result(motion)
        use forcad_render, only: camera_t => camera
        use forcad_studio_viewport_camera, only: prepare_camera
        type(studio_t),intent(in) :: s
        logical,optional,intent(out) :: relative
        real(dp),optional,intent(in) :: up(3),target(3)
        type(frame_plan) :: motion
        type(camera_t) :: camera
        logical :: empty

        if(present(relative))relative=s%orbit_relative
        if(output_active(s))then
            associate(job=>s%display_cache%lights%output)
                if(allocated(job%folder).and.job%origin>0)then
                    motion=job%motion
                    return
                end if
            end associate
        end if
        motion=s%orbit
        if(.not.s%orbit_relative)return
        if(present(up).and.present(target))then
            motion%axis=up
            motion%pivot=target
        else if(prepare_camera(s,camera,empty))then
            motion%axis=-camera%basis(2,:)
            motion%pivot=camera%center
        end if
    end function output_motion

    subroutine set_output_settings(s,settings,error,motion,bytes,relative,filter)
        type(studio_t),intent(inout) :: s
        type(render_settings),value :: settings
        character(:),allocatable,intent(out) :: error
        type(frame_plan),optional,intent(in) :: motion
        integer(int64),optional,intent(out) :: bytes
        logical,optional,intent(in) :: relative
        integer,optional,intent(in) :: filter
        integer :: mode

        mode=merge(1,0,settings%guides)
        if(present(filter))mode=filter
        call check_output_plan(s,settings,error,motion,mode,bytes)
        if(len(error)>0)return
        if(output_active(s).or.s%playhead>=0)then
            error='Finish playback or stop the active render before configuring another job.'
            if(present(bytes))bytes=0
            return
        end if
        if(present(motion))then
            s%orbit=motion
            s%orbit_relative=.false.
            if(present(relative))s%orbit_relative=relative
        end if
        settings%guides=mode>0
        s%output_settings=settings
        s%output_temporal=mode==2
    end subroutine set_output_settings

    subroutine pause_output(data)
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s
        character(:), allocatable :: error
        logical :: requested

        s=>callback_workspace(data)
        if(.not.associated(s))return
        if(.not.output_active(s))return
        requested = .not. s%display_cache%lights%output%paused
        call set_output_paused(s, requested, error)
        if (len(error)>0) call s%status%showMessage(error, 3000, warning=.true.)
    end subroutine pause_output

    subroutine set_output_paused(s, paused, error)
        type(studio_t), intent(inout) :: s
        logical, intent(in) :: paused
        character(:), allocatable, intent(out) :: error
        integer(int64) :: now

        error = 'Pause and resume require a running frame sequence.'
        if (.not. output_active(s)) return
        associate(job=>s%display_cache%lights%output)
            if (.not.allocated(job%folder) .or. job%image%finished) return
            error = ''
            if (job%paused .eqv. paused) return
            call system_clock(now)
            job%paused=paused
            if(job%paused)then
                job%paused_at=now
                call request_samples(job%sampler)
                call s%output_timer%stop()
                call s%widgets%ribbon%trace_pause%setText('Resume')
            else
                if(job%origin>0)job%origin=job%origin+(now-job%paused_at)
                call s%widgets%ribbon%trace_pause%setText('Pause')
                call s%output_timer%start(1)
            end if
        end associate
    end subroutine

    subroutine check_output_plan(s,settings,error,motion,filter,bytes)
        type(studio_t),intent(in) :: s
        type(render_settings),value :: settings
        character(:),allocatable,intent(out) :: error
        type(frame_plan),optional,intent(in) :: motion
        integer,optional,intent(in) :: filter
        integer(int64),optional,intent(out) :: bytes
        integer :: mode,w,h
        integer(int64) :: disk

        if(present(bytes))bytes=0
        mode=merge(1,0,settings%guides)
        if(present(filter))mode=filter

        settings%guides=mode>0
        error='Choose a valid reconstruction mode. Filtering requires complete passes without a time limit.'
        if(mode<0.or.mode>2.or.(mode/=0.and.settings%seconds/=0))return
        error='Temporal reconstruction requires a frame sequence.'
        if(mode==2.and..not.present(motion))return
        error='Choose a smaller output or disable reconstruction to fit available memory.'
        if(.not.settings%is_valid())then
            error='Choose valid output limits. A pilot needs positive Error and no time limit.'
            return
        end if
        if(min(s%surface%width(),s%surface%height())<1)then
            error='Open a viewport with positive dimensions.'
            return
        end if
        if(int(s%surface%width(),int64)*s%surface%height()>operation_memory_budget()/ &
            settings%bytes_per_pixel()/settings%scale**2/merge(mode+1,1,mode>0))return
        error='Choose Perspective to use an aperture.'
        if(settings%aperture>0.and..not.s%lens%perspective)return
        if(present(motion))then
            error='Choose valid frame settings and disable the still time limit.'
            if(.not.motion%is_valid().or.settings%seconds/=0)return
            error='Reduce the frame dimensions or output scale.'
            if(.not.default_image%fits_hdr(s%surface%width(),s%surface%height(),scale=settings%scale))return
            w=s%surface%width()*settings%scale
            h=s%surface%height()*settings%scale
            disk=motion%disk_bytes(w,h)
            if(disk<=0.or.disk>huge(disk)/merge(2,1,mode>0))return
            if(present(bytes))bytes=disk*merge(2,1,mode>0)
        end if
        error=''
    end subroutine check_output_plan

    subroutine start_output(s,settings,error,motion,folder,filter,parent,leaf,relative)
        type(studio_t),intent(inout),target :: s
        type(render_settings),value :: settings
        character(:),allocatable,intent(out) :: error
        type(frame_plan),optional,intent(in) :: motion
        character(*),optional,intent(in) :: folder,leaf
        integer,optional,intent(in) :: filter
        integer(c_int),optional,intent(inout) :: parent
        logical,optional,intent(in) :: relative
        integer(c_int) :: destination,ignored
        integer :: mode
        character(:),allocatable :: path

        error='Supply a frame plan and output folder together.'
        if(present(motion).neqv.present(folder))return
        if(present(parent).neqv.present(leaf))return
        if(present(parent).and..not.present(folder))return
        mode=merge(1,0,settings%guides)
        if(present(filter))mode=filter
        settings%guides=mode>0
        call check_output_plan(s,settings,error,motion,mode)
        if(len(error)>0)return
        error='Turn on Geometry and Render and choose shaded faces first.'
        if(.not.s%display%geometry.or..not.s%display%render.or.s%viewport_style==viewport_wireframe)return
        error='Finish navigation before starting a still image.'
        if(viewport_navigation_active(s).or.s%playhead>=0)return
        error='Stop the current render before starting another job.'
        if(output_active(s))return
        destination=-1
        if(present(motion))then
            error='Choose a parent folder for the frame sequence.'
            if(len_trim(folder)==0)return
            error='Cannot create a new animation directory.'
            if(present(parent))then
                if(.not.create_private_child(parent,leaf))return
                destination=open_directory(parent,leaf)
                if(destination<0)then
                    ignored=remove_child(parent,leaf,1_c_int)
                    return
                end if
                path=folder
            else
                path=sequence_folder(folder)
                if(len(path)==0)return
                destination=open_directory(current_directory,path)
                if(destination<0)then
                    ignored=remove_child(current_directory,path,1_c_int)
                    return
                end if
            end if
        end if

        ! Publication begins only after validation and output reservation succeed.
        s%output_settings=settings
        s%output_temporal=mode==2
        error=''
        if(s%output_timer%isNull())then
            s%output_timer=QTimer(s%surface)
            call s%output_timer%setSingleShot(.true.)
            call s%output_timer%timeout%connect(sample_output,s)
        end if
        if(.not.allocated(s%display_cache%lights))allocate(s%display_cache%lights)
        allocate(s%display_cache%lights%output)
        associate(job=>s%display_cache%lights%output)
            if(present(motion))then
                job%queue%destination=destination
                if(present(parent))then
                    job%queue%parent=parent
                    job%queue%leaf=leaf
                    parent=-1
                else
                    job%queue%leaf=path
                end if
                job%motion=motion
                s%orbit=job%motion
                s%orbit_relative=.false.
                if(present(relative))s%orbit_relative=relative
                call move_alloc(path,job%folder)
                job%temporal=mode==2
                call s%widgets%ribbon%orbit_play%setVisible(.false.)
                call s%widgets%ribbon%trace_pause%setText('Pause')
                call s%widgets%ribbon%trace_pause%setVisible(.true.)
            end if
            job%settings=settings
            job%direct=s%options%nurbs()
            job%revision=s%document%document_revision
            job%stamp=document_undo_stamp(s%document)
        end associate
        call s%widgets%ribbon%trace_button%setText('Stop')
        call s%status%beginProgress(progress_trace,'Preparing trace',s%display_cache%lights%output%progress_id,cancellable=.true.)
        call s%surface%update()
        call s%output_timer%start(10)
    end subroutine

    subroutine stop_output(s,redraw)
        type(studio_t),intent(inout) :: s
        logical,optional,intent(in) :: redraw
        if(.not.output_active(s))return
        if(associated(s%display_cache%rays).and.s%display_cache%lights%output%direct)then
            call s%display_cache%ray_worker%requestInterruption()
        end if
        if(allocated(s%display_cache%events))s%display_cache%events%resets=s%display_cache%events%resets+1
        if(.not.s%output_timer%isNull())call s%output_timer%stop()
        call s%status%endProgress(s%display_cache%lights%output%progress_id)
        if(.not.s%widgets%ribbon%trace_pause%isNull())call s%widgets%ribbon%trace_pause%setVisible(.false.)
        call end_sampling(s%display_cache%lights)
        deallocate(s%display_cache%lights%output)
        associate(c=>s%widgets%ribbon)
            if(.not.c%trace_button%isNull())then
                call c%orbit_play%setVisible(c%lens_page%currentIndex()>=8)
                call c%trace_button%setText(trim(merge('Export','Trace ',c%lens_page%currentIndex()>=8)))
            end if
        end associate
        if(present(redraw))then
            if(.not.redraw)return
        end if
        call s%surface%update()
    end subroutine

    logical function output_changed(s,job) result(stale)
        type(studio_t),intent(in) :: s
        type(render_job),intent(in) :: job
        stale=.not.s%display%render.or..not.s%display%geometry.or.s%viewport_style==viewport_wireframe.or. &
            (job%direct.neqv.s%options%nurbs()).or..not.job%is_current(s%document%document_revision,document_undo_stamp(s%document))
        if(job%origin>0)stale=stale.or.s%surface%intProperty('studioSceneNeedsPaint',0)==paint_scene
        if(associated(job%sampler%work))then
            stale=stale.or.any(job%sampler%extent/=[s%surface%width(),s%surface%height()]*job%settings%scale)
            return
        end if
        if(.not.allocated(job%image%rgb))return
        stale=stale.or. &
            s%surface%width()*job%image%settings%scale/=size(job%image%rgb,2).or. &
            s%surface%height()*job%image%settings%scale/=size(job%image%rgb,3)
    end function

    logical function redisplay_output(s) result(reused)
        type(studio_t),intent(inout) :: s

        reused=.false.
        if(.not.output_active(s).or.s%display_cache%dirty.or.s%display_cache%redraw_requested)return
        associate(job=>s%display_cache%lights%output)
            if(allocated(job%folder))return
            if(job%revision/=s%document%document_revision.or.(job%direct.neqv.s%options%nurbs()))return
            if(.not.same_illumination(job%key,s%document%scene%light))return
            if(worker_image_ready(job%sampler))then
                call redisplay(job%sampler%work%image)
            else
                call redisplay(job%image)
            end if
            if(reused)then
                job%stamp=document_undo_stamp(s%document)
                call s%surface%setProperty('studioSceneNeedsPaint',0)
            end if
        end associate
    contains
        subroutine redisplay(image)
            type(image_t),intent(in) :: image
            integer :: rows
            rows=image%ready_rows()
            if(rows==0)return
            call publish_rows(s,image,1,rows,reused)
        end subroutine
    end function

    subroutine sample_output(data)
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s
        integer(int64) :: rate,finish,budget,eta
        integer :: passes,rows
        real(dp) :: samples
        type(render_context) :: light
        type(viewport_light_cache),pointer :: cache
        type(render_job),pointer :: job
        logical :: ok,lit,starting
        character(:),allocatable :: message

        s=>callback_workspace(data)
        if(.not.associated(s))return
        if(.not.output_active(s))return
        cache=>s%display_cache%lights
        job=>cache%output
        if(job%paused)return
        associate(image=>job%image)
            if(s%surface%boolProperty('studioSceneNeedsPaint').or.allocated(s%display_cache%pass))then
                call s%output_timer%start(20)
                return
            end if
            if(output_changed(s,job))then
                call stop_output(s)
                return
            end if
            if(allocated(cache%visibility_warning).or.cache%sky_failed)then
                call stop_output(s)
                return
            end if
            ! Do not trace against provisional grids or a detached index.
            if(s%display_cache%redraw_requested.or.associated(s%display_cache%rays).or. &
                (.not.s%options%nurbs().and.(s%display_cache%dirty.or.associated(s%display_cache%batch))))then
                call s%output_timer%start(20)
                return
            end if
            if(job%queue%pending())then
                if(job%queue%busy())then
                    call s%output_timer%start(5)
                    return
                end if
                call job%queue%collect(image,job%filtered,ok)
                if(.not.ok)then
                    call fail('Could not finish the frame. Check disk space or try raw output.')
                    return
                end if
                passes=image%passes
                call system_clock(finish,rate)
            else
                passes=image%passes
                if(associated(job%sampler%work))then
                    call receive_samples(job%sampler,image,ok)
                    if(.not.ok)then
                        if(.not.job%sampler%thread%isRunning())then
                            call fail('The trace worker stopped unexpectedly.')
                            return
                        end if
                        call s%output_timer%start(3)
                        return
                    end if
                    if(allocated(job%sampler%work%error))then
                        call move_alloc(job%sampler%work%error,message)
                        call fail(message)
                        return
                    end if
                    if(image%finished)call end_sampling(cache)
                    call system_clock(finish,rate)
                else
                    if(.not.allocated(job%scene).or..not.allocated(cache%shadows))then
                        call fail('Show a shaded surface or volume before tracing.')
                        return
                    end if
                    if(job%direct.neqv.cache%shadows%sources%direct)then
                        call fail('The visibility scene does not match the requested CAD geometry.')
                        return
                    end if
                    if(cache%shadows%index%count()==0)then
                        call fail('No visible faces to trace.')
                        return
                    end if
                    lit=light_slots(s%document%scene%lights)>0.and.cache%illumination%lights%count()>0
                    starting=.not.allocated(image%rgb)
                    budget=0
                    if(starting)then
                        if(job%frame==0)then
                            job%base=job%camera
                            if(s%orbit_relative)then
                                job%motion%axis=-job%base%basis(2,:)
                                job%motion%pivot=job%base%center
                            end if
                            call system_clock(job%origin)
                        end if
                        budget=operation_memory_budget()
                        if(job%settings%guides)budget=budget/merge(3,2,job%temporal)
                        call job%begin_frame(job%settings,s%surface%width(),s%surface%height(),budget, &
                            s%document%document_revision,document_undo_stamp(s%document),ok)
                        if(ok.and.job%frame>0.and.cache%illumination%lights%count()>0)then
                            call job%illumination%lights%prepare(cache%inputs,job%camera,display_length(1.0_dp,s%document%model_unit,unit_m),ok)
                        end if
                        if(.not.ok)then
                            call fail('Not enough memory for this image. Reduce the output scale.')
                            return
                        end if
                        call system_clock(job%started)
                        job%published=job%started
                    end if
                    if(starting.or.job%staging%pending())then
                        call begin_sampling(cache,s%document%scene%textures%items,lit,budget)
                        if(associated(job%sampler%work).or.job%staging%pending())then
                            call s%output_timer%start(3)
                            return
                        end if
                    end if
                    ! Low-memory and serial fallback. No borrowed pointers survive this callback.
                    light%camera=job%camera
                    call light%set_display(job%key)
                    if(light%point)light%position=job%camera%project(job%key%position)
                    light%scene=>job%scene
                    light%visibility=>cache%shadows%index
                    if(lit)light%sources=>cache%illumination%lights
                    if(job%frame>0.and.associated(light%sources))light%sources=>job%illumination%lights
                    if(allocated(cache%illumination%sky))light%environment=>cache%illumination%sky
                    call advance_packet(image,light,s%document%scene%textures%items,job%started,job%packet, &
                        job%work_ticks,finish,rate,message)
                    if(allocated(message))then
                        call fail(message)
                        return
                    end if
                end if
                if(image%finished.and.image%passes==0)then
                    call fail('Time limit reached before the first sample. Increase the time or reduce the scale.')
                    return
                end if
                if(image%finished.and.(image%settings%guides.or.allocated(job%folder)))then
                    call job%queue%submit(image,job%camera,job%previous,job%prior_camera,job%folder,job%temporal, &
                        viewport_thread_count(size(image%rgb,3),32),ok)
                    if(.not.ok)then
                        call fail('Could not queue frame output. Check memory and permissions.')
                        return
                    end if
                    call s%output_timer%start(5)
                    return
                end if
            end if
            if(image%finished.or.finish-job%published>=rate/10.or.image%passes/=passes)then
                rows=image%ready_rows(passes)
                ! Reconstruct the final scaled image in one pass so neighboring
                ! rows use the same filter at every intermediate tile boundary.
                if(image%finished)job%rows=0
                if(rows>job%rows)then
                    call publish_rows(s,image,job%rows+1,rows,ok)
                    if(.not.ok)then
                        call fail('Could not display the image. Reduce the output scale.')
                        return
                    end if
                    job%rows=rows
                    if(rows==size(image%rgb,3))job%rows=0
                end if
                job%published=finish
                message=integer_text(image%passes)//' / '//integer_text(image%settings%samples)//' samples'
                if(image%finished)then
                    if(allocated(job%folder))then
                        call commit_frame(job%renderer_t,job%queue,ok)
                        if(.not.ok)then
                            call fail('Cannot save a completed frame. Check disk space and permissions.')
                            return
                        end if
                        if(job%frame+1<job%motion%frames)then
                            if(allocated(job%filtered))deallocate(job%filtered)
                            if(job%temporal)then
                                job%prior_camera=job%camera
                                call image%handoff(job%previous,history=.true.)
                            end if
                            job%image=image_t(settings=render_settings())
                            job%frame=job%frame+1
                            job%rows=0
                            call s%output_timer%start(1)
                            return
                        end if
                        call s%widgets%ribbon%trace_pause%setVisible(.false.)
                    end if
                    call s%status%endProgress(job%progress_id)
                    call s%widgets%ribbon%trace_button%setText('Exit')
                    message='Still image · '//message//' · Use Screenshot to save'
                    if(allocated(job%folder))message=integer_text(job%motion%frames)//' frames saved in '//job%folder
                    if(image%unresolved>0)then
                        message=message//' · Unresolved NURBS intersections'
                    else if(image%unsupported)then
                        message=message//' · Ambiguous material boundaries'
                    end if
                    call s%status%showMessage(message,8000,warning=image%unsupported)
                    return
                end if
                samples=image%progress()
                if(image%is_estimating())message='Estimating sample counts'
                if(allocated(job%folder))then
                    message=integer_text(job%frame+1)//' / '//integer_text(job%motion%frames)//' frames · '//message
                    if(job%frame>0)then
                        eta=int(real(finish-job%origin,dp)/rate*(job%motion%frames/(job%frame+samples)-1),int64)
                        if(eta<huge(0))message=message//' · ~'//integer_text(int(eta))//' s'
                    end if
                end if
                call s%status%updateProgress(job%progress_id,int(100.0_dp*(job%frame+samples)/job%motion%frames), &
                    label='Tracing',detail=message)
            end if
            call resume_sampling(job%sampler,image)
            call s%output_timer%start(merge(3,1,associated(job%sampler%work)))
        end associate
    contains
        subroutine fail(reason)
            character(*),intent(in) :: reason
            call stop_output(s)
            call s%status%showMessage(reason,6000,warning=.true.)
        end subroutine
    end subroutine

    subroutine resolve(s,image,first,last,frame)
        type(studio_t),intent(in) :: s
        type(image_t),intent(in) :: image
        integer,intent(in) :: first,last
        type(viewport_image_t),intent(out) :: frame
        integer :: w,y
        w=size(image%rgb,2)
        call frame%create([w,last-first+1])
        if(.not.associated(frame%pixels))return
        !$omp parallel do schedule(static) num_threads(viewport_thread_count(last-first+1,32))
        do y=first,last
            if(allocated(s%display_cache%lights%output%filtered))then
                call default_raster%display_rgb_row(s%display_cache%lights%output%filtered(:,:,y),s%document%scene%light, &
                    frame%pixels(:w,y-first+1))
            else
                call default_raster%display_rgb_row(image%rgb(:,:,y),s%document%scene%light,frame%pixels(:w,y-first+1))
            end if
        end do
        !$omp end parallel do
    end subroutine

    subroutine publish_rows(s,image,first,last,ok)
        type(studio_t),intent(inout) :: s
        type(image_t),intent(in) :: image
        integer,intent(in) :: first,last
        logical,intent(out) :: ok
        type(viewport_image_t) :: frame
        type(QPainter) :: painter
        real(dp) :: scale

        call resolve(s,image,first,last,frame)
        ok=associated(frame%pixels)
        if(ok)then
            nullify(frame%pixels)
            painter=QPainter(s%viewport_frame)
            ok=painter%isActive()
            if(ok)then
                scale=real(s%viewport_frame%height(),dp)/size(image%rgb,3)
                call painter%setRenderHint(QPainter_SmoothPixmapTransform)
                call painter%drawImage(0.0_dp,(first-1)*scale,real(s%viewport_frame%width(),dp),(last-first+1)*scale,frame%image)
                call painter%end()
                associate(job=>s%display_cache%lights%output)
                    if(.not.allocated(job%filtered))job%queue%applied_filter='raw'
                end associate
                call s%surface%QWidget%update()
            end if
        end if
        call frame%release()
    end subroutine

    logical function save_output(s,path,max_dimension,linear) result(saved)
        use forcad_studio_background, only: save_capture_hdr,save_capture_image
        logical,optional,intent(in) :: linear
        type(studio_t),intent(inout) :: s
        character(*),intent(in) :: path
        integer,optional,intent(in) :: max_dimension
        type(viewport_image_t) :: frame,small
        type(QPainter) :: painter
        integer :: w,h
        real(dp) :: scale

        saved=.false.
        if(.not.output_active(s))return
        associate(job=>s%display_cache%lights%output)
            if(output_changed(s,job))return
            if(worker_image_ready(job%sampler))then
                call capture(job%sampler%work%image)
            else
                call capture(job%image)
            end if
        end associate
        if(.not.associated(frame%pixels))then
            call frame%release()
            return
        end if
        w=frame%image%width()
        h=frame%image%height()
        scale=1
        if(present(max_dimension))scale=min(1.0_dp,real(max_dimension,dp)/max(w,h))
        nullify(frame%pixels)
        if(scale==1)then
            saved=save_capture_image(s,path,frame%image)
        else
            call small%create(max(1,nint(scale*[w,h])))
            if(associated(small%pixels))then
                nullify(small%pixels)
                painter=QPainter(small%image)
                if(painter%isActive())then
                    call painter%setRenderHint(QPainter_SmoothPixmapTransform)
                    call painter%drawImage(0,0,small%image%width(),small%image%height(),frame%image)
                    call painter%end()
                    saved=save_capture_image(s,path,small%image)
                end if
            end if
            call small%release()
        end if
        call frame%release()
    contains
        subroutine capture(image)
            type(image_t),intent(in) :: image
            if(.not.allocated(image%rgb))return
            if(image%passes==0.or.image%is_estimating())return
            if(present(linear))then
                if(linear)then
                    saved=save_capture_hdr(s,path,image%rgb)
                    return
                end if
            end if
            call resolve(s,image,1,size(image%rgb,3),frame)
        end subroutine
    end function
end module forcad_studio_progressive
