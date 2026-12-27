module studio_progressive
    use, intrinsic :: iso_fortran_env, only: int64
    use studio_status_bar, only: progress_trace
    use qt, only: QTimer,QPainter,QPainter_SmoothPixmapTransform
    use forcad_camera, only: project_vertex
    use studio_materials, only: same_illumination
    use studio_lights, only: light_slots
    use forcad_raster, only: grid_lighting,display_rgb_row
    use forcad_progressive, only: render_settings,progressive_image
    use studio_state, only: studio_t,callback_workspace,dp,viewport_wireframe,paint_scene
    use studio_display_cache, only: render_job,viewport_light_cache
    use studio_system_memory, only: operation_memory_budget
    use studio_viewport_depth, only: viewport_image_t
    use studio_viewport_camera, only: viewport_thread_count,viewport_navigation_active
    use studio_presentation_text, only: integer_text
    use studio_edit_history, only: document_undo_stamp
    implicit none(type,external)
    private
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
            if(allocated(image%rgb))state='sampling'
            if(image%finished)state='finished'
        end associate
    end function

    subroutine set_output_settings(s,settings,error)
        type(studio_t),intent(inout) :: s
        type(render_settings),value :: settings
        character(:),allocatable,intent(out) :: error

        error='Choose valid output limits. Ambient occlusion requires zero diffuse bounces.'
        if(.not.settings%valid())return
        error='Choose Perspective to use an aperture.'
        if(settings%aperture>0.and..not.s%lens%perspective)return
        if(output_active(s))call stop_output(s)
        s%output_settings=settings
        error=''
    end subroutine

    subroutine start_output(s,settings,error)
        type(studio_t),intent(inout),target :: s
        type(render_settings),value :: settings
        character(:),allocatable,intent(out) :: error

        error='Turn on Geometry and Render and choose shaded faces first.'
        if(.not.s%display%geometry.or..not.s%display%render.or.s%viewport_style==viewport_wireframe)return
        error='Finish navigation before starting a still image.'
        if(viewport_navigation_active(s))return
        call set_output_settings(s,settings,error)
        if(len(error)>0)return
        if(s%output_timer%isNull())then
            s%output_timer=QTimer(s%surface)
            call s%output_timer%setSingleShot(.true.)
            call s%output_timer%timeout%connect(sample_output,s)
        end if
        if(.not.allocated(s%display_cache%lights))allocate(s%display_cache%lights)
        allocate(s%display_cache%lights%output)
        associate(job=>s%display_cache%lights%output)
            job%revision=s%document%document_revision
            job%stamp=document_undo_stamp(s%document)
        end associate
        call s%widgets%ribbon%trace_button%setText('Stop')
        call s%status%beginProgress(progress_trace,'Preparing trace',s%display_cache%lights%output%progress,cancellable=.true.)
        call s%surface%update()
        call s%output_timer%start(10)
    end subroutine

    subroutine stop_output(s,redraw)
        type(studio_t),intent(inout) :: s
        logical,optional,intent(in) :: redraw
        if(.not.output_active(s))return
        if(.not.s%output_timer%isNull())call s%output_timer%stop()
        call s%status%endProgress(s%display_cache%lights%output%progress)
        deallocate(s%display_cache%lights%output)
        if(.not.s%widgets%ribbon%trace_button%isNull())call s%widgets%ribbon%trace_button%setText('Trace')
        if(present(redraw))then
            if(.not.redraw)return
        end if
        call s%surface%update()
    end subroutine

    logical function output_changed(s,job) result(stale)
        type(studio_t),intent(in) :: s
        type(render_job),intent(in) :: job
        stale=.not.s%display%render.or..not.s%display%geometry.or.s%viewport_style==viewport_wireframe.or. &
            job%revision/=s%document%document_revision.or.job%stamp/=document_undo_stamp(s%document)
        if(.not.allocated(job%image%rgb))return
        stale=stale.or.s%surface%intProperty('studioSceneNeedsPaint',0)==paint_scene.or. &
            s%surface%width()*job%image%settings%scale/=size(job%image%rgb,2).or. &
            s%surface%height()*job%image%settings%scale/=size(job%image%rgb,3)
    end function

    logical function redisplay_output(s) result(reused)
        type(studio_t),intent(inout) :: s
        integer :: rows

        reused=.false.
        if(.not.output_active(s).or.s%display_cache%dirty.or.s%display_cache%redraw_requested)return
        associate(job=>s%display_cache%lights%output)
            if(.not.allocated(job%image%rgb))return
            if(job%revision/=s%document%document_revision)return
            if(.not.same_illumination(job%key,s%document%scene%light))return
            rows=job%image%offset/size(job%image%rgb,2)
            if(job%image%passes>0)rows=size(job%image%rgb,3)
            if(rows==0)return
            call publish_rows(s,job%image,1,rows,reused)
            if(reused)then
                job%stamp=document_undo_stamp(s%document)
                call s%surface%setProperty('studioSceneNeedsPaint',0)
            end if
        end associate
    end function

    subroutine sample_output(data)
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s
        integer(int64) :: now,rate,finish
        integer :: threads,passes,rows
        real(dp) :: samples
        type(grid_lighting) :: light
        type(viewport_light_cache),pointer :: cache
        type(render_job),pointer :: job
        logical :: ok
        character(:),allocatable :: message

        s=>callback_workspace(data)
        if(.not.associated(s))return
        if(.not.output_active(s))return
        cache=>s%display_cache%lights
        job=>cache%output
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
            if(s%display_cache%dirty.or. &
                s%display_cache%redraw_requested.or.associated(s%display_cache%rays).or.associated(s%display_cache%batch))then
                call s%output_timer%start(20)
                return
            end if
            if(.not.allocated(job%scene).or..not.allocated(cache%shadows))then
                call fail('Show a shaded surface or volume before tracing.')
                return
            end if
            if(cache%shadows%index%count()==0)then
                call fail('No visible faces to trace.')
                return
            end if
            if(.not.allocated(image%rgb))then
                call image%initialize(s%output_settings,s%surface%width(),s%surface%height(),operation_memory_budget(),ok)
                if(.not.ok)then
                    call fail('Not enough memory for this image. Reduce the output scale.')
                    return
                end if
                call system_clock(job%started)
                job%published=job%started
            end if
            ! The scene and source textures are read-only until this OpenMP
            ! packet joins. No pointer into a project survives the Qt callback.
            light%camera=job%camera
            light%light=job%key
            if(light%light%point)light%light%position=project_vertex(job%camera,job%key%position)
            light%scene=>job%scene
            light%visibility=>cache%shadows%index
            if(light_slots(s%document%scene%lights)>0.and.cache%prepared%count()>0)light%sources=>cache%prepared
            if(allocated(cache%environment))light%environment=>cache%environment
            threads=viewport_thread_count(job%packet,64)
            passes=image%passes
            call system_clock(now,rate)
            call image%advance(light,s%document%scene%textures%items,job%packet,threads,real(now-job%started,dp)/rate)
            call system_clock(finish)
            ! Aim for about 8 ms of work per event, including on expensive materials.
            job%packet=max(1,min(65536,2*job%packet,nint(job%packet*min(2.0_dp,0.008_dp*rate/max(1_int64,finish-now)))))
            if(image%finished.and.image%passes==0)then
                call fail('Time limit reached before the first sample. Increase the time or reduce the scale.')
                return
            end if
            if(image%finished.or.finish-job%published>=rate/10.or.image%passes/=passes)then
                rows=image%offset/size(image%rgb,2)
                if(image%passes/=passes.or.image%finished)rows=size(image%rgb,3)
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
                    call s%status%endProgress(job%progress)
                    call s%widgets%ribbon%trace_button%setText('Exit')
                    message='Still image · '//message//' · Use Screenshot to save'
                    if(image%unsupported)message=message//' · Ambiguous material boundaries'
                    call s%status%showMessage(message,8000,warning=image%unsupported)
                    return
                end if
                samples=image%passes+real(image%offset,dp)/(real(size(image%rgb,2),dp)*size(image%rgb,3))
                call s%status%updateProgress(job%progress,int(100.0_dp*samples/image%settings%samples), &
                    label='Tracing',detail=message)
            end if
            call s%output_timer%start(1)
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
        type(progressive_image),intent(in) :: image
        integer,intent(in) :: first,last
        type(viewport_image_t),intent(out) :: frame
        integer :: w,y
        w=size(image%rgb,2)
        call frame%create([w,last-first+1])
        if(.not.associated(frame%pixels))return
        !$omp parallel do schedule(static) num_threads(viewport_thread_count(last-first+1,32))
        do y=first,last
            call display_rgb_row(image%rgb(:,:,y),s%document%scene%light,frame%pixels(:w,y-first+1))
        end do
        !$omp end parallel do
    end subroutine

    subroutine publish_rows(s,image,first,last,ok)
        type(studio_t),intent(inout) :: s
        type(progressive_image),intent(in) :: image
        integer,intent(in) :: first,last
        logical,intent(out) :: ok
        type(viewport_image_t) :: frame
        type(QPainter) :: painter
        real(dp) :: scale

        call resolve(s,image,first,last,frame)
        ok=associated(frame%pixels)
        if(ok)then
            painter=QPainter(s%viewport_frame)
            ok=painter%isActive()
            if(ok)then
                scale=real(s%viewport_frame%height(),dp)/size(image%rgb,3)
                call painter%setRenderHint(QPainter_SmoothPixmapTransform)
                call painter%drawImage(0.0_dp,(first-1)*scale,real(s%viewport_frame%width(),dp),(last-first+1)*scale,frame%image)
                call painter%end()
                call s%surface%QWidget%update()
            end if
        end if
        call frame%release()
    end subroutine

    logical function save_output(s,path,max_dimension,linear) result(saved)
        use forcad_rgbe, only: write_rgbe
        logical,optional,intent(in) :: linear
        type(studio_t),intent(in) :: s
        character(*),intent(in) :: path
        integer,optional,intent(in) :: max_dimension
        type(viewport_image_t) :: frame,small
        type(QPainter) :: painter
        integer :: w,h
        real(dp) :: scale

        saved=.false.
        if(.not.output_active(s))return
        associate(job=>s%display_cache%lights%output)
            if(job%image%passes==0.or.output_changed(s,job))return
            if(present(linear))then
                if(linear)then
                    call write_rgbe(path,job%image%rgb,saved)
                    return
                end if
            end if
            w=size(job%image%rgb,2)
            h=size(job%image%rgb,3)
            call resolve(s,job%image,1,h,frame)
        end associate
        scale=1
        if(present(max_dimension))scale=min(1.0_dp,real(max_dimension,dp)/max(w,h))
        if(associated(frame%pixels))then
            if(scale==1)then
                saved=frame%image%save(path)
            else
                call small%create(max(1,nint(scale*[w,h])))
                if(associated(small%pixels))then
                    painter=QPainter(small%image)
                    if(painter%isActive())then
                        call painter%setRenderHint(QPainter_SmoothPixmapTransform)
                        call painter%drawImage(0,0,small%image%width(),small%image%height(),frame%image)
                        call painter%end()
                        saved=small%image%save(path)
                    end if
                end if
                call small%release()
            end if
        end if
        call frame%release()
    end function
end module studio_progressive
