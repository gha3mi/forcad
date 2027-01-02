! The workspace timer owns presentation. The solver supplies complete
! samples on its own worker, independent of the display frame rate.
module forcad_studio_playback
    use, intrinsic :: iso_fortran_env, only: int64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use qt, only: QTimer
    use fordebug, only: debug_error
    use forcad_core, only: rk, diagnostic, analysis_data
    use forcad_studio_document, only: attach_project, project_document
    use forcad_studio_selection, only: selection_target_t, selection_mesh
    use forcad_studio_field_controls, only: sync_time_controls
    use forcad_studio_state, only: studio_t, callback_workspace
    use forcad_studio_result_stream, only: result_reader
    implicit none(type, external)
    private
    public :: set_workspace_time, connect_source, disconnect_source, sync_time_controls, install_recording

contains

    subroutine invalid(err,message)
        type(diagnostic), intent(out) :: err
        character(*), intent(in) :: message
        call err%set(code=2273,category='viewport',location='playback',severity=debug_error,message=message, &
            suggestion='Check the active field, source revision and time controls.')
    end subroutine

    subroutine schedule(s)
        type(studio_t), target, intent(inout) :: s
        if(s%result_timer%isNull())then
            s%result_timer=QTimer(s%surface)
            call s%result_timer%setSingleShot(.true.)
            call s%result_timer%timeout%connect(advance,s)
        end if
        call s%result_timer%start(16)
    end subroutine

    subroutine set_workspace_time(s,err,step,time,interpolate,playing,speed,loop,follow,global_range)
        type(studio_t), target, intent(inout) :: s
        type(diagnostic), intent(out) :: err
        integer, optional, intent(in) :: step
        real(rk), optional, intent(in) :: time,speed
        logical, optional, intent(in) :: interpolate,playing,loop,follow,global_range
        type(project_document), target :: project
        integer :: n
        logical :: run,seek

        if(s%project_busy(err,'playback'))return
        associate(clock=>s%document%timeline)
            if(.not.s%document%field_visible().or..not.clock%ready.or.clock%index<1)then
                call invalid(err,'Display a recorded or live result first.')
                return
            end if
            seek=present(step).or.present(time)
            if(clock%live)then
                if(seek.or.present(playing).or.present(speed).or.present(loop).or.present(interpolate).or.present(global_range))then
                    call invalid(err,'Use Follow to pause or resume a live display.')
                    return
                end if
                if(present(follow))clock%follow=follow
                call sync_time_controls(s)
                return
            end if
            if(present(speed))then
                if(.not.ieee_is_finite(speed).or.speed<=0)then
                    call invalid(err,'Use a positive finite playback speed.')
                    return
                end if
            end if
            run=clock%playing.and..not.seek
            if(present(playing))run=playing
            n=s%document%fields%entries(clock%index)%data%step_count()
            if(present(follow).or.(run.and.n<2))then
                call invalid(err,'Play requires two recorded steps. Follow requires a live source.')
                return
            end if
            call attach_project(project,s%document,s%viewport_settings)
            if(run.and..not.seek.and.clock%step==n)then
                call project%set_time(step=1,interpolate=interpolate,global_range=global_range)
            else
                call project%set_time(step,time,interpolate,global_range)
            end if
            err=project%err
            if(.not.err%ok)return
            if(present(speed))clock%speed=speed
            if(present(loop))clock%loop=loop
            clock%playing=run
            if(run)then
                call system_clock(clock%started)
                clock%origin=clock%time
                call schedule(s)
            end if
        end associate
        call s%result_error%reset()
        call sync_time_controls(s)
        call s%surface%update()
    end subroutine

    subroutine advance(data)
        class(*), optional, intent(inout) :: data
        type(studio_t), pointer :: s
        type(project_document), target :: project
        type(diagnostic) :: err
        integer(int64) :: now,rate
        real(rk) :: t,first,last,elapsed
        integer :: old

        s=>callback_workspace(data)
        if(.not.associated(s))return
        if(s%project_busy())then
            call schedule(s)
            return
        end if
        associate(clock=>s%document%timeline)
            if(associated(s%stream%work))then
                call poll_source(s,err)
            else if(clock%playing.and.s%document%field_visible())then
                call system_clock(now,rate)
                associate(series=>s%document%fields%entries(clock%index)%data)
                    first=series%step_time(1)
                    last=series%step_time(series%step_count())
                end associate
                elapsed=real(now-clock%started,rk)/real(rate,rk)
                t=clock%origin+elapsed*clock%speed
                if(t>=last)then
                    if(clock%loop.and.last>first)then
                        t=first+modulo(t-first,last-first)
                    else
                        t=last
                        clock%playing=.false.
                    end if
                end if
                old=clock%step
                call attach_project(project,s%document,s%viewport_settings)
                call project%set_time(time=t)
                err=project%err
                if(old/=clock%step.or.clock%interpolate.or..not.clock%playing)then
                    call s%surface%update()
                    call sync_time_controls(s)
                end if
            else
                clock%playing=.false.
                return
            end if
            if(.not.err%ok)then
                clock%playing=.false.
                clock%live=.false.
                call s%stream%stop()
                s%result_error=err
                call s%status%showMessage(trim(err%get_message()),5000,warning=.true.)
                call sync_time_controls(s)
            else if(clock%playing.or.associated(s%stream%work))then
                call schedule(s)
            end if
        end associate
    end subroutine

    subroutine connect_source(s,item,reader,revision,capacity,interval,stride,err)
        type(studio_t), target, intent(inout) :: s
        type(selection_target_t), intent(in) :: item
        procedure(result_reader) :: reader
        integer(int64), intent(in) :: revision
        integer, optional, intent(in) :: capacity,interval,stride
        type(diagnostic), intent(out) :: err
        integer :: i,limit,ms,every

        limit=0
        ms=16
        every=1
        if(present(capacity))limit=capacity
        if(present(interval))ms=interval
        if(present(stride))every=stride
        i=s%document%field_index(item)
        if(s%simulation%connected.or.associated(s%stream%work).or.i==0.or..not.s%document%field_visible().or. &
            i/=s%document%timeline%index.or.s%document%field_revision(item)/=revision)then
            call invalid(err,'Display the current source and disconnect any previous reader first.')
            return
        end if
        if(limit<0.or.ms<1.or.every<1.or.(limit==0.and.present(stride)))then
            call invalid(err,'Use a positive polling interval in ms and a positive recording stride with a bounded capacity.')
            return
        end if
        associate(clock=>s%document%timeline,source=>s%document%fields%entries(i)%data)
            call s%stream%start(source,reader,limit,every,ms,err)
            if(.not.err%ok)return
            call source%snapshot(clock%pending,include_sets=.false.)
            if(.not.clock%ready)call source%snapshot(clock%frame,include_sets=.false.)
            clock%ready=.true.
            clock%live=.true.
            clock%step=0
            clock%playing=.false.
            clock%follow=.true.
            clock%global_range=.false.
            s%stream%index=i
            s%stream%revision=revision
            s%stream%stamp=s%document%set_revision(s%document%field_view%target)
        end associate
        call s%result_error%reset()
        call sync_time_controls(s)
        call schedule(s)
    end subroutine

    logical function current_source(s)
        type(studio_t), intent(in) :: s
        current_source=s%document%timeline%live.and.s%document%timeline%index==s%stream%index.and. &
            s%document%field_visible().and.s%document%set_revision(s%document%field_view%target)==s%stream%stamp
        if(current_source)current_source=s%document%field_revision(s%document%field_view%target)==s%stream%revision
    end function

    subroutine poll_source(s,err)
        type(studio_t), target, intent(inout) :: s
        type(diagnostic), intent(out) :: err
        type(project_document), target :: project
        real(rk) :: time
        logical :: ready,finished

        if(.not.current_source(s))then
            call invalid(err,'The live result source changed. Its recording was discarded.')
            return
        end if
        associate(clock=>s%document%timeline)
            call s%stream%receive(clock%pending,time,ready,finished,err)
            if(.not.err%ok)return
            if(ready.and.clock%follow)then
                call attach_project(project,s%document,s%viewport_settings)
                clock%incoming=.true.
                call project%set_time(time=time)
                clock%incoming=.false.
                err=project%err
                if(.not.err%ok)return
                call sync_time_controls(s)
                call s%surface%update()
            end if
        end associate
        if(finished)call disconnect_source(s,err)
    end subroutine

    subroutine disconnect_source(s,err,discard)
        type(studio_t), target, intent(inout) :: s
        type(diagnostic), intent(out) :: err
        logical, optional, intent(in) :: discard
        type(analysis_data) :: record
        logical :: save
        type(selection_target_t) :: owner

        if(.not.associated(s%stream%work))return
        save=current_source(s)
        if(present(discard))save=save.and..not.discard
        call s%stream%stop(record,err)
        s%document%timeline%live=.false.
        if(save.and.err%ok.and.record%step_count()>0)then
            owner=s%document%field_view%target
            call install_recording(s,owner,s%stream%revision,record,err)
        else
            call sync_time_controls(s)
            call s%surface%update()
        end if
    end subroutine

    ! The incoming reader and the solver share one atomic document edit.
    subroutine install_recording(s,owner,revision,record,err)
        type(studio_t),target,intent(inout) :: s
        type(selection_target_t),intent(in) :: owner
        integer(int64),intent(in) :: revision
        type(analysis_data),intent(inout) :: record
        type(diagnostic),intent(out) :: err
        type(project_document), target :: project
        type(selection_target_t) :: mesh
        character(:),allocatable :: name,palette,shift
        real(rk),allocatable :: lower,upper
        real(rk) :: scale
        integer :: component,n
        logical :: restore

        call attach_project(project,s%document,s%viewport_settings)
        n=record%step_count()
        associate(v=>s%document%field_view)
            restore=s%document%field_visible().and.s%document%field_index(owner)==s%document%timeline%index
            if(restore)then
                mesh%id=v%mesh
                mesh%category=selection_mesh
                name=v%name
                palette=v%palette
                shift=v%deformation
                component=v%component
                scale=v%scale
                if(.not.v%automatic)then
                    lower=v%lower
                    upper=v%upper
                end if
            end if
        end associate
        call project%set_series(owner,record,revision)
        err=project%err
        if(.not.err%ok)return
        if(restore)then
            call project%set_field_view(owner,name,component,palette,lower,upper,shift,scale,mesh)
            if(project%err%ok)call project%set_time(step=n)
            if(.not.project%err%ok)call s%status%showMessage(trim(project%err%get_message()),5000,warning=.true.)
        end if
        call sync_time_controls(s)
        call s%surface%update()
    end subroutine
end module forcad_studio_playback
