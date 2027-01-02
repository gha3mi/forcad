! One host connection is scoped to the current document. Only prepared
! analysis buffers cross into the existing results worker.
module forcad_studio_simulation
    use, intrinsic :: iso_fortran_env, only: int64
    use fordebug, only: debug_error
    use qt, only: QTimer, Qt_NoButton
    use forcad_core, only: simulation, analysis_data, diagnostic, rk
    use forcad_studio_document, only: attach_project, project_document
    use forcad_studio_mesh_updates, only: mesh_manual, mesh_automatic, mesh_deferred, mesh_update_revisions
    use forcad_studio_selection, only: selection_target_t
    use forcad_studio_state, only: studio_t, callback_workspace, prepare_simulation
    use forcad_studio_fields, only: initialize_analysis
    use forcad_studio_status_bar, only: progress_simulation
    use forcad_studio_field_controls, only: sync_time_controls
    use forcad_studio_simulation_controls, only: sync_simulation_controls
    implicit none(type,external)
    private
    public :: connect_solver, disconnect_solver, simulation_action, simulation_status, sync_simulation

contains

    subroutine invalid(err,message)
        type(diagnostic),intent(out) :: err
        character(*),intent(in) :: message

        call err%set(code=2276,category='simulation',location='application',severity=debug_error,message=message, &
            suggestion='Check the active project, solver connection, named sets and source revisions.')
    end subroutine

    function simulation_status(s) result(status)
        type(studio_t),intent(in) :: s
        character(:),allocatable :: status

        status=trim(s%simulation%status)
    end function

    subroutine transition(s,status)
        type(studio_t),intent(inout) :: s
        character(*),intent(in) :: status

        s%simulation%status=status
        s%simulation%generation=s%simulation%generation+1
        call sync_simulation_controls(s)
    end subroutine

    integer function update_policy(name) result(mode)
        character(*),intent(in) :: name

        select case(name)
        case('manual')
            mode=mesh_manual
        case('automatic')
            mode=mesh_automatic
        case('deferred')
            mode=mesh_deferred
        case default
            mode=-1
        end select
    end function

    subroutine connect_solver(s,item,solver,err,prepare,policy,capacity,allow_assistant,dependencies)
        type(studio_t),target,intent(inout) :: s
        type(selection_target_t),intent(in) :: item
        type(simulation),intent(inout) :: solver
        type(diagnostic),intent(out) :: err
        procedure(prepare_simulation),optional :: prepare
        character(*),optional,intent(in) :: policy
        integer,optional,intent(in) :: capacity
        logical,optional,intent(in) :: allow_assistant
        type(selection_target_t),optional,intent(in) :: dependencies(:)
        integer :: i,n,mode,limit,k

        associate(q=>s%simulation,d=>s%document)
            if(q%connected.or.q%running.or.associated(s%stream%work))then
                call invalid(err,'Disconnect the active solver or result reader first.')
                return
            end if
            mode=mesh_manual
            if(present(policy))then
                mode=update_policy(policy)
                if(policy=='project')mode=d%fields%simulation_policy
            end if
            limit=1
            if(present(capacity))limit=capacity
            if(mode<0.or.limit<1)then
                call invalid(err,'Choose a valid update policy and a positive recording capacity.')
                return
            end if
            n=1
            if(present(dependencies))n=n+size(dependencies)
            allocate(q%inputs(n))
            q%inputs(1)%item=item
            if(present(dependencies))q%inputs(2:)%item=dependencies
            do i=1,n
                associate(input=>q%inputs(i))
                    input%revision=d%field_revision(input%item)
                    if(input%revision<0)then
                        call invalid(err,'Connect to a current mesh, patch or multipatch.')
                        deallocate(q%inputs)
                        return
                    end if
                    if(input%item%is_mesh())input%identity=d%meshes(input%item%id)%identity
                    if(input%item%is_multipatch())then
                        associate(group=>d%multipatches%groups(input%item%id)%definition)
                            input%members=group%members
                            input%group_name=group%name
                        end associate
                    end if
                    input%sets=d%set_revision(input%item)
                    k=d%field_index(input%item)
                    if(k==0)cycle
                    call check_regions(s,i,d%fields%entries(k)%data,err)
                end associate
            end do
            call solver%move_to(q%solver)
            if(.not.solver%err%ok)then
                err=solver%err
                deallocate(q%inputs)
                return
            end if
            call q%err%reset()
            q%connected=.true.
            q%capacity=limit
            q%policy=mode
            q%units=d%model_unit
            q%observed=mesh_update_revisions(d)
            q%allow_assistant=.false.
            if(present(allow_assistant))q%allow_assistant=allow_assistant
            if(present(prepare))q%prepare=>prepare
            if(q%timer%isNull())then
                q%timer=QTimer(s%surface)
                call q%timer%setSingleShot(.true.)
                call q%timer%timeout%connect(tick,s)
            end if
            call transition(s,'Ready')
            call q%timer%start(50)
        end associate
    end subroutine

    ! Remeshing preserves object identity. Removal can compact slots, and
    ! missing data must never resolve to the next surviving mesh by accident.
    subroutine sync_simulation(s,force)
        type(studio_t),intent(inout) :: s
        logical,optional,intent(in) :: force
        integer(int64) :: observed(3),revision,sets
        integer :: i,id
        logical :: changed

        associate(q=>s%simulation,d=>s%document)
            if(.not.q%connected.or.s%project_busy())return
            observed=mesh_update_revisions(d)
            if(q%observed(1)/=observed(1))then
                call disconnect_solver(s)
                return
            end if
            changed=d%model_unit/=q%units
            if(present(force))changed=changed.or.force
            if(.not.changed.and.all(observed==q%observed))return
            q%observed=observed
            q%units=d%model_unit
            q%missing=.false.
            do i=1,size(q%inputs)
                associate(input=>q%inputs(i))
                    if(input%identity>0)then
                        id=0
                        if(allocated(d%meshes))id=findloc(d%meshes%identity,input%identity,dim=1)
                        if(id>0)input%item%id=id
                        if(id==0)then
                            q%missing=.true.
                            changed=changed.or.input%revision/=-1
                            input%revision=-1
                            cycle
                        end if
                    end if
                    revision=d%field_revision(input%item)
                    if(allocated(input%members).and.revision>=0)then
                        associate(members=>d%multipatches%groups(input%item%id)%definition%members)
                            if(size(input%members)/=size(members).or. &
                                input%group_name/=d%multipatches%groups(input%item%id)%definition%name)then
                                revision=-1
                            else if(any(input%members/=members))then
                                revision=-1
                            end if
                        end associate
                    end if
                    sets=d%set_revision(input%item)
                    if(revision<0.and..not.input%item%is_mesh())q%missing=.true.
                    changed=changed.or.input%revision/=revision.or.input%sets/=sets
                    input%revision=revision
                    input%sets=sets
                end associate
            end do
            if(.not.changed)return
            call discard(s)
            q%requested=q%policy/=mesh_manual.or.q%explicit
            call system_clock(q%changed)
            if(q%missing)then
                call invalid(q%err,'An original simulation input is no longer available.')
                call transition(s,'Needs input')
            else if(q%requested.and.any(q%inputs%revision<0))then
                call transition(s,'Waiting')
            else
                call transition(s,'Outdated')
            end if
        end associate
    end subroutine

    subroutine discard(s)
        type(studio_t),intent(inout) :: s

        associate(q=>s%simulation,d=>s%document)
            if(q%running)then
                q%cancelling=.true.
                call q%stream%thread%requestInterruption()
            end if
            if(q%live_index>0.and.d%timeline%index==q%live_index.and.d%timeline%live)then
                ! Use the stable workspace that owns the document and Qt callbacks.
                call restore_display(s%callback%workspace)
                call sync_time_controls(s)
                call s%surface%update()
            end if
            q%live_index=0
            q%available=.false.
            call q%result%clear()
            call q%frame%clear()
        end associate
    end subroutine

    subroutine restore_display(s)
        use forcad_studio_fields, only: field_view_t
        use forcad_studio_selection, only: selection_mesh
        type(studio_t),target,intent(inout) :: s
        type(field_view_t) :: previous
        type(project_document), target :: project
        type(selection_target_t) :: mesh
        real(rk),allocatable :: lo,hi
        logical :: visible

        visible=s%document%field_visible()
        call s%document%timeline%clear()
        call s%document%field_view%move_to(previous)
        call s%document%field_view%clear()
        if(.not.visible)return
        call attach_project(project,s%document,s%viewport_settings)
        if(.not.previous%automatic)then
            lo=previous%lower
            hi=previous%upper
        end if
        mesh%category=selection_mesh
        mesh%id=previous%mesh
        call project%set_field_view(previous%target,previous%name,previous%component,previous%palette,lo,hi, &
            previous%deformation,previous%scale,mesh)
    end subroutine

    subroutine disconnect_solver(s)
        type(studio_t),intent(inout) :: s

        associate(q=>s%simulation)
            if(.not.q%connected)return
            call q%timer%stop()
            call discard(s)
            if(q%running)then
                call q%stream%stop(solver=q%solver)
                call s%status%endProgress(q%job)
            end if
            call q%solver%disconnect()
            nullify(q%prepare)
            deallocate(q%inputs)
            q%connected=.false.
            q%allow_assistant=.false.
            q%requested=.false.
            q%explicit=.false.
            q%running=.false.
            q%missing=.false.
            q%cancelling=.false.
            q%policy=mesh_manual
            call transition(s,'Disconnected')
        end associate
    end subroutine

    subroutine simulation_action(s,action,err)
        type(studio_t),target,intent(inout) :: s
        character(*),intent(in) :: action
        type(diagnostic),intent(out) :: err
        integer :: mode

        if(s%project_busy(err,'simulation'))return
        call sync_simulation(s)
        associate(q=>s%simulation)
            if(.not.q%connected)then
                call invalid(err,'No solver is connected to this project.')
                return
            end if
            select case(action)
            case('run')
                if(q%running.or.q%missing)then
                    call invalid(err,'A simulation is already running or an input is missing.')
                    return
                end if
                q%explicit=.true.
                q%requested=.true.
                call transition(s,'Waiting')
                call schedule_run(s,err)
            case('stop')
                q%requested=.false.
                q%explicit=.false.
                call discard(s)
                call transition(s,'Cancelled')
            case('invalidate')
                call sync_simulation(s,force=.true.)
            case('accept')
                if(.not.q%available.or.q%running)then
                    call invalid(err,'No completed result matches the current inputs.')
                    return
                end if
                call accept(s,err)
            case default
                mode=update_policy(action)
                if(mode<0)then
                    call invalid(err,'Unknown solver action or update policy.')
                    return
                end if
                q%policy=mode
                s%document%fields%simulation_policy=mode
                if(.not.q%explicit)q%requested=mode/=mesh_manual.and.(q%status=='Outdated'.or.q%status=='Waiting')
                q%generation=q%generation+1
                call sync_simulation_controls(s)
            end select
            call q%timer%start(16)
        end associate
    end subroutine

    subroutine schedule_run(s,err)
        type(studio_t),target,intent(inout) :: s
        type(diagnostic),intent(out) :: err
        integer(int64) :: now,rate

        associate(q=>s%simulation)
            if(q%running.or..not.q%requested.or.q%missing)return
            if(any(q%inputs%revision<0))then
                if(q%status/='Waiting')call transition(s,'Waiting')
                return
            end if
            if(s%updating.or.s%dragging.or.s%control_dragging.or.s%deformation%drag.or. &
                s%canvas_gesture%pointer_button/=Qt_NoButton)return
            if(q%policy==mesh_deferred.and..not.q%explicit)then
                call system_clock(now,rate)
                if(now>=q%changed.and.now-q%changed<rate/2)return
            end if
            q%requested=.false.
            q%explicit=.false.
            call discard(s)
            call begin_run(s,err)
            if(.not.err%ok)then
                q%err=err
                call transition(s,'Needs input')
                return
            end if
            call q%err%reset()
            q%running=.true.
            call s%status%beginProgress(progress_simulation,'Solving',q%job,cancellable=.true.)
            call transition(s,'Running')
        end associate
    end subroutine

    ! Keep region names and locations only. A host may reconstruct their
    ! membership during preparation, including on an equal-size replacement.
    subroutine check_regions(s,i,data,err)
        type(studio_t),intent(inout) :: s
        integer,intent(in) :: i
        type(analysis_data),intent(in) :: data
        type(diagnostic),intent(out) :: err
        integer :: j,id

        associate(input=>s%simulation%inputs(i))
            if(allocated(input%regions))then
                do j=1,size(input%regions)
                    associate(region=>input%regions(j))
                        id=data%set_id(region%name)
                        if(id==0.or.data%set_location(id)/=region%location)then
                            call invalid(err,'Re-establish the named region '//region%name//' before solving.')
                            return
                        end if
                    end associate
                end do
                if(size(input%regions)==data%set_count())return
                deallocate(input%regions)
            end if
            if(data%set_count()==0)return
            allocate(input%regions(data%set_count()))
            do j=1,size(input%regions)
                input%regions(j)%name=data%set_name(j)
                input%regions(j)%location=data%set_location(j)
            end do
        end associate
    end subroutine

    subroutine begin_run(s,err)
        type(studio_t),target,intent(inout) :: s
        type(diagnostic),intent(out) :: err
        type(project_document), target :: project
        type(analysis_data) :: inputs,numbering
        integer :: i,k

        associate(q=>s%simulation,d=>s%document,item=>s%simulation%inputs(1)%item)
            call attach_project(project,d,s%viewport_settings)
            k=d%field_index(item)
            if(k>0)then
                call d%fields%entries(k)%data%snapshot(inputs,[character(1)::],include_sets=.true.)
            else
                call initialize_analysis(item,d%patches,d%multipatches,d%meshes,inputs)
            end if
            if(inputs%err%ok.and.associated(q%prepare))then
                call inputs%snapshot(numbering,[character(1)::])
                call q%prepare(project,item,inputs)
                if(inputs%err%ok.and..not.numbering%compatible(inputs))then
                    call invalid(err,'Preparation changed the owner numbering.')
                    return
                end if
            end if
            err=inputs%err
            if(err%ok)err=project%err
            if(.not.err%ok)return
            if(any(q%observed/=mesh_update_revisions(d)))then
                call invalid(err,'The project changed during input preparation.')
                return
            end if
            call check_regions(s,1,inputs,err)
            if(.not.err%ok)return
            do i=2,size(q%inputs)
                k=d%field_index(q%inputs(i)%item)
                if(k==0)then
                    if(.not.allocated(q%inputs(i)%regions))cycle
                    call invalid(err,'Re-establish the required sets on the dependent source.')
                    return
                end if
                call check_regions(s,i,d%fields%entries(k)%data,err)
                if(.not.err%ok)return
            end do
            call q%stream%solve(q%solver,inputs,q%capacity,err)
        end associate
    end subroutine

    subroutine tick(data)
        class(*),optional,intent(inout) :: data
        type(studio_t),pointer :: s
        type(diagnostic) :: err

        s=>callback_workspace(data)
        if(.not.associated(s))return
        associate(q=>s%simulation)
            if(.not.q%connected)return
            if(.not.s%project_busy())then
                call sync_simulation(s)
                if(.not.q%connected)return
                if(q%running)call collect(s,err)
                if(err%ok)call schedule_run(s,err)
                if(.not.err%ok)then
                    q%err=err
                    call s%status%showMessage(trim(err%get_message()),5000,warning=.true.)
                end if
            end if
            if(q%connected)call q%timer%start(merge(16,80,q%running))
        end associate
    end subroutine

    subroutine collect(s,err)
        type(studio_t),target,intent(inout) :: s
        type(diagnostic),intent(out) :: err
        real(rk) :: time,progress
        logical :: ready,finished

        associate(q=>s%simulation)
            if(q%cancelling)then
                ! No wait in response to an edit or a Stop request. A single
                ! producer must leave its callback before the next job starts.
                if(q%stream%thread%isRunning())return
                call q%stream%stop(solver=q%solver)
                call s%status%endProgress(q%job)
                q%cancelling=.false.
                q%running=.false.
                call sync_simulation_controls(s)
                return
            end if
            call q%stream%receive(q%frame,time,ready,finished,err,progress)
            if(progress>=0)call s%status%updateProgress(q%job,nint(progress*100))
            if(ready.and.err%ok)call display_sample(s,time)
            if(.not.finished.and.err%ok)return
            if(err%ok)then
                call q%stream%stop(q%result,err,q%solver)
            else
                call q%stream%stop(solver=q%solver)
            end if
            call s%status%endProgress(q%job)
            q%running=.false.
            if(.not.err%ok)then
                call discard(s)
                call transition(s,'Failed')
                return
            end if
            q%available=.true.
            call transition(s,'Current')
        end associate
    end subroutine

    ! Display is optional. A different field selection, a hidden mesh or a
    ! different layout must never cancel a calculation or change its result.
    subroutine display_sample(s,time)
        type(studio_t),target,intent(inout) :: s
        real(rk),intent(in) :: time
        type(project_document), target :: project
        integer :: k

        associate(d=>s%document,q=>s%simulation,t=>s%document%timeline)
            if(.not.d%field_visible())return
            k=d%field_index(q%inputs(1)%item)
            if(k==0.or.t%index/=k.or.t%playing)return
            if(t%live.and..not.t%follow)return
            associate(saved=>d%fields%entries(k)%data)
                if(q%frame%field_id(d%field_view%name)==0.and.q%frame%field_id(d%field_view%deformation)==0)return
                if(.not.t%live)then
                    call saved%snapshot(t%pending,include_sets=.false.)
                    if(.not.t%ready)call saved%snapshot(t%frame,include_sets=.false.)
                end if
                call q%frame%exchange_fields(t%pending,subset=.true.)
                if(.not.q%frame%err%ok)then
                    call q%frame%err%reset()
                    return
                end if
            end associate
            if(.not.t%live)t%step=0
            t%live=.true.
            t%incoming=.true.
            t%global_range=.false.
            q%live_index=k
            call attach_project(project,d,s%viewport_settings)
            call project%set_time(time=time)
            t%incoming=.false.
            if(.not.project%err%ok)then
                t%live=.false.
                q%live_index=0
                return
            end if
            call sync_time_controls(s)
            call s%surface%update()
        end associate
    end subroutine

    subroutine accept(s,err)
        use forcad_studio_playback, only: install_recording
        type(studio_t),target,intent(inout) :: s
        type(diagnostic),intent(out) :: err

        associate(q=>s%simulation)
            call install_recording(s,q%inputs(1)%item,q%inputs(1)%revision,q%result,err)
            if(.not.err%ok)return
            q%live_index=0
            q%available=.false.
            call q%frame%clear()
            call transition(s,'Current')
        end associate
    end subroutine
end module forcad_studio_simulation
