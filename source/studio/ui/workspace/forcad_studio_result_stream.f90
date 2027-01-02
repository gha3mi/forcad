! A producer owns its field buffers. Only a complete, validated sample can
! cross into the workspace. No document, widget, geometry or mesh crosses.
module forcad_studio_result_stream
    use, intrinsic :: iso_fortran_env, only: int64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use fordebug, only: debug_error
    use forcad_core, only: analysis_data, diagnostic, rk, simulation
    use qt, only: QThread, QThread_create, QThread_isInterruptionRequested, QThread_msleep
    implicit none(type, external)
    private

    abstract interface
        subroutine result_reader(fields,time,available,finished)
            import :: analysis_data, rk
            implicit none(type, external)
            type(analysis_data), intent(inout) :: fields
            real(rk), intent(out) :: time
            logical, intent(out) :: available,finished
        end subroutine
    end interface
    public :: result_reader

    type :: producer
        procedure(result_reader), pointer, nopass :: read => null()
        type(simulation) :: solver
        type(analysis_data) :: fields, mailbox
        real(rk) :: progress=-1
        type(diagnostic) :: err
        integer :: capacity=0, stride=1, interval=16
        integer(int64) :: count=0
        real(rk) :: last=0, time=0
        logical :: ready=.false., finished=.false., concurrent=.false.
    end type

    type, public :: result_stream
        type(producer), pointer :: work => null()
        type(QThread) :: thread
        integer(int64) :: revision=-1, stamp=-1
        integer :: index=0
    contains
        procedure :: start
        procedure :: solve
        procedure :: receive
        procedure :: stop
    end type

contains

    subroutine start(self,source,reader,capacity,stride,interval,err)
        class(result_stream), intent(inout) :: self
        type(analysis_data), intent(in) :: source
        procedure(result_reader) :: reader
        integer, intent(in) :: capacity,stride,interval
        type(diagnostic), intent(out) :: err

        allocate(self%work)
        associate(w=>self%work)
            !$ w%concurrent=.true.
            w%read=>reader
            w%capacity=capacity
            w%stride=stride
            w%interval=interval
            ! The reader can change its own fields, never the hidden recorder.
            ! The mailbox owns the bounded history and exchanges values only.
            call source%snapshot(w%fields,include_sets=.false.)
            call source%snapshot(w%mailbox,include_sets=.false.)
        end associate
        call launch(self,err)
    end subroutine

    ! Move the prepared inputs once. No reference into the editable document
    ! can outlive preparation. The worker exclusively owns the host callbacks.
    subroutine solve(self,solver,inputs,capacity,err)
        class(result_stream), intent(inout) :: self
        type(simulation), intent(inout) :: solver
        type(analysis_data), intent(inout) :: inputs
        integer, intent(in) :: capacity
        type(diagnostic), intent(out) :: err

        allocate(self%work)
        call solver%move_to(self%work%solver)
        if(.not.solver%err%ok)then
            err=solver%err
            deallocate(self%work)
            return
        end if
        !$ self%work%concurrent=.true.
        self%work%capacity=capacity
        call inputs%move_to(self%work%fields)
        call launch(self,err,solver)
    end subroutine

    subroutine launch(self,err,owner)
        class(result_stream), intent(inout) :: self
        type(diagnostic), intent(out) :: err
        type(simulation), optional, intent(inout) :: owner

        self%thread=QThread_create(pump,self%work)
        if(self%thread%isNull())then
            call err%set(code=2274,category='application',location='connect_results',severity=debug_error, &
                message='Could not start the result reader.',suggestion='Check available worker resources and reconnect.')
            if(present(owner))call self%work%solver%move_to(owner)
            deallocate(self%work)
            return
        end if
        call self%thread%start()
    end subroutine

    subroutine pump(data)
        class(*), optional, intent(inout) :: data
        logical :: available
        real(rk) :: time,progress
        integer :: remaining

        select type(w=>data)
        type is(producer)
            if(w%solver%connected().and..not.w%solver%running())then
                call w%solver%update(w%fields)
                w%err=w%solver%err
                if(.not.w%err%ok)return
            end if
            do while(.not.QThread_isInterruptionRequested())
                if(associated(w%read))then
                    call w%read(w%fields,time,available,w%finished)
                    if(.not.w%fields%err%ok)then
                        w%err=w%fields%err
                        return
                    end if
                else
                    call w%solver%poll(w%fields,time,available,w%finished,progress)
                    !$omp atomic write
                    w%progress=progress
                    if(.not.w%solver%err%ok)then
                        w%err=w%solver%err
                        return
                    end if
                end if
                if(available)then
                    if(associated(w%read).and.(.not.ieee_is_finite(time).or.(w%count>0.and.time<=w%last)))then
                        call w%err%set(code=2275,category='application',location='connect_results',severity=debug_error, &
                            message='Invalid live result time.',suggestion='Supply finite, strictly increasing sample times in seconds.')
                        return
                    end if
                    ! Claim the slot before overwriting a superseded sample.
                    ! The GUI only swaps a ready slot. No payload copies run
                    ! under the lock and the next poll retains its input values.
                    !$omp critical(forcad_result_mailbox)
                    w%ready=.false.
                    !$omp end critical(forcad_result_mailbox)
                    if(w%mailbox%rank()==0)then
                        call w%fields%snapshot(w%mailbox,include_sets=.false.)
                    else
                        call w%mailbox%copy_fields(w%fields)
                    end if
                    if(w%mailbox%err%ok.and.w%capacity>0.and.mod(w%count,int(w%stride,int64))==0)then
                        call w%mailbox%append_step(time,capacity=w%capacity)
                    end if
                    if(.not.w%mailbox%err%ok)then
                        w%err=w%mailbox%err
                        return
                    end if
                    w%last=time
                    w%count=w%count+1
                    !$omp critical(forcad_result_mailbox)
                    w%time=time
                    w%ready=.true.
                    !$omp end critical(forcad_result_mailbox)
                end if
                if(w%finished.or..not.w%concurrent)return
                remaining=w%interval
                do while(remaining>0)
                    if(QThread_isInterruptionRequested())return
                    call QThread_msleep(min(remaining,10))
                    remaining=remaining-10
                end do
            end do
        end select
    end subroutine

    subroutine receive(self,fields,time,ready,finished,err,progress)
        class(result_stream), intent(inout) :: self
        type(analysis_data), intent(inout) :: fields
        real(rk), intent(out) :: time
        logical, intent(out) :: ready,finished
        type(diagnostic), intent(out) :: err

        real(rk), optional, intent(out) :: progress

        if(present(progress))progress=-1
        ready=.false.
        finished=.not.self%thread%isRunning()
        associate(w=>self%work)
            ! Without OpenMP only one poll runs at a time. Join it before
            ! touching the mailbox or starting the next poll.
            if(.not.w%concurrent.and..not.finished)return
            if(present(progress))then
                !$omp atomic read
                progress=w%progress
            end if
            if(finished)then
                call self%thread%wait()
                err=w%err
                if(.not.err%ok)return
            end if
            !$omp critical(forcad_result_mailbox)
            if(w%ready)then
                if(fields%rank()==0)then
                    call w%mailbox%snapshot(fields,include_sets=.false.)
                else
                    call fields%exchange_fields(w%mailbox)
                end if
                err=fields%err
                time=w%time
                ready=err%ok
                w%ready=.false.
            end if
            !$omp end critical(forcad_result_mailbox)
            if(.not.err%ok)return
            ! Only inspect the reader's completion flag after joining its thread.
            if(.not.finished)return
            if(.not.w%concurrent.and..not.w%finished)then
                finished=.false.
                call self%thread%start()
            end if
        end associate
    end subroutine

    subroutine stop(self,recording,err,solver)
        class(result_stream), intent(inout) :: self
        type(analysis_data), optional, intent(out) :: recording
        type(diagnostic), optional, intent(out) :: err
        type(simulation), optional, intent(inout) :: solver
        integer :: last

        if(.not.associated(self%work))return
        call self%thread%requestInterruption()
        call self%thread%wait()
        call self%thread%delete()
        if(present(solver))then
            call self%work%solver%cancel()
            call self%work%solver%move_to(solver)
        end if
        if(present(err))err=self%work%err
        if(present(recording).and.self%work%capacity>0.and.self%work%err%ok)then
            associate(w=>self%work)
                ! Presentation may have exchanged the last retained values.
                last=w%mailbox%step_count()
                if(last>0)then
                    call w%mailbox%select_step(last)
                    if(present(err))err=w%mailbox%err
                    if(w%mailbox%err%ok)call w%mailbox%move_to(recording)
                end if
            end associate
        end if
        deallocate(self%work)
    end subroutine
end module forcad_studio_result_stream
