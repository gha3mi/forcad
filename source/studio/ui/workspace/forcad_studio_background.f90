! Shared wait and ownership rules for project operations and image exports.
module forcad_studio_background
    use, intrinsic :: iso_fortran_env, only: real32
    use qt, only: QImage,QThread_isInterruptionRequested
    use fordebug, only: debug
    use forcad_studio_units, only: model_units,unitless
    use forcad_studio_dimensions, only: studio_design_t
    use forcad_core, only: rk,response
    use forcad_studio_document, only: project_document,attach_project,studio_document_t
    use forcad_studio_state, only: studio_t
    use forcad_studio_system_memory, only: operation_memory_budget
    use forcad_render, only: default_image
    implicit none(type,external)
    private
    public :: run_workspace_worker,wait_project_worker,save_capture_image,save_capture_hdr

    public :: run_design_study,study_unit
    integer,parameter,public :: study_page_size=128

    type :: design_study
        type(studio_document_t),pointer :: document=>null()
        character(:),allocatable :: drivers(:)
        type(response),allocatable :: targets(:)
        type(debug) :: issue
        real(rk),allocatable :: samples(:,:),steps(:),values(:,:)
    end type

    type :: capture_job
        character(:),allocatable :: path
        type(QImage) :: image
        real(real32),allocatable :: rgb(:,:,:)
        logical :: saved=.false.
    end type
contains

    ! Study coordinates always use model units or radians, including derivatives.
    function study_unit(design,id) result(unit)
        class(studio_design_t),intent(in) :: design
        integer,intent(in) :: id
        character(:),allocatable :: unit

        unit=trim(model_units(design%unit))
        associate(link=>design%links(id))
            if(link%number)unit='unitless'
            if(link%angle)unit='rad'
            if(design%unit==unitless)return
            if(link%kind==2)unit=unit//'²'
            if(link%kind==3)unit=unit//'³'
        end associate
    end function study_unit

    ! Resolve the complete ordered request once before borrowing the document.
    ! Only a worker may see trial geometry. Core restores it before returning.
    subroutine run_design_study(s,drivers,responses,values,error,issue,samples,steps)
        type(studio_t),intent(inout),target :: s
        integer,intent(in) :: drivers(:),responses(:)
        real(rk),allocatable,intent(out) :: values(:,:)
        character(:),allocatable,intent(out) :: error
        type(debug),intent(out) :: issue
        real(rk),optional,intent(in) :: samples(:,:),steps(:)
        type(design_study),target :: study
        integer :: i,n,width

        error='Wait for the current project operation to finish.'
        if(s%project_busy())return
        error='Choose driving parameters and existing parameters or linked features as responses.'
        if(.not.allocated(s%document%patches%design))return
        if(min(size(drivers),size(responses))<1)return
        associate(d=>s%document%patches%design)
            n=d%model%feature_count()
            if(any(drivers<1.or.drivers>n).or.any(responses<1.or.responses>n))return
            width=0
            do i=1,size(drivers)
                if(d%links(drivers(i))%kind/=0)return
                width=max(width,len(d%model%name(drivers(i))))
            end do
            allocate(character(width)::study%drivers(size(drivers)))
            do i=1,size(drivers)
                study%drivers(i)=d%model%name(drivers(i))
            end do
            allocate(study%targets(size(responses)))
            do i=1,size(responses)
                if(d%links(responses(i))%kind<0.or.d%links(responses(i))%kind>3)return
                study%targets(i)%name=d%model%name(responses(i))
            end do
        end associate
        study%document=>s%document
        if(present(samples))study%samples=samples
        if(present(steps))study%steps=steps
        call run_workspace_worker(s,'Parameter study',evaluate_study,study,borrow=.true.)
        issue=study%issue
        error=''
        if(.not.issue%ok)error=issue%get_message()
        if(len(error)==0)call move_alloc(study%values,values)
    end subroutine run_design_study

    subroutine evaluate_study(data)
        class(*),intent(inout),optional :: data
        type(project_document),target :: doc

        select type(job=>data)
        type is(design_study)
            call attach_project(doc,job%document)
            if(allocated(job%samples))then
                call doc%design_sweep(job%drivers,job%samples,job%targets,job%values,QThread_isInterruptionRequested)
            else
                call doc%sensitivity(job%drivers,job%targets,job%values,job%steps,QThread_isInterruptionRequested)
            end if
            job%issue=doc%err
        end select
    end subroutine evaluate_study

    ! Detached jobs can start immediately. Read-only document borrows must
    ! wait for editing signals from the focused control to finish first.
    subroutine run_workspace_worker(s,label,work,data,borrow)
        use qt_core, only: qt_slot
        use qt,only: QThread,QThread_create
        type(studio_t),intent(inout) :: s
        character(*),intent(in) :: label
        procedure(qt_slot) :: work
        class(*),intent(inout),target :: data
        logical,optional,intent(in) :: borrow
        type(QThread),target :: worker
        logical :: borrowed

        borrowed=.false.
        if(present(borrow))borrowed=borrow
        if(s%window%isNull().or.s%project_io_busy)then
            call work(data)
            return
        end if
        worker=QThread_create(work,data)
        if(worker%isNull())then
            call work(data)
            return
        end if
        if(.not.borrowed)call worker%start()
        select type(data)
        type is(design_study)
            s%study_worker=>worker
        end select
        call wait_project_worker(s,worker,label,start_write=borrowed)
        nullify(s%study_worker)
        call worker%delete()
    end subroutine

    ! Keep repaints and status updates flowing without admitting another
    ! project operation, tab switch, mesh publication or import callback.
    subroutine wait_project_worker(s,worker,label,reading,start_write)
        use qt,only: QThread,QApplication_processEvents,QWidget
        use forcad_studio_project_file,only: reading_meshes,framing_geometry,checking_interfaces
        use forcad_studio_status_bar,only: progress_project
        use, intrinsic :: iso_fortran_env,only: int64
        type(studio_t),intent(inout) :: s
        type(QThread),intent(in) :: worker
        character(*),intent(in) :: label
        integer,optional,intent(in) :: reading
        logical,optional,intent(in) :: start_write
        integer :: progress,previous,job
        integer(int64) :: started
        logical :: enabled,changing,writing,study
        type(QWidget) :: blocked

        s%project_io_busy=.true.
        call system_clock(started)
        writing=.false.
        if(present(start_write))writing=start_write
        if(.not.writing)call worker%wait(merge(150,30,present(reading)))
        if(writing.or..not.worker%isFinished())then
            study=associated(s%study_worker)
            if(study)then
                ! Leave the status bar's interrupt button reachable.
                blocked=s%window%centralWidget()
            else
                call blocked%attach(s%window%ptr)
            end if
            enabled=blocked%isEnabled()
            changing=s%project_tabs%changing
            s%project_tabs%changing=.true.
            call blocked%setEnabled(.false.)
            ! Disabling a focused editor may finish its edit synchronously.
            ! Start borrowing the live document only after those signals return.
            if(writing)then
                call worker%start()
                call worker%wait(30)
            end if
            previous=-huge(1)
            call s%status%beginProgress(progress_project,label,job,cancellable=study,started=started)
            do while(.not.worker%isFinished())
                if(present(reading))then
                    !$omp atomic read
                    progress=reading
                    if(progress/=previous)then
                        select case(progress)
                        case(reading_meshes)
                            call s%status%updateProgress(job,label='Reading meshes')
                        case(checking_interfaces)
                            call s%status%updateProgress(job,label='Checking interfaces')
                        case(framing_geometry)
                            call s%status%updateProgress(job,label='Fitting view')
                        case default
                            call s%status%updateProgress(job,progress)
                        end select
                        previous=progress
                    end if
                end if
                call QApplication_processEvents()
                call worker%wait(30)
            end do
            call s%status%endProgress(job)
            call blocked%setEnabled(enabled)
            s%project_tabs%changing=changing
        end if
        call worker%wait()
        s%project_io_busy=.false.
    end subroutine wait_project_worker

    ! Only a finished, privately owned QImage crosses threads. Its caller
    ! keeps it alive until join. No painter, widget or QPixmap leaves the GUI.
    logical function save_capture_image(s,path,image) result(saved)
        type(studio_t),intent(inout) :: s
        character(*),intent(in) :: path
        type(QImage),intent(in) :: image
        type(capture_job),target :: job
        saved=.false.
        if(image%isNull())return
        job%image=image
        job%path=path
        call run_workspace_worker(s,'Saving image',encode_capture,job)
        saved=job%saved
    end function

    logical function save_capture_hdr(s,path,pixels) result(saved)
        use, intrinsic :: iso_fortran_env, only: int64
        type(studio_t),intent(inout) :: s
        character(*),intent(in) :: path
        real(real32),intent(in) :: pixels(:,:,:)
        type(capture_job),target :: job
        integer :: stat
        ! A timer can publish the next packet while the encoder is writing.
        ! If the extra snapshot cannot fit, keep the caller's exclusive borrow.
        stat=1
        if(size(pixels,kind=int64)<=operation_memory_budget()/4)allocate(job%rgb,source=pixels,stat=stat)
        if(stat/=0)then
            call default_image%write_hdr(path,pixels,saved)
            return
        end if
        job%path=path
        call run_workspace_worker(s,'Saving HDR image',encode_capture,job)
        saved=job%saved
    end function

    subroutine encode_capture(data)
        class(*),optional,intent(inout) :: data
        select type(job=>data)
        type is(capture_job)
            if(allocated(job%rgb))then
                call default_image%write_hdr(job%path,job%rgb,job%saved)
            else
                job%saved=job%image%save(job%path)
            end if
        end select
    end subroutine
end module forcad_studio_background
