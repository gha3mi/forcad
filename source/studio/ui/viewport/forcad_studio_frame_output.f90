! Sequences have a private, unique output folder. Publish the completion
! record last. A cancelled job leaves completed frames in place.
module forcad_studio_frame_output
    use, intrinsic :: iso_fortran_env, only: real32,int64
    use qt, only: QTemporaryDir,QSaveFile,QThread,QThread_create,QThread_isInterruptionRequested
    use forcad_render, only: camera_t => camera, image_t => image, renderer_t => renderer
    use, intrinsic :: iso_c_binding, only: c_int
    use forcad_studio_platform_files, only: publish_file, close_file, inspect_entry, inspect_file, same_file, &
        current_directory, rename_child, open_directory, remove_child, make_private_child, file_metadata
    implicit none(type,external)
    private
    public :: sequence_folder,commit_frame

    type :: finish_work
        type(image_t) :: image,previous
        type(camera_t) :: camera,prior_camera
        character(:),allocatable :: path
        real(real32),allocatable :: filtered(:,:,:)
        integer :: threads=1
        logical :: temporal=.false.,ok=.false.,used_history=.false.
    end type

    type,public :: frame_queue
        private
        type(finish_work),pointer :: work=>null()
        type(QThread) :: worker
        type(QTemporaryDir) :: staging
        integer(c_int), public :: destination = -1, parent = current_directory
        character(:),allocatable,public :: leaf
        ! Keep the displayed frame's mode after its scratch pixels are released.
        character(8),public :: applied_filter='raw'
    contains
        procedure :: submit
        procedure :: pending
        procedure :: busy
        procedure :: collect
        final :: release
    end type
contains
    logical function pending(self)
        class(frame_queue),intent(in) :: self
        pending=associated(self%work)
    end function

    logical function busy(self)
        class(frame_queue),intent(in) :: self
        busy=.not.self%worker%isNull()
        if(busy)busy=self%worker%isRunning()
    end function

    subroutine submit(self,image,camera,previous,prior_camera,folder,temporal,threads,ok)
        class(frame_queue),intent(inout) :: self
        type(image_t),intent(inout) :: image,previous
        type(camera_t),intent(in) :: camera,prior_camera
        character(:),allocatable,intent(in) :: folder
        logical,intent(in) :: temporal
        integer,intent(in) :: threads
        logical,intent(out) :: ok
        integer :: stat
        ok=.false.
        if(self%pending().or..not.image%is_complete())return
        allocate(self%work,stat=stat)
        if(stat/=0)return
        if(allocated(folder))then
            if(self%parent/=current_directory)then
                self%staging=QTemporaryDir()
            else
                self%staging=QTemporaryDir(folder//'/.frame-XXXXXX')
            end if
            if(.not.self%staging%isValid())return
            self%work%path=self%staging%path()
        end if
        self%work%camera=camera
        self%work%prior_camera=prior_camera
        self%work%temporal=temporal
        self%work%threads=threads
        call image%handoff(self%work%image)
        if(temporal)call previous%handoff(self%work%previous)
        self%worker=QThread_create(finish,self%work)
        if(self%worker%isNull())return
        call self%worker%start()
        ok=.true.
    end subroutine

    subroutine finish(data)
        class(*),optional,intent(inout) :: data
        ! Only private arrays and paths cross the thread boundary.
        select type(w=>data)
        type is(finish_work)
            ! Stop between expensive stages. A partial write remains private
            ! to the staging directory and is never published on cancellation.
            if(QThread_isInterruptionRequested())return
            w%ok=.true.
            if(w%image%settings%guides)then
                call w%image%reconstruct(w%camera,w%filtered,w%ok,w%previous,w%prior_camera,w%temporal, &
                    threads=w%threads,used_history=w%used_history)
            end if
            if(.not.allocated(w%path).or..not.w%ok)return
            w%ok=.false.
            if(QThread_isInterruptionRequested())return
            call w%image%save(w%path//'/raw.hdr',w%ok)
            if(.not.w%ok.or..not.allocated(w%filtered))return
            w%ok=.false.
            if(QThread_isInterruptionRequested())return
            call w%image%write_hdr(w%path//'/filtered.hdr',w%filtered,w%ok)
        end select
    end subroutine

    subroutine collect(self,image,filtered,ok)
        class(frame_queue),intent(inout) :: self
        type(image_t),intent(out) :: image
        real(real32),allocatable,intent(out) :: filtered(:,:,:)
        logical,intent(out) :: ok
        ok=.false.
        if(.not.self%pending())return
        call self%worker%wait()
        call self%worker%delete()
        ok=self%work%ok
        if(ok)then
            self%applied_filter='raw'
            if(allocated(self%work%filtered))self%applied_filter=merge('temporal','spatial ',self%work%used_history)
        end if
        call self%work%image%handoff(image)
        call move_alloc(self%work%filtered,filtered)
        deallocate(self%work)
    end subroutine

    subroutine release(self)
        type(frame_queue),intent(inout) :: self
        type(file_metadata) :: original,current
        logical :: owned
        integer(c_int) :: status

        if(.not.self%worker%isNull())then
            call self%worker%requestInterruption()
            call self%worker%wait()
            call self%worker%delete()
        end if
        if(associated(self%work))deallocate(self%work)
        call self%staging%delete()
        ! Only an empty, still-owned directory may disappear on stop or failure.
        ! Completed frames and any files supplied by the user stay in place.
        if(self%destination>=0)then
            owned=allocated(self%leaf)
            if(owned)owned=inspect_file(self%destination,original)==0
            if(owned)owned=inspect_entry(self%parent,self%leaf,current)==0
            if(owned)owned=same_file(original,current)
            status=close_file(self%destination)
            if(owned)status=remove_child(self%parent,self%leaf,1_c_int)
            self%destination=-1
        end if
        if(self%parent>=0)status=close_file(self%parent)
        self%parent=current_directory
    end subroutine

    function sequence_folder(parent) result(folder)
        character(*),intent(in) :: parent
        character(:),allocatable :: folder
        type(QTemporaryDir) :: directory

        folder=''
        if(len_trim(parent)==0)return
        directory=QTemporaryDir(parent//'/ForCAD-XXXXXX')
        if(directory%isValid())then
            call directory%setAutoRemove(.false.)
            folder=directory%path()
        end if
        call directory%delete()
    end function

    subroutine commit_frame(session,queue,ok)
        type(frame_queue),intent(inout) :: queue

        class(renderer_t),intent(in) :: session
        logical,intent(out) :: ok
        type(QSaveFile) :: record
        character(10) :: number
        character(2048) :: line
        character(:),allocatable :: base,path,text,relay_name
        integer :: stat
        integer(c_int) :: staging,relay
        type(file_metadata) :: raw,filtered
        logical :: has_raw,has_filtered

        ok=.false.
        if(.not.session%image%is_complete().or.session%cancelled.or.queue%destination<0)return
        write(number,'(i10.10)')session%frame
        base='frame-'//number
        associate(c=>session%camera,p=>session%motion,image=>session%image,o=>session%image%settings)
            write(line,'(*(g0,:,","))',iostat=stat)session%frame,p%frames,p%numerator,p%denominator,p%seconds(session%frame), &
                session%revision,session%stamp,size(image%rgb,2),size(image%rgb,3),o%seed,image%passes,image%samples_taken, &
                o%samples,o%bounces,o%scale,o%tolerance,o%pilot,o%area_budget,o%stratified,o%aperture,o%focus,o%occlusion, &
                o%guides,queue%applied_filter=='temporal',c%center,c%screen,c%scale,c%near,c%distance,c%basis,image%unsupported
        end associate
        if(stat/=0)return
        text='frame,frames,fps_num,fps_den,seconds,revision,stamp,width,height,seed,passes,samples_taken,'// &
            'max_spp,bounces,scale,tolerance,pilot,area_budget,stratified,aperture,focus,occlusion,filtered,temporal,'// &
            'x,y,z,screen_x,screen_y,scale_px,near,distance,r11,r21,r31,r12,r22,r32,r13,r23,r33,ambiguous'// &
            achar(10)//trim(line)//achar(10)
        path=queue%staging%path()
        ! Finish every file privately, then publish the record last. All renames
        ! refuse collisions. Only our own files may be rolled back on failure.
        record=QSaveFile(path//'/record.csv')
        ok=record%open()
        if(ok)ok=record%write(text)==len(text,kind=int64)
        if(ok)ok=record%commit()
        call record%delete()
        if(.not.ok)return
        staging=open_directory(current_directory,path)
        ok=staging>=0
        if(.not.ok)return
        relay=-1
        relay_name=''
        has_filtered=.false.
        if(session%image%settings%guides)then
            has_filtered=publish('filtered.hdr','-filtered.hdr',filtered)
            ok=has_filtered
        end if
        has_raw=.false.
        if(ok)has_raw=publish('raw.hdr','.hdr',raw)
        ok=has_raw
        if(ok)ok=publish('record.csv','.csv')
        if(.not.ok)then
            if(has_raw)call rollback('.hdr',raw)
            if(has_filtered)call rollback('-filtered.hdr',filtered)
        end if
        if(relay>=0)stat=close_file(relay)
        if(len(relay_name)>0)stat=remove_child(queue%destination,relay_name,1_c_int)
        stat=close_file(staging)
        call queue%staging%delete()
    contains
        logical function publish(source,suffix,identity)
            character(*),intent(in) :: source,suffix
            type(file_metadata),optional,intent(out) :: identity
            type(file_metadata) :: existing

            publish=.false.
            if(present(identity))then
                if(inspect_entry(staging,source,identity)/=0)return
            end if
            publish=rename_child(staging,source,queue%destination,base//suffix,0_c_int)==0
            if(publish.or.queue%parent==current_directory)return
            ! On a different filesystem the copy has a new file identity. Obtain
            ! it privately before the no-replace rename into the approved folder.
            if(inspect_entry(queue%destination,base//suffix,existing)==0)return
            if(relay<0)then
                relay_name=make_private_child(queue%destination,'.forcad-frame-')
                if(len(relay_name)==0)return
                relay=open_directory(queue%destination,relay_name)
                if(relay<0)return
            end if
            if(publish_file(path//'/'//source,relay,source,0_c_int)/=0)return
            publish=.true.
            if(present(identity))publish=inspect_entry(relay,source,identity)==0
            if(publish)publish=rename_child(relay,source,queue%destination,base//suffix,0_c_int)==0
            if(.not.publish)stat=remove_child(relay,source,0_c_int)
        end function publish

        subroutine rollback(suffix,identity)
            character(*),intent(in) :: suffix
            type(file_metadata),intent(in) :: identity
            type(file_metadata) :: current

            if(inspect_entry(queue%destination,base//suffix,current)/=0)return
            if(same_file(current,identity))stat=remove_child(queue%destination,base//suffix,0_c_int)
        end subroutine rollback
    end subroutine commit_frame
end module forcad_studio_frame_output
