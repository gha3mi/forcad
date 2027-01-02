! Mesh updates operate on committed geometry. Only the GUI thread prepares
! and publishes a batch. The worker owns a private snapshot of each source.
module forcad_studio_mesh_updates
    use, intrinsic :: iso_fortran_env, only: int64
    use, intrinsic :: iso_c_binding, only: c_double
    use fordebug, only: debug,debug_error
    use forcad_studio_document, only: studio_document_t, record_mesh_updates
    use forcad_studio_edit_history, only: document_undo_stamp,mesh_update_stamp
    use forcad_studio_patch, only: next_patch_revision
    use forcad_studio_mesh, only: move_studio_mesh,mesh_rule_t,resolve_mesh_rule
    use forcad_studio_mesh_ops, only: mesh_source_t,document_mesh_job,read_document_mesh_source, &
        missing_mesh_source,stale_mesh_source,mesh_history_failure, &
        prepare_document_mesh,sample_document_mesh,mesh_target_fits_memory
    implicit none(type,external)
    private

    integer,parameter,public :: mesh_manual=0,mesh_automatic=1,mesh_deferred=2
    type,public :: mesh_update_batch
        integer :: completed=0
        integer(int64) :: revisions(3)=0,parent=0
        integer,allocatable :: ids(:)
        type(document_mesh_job),allocatable :: jobs(:)
        logical :: ready=.false.
    end type

    public :: saved_mesh_sizing
    public :: mesh_update_revisions,stale_mesh_ids,prepare_mesh_updates,run_mesh_updates,publish_mesh_updates

contains

    function mesh_update_revisions(document) result(revisions)
        type(studio_document_t),intent(in) :: document
        integer(int64) :: revisions(3)

        revisions=[document%document_revision,document_undo_stamp(document),document%mesh_generation]
    end function

    function stale_mesh_ids(document) result(ids)
        type(studio_document_t),intent(in) :: document
        integer,allocatable :: ids(:)
        integer :: i,n

        n=document%mesh_count()
        ids=pack([(i,i=1,n)],[(.not.document%mesh_valid(i),i=1,n)])
    end function

    subroutine prepare_mesh_updates(document,automatic,batch)
        type(studio_document_t),intent(inout) :: document
        logical,intent(in) :: automatic
        type(mesh_update_batch),intent(out) :: batch
        integer :: i

        batch%revisions=mesh_update_revisions(document)
        if(automatic)then
            batch%parent=mesh_update_stamp(document)
            if(batch%parent==0)then
                allocate(batch%ids(0))
                return
            end if
        end if
        batch%ids=stale_mesh_ids(document)
        allocate(batch%jobs(size(batch%ids)))
        do i=1,size(batch%ids)
            call prepare_update(document,batch%ids(i),batch%jobs(i))
        end do
    end subroutine

    subroutine prepare_update(document,id,job)
        type(studio_document_t),intent(inout) :: document
        integer,intent(in) :: id
        type(document_mesh_job),intent(out) :: job
        type(mesh_rule_t),allocatable :: rule
        type(mesh_source_t) :: source
        integer,allocatable :: counts(:,:)
        integer :: uniform(3)
        real(c_double) :: target
        character(:),allocatable :: error

        source=read_document_mesh_source(document,0,0,0,id)
        call saved_mesh_sizing(document,source,uniform,counts,target,rule,error,job%diagnostic)
        if(len(error)>0)then
            job%error=error
            return
        end if
        associate(mesh=>document%meshes(id))
            call prepare_document_mesh(document,source,uniform(:source%kind),allocated(mesh%connected_cells), &
                job,error,counts,target,mesh%synchronize,rule)
        end associate
        job%error=error
        job%estimate_target=target>0
    end subroutine

    subroutine saved_mesh_sizing(document,source,uniform,counts,target,rule,error,diagnostic)
        type(studio_document_t),intent(in) :: document
        type(mesh_source_t),intent(in) :: source
        integer,intent(out) :: uniform(3)
        integer,allocatable,intent(out) :: counts(:,:)
        real(c_double),intent(out) :: target
        type(mesh_rule_t),allocatable,intent(out) :: rule
        character(:),allocatable,intent(out) :: error
        type(debug),intent(out) :: diagnostic
        integer :: id,i,part,rank,group
        logical :: individual

        id=source%mesh_id
        call missing_mesh_source(diagnostic)
        error=trim(diagnostic%get_message())
        if(id<=0.or.id>document%mesh_count())return
        if(size(source%members)==0)return
        rank=source%kind
        group=source%assembly_id
        associate(mesh=>document%meshes(id))
            if(mesh%kind/=rank.or..not.allocated(mesh%parts))return
            if(size(mesh%parts)==0)return
            target=real(mesh%target_size,c_double)
            uniform=mesh%parts(1)%samples-1
            individual=mesh%per_patch_sizing
            if(allocated(mesh%rule))then
                rule=mesh%rule
                call resolve_mesh_rule(rule,document%patches%design,document%model_unit,mesh%target_size>0,uniform(:rank),target,error)
                if(len(error)>0)then
                    call diagnostic%set(code=2041,category='workspace',location='mesh',severity=debug_error, &
                        message=error,suggestion='Check linked expressions in Mesh sizing.')
                    return
                end if
                individual=.false.
            else if(group>0.and.target<=0.and..not.individual)then
                do i=2,size(mesh%parts)
                    if(all(mesh%parts(i)%samples(:rank)==mesh%parts(1)%samples(:rank)))cycle
                    individual=.true.
                    exit
                end do
            end if
            if(target>0)then
                ! The worker estimates fresh counts on the new geometry.
                uniform=1
            else if(group>0.and.individual)then
                allocate(counts(rank,size(source%members)))
                do i=1,size(source%members)
                    part=0
                    if(i<=size(mesh%parts))then
                        if(mesh%parts(i)%variant==source%members(i))part=i
                    end if
                    if(part==0)part=findloc(mesh%parts%variant,source%members(i),dim=1)
                    if(part==0)then
                        call diagnostic%set(code=2041,category='workspace',location='mesh',severity=debug_error, &
                            message='A new assembly member has no cell counts.', &
                            suggestion='Set cell counts for new members in Remesh.')
                        error=trim(diagnostic%get_message())
                        return
                    end if
                    counts(:,i)=mesh%parts(part)%samples(:rank)-1
                    if(allocated(mesh%requested))counts(:,i)=mesh%requested(:,part)
                end do
            end if
        end associate
        call diagnostic%reset()
        error=''
    end subroutine

    subroutine run_mesh_updates(batch)
        type(mesh_update_batch),intent(inout) :: batch
        integer :: i

        if(batch%ready.or..not.allocated(batch%jobs))return
        do i=1,size(batch%jobs)
            !$omp atomic write
            batch%completed=i-1
            associate(job=>batch%jobs(i))
                if(len(job%error)/=0)cycle
                if(.not.mesh_target_fits_memory(job%sample%mesh%kind,job%sample%resolution,job%diagnostic))then
                    job%error=trim(job%diagnostic%get_message())
                else
                    call sample_document_mesh(job)
                end if
                if(allocated(job%sample%geometry))deallocate(job%sample%geometry)
            end associate
        end do
        batch%ready=.true.
    end subroutine

    ! Validate all successful results before saving history or replacing a
    ! single slot. Failed sources remain stale and cannot be drawn or picked.
    subroutine publish_mesh_updates(document,batch,selection,updated,error,diagnostic)
        type(debug),optional,intent(out) :: diagnostic
        type(studio_document_t),intent(inout) :: document
        type(mesh_update_batch),intent(inout) :: batch
        integer,intent(in) :: selection
        integer,allocatable,intent(out) :: updated(:)
        character(:),allocatable,intent(out) :: error
        integer :: i,id,j,n
        integer,allocatable :: ids(:)
        logical :: saved

        allocate(updated(0))
        error='The model changed during mesh generation.'
        if(present(diagnostic))call stale_mesh_source(diagnostic)
        if(.not.batch%ready.or.any(batch%revisions/=mesh_update_revisions(document)))return
        if(batch%parent/=0.and.batch%parent/=mesh_update_stamp(document))return
        batch%ready=.false.
        allocate(ids(size(batch%ids)))
        n=0
        do i=1,size(batch%ids)
            id=batch%ids(i)
            if(len(batch%jobs(i)%error)>0)cycle
            if(document%mesh_valid(id))return
            associate(candidate=>batch%jobs(i)%sample%mesh)
                do j=1,size(candidate%parts)
                    associate(part=>candidate%parts(j))
                        if(part%revision/=document%patches%patch_revision(candidate%kind,part%variant,mesh=.true.))return
                    end associate
                end do
            end associate
            n=n+1
            ids(n)=id
        end do
        error=''
        if(present(diagnostic))call diagnostic%reset()
        if(n>0)then
            call record_mesh_updates(document,ids(:n),batch%parent,selection,saved)
            if(.not.saved)then
                call mesh_history_failure(error,diagnostic)
                return
            end if
            updated=ids(:n)
            document%mesh_generation=document%mesh_generation+1
        end if
        do i=1,size(batch%ids)
            id=batch%ids(i)
            associate(job=>batch%jobs(i),previous=>document%meshes(id))
                if(len(job%error)>0)then
                    if(len(error)==0)then
                        error=previous%name//' · '//job%error
                        if(present(diagnostic))diagnostic=job%diagnostic
                    end if
                    cycle
                end if
                job%sample%mesh%name=previous%name
                job%sample%mesh%visible=previous%visible
                job%sample%mesh%construction_stamp=previous%construction_stamp
                job%sample%mesh%content_revision=next_patch_revision()
                job%sample%mesh%identity=previous%identity
                call move_studio_mesh(job%sample%mesh,previous)
            end associate
        end do
        if(n>0)call document%resample_field()
    end subroutine
end module forcad_studio_mesh_updates
