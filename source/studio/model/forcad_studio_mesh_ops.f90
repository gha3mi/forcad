module forcad_studio_mesh_ops
    use, intrinsic :: iso_fortran_env, only: int64
    use forcad_studio_system_memory, only: operation_memory_budget
    use, intrinsic :: iso_c_binding, only: c_double
    use forcad_core, only: cad_topology => topology, rk, mesh_conflict
    use forcad_studio_document, only: studio_document_t, record_document_mesh_edit, remove_document_mesh
    use fordebug, only: debug,debug_error
    use forcad_studio_core_mesh, only: resolve_mesh_interfaces, estimate_forcad_mesh_cells
    use forcad_studio_geometry_ops, only: read_geometry_target
    use forcad_studio_mesh, only: mesh_rule_t,studio_mesh_t, mesh_sample_job, prepare_studio_mesh, sample_studio_mesh, stitch_studio_mesh, move_studio_mesh
    use forcad_studio_patch, only: next_patch_revision
    use forcad_studio_multipatch, only: multipatch_join
    use forcad_studio_patch_groups, only: count_multipatches, refresh_multipatch
    use forcad_studio_labels, only: integer_text
    implicit none(type, external)
    private

    public :: mesh_source_t, mesh_publication_t, read_document_mesh_source, find_document_mesh, generate_document_mesh
    public :: request_document_mesh_cells, resolve_document_mesh_cells, mesh_target_fits_memory, mesh_source_revisions
    public :: unique_mesh_source
    public :: require_mesh_joins, mesh_history_failure, missing_mesh_source, stale_mesh_source

    type :: mesh_source_t
        integer :: kind=0, assembly_id=0, mesh_id=0
        integer, allocatable :: members(:)
        character(:), allocatable :: name
    contains
        procedure :: match_counts
    end type mesh_source_t

    type,public :: document_mesh_job
        type(mesh_sample_job) :: sample
        type(debug) :: diagnostic
        logical :: estimate_target=.false.
        type(multipatch_join),allocatable :: joins(:)
        character(:),allocatable :: error
    end type
    public :: prepare_document_mesh, sample_document_mesh, publish_document_mesh

    type :: mesh_publication_t
        integer :: id=0, cells=0
        logical :: remeshed=.false.
        integer, allocatable :: removed_ids(:)
    end type mesh_publication_t

contains

    ! Exact counts are literal. A physical size is an estimate, so match joins
    ! by default. Keep the saved choice only when reusing the same method.
    logical function match_counts(self,document,physical,override)
        class(mesh_source_t),intent(in) :: self
        type(studio_document_t),intent(in) :: document
        logical,intent(in) :: physical
        logical,optional,intent(in) :: override

        match_counts=physical
        if(self%mesh_id>0.and.self%mesh_id<=document%mesh_count())then
            associate(mesh=>document%meshes(self%mesh_id))
                if((mesh%target_size>0).eqv.physical)match_counts=mesh%synchronize
            end associate
        end if
        if(present(override))match_counts=override
    end function match_counts

    function read_document_mesh_source(document,kind,patch_id,assembly_id,mesh_id) result(source)
        type(studio_document_t), intent(in) :: document
        integer, intent(in) :: kind,patch_id,assembly_id,mesh_id
        type(mesh_source_t) :: source
        integer :: group

        if(mesh_id==0)then
            source%assembly_id=assembly_id
            source%mesh_id=find_document_mesh(document,kind,patch_id,assembly_id)
            call read_geometry_target(document,kind,patch_id,assembly_id,source%kind,source%members,source%name)
            return
        end if
        allocate(source%members(0))
        if(mesh_id<1.or.mesh_id>document%mesh_count())return
        source%mesh_id=mesh_id
        associate(mesh=>document%meshes(mesh_id))
            source%kind=mesh%kind
            source%name=mesh%name
            group=document%mesh_source(mesh_id)
            source%assembly_id=group
            if(group>0)then
                source%kind=document%multipatches%groups(group)%definition%kind
                source%members=document%multipatches%groups(group)%definition%members
            else if(mesh%group==0)then
                if(document%has_patch(source%kind,mesh%variant))source%members=[mesh%variant]
            end if
        end associate
    end function read_document_mesh_source

    integer function find_document_mesh(document,kind,patch_id,assembly_id) result(id)
        type(studio_document_t), intent(in) :: document
        integer, intent(in) :: kind,patch_id,assembly_id
        integer :: candidate

        id=0
        if(assembly_id==0.and.patch_id==0)return
        do candidate=document%mesh_count(),1,-1
            if(.not.mesh_matches_source(document,candidate,kind,assembly_id,patch_id))cycle
            id=candidate
            return
        end do
    end function find_document_mesh

    logical function unique_mesh_source(document,source) result(unique)
        type(studio_document_t), intent(in) :: document
        type(mesh_source_t), intent(in) :: source
        integer :: i

        unique=.false.
        if(source%mesh_id<1.or.source%mesh_id>document%mesh_count())return
        if(size(source%members)==0)return
        do i=1,document%mesh_count()
            if(i==source%mesh_id)cycle
            if(mesh_matches_source(document,i,source%kind,source%assembly_id,source%members(1)))return
        end do
        unique=.true.
    end function unique_mesh_source

    logical function mesh_matches_source(document,id,kind,group,variant) result(matches)
        type(studio_document_t), intent(in) :: document
        integer, intent(in) :: id,kind,group,variant

        if(group>0)then
            matches=document%mesh_source(id)==group
        else
            associate(mesh=>document%meshes(id))
                matches=mesh%group==0.and.mesh%kind==kind.and.mesh%variant==variant
            end associate
        end if
    end function mesh_matches_source

    subroutine missing_mesh_source(issue)
        type(debug),intent(out) :: issue
        call issue%set(code=2037,category='workspace',location='mesh',severity=debug_error, &
            message='The selected mesh source is unavailable.', &
            suggestion='Select one patch, multipatch, or mesh with an available source.')
    end subroutine

    subroutine stale_mesh_source(issue)
        type(debug),intent(out) :: issue
        call issue%set(code=2035,category='workspace',location='mesh',severity=debug_error, &
            message='The selected mesh source has changed.', &
            suggestion='Select the source again and repeat the mesh operation.')
    end subroutine

    subroutine check_mesh_source(document,source,issue)
        type(studio_document_t),intent(in) :: document
        type(mesh_source_t),intent(in) :: source
        type(debug),intent(out) :: issue
        integer :: group

        group=source%assembly_id
        if(allocated(source%members).and.source%kind>=1.and.source%kind<=3)then
            if(group==0.and.size(source%members)==1)then
                if(document%has_patch(source%kind,source%members(1)))return
            else if(group>0.and.group<=count_multipatches(document%multipatches))then
                associate(entry=>document%multipatches%groups(group))
                    if(entry%validation%diagnostic%has_error())then
                        issue=entry%validation%diagnostic
                        return
                    end if
                    if(allocated(entry%native).and.allocated(entry%definition%members).and.entry%validation%valid)then
                        if(entry%definition%kind==source%kind.and.size(entry%definition%members)==size(source%members))then
                            if(all(entry%definition%members==source%members))return
                        end if
                        call stale_mesh_source(issue)
                        return
                    end if
                end associate
            end if
        end if
        call missing_mesh_source(issue)
    end subroutine

    ! Called after resolving the source. Both Studio and the Assistant use the same stitching policy.
    subroutine require_mesh_joins(document,source,issue)
        type(studio_document_t),intent(in) :: document
        type(mesh_source_t),intent(in) :: source
        type(debug),intent(out) :: issue
        if(source%assembly_id>0.and.source%assembly_id<=count_multipatches(document%multipatches))then
            associate(entry=>document%multipatches%groups(source%assembly_id))
                if(entry%validation%valid.and.entry%validation%connections>0.and.allocated(source%members))then
                    if(size(source%members)>1)return
                end if
            end associate
        end if
        call issue%set(code=2036,category='workspace',location='mesh',severity=debug_error, &
            message='Sharing nodes requires a multipatch with a validated join.', &
            suggestion='Select a connected multipatch or turn off Share nodes.')
    end subroutine

    subroutine request_document_mesh_cells(document,source,target_size,cells,error,diagnostic)
        type(studio_document_t), intent(in) :: document
        type(mesh_source_t), intent(in) :: source
        real(c_double), intent(in) :: target_size
        type(debug), intent(out) :: diagnostic
        integer, allocatable, intent(out) :: cells(:,:)
        character(:), allocatable, intent(out) :: error
        class(*), allocatable :: patch
        integer :: kind,group

        call check_mesh_source(document,source,diagnostic)
        if(.not.diagnostic%ok)then
            error=trim(diagnostic%get_message())
            return
        end if
        kind=source%kind
        group=source%assembly_id
        if(group==0)then
            call document%patches%copy_geometry(kind,source%members(1),patch)
            if(.not.allocated(patch))then
                call missing_mesh_source(diagnostic)
                error=trim(diagnostic%get_message())
                return
            end if
            call estimate_forcad_mesh_cells(patch,kind,real(target_size,rk),cells,error,diagnostic)
        else
            call estimate_forcad_mesh_cells(document%multipatches%groups(group)%native,kind,real(target_size,rk),cells,error,diagnostic)
        end if
    end subroutine request_document_mesh_cells

    ! Validate the source and resolve cell counts before constructing any sample grid.
    subroutine resolve_document_mesh_cells(document,source,requested,cells,synchronize,error,diagnostic, &
            conforming,total,requested_total,synchronized,conflicts)
        type(studio_document_t), intent(in) :: document
        type(mesh_source_t), intent(in) :: source
        integer, intent(in) :: requested(:,:)
        integer, allocatable, intent(out) :: cells(:,:)
        logical, intent(in) :: synchronize
        character(:), allocatable, intent(out) :: error
        type(debug), optional, intent(out) :: diagnostic
        logical, optional, intent(in) :: conforming
        integer, optional, intent(out) :: total,requested_total
        integer, optional, allocatable, intent(out) :: synchronized(:,:)
        type(mesh_conflict), optional, allocatable, intent(out) :: conflicts(:)
        type(debug) :: issue

        call check_mesh_source(document,source,issue)
        if(present(conforming))then
            if(issue%ok.and.conforming)call require_mesh_joins(document,source,issue)
        end if
        if(.not.issue%ok)then
            error=trim(issue%get_message())
            if(present(diagnostic))diagnostic=issue
            return
        end if
        if(source%assembly_id==0)then
            call resolve_mesh_interfaces(source%kind,requested=requested,resolved=cells,conflicts=conflicts,error=error, &
                synchronize=synchronize,diagnostic=diagnostic,total=total,requested_total=requested_total, &
                synchronized=synchronized,conforming=conforming)
        else
            call resolve_mesh_interfaces(source%kind,document%multipatches%groups(source%assembly_id)%native, &
                requested,cells,conflicts, &
                error,synchronize,diagnostic,total,requested_total,synchronized,conforming)
        end if
    end subroutine

    function mesh_source_revisions(document,source) result(revisions)
        type(studio_document_t), intent(in) :: document
        type(mesh_source_t), intent(in) :: source
        integer(int64), allocatable :: revisions(:)
        integer :: i,offset

        revisions=[(document%patches%patch_revision(source%kind,source%members(i)),i=1,size(source%members))]
        if(source%assembly_id==0)return
        associate(assembly=>document%multipatches%groups(source%assembly_id)%definition)
            if(.not.allocated(assembly%joins))return
            offset=size(revisions)
            revisions=[revisions,spread(0_int64,1,8*size(assembly%joins))]
            do i=1,size(assembly%joins)
                associate(join=>assembly%joins(i))
                    revisions(offset+1:offset+8)=[int([join%patch_a,join%side_a,join%patch_b,join%side_b],int64), &
                        merge(1_int64,0_int64,[join%reverse,join%swap,join%flip])]
                    offset=offset+8
                end associate
            end do
        end associate
    end function mesh_source_revisions

    integer function mesh_sample_bytes(kind) result(bytes)
        integer, intent(in) :: kind

        bytes=(4*(3+kind)*storage_size(0.0_rk)+4*2**kind*storage_size(0))/8
    end function mesh_sample_bytes

    logical function mesh_target_fits_memory(kind,samples,diagnostic) result(fits)
        type(debug),optional,intent(out) :: diagnostic
        integer, intent(in) :: kind,samples(:,:)
        integer :: i
        integer(int64) :: total_samples
        type(debug) :: issue

        fits=.false.
        call cad_topology%check_samples(samples,issue,dimension=kind)
        if(.not.issue%ok)then
            if(present(diagnostic))diagnostic=issue
            return
        end if
        total_samples=sum([(product(int(samples(:kind,i),int64)),i=1,size(samples,2))])
        fits=total_samples<=operation_memory_budget()/mesh_sample_bytes(kind)
        if(.not.fits.and.present(diagnostic))then
            call diagnostic%set(code=2034,category='workspace',location='mesh',severity=debug_error, &
                message='The requested mesh exceeds the available memory budget.', &
                suggestion='Reduce the cell counts or increase the target size.')
        end if
    end function mesh_target_fits_memory

    subroutine generate_document_mesh(document,source,cell_counts,conforming,selected_mesh,published,error,patch_cells, &
        target_size,synchronize,diagnostic,rule)
        type(mesh_rule_t),intent(in),optional :: rule
        type(studio_document_t), intent(inout) :: document
        type(mesh_source_t), intent(in) :: source
        integer, intent(in) :: selected_mesh
        integer, optional, intent(in) :: cell_counts(:)
        type(debug), optional, intent(out) :: diagnostic
        logical, intent(in), optional :: conforming,synchronize
        real(c_double), intent(in), optional :: target_size
        type(mesh_publication_t), intent(out) :: published
        character(:), allocatable, intent(out) :: error
        integer, intent(in), optional :: patch_cells(:,:)
        type(document_mesh_job) :: job

        call prepare_document_mesh(document,source,cell_counts,conforming,job,error,patch_cells,target_size,synchronize,rule)
        if(len(error)==0)then
            call sample_document_mesh(job)
            error=job%error
        end if
        if(len(error)==0)call publish_document_mesh(document,source,job%sample%mesh,selected_mesh,published,error,job%diagnostic)
        if(present(diagnostic))diagnostic=job%diagnostic
    end subroutine generate_document_mesh

    subroutine prepare_document_mesh(document,source,cell_counts,conforming,job,error,patch_cells, &
        target_size,synchronize,rule)
        type(mesh_rule_t),intent(in),optional :: rule
        type(studio_document_t), intent(inout) :: document
        type(mesh_source_t), intent(in) :: source
        integer, optional, intent(in) :: cell_counts(:)
        type(document_mesh_job), intent(out) :: job
        logical, intent(in), optional :: conforming,synchronize
        real(c_double), intent(in), optional :: target_size
        character(:), allocatable, intent(out) :: error
        integer, intent(in), optional :: patch_cells(:,:)
        integer, allocatable :: patch_samples(:,:),requested(:,:),resolved(:,:)
        integer :: kind,group,variant,mesh_count,i
        integer(int64) :: construction_stamp
        logical :: connected,sync

        kind=source%kind
        group=source%assembly_id
        mesh_count=document%mesh_count()
        if(.not.allocated(source%members).or..not.allocated(source%name).or. &
            source%mesh_id<0.or.source%mesh_id>mesh_count)then
            call missing_mesh_source(job%diagnostic)
            error=trim(job%diagnostic%get_message())
            return
        end if
        connected=.false.
        if(source%mesh_id>0)connected=allocated(document%meshes(source%mesh_id)%connected_cells)
        if(present(conforming))connected=conforming
        sync=.false.
        if(present(target_size))sync=target_size>0
        sync=source%match_counts(document,sync,synchronize)
        if(group>0.and.group<=count_multipatches(document%multipatches))then
            call refresh_multipatch(document%multipatches,group,.false.,catalog=document%patches)
        end if
        if(present(patch_cells))then
            if(group==0)then
                call job%diagnostic%set(code=2038,category='workspace',location='mesh',severity=debug_error, &
                    message='Per-patch cell counts require an assembly.', &
                    suggestion='Select an assembly or specify uniform cell counts.')
                error=trim(job%diagnostic%get_message())
                return
            end if
            requested=patch_cells
        else if (present(cell_counts)) then
            requested=spread(cell_counts,2,size(source%members))
        else if (present(target_size)) then
            call request_document_mesh_cells(document,source,target_size,requested,error,job%diagnostic)
            if (len(error)>0) return
        else
            error='Supply cell counts or a target size.'
            return
        end if
        call resolve_document_mesh_cells(document,source,requested,resolved,sync,error,job%diagnostic,connected)
        if(len(error)>0)return
        allocate(patch_samples(3,size(source%members)),source=1)
        patch_samples(:kind,:)=resolved+1
        if(.not.mesh_target_fits_memory(kind,patch_samples,job%diagnostic))then
            error=trim(job%diagnostic%get_message())
            return
        end if
        variant=source%members(1)
        construction_stamp=0
        if(source%mesh_id>0.and.group>0)then
            do i=1,mesh_count
                if(.not.mesh_matches_source(document,i,kind,group,variant))cycle
                if(document%meshes(i)%construction_stamp>0)construction_stamp=document%meshes(i)%construction_stamp
            end do
        end if
        if(group>0)then
            associate(assembly=>document%multipatches%groups(group))
                call prepare_studio_mesh(kind,0,group,source%members,patch_samples(:,1),job%sample,error, &
                    assembly%native,catalog=document%patches,patch_samples=patch_samples,diagnostic=job%diagnostic)
                job%sample%mesh%source_group=assembly%definition%name
            end associate
        else
            call prepare_studio_mesh(kind,variant,0,source%members,patch_samples(:,1),job%sample,error,catalog=document%patches,diagnostic=job%diagnostic)
        end if
        if(len(error)>0)return
        if(present(rule))then
            job%sample%mesh%rule=rule
        else
            job%sample%mesh%per_patch_sizing = (group>0 .and. .not.present(cell_counts)) .or. &
                present(patch_cells) .or. any(resolved/=requested)
        end if
        if(any(resolved/=requested))call move_alloc(requested,job%sample%mesh%requested)
        job%sample%mesh%construction_stamp=construction_stamp
        if(present(target_size))job%sample%mesh%target_size=real(target_size,rk)
        job%sample%mesh%synchronize=sync
        if(connected)job%joins=document%multipatches%groups(group)%definition%joins
    end subroutine prepare_document_mesh

    subroutine sample_document_mesh(job)
        type(document_mesh_job),intent(inout) :: job
        integer,allocatable :: samples(:,:),requested(:,:),resolved(:,:)
        integer :: kind

        if(job%estimate_target.and.job%sample%mesh%target_size>0)then
            associate(mesh=>job%sample%mesh)
                kind=mesh%kind
                call estimate_forcad_mesh_cells(job%sample%geometry,kind,mesh%target_size,requested,job%error,job%diagnostic)
                if(len(job%error)>0)return
                if(mesh%group>0)then
                    call resolve_mesh_interfaces(kind,job%sample%geometry,requested,resolved,error=job%error, &
                        synchronize=mesh%synchronize,diagnostic=job%diagnostic,conforming=allocated(job%joins))
                else
                    call resolve_mesh_interfaces(kind,requested=requested,resolved=resolved, &
                        error=job%error,diagnostic=job%diagnostic)
                end if
                if(len(job%error)>0)return
                allocate(samples(3,size(resolved,2)),source=1)
                samples(:kind,:)=resolved+1
                if(.not.mesh_target_fits_memory(kind,samples,job%diagnostic))then
                    job%error=trim(job%diagnostic%get_message())
                    return
                end if
                if(allocated(mesh%requested))deallocate(mesh%requested)
                if(any(resolved/=requested))call move_alloc(requested,mesh%requested)
                mesh%samples(:kind)=maxval(samples(:kind,:),dim=2)
                call move_alloc(samples,job%sample%resolution)
            end associate
        end if
        call sample_studio_mesh(job%sample,job%error,job%diagnostic)
        if(len(job%error)>0)return
        if(allocated(job%joins))call stitch_studio_mesh(job%sample%mesh,job%joins,job%error,job%diagnostic)
    end subroutine sample_document_mesh

    subroutine mesh_history_failure(error,diagnostic)
        character(:),allocatable,intent(out) :: error
        type(debug),optional,intent(out) :: diagnostic
        type(debug) :: issue

        call issue%set(code=2039,category='workspace',location='mesh',severity=debug_error, &
            message='The mesh history could not be saved.', &
            suggestion='Check free disk space and write access to the project folder.')
        error=trim(issue%get_message())
        if(present(diagnostic))diagnostic=issue
    end subroutine

    subroutine publish_document_mesh(document,source,candidate,selected_mesh,published,error,diagnostic)
        type(debug),optional,intent(out) :: diagnostic
        type(studio_document_t),intent(inout) :: document
        type(mesh_source_t),intent(in) :: source
        type(studio_mesh_t),intent(inout) :: candidate
        integer,intent(in) :: selected_mesh
        type(mesh_publication_t),intent(inout) :: published
        character(:),allocatable,intent(out) :: error
        logical :: saved

        error=''
        published%cells=candidate%elements
        if(source%mesh_id>0)then
            call replace_document_mesh(document,source,candidate,selected_mesh,published,error,diagnostic)
            if(len(error)>0)return
        else
            candidate%name=next_mesh_name(document,source%name)
            published%id=document%mesh_count()+1
            call record_document_mesh_edit(document,[integer::],published%id,selected_mesh,saved)
            if(.not.saved)then
                call mesh_history_failure(error,diagnostic)
                return
            end if
            call document%append_mesh(candidate)
        end if
        document%mesh_generation=document%mesh_generation+1
    end subroutine publish_document_mesh

    subroutine replace_document_mesh(document,source,candidate,selected_mesh,published,error,diagnostic)
        type(debug),optional,intent(out) :: diagnostic
        type(studio_document_t), intent(inout) :: document
        type(mesh_source_t), intent(in) :: source
        type(studio_mesh_t), intent(inout) :: candidate
        integer, intent(in) :: selected_mesh
        type(mesh_publication_t), intent(inout) :: published
        character(:), allocatable, intent(out) :: error
        integer, allocatable :: prior_ids(:)
        integer :: id,i,mesh_count
        logical :: saved

        id=source%mesh_id
        mesh_count=document%mesh_count()
        candidate%name=document%meshes(id)%name
        if(candidate%construction_stamp==0)candidate%construction_stamp=document%meshes(id)%construction_stamp
        candidate%visible=document%meshes(id)%visible
        prior_ids=pack([(i,i=1,mesh_count)],[(i==id.or. &
            mesh_matches_source(document,i,source%kind,source%assembly_id,source%members(1)),i=1,mesh_count)])
        published%remeshed=.true.
        published%id=id-count(prior_ids<id)
        published%removed_ids=pack(prior_ids,prior_ids/=id)
        call record_document_mesh_edit(document,prior_ids,published%id,selected_mesh,saved)
        if(.not.saved)then
            call mesh_history_failure(error,diagnostic)
            return
        end if
        candidate%content_revision=next_patch_revision()
        candidate%identity=document%meshes(id)%identity
        call move_studio_mesh(candidate,document%meshes(id))
        do i=size(published%removed_ids),1,-1
            call remove_document_mesh(document,published%removed_ids(i))
        end do
        call document%resample_field()
        error=''
    end subroutine replace_document_mesh

    function next_mesh_name(document,source_name) result(name)
        type(studio_document_t), intent(in) :: document
        character(*), intent(in) :: source_name
        character(:), allocatable :: name,prefix
        integer :: mesh_count,suffix,i

        mesh_count=document%mesh_count()
        suffix=mesh_count+1
        do
            prefix='Mesh '//integer_text(suffix)//' · '
            if(.not.any([(index(document%meshes(i)%name,prefix)==1,i=1,mesh_count)]))exit
            suffix=suffix+1
        end do
        name=prefix//source_name
    end function next_mesh_name

end module forcad_studio_mesh_ops
