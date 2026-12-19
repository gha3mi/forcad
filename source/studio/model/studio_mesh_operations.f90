module studio_mesh_operations
    use, intrinsic :: iso_fortran_env, only: int64
    use studio_system_memory, only: operation_memory_budget
    use, intrinsic :: iso_c_binding, only: c_double
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use studio_document, only: studio_document_t, document_has_patch, document_mesh_count, document_mesh_source_group, &
        append_document_mesh, record_document_mesh_edit, remove_document_mesh
    use fordebug, only: debug
    use studio_forcad, only: rk, resolve_mesh_interfaces, mesh_axis_conflict, estimate_forcad_mesh_cells
    use studio_geometry_operations, only: read_geometry_target
    use studio_mesh, only: studio_mesh_t, mesh_sample_job, prepare_studio_mesh, sample_studio_mesh, stitch_studio_volume_mesh, move_studio_mesh, mesh_samples_fit
    use studio_single_patch, only: copy_single_patch_geometry,next_patch_revision,single_patch_revision
    use studio_multipatch, only: multipatch_join
    use studio_multipatch_collection, only: count_multipatches, refresh_multipatch
    use studio_presentation_text, only: integer_text
    implicit none(type, external)
    private

    public :: mesh_source_t, mesh_publication_t, read_document_mesh_source, find_document_mesh, generate_document_mesh
    public :: request_document_mesh_cells, resolve_document_mesh_cells, mesh_target_fits_memory, mesh_source_revisions
    integer, parameter, public :: mesh_source_missing=1, mesh_build_failed=2

    type :: mesh_source_t
        integer :: kind=0, assembly_id=0, mesh_id=0
        integer, allocatable :: members(:)
        character(:), allocatable :: name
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
        integer :: id=0, cells=0, failure=0
        logical :: remeshed=.false.
        integer, allocatable :: removed_ids(:)
    end type mesh_publication_t

contains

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
        if(mesh_id<1.or.mesh_id>document_mesh_count(document))return
        source%mesh_id=mesh_id
        associate(mesh=>document%meshes(mesh_id))
            source%kind=mesh%kind
            source%name=mesh%name
            group=document_mesh_source_group(document,mesh_id)
            source%assembly_id=group
            if(group>0)then
                source%kind=document%multipatches%groups(group)%definition%kind
                source%members=document%multipatches%groups(group)%definition%members
            else if(mesh%group==0)then
                if(document_has_patch(document,source%kind,mesh%variant))source%members=[mesh%variant]
            end if
        end associate
    end function read_document_mesh_source

    integer function find_document_mesh(document,kind,patch_id,assembly_id) result(id)
        type(studio_document_t), intent(in) :: document
        integer, intent(in) :: kind,patch_id,assembly_id
        integer :: candidate

        id=0
        if(assembly_id==0.and.patch_id==0)return
        do candidate=document_mesh_count(document),1,-1
            if(.not.mesh_matches_source(document,candidate,kind,assembly_id,patch_id))cycle
            id=candidate
            return
        end do
    end function find_document_mesh

    logical function mesh_matches_source(document,id,kind,group,variant) result(matches)
        type(studio_document_t), intent(in) :: document
        integer, intent(in) :: id,kind,group,variant

        if(group>0)then
            matches=document_mesh_source_group(document,id)==group
        else
            associate(mesh=>document%meshes(id))
                matches=mesh%group==0.and.mesh%kind==kind.and.mesh%variant==variant
            end associate
        end if
    end function mesh_matches_source

    subroutine request_document_mesh_cells(document,source,target_size,cells,error,diagnostic)
        type(studio_document_t), intent(in) :: document
        type(mesh_source_t), intent(in) :: source
        real(c_double), intent(in) :: target_size
        type(debug), intent(out) :: diagnostic
        integer, allocatable, intent(out) :: cells(:,:)
        character(:), allocatable, intent(out) :: error
        class(*), allocatable :: patch
        integer :: kind,group

        error='Select a patch or assembly with an available mesh source.'
        if(.not.allocated(source%members))return
        if(size(source%members)==0)return
        kind=source%kind
        group=source%assembly_id
        if(kind<1.or.kind>3.or.group<0)return
        error='Enter a positive finite target size.'
        if(.not.ieee_is_finite(target_size).or.target_size<=0.0_c_double)return

        error='Select a patch or assembly with an available mesh source.'
        if(group==0)then
            if(size(source%members)/=1)return
            if(.not.document_has_patch(document,kind,source%members(1)))return
            call copy_single_patch_geometry(kind,source%members(1),patch,catalog=document%patches)
            if(.not.allocated(patch))return
            call estimate_forcad_mesh_cells(patch,kind,real(target_size,rk),cells,error,diagnostic)
        else
            if(group>count_multipatches(document%multipatches))return
            associate(assembly=>document%multipatches%groups(group))
                if(.not.allocated(assembly%native))return
                if(size(assembly%definition%members)/=size(source%members))return
                if(any(assembly%definition%members/=source%members))return
                call estimate_forcad_mesh_cells(assembly%native,kind,real(target_size,rk),cells,error,diagnostic)
            end associate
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
        type(mesh_axis_conflict), optional, allocatable, intent(out) :: conflicts(:)
        integer :: group

        group=source%assembly_id
        error='The mesh source changed. Select the patches again.'
        if(.not.allocated(source%members))return
        if(group==0)then
            if(size(source%members)/=1.or.size(requested,1)/=source%kind)return
            call resolve_mesh_interfaces(requested=requested,resolved=cells,conflicts=conflicts,error=error, &
                synchronize=synchronize,diagnostic=diagnostic,total=total,requested_total=requested_total, &
                synchronized=synchronized,conforming=conforming)
            return
        end if
        if(group<1.or.group>count_multipatches(document%multipatches))return
        associate(assembly=>document%multipatches%groups(group))
            if(.not.allocated(assembly%native))return
            if(assembly%definition%kind/=source%kind)return
            if(size(assembly%definition%members)/=size(source%members))return
            if(any(assembly%definition%members/=source%members))return
            call resolve_mesh_interfaces(assembly%native,requested,cells,conflicts,error,synchronize,diagnostic, &
                total,requested_total,synchronized,conforming)
        end associate
    end subroutine

    function mesh_source_revisions(document,source) result(revisions)
        type(studio_document_t), intent(in) :: document
        type(mesh_source_t), intent(in) :: source
        integer(int64), allocatable :: revisions(:)
        integer :: i,offset

        revisions=[(single_patch_revision(source%kind,source%members(i),catalog=document%patches),i=1,size(source%members))]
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

    logical function mesh_target_fits_memory(kind,samples) result(fits)
        integer, intent(in) :: kind,samples(:,:)
        integer :: i
        integer(int64) :: total_samples

        fits=.false.
        if(.not.mesh_samples_fit(kind,samples))return
        total_samples=sum([(product(int(samples(:kind,i),int64)),i=1,size(samples,2))])
        fits=total_samples<=operation_memory_budget()/mesh_sample_bytes(kind)
    end function mesh_target_fits_memory

    subroutine generate_document_mesh(document,source,cell_counts,conforming,selected_mesh,mesh_only,published,error,patch_cells, &
        target_size,synchronize,diagnostic)
        type(studio_document_t), intent(inout) :: document
        type(mesh_source_t), intent(in) :: source
        integer, intent(in) :: cell_counts(:),selected_mesh
        type(debug), optional, intent(out) :: diagnostic
        logical, intent(in) :: mesh_only
        logical, intent(in), optional :: conforming,synchronize
        real(c_double), intent(in), optional :: target_size
        type(mesh_publication_t), intent(out) :: published
        character(:), allocatable, intent(out) :: error
        integer, intent(in), optional :: patch_cells(:,:)
        type(document_mesh_job) :: job

        call prepare_document_mesh(document,source,cell_counts,conforming,job,published,error,patch_cells,target_size,synchronize)
        if(len(error)==0)then
            call sample_document_mesh(job)
            error=job%error
        end if
        if(present(diagnostic))diagnostic=job%diagnostic
        if(len(error)==0)call publish_document_mesh(document,source,job%sample%mesh,selected_mesh,mesh_only,published,error)
    end subroutine generate_document_mesh

    subroutine prepare_document_mesh(document,source,cell_counts,conforming,job,published,error,patch_cells, &
        target_size,synchronize)
        type(studio_document_t), intent(inout) :: document
        type(mesh_source_t), intent(in) :: source
        integer, intent(in) :: cell_counts(:)
        type(document_mesh_job), intent(out) :: job
        logical, intent(in), optional :: conforming,synchronize
        real(c_double), intent(in), optional :: target_size
        type(mesh_publication_t), intent(out) :: published
        character(:), allocatable, intent(out) :: error
        integer, intent(in), optional :: patch_cells(:,:)
        integer, allocatable :: patch_samples(:,:),requested(:,:),resolved(:,:)
        integer :: kind,group,variant,mesh_count,i
        integer(int64) :: construction_stamp
        logical :: connected,sync

        error='Select a patch, assembly, or mesh with an available source.'
        published%failure=mesh_source_missing
        if(.not.allocated(source%members).or..not.allocated(source%name))return
        if(size(source%members)==0)return
        kind=source%kind
        group=source%assembly_id
        if(kind<1.or.kind>3.or.group<0)return
        mesh_count=document_mesh_count(document)
        if(source%mesh_id<0.or.source%mesh_id>mesh_count)return

        published%failure=0
        connected=.false.
        if(source%mesh_id>0)connected=allocated(document%meshes(source%mesh_id)%connected_cells)
        if(present(conforming))connected=conforming
        error='Select a volume assembly to generate a conforming hex mesh.'
        if(connected.and.(kind/=3.or.group<=0))return
        published%failure=mesh_build_failed
        sync=job%sample%mesh%synchronize
        if(source%mesh_id>0)sync=document%meshes(source%mesh_id)%synchronize
        if(present(synchronize))sync=synchronize
        if(group>0)then
            error='Resolve the multipatch interfaces before generating a mesh.'
            if(group>count_multipatches(document%multipatches))return
            call refresh_multipatch(document%multipatches,group,.false.,catalog=document%patches)
            if(connected)then
                associate(assembly=>document%multipatches%groups(group))
                    error='The mesh needs a sampled volume assembly with validated joins.'
                    if(.not.allocated(assembly%definition%joins).or..not.assembly%validation%valid)return
                    if(size(assembly%definition%joins)==0.or.size(source%members)<2)return
                end associate
            end if
        end if
        if(present(patch_cells))then
            error='Select an assembly for individual patch counts.'
            if(group==0)return
            requested=patch_cells
        else
            error='Supply one positive cell count for each active direction.'
            if(size(cell_counts)/=kind)return
            requested=spread(cell_counts,2,size(source%members))
        end if
        call resolve_document_mesh_cells(document,source,requested,resolved,sync,error,job%diagnostic,connected)
        if(len(error)>0)return
        allocate(patch_samples(3,size(source%members)),source=1)
        patch_samples(:kind,:)=resolved+1
        if(present(target_size))then
            if(target_size>0.0_c_double)then
                error='The requested mesh exceeds available memory or indices. Preview a larger target size.'
                if(.not.mesh_target_fits_memory(kind,patch_samples))return
            end if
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
                    assembly%native,catalog=document%patches,patch_samples=patch_samples)
                job%sample%mesh%source_group=assembly%definition%name
            end associate
        else
            call prepare_studio_mesh(kind,variant,0,source%members,patch_samples(:,1),job%sample,error,catalog=document%patches)
        end if
        if(len(error)>0)return
        job%sample%mesh%per_patch_sizing=present(patch_cells).or.any(resolved/=requested)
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
                    call resolve_mesh_interfaces(job%sample%geometry,requested,resolved,error=job%error, &
                        synchronize=mesh%synchronize,diagnostic=job%diagnostic,conforming=allocated(job%joins))
                else
                    call resolve_mesh_interfaces(requested=requested,resolved=resolved,error=job%error,diagnostic=job%diagnostic)
                end if
                if(len(job%error)>0)return
                allocate(samples(3,size(resolved,2)),source=1)
                samples(:kind,:)=resolved+1
                if(.not.mesh_target_fits_memory(kind,samples))then
                    job%error='The estimated mesh exceeds the available memory budget. Increase the target size.'
                    return
                end if
                mesh%samples(:kind)=maxval(samples(:kind,:),dim=2)
                call move_alloc(samples,job%sample%resolution)
            end associate
        end if
        call sample_studio_mesh(job%sample,job%error)
        if(len(job%error)>0)return
        if(allocated(job%joins))call stitch_studio_volume_mesh(job%sample%mesh,job%joins,job%error)
    end subroutine sample_document_mesh

    subroutine publish_document_mesh(document,source,candidate,selected_mesh,mesh_only,published,error)
        type(studio_document_t),intent(inout) :: document
        type(mesh_source_t),intent(in) :: source
        type(studio_mesh_t),intent(inout) :: candidate
        integer,intent(in) :: selected_mesh
        logical,intent(in) :: mesh_only
        type(mesh_publication_t),intent(inout) :: published
        character(:),allocatable,intent(out) :: error
        logical :: saved

        error=''
        published%cells=candidate%elements
        if(source%mesh_id>0)then
            call replace_document_mesh(document,source,candidate,selected_mesh,mesh_only,published,error)
            if(len(error)>0)return
        else
            candidate%name=next_mesh_name(document,source%name)
            published%id=document_mesh_count(document)+1
            call record_document_mesh_edit(document,[integer::],published%id,selected_mesh,mesh_only,saved)
            if(.not.saved)then
                error='Could not write the mesh history.'
                return
            end if
            call append_document_mesh(document,candidate)
        end if
        document%mesh_generation=document%mesh_generation+1
        published%failure=0
    end subroutine publish_document_mesh

    subroutine replace_document_mesh(document,source,candidate,selected_mesh,mesh_only,published,error)
        type(studio_document_t), intent(inout) :: document
        type(mesh_source_t), intent(in) :: source
        type(studio_mesh_t), intent(inout) :: candidate
        integer, intent(in) :: selected_mesh
        logical, intent(in) :: mesh_only
        type(mesh_publication_t), intent(inout) :: published
        character(:), allocatable, intent(out) :: error
        integer, allocatable :: prior_ids(:)
        integer :: id,i,mesh_count
        logical :: saved

        id=source%mesh_id
        mesh_count=document_mesh_count(document)
        candidate%name=document%meshes(id)%name
        if(candidate%construction_stamp==0)candidate%construction_stamp=document%meshes(id)%construction_stamp
        candidate%visible=document%meshes(id)%visible
        prior_ids=pack([(i,i=1,mesh_count)],[(i==id.or. &
            mesh_matches_source(document,i,source%kind,source%assembly_id,source%members(1)),i=1,mesh_count)])
        published%remeshed=.true.
        published%id=id-count(prior_ids<id)
        published%removed_ids=pack(prior_ids,prior_ids/=id)
        call record_document_mesh_edit(document,prior_ids,published%id,selected_mesh,mesh_only,saved)
        error='Could not write the mesh history.'
        if(.not.saved)return
        candidate%content_revision=next_patch_revision()
        call move_studio_mesh(candidate,document%meshes(id))
        do i=size(published%removed_ids),1,-1
            call remove_document_mesh(document,published%removed_ids(i))
        end do
        error=''
    end subroutine replace_document_mesh

    function next_mesh_name(document,source_name) result(name)
        type(studio_document_t), intent(in) :: document
        character(*), intent(in) :: source_name
        character(:), allocatable :: name,prefix
        integer :: mesh_count,suffix,i

        mesh_count=document_mesh_count(document)
        suffix=mesh_count+1
        do
            prefix='Mesh '//integer_text(suffix)//' · '
            if(.not.any([(index(document%meshes(i)%name,prefix)==1,i=1,mesh_count)]))exit
            suffix=suffix+1
        end do
        name=prefix//source_name
    end function next_mesh_name

end module studio_mesh_operations
