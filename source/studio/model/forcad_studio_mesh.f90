! Keep the sampled mesh returned by ForCAD separate from editable patch geometry.
module forcad_studio_mesh
    use, intrinsic :: iso_fortran_env, only: int64
    use, intrinsic :: iso_c_binding, only: c_double
    use forcad_studio_dimensions, only: studio_design_t
    use forcad_studio_units, only: model_units,display_length
    use forcad_core, only: quantity, expression, topology, rk
    use fordebug, only: debug,debug_error
    use forcad_studio_core_mesh, only: studio_mesh_part=>forcad_mesh_samples, sample_forcad_patch, sample_forcad_assembly, &
        volume_assembly_size, join_forcad_mesh
    use forcad_studio_core_evaluation, only: studio_native_problem
    use forcad_studio_patch, only: studio_patch_catalog
    use forcad_studio_multipatch, only: multipatch_join
    implicit none(type, external)
    private
    public :: studio_mesh_t,studio_mesh_part,build_studio_mesh,move_studio_mesh
    public :: build_planned_volume_mesh,stitch_studio_mesh

    public :: mesh_sample_job,prepare_studio_mesh,sample_studio_mesh

    public :: mesh_rule_t,resolve_mesh_rule,mesh_rule_current,set_mesh_expression,same_mesh_rule

    ! Store only referenced values. The IDs survive renames, undo and save-time
    ! pruning. No expressions are parsed on a viewport validity check.
    type :: mesh_variable
        integer :: id=0
        character(:),allocatable :: name
        type(quantity) :: original
    end type

    type :: mesh_rule_t
        character(256) :: text(3)=''
        integer :: target_unit=-1
        type(mesh_variable),allocatable :: inputs(:)
    end type

    ! Pages have independent scan and detail continuations. A caller can stop
    ! after any page; no result retains references to the source mesh.
    integer,parameter,public :: quality_page_size=8192
    integer,parameter :: finding_capacity=16
    public :: stop_requested
    abstract interface
        logical function stop_requested()
            implicit none(type,external)
        end function stop_requested
    end interface

    type,public :: mesh_quality_page
        integer(int64) :: revision=0
        integer :: total=0,scanned=0,inverted=0,near=0,shown=0,next_offset=0,next_finding_offset=-1
        integer :: cell(finding_capacity)=0,part(finding_capacity)=0,local(finding_capacity)=0,patch(finding_capacity)=0
        real(rk) :: jacobian(finding_capacity)=0,ratio(finding_capacity)=0
    end type mesh_quality_page

    type :: studio_mesh_t
        integer :: kind=0,variant=0,group=0,samples(3)=0,nodes=0,elements=0
        ! Identity follows the mesh within a session. Content revision changes
        ! on every rebuild, including rebuilds with unchanged counts.
        integer(int64) :: construction_stamp=0_int64,content_revision=0_int64,identity=0_int64
        real(rk) :: target_size=0.0_rk
        logical :: visible=.true., per_patch_sizing=.false., synchronize=.true.
        logical :: joins_current=.true.
        character(:), allocatable :: name, source_group
        type(mesh_rule_t),allocatable :: rule
        type(studio_mesh_part), allocatable :: parts(:)
        real(rk), allocatable :: connected_points(:,:)
        integer, allocatable :: connected_cells(:,:)
        ! Only store a separate request when interface synchronization changed it.
        integer, allocatable :: requested(:,:)
    contains
        procedure :: global_cell
        procedure :: quality_page
    end type studio_mesh_t

    type :: mesh_sample_job
        class(*),allocatable :: geometry
        integer,allocatable :: resolution(:,:)
        type(studio_mesh_t) :: mesh
    end type
contains
    subroutine quality_page(self,page,error,offset,limit,threshold,stop_on_full,expected_revision,cancelled)
        use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
        class(studio_mesh_t),intent(in) :: self
        type(mesh_quality_page),intent(out) :: page
        character(:),allocatable,intent(out) :: error
        integer,optional,intent(in) :: offset,limit
        real(rk),optional,intent(in) :: threshold
        logical,optional,intent(in) :: stop_on_full
        integer(int64),optional,intent(in) :: expected_revision
        procedure(stop_requested),optional :: cancelled
        real(rk) :: cutoff,jacobian,ratio
        integer :: first,last,n,base,part,cell,i
        logical :: valid,stop

        if(present(expected_revision))then
            error='The mesh changed. Start a new quality scan.'
            if(expected_revision/=self%content_revision)return
        end if
        first=0
        if(present(offset))first=offset
        n=quality_page_size
        if(present(limit))n=min(limit,n)
        cutoff=0.02_rk
        if(present(threshold))cutoff=threshold
        stop=.false.
        if(present(stop_on_full))stop=stop_on_full
        error='Use a valid offset, positive limit and a finite threshold between zero and one.'
        if(first<0.or.first>self%elements.or.n<1.or..not.ieee_is_finite(cutoff))return
        if(cutoff<0.or.cutoff>1)return
        error='The mesh has invalid cell geometry or connectivity.'
        if(self%kind<1.or.self%kind>3.or..not.allocated(self%parts))return
        page%revision=self%content_revision
        page%total=self%elements
        last=first+min(page%total-first,n)
        base=0
        parts: do part=1,size(self%parts)
            if(base>=last)exit parts
            associate(data=>self%parts(part))
                if(.not.allocated(data%cells))return
                if(size(data%cells,2)/=2**self%kind)return
                if(size(data%cells,1)>page%total-base)return
                if(first-base>=size(data%cells,1))then
                    base=base+size(data%cells,1)
                    cycle parts
                end if
                do cell=max(0,first-base)+1,min(size(data%cells,1),last-base)
                    if(present(cancelled))then
                        if(mod(base+cell-1-first,128)==0)then
                            if(cancelled())then
                                page=mesh_quality_page()
                                error='Mesh quality scan cancelled.'
                                return
                            end if
                        end if
                    end if
                    call data%quality(cell,jacobian,ratio,valid)
                    if(.not.valid)return
                    if(.not.ieee_is_finite(jacobian).or..not.ieee_is_finite(ratio))return
                    if(jacobian<0)then
                        page%inverted=page%inverted+1
                    else if(min(jacobian,ratio)<=cutoff)then
                        page%near=page%near+1
                    else
                        cycle
                    end if
                    if(page%shown==finding_capacity)then
                        if(page%next_finding_offset<0)page%next_finding_offset=base+cell-1
                        cycle
                    end if
                    i=page%shown+1
                    page%shown=i
                    page%cell(i)=base+cell
                    page%part(i)=part
                    page%local(i)=cell
                    page%patch(i)=data%variant
                    page%jacobian(i)=jacobian
                    page%ratio(i)=ratio
                    if(stop.and.i==finding_capacity)then
                        last=base+cell
                        base=last
                        exit parts
                    end if
                end do
                base=base+size(data%cells,1)
            end associate
        end do parts
        if(base<last)return
        page%scanned=last-first
        page%next_offset=last
        error=''
    end subroutine quality_page

    integer function global_cell(self,part,cell) result(number)
        class(studio_mesh_t),intent(in) :: self
        integer,intent(in) :: part,cell
        integer :: i

        number=0
        if(.not.allocated(self%parts))return
        if(part<1.or.part>size(self%parts).or.cell<1)return
        if(cell>size(self%parts(part)%cells,1))return
        number=cell
        do i=1,part-1
            number=number+size(self%parts(i)%cells,1)
        end do
    end function global_cell

    logical function set_mesh_expression(rule,axis,input) result(ok)
        type(mesh_rule_t),intent(inout) :: rule
        integer,intent(in) :: axis
        character(*),intent(in) :: input
        character(:),allocatable :: text
        text=adjustl(input)
        if(index(text,'=')==1)text=adjustl(text(2:))
        ok=len_trim(text)>0.and.len_trim(text)<=len(rule%text)
        if(ok)rule%text(axis)=text
    end function

    logical function same_mesh_rule(a,b) result(same)
        type(mesh_rule_t),allocatable,intent(in) :: a,b
        same=allocated(a).eqv.allocated(b)
        if(same.and.allocated(a))same=all(a%text==b%text)
    end function

    logical function mesh_rule_current(rule,design,unit) result(current)
        integer,intent(in) :: unit
        type(mesh_rule_t),intent(in) :: rule
        class(studio_design_t),allocatable,intent(in) :: design
        integer :: i,id
        logical :: found
        type(quantity) :: q
        current=.false.
        if(rule%target_unit>=0.and.rule%target_unit/=unit)return
        if(.not.allocated(design).or..not.allocated(rule%inputs))return
        do i=1,size(rule%inputs)
            associate(v=>rule%inputs(i))
                id=design%local_handle(v%id)
                if(id==0)return
                call design%model%parameter(id,q%value,found,q%powers)
                if(.not.found)return
                if(any(q%powers/=v%original%powers).or.q%value/=v%original%value)return
            end associate
        end do
        current=.true.
    end function

    ! Core resolves expressions in design units. The first call binds names to
    ! IDs. Updates resolve only that subset, even on a large design graph.
    subroutine resolve_mesh_rule(rule,design,unit,physical,cells,target,error)
        type(mesh_rule_t),intent(inout) :: rule
        class(studio_design_t),allocatable,intent(in) :: design
        integer,intent(in) :: unit
        logical,intent(in) :: physical
        integer,intent(out) :: cells(:)
        real(c_double),intent(out) :: target
        character(:),allocatable,intent(out) :: error
        type(expression) :: latest
        character(:),allocatable :: rewritten
        type(quantity),allocatable :: values(:)
        type(quantity) :: value
        type(expression) :: formula
        integer,allocatable :: refs(:),handles(:)
        logical,allocatable :: used(:)
        logical :: found,bound,ok
        integer :: n,i,slot,id,j,fields
        real(rk) :: scale

        cells=1
        target=0
        error='Define project parameters before linking mesh sizing.'
        if(.not.allocated(design))return
        rule%target_unit=merge(unit,-1,physical)
        bound=allocated(rule%inputs)
        n=design%model%feature_count()
        if(bound)n=size(rule%inputs)
        allocate(values(n),handles(n),used(n))
        used=.false.
        handles=0
        do i=1,n
            id=i
            if(bound)then
                id=design%local_handle(rule%inputs(i)%id)
                error='A mesh references a missing parameter. Unlink its sizing before deleting the parameter.'
                if(id==0)return
            end if
            call design%model%parameter(id,value%value,found,value%powers)
            if(.not.found)then
                if(bound)return
                cycle
            end if
            if(bound)then
                error='Invalid mesh parameter binding.'
                if(any(value%powers/=rule%inputs(i)%original%powers))return
                if(any(rule%inputs(:i-1)%id==rule%inputs(i)%id))return
                call formula%bind(rule%inputs(i)%name,slot)
                error='Invalid mesh parameter reference.'
                if(slot/=i)return
                call latest%bind(design%model%name(id),slot)
                if(slot/=i)return
                rule%inputs(i)%name=design%model%name(id)
                rule%inputs(i)%original=value
            else
                call formula%bind(design%model%name(id),slot)
            end if
            handles(slot)=id
            values(slot)=value
        end do
        fields=merge(1,size(cells),physical)
        scale=formula%length_scale(trim(model_units(design%unit)))
        do i=1,fields
            call formula%compile(rule%text(i),scale,refs,error)
            if(len(error)/=0)return
            do j=1,size(refs)
                used(refs(j))=.true.
            end do
            if(bound)then
                call formula%remap(latest,ok)
                error='Invalid mesh parameter reference.'
                if(.not.ok)return
                error='Mesh expression exceeds 256 characters after renaming.'
                rewritten=formula%text()
                if(len(rewritten)>len(rule%text))return
                rule%text(i)=rewritten
            end if
            call formula%evaluate(values,value,error)
            if(len(error)/=0)return
            if(physical)then
                error='Mesh size must be a positive length.'
                if(any(value%powers/=[1,0]).or.value%value<=0)return
                target=display_length(real(value%value,c_double),design%unit,unit)
                if(target<=0)return
            else
                error='Each mesh division must be a positive whole number.'
                if(any(value%powers/=0).or.value%value<1.or.value%value>topology%axis_cell_limit(size(cells),1))return
                if(value%value/=anint(value%value))return
                cells(i)=nint(value%value)
            end if
        end do
        error='Link at least one project parameter or enter literal mesh values.'
        if(.not.any(used))return
        if(bound)then
            if(.not.all(used))return
        else
            allocate(rule%inputs(count(used)))
            j=0
            do i=1,n
                if(.not.used(i))cycle
                j=j+1
                rule%inputs(j)%id=design%persistent_id(handles(i))
                rule%inputs(j)%name=design%model%name(handles(i))
                rule%inputs(j)%original=values(i)
            end do
        end if
        error=''
    end subroutine

    subroutine move_studio_mesh(source,destination)

        type(studio_mesh_t),intent(inout) :: source
        type(studio_mesh_t),intent(out) :: destination

        destination%kind=source%kind
        destination%variant=source%variant
        destination%group=source%group
        destination%samples=source%samples
        destination%nodes=source%nodes
        destination%elements=source%elements
        destination%visible=source%visible
        destination%joins_current=source%joins_current
        destination%per_patch_sizing=source%per_patch_sizing
        destination%construction_stamp=source%construction_stamp
        destination%content_revision=source%content_revision
        destination%identity=source%identity
        destination%target_size=source%target_size
        destination%synchronize=source%synchronize
        call move_alloc(source%rule,destination%rule)
        call move_alloc(source%requested,destination%requested)
        call move_alloc(source%name,destination%name)
        call move_alloc(source%source_group,destination%source_group)
        call move_alloc(source%parts,destination%parts)
        call move_alloc(source%connected_points,destination%connected_points)
        call move_alloc(source%connected_cells,destination%connected_cells)
    end subroutine move_studio_mesh

    subroutine build_studio_mesh(kind,variant,group,members,samples,mesh,error,native_group,catalog,patch_samples,diagnostic)
        type(debug),optional,intent(out) :: diagnostic
        integer,intent(in) :: kind,variant,group,members(:),samples(3)
        type(studio_mesh_t),intent(out) :: mesh
        character(:),allocatable,intent(out) :: error
        class(*),intent(in),optional :: native_group
        type(studio_patch_catalog), intent(in) :: catalog
        integer, intent(in), optional :: patch_samples(:,:)
        type(mesh_sample_job) :: job

        call prepare_studio_mesh(kind,variant,group,members,samples,job,error,native_group,catalog,patch_samples,diagnostic)
        if(len(error)>0)return
        call sample_studio_mesh(job,error,diagnostic)
        if(len(error)==0)call move_studio_mesh(job%mesh,mesh)
    end subroutine build_studio_mesh

    subroutine prepare_studio_mesh(kind,variant,group,members,samples,job,error,native_group,catalog,patch_samples,diagnostic)
        type(debug),optional,intent(out) :: diagnostic
        integer,intent(in) :: kind,variant,group,members(:),samples(3)
        type(mesh_sample_job),intent(out) :: job
        character(:),allocatable,intent(out) :: error
        class(*),intent(in),optional :: native_group
        type(studio_patch_catalog), intent(in) :: catalog
        integer, intent(in), optional :: patch_samples(:,:)
        integer, allocatable :: resolution(:,:)
        integer :: i
        type(debug) :: issue

        error='Select a curve, surface, volume or multipatch to mesh.'
        if(kind<1.or.kind>3.or.group<0.or.size(members)==0)return
        if(group==0)then
            if(size(members)/=1.or.members(1)/=variant)return
        else if(.not.present(native_group))then
            return
        end if
        if(.not.all([(catalog%patch_available(kind,members(i)),i=1,size(members))]))return

        error='Enter at least two samples along each active direction for every patch.'
        resolution=spread(samples,2,size(members))
        if(present(patch_samples))then
            if(any(shape(patch_samples)/=shape(resolution)))return
            resolution=patch_samples
        end if
        if(any(resolution(:kind,:)<2))return
        resolution(kind+1:,:)=1
        call topology%check_samples(resolution,issue,dimension=kind)
        if (.not.issue%ok) then
            error=trim(issue%get_message())
            if(present(diagnostic))diagnostic=issue
            return
        end if

        associate(mesh=>job%mesh)
            mesh%kind=kind
            mesh%variant=variant
            mesh%group=group
            mesh%samples(:kind)=maxval(resolution(:kind,:),dim=2)
            allocate(mesh%parts(size(members)))
            do i=1,size(members)
                mesh%parts(i)%variant=members(i)
                mesh%parts(i)%revision=catalog%patch_revision(kind,members(i),mesh=.true.)
            end do
        end associate
        if(group==0)then
            call catalog%copy_geometry(kind,variant,job%geometry)
        else
            allocate(job%geometry,source=native_group)
        end if
        error='The selected source geometry is unavailable.'
        if(.not.allocated(job%geometry))return
        call move_alloc(resolution,job%resolution)
        error=''
    end subroutine prepare_studio_mesh

    subroutine sample_studio_mesh(job,error,diagnostic)
        type(debug),optional,intent(out) :: diagnostic
        type(mesh_sample_job),intent(inout) :: job
        character(:),allocatable,intent(out) :: error
        logical :: sampled
        integer :: i

        associate(mesh=>job%mesh)
            if(mesh%group==0)then
                sampled=sample_forcad_patch(job%geometry,job%resolution(:,1),mesh%parts(1))
            else
                sampled=sample_forcad_assembly(job%geometry,mesh%kind,job%resolution,mesh%parts)
            end if
            if(.not.sampled)then
                call sampling_failure(job%geometry,error,diagnostic)
                return
            end if
            do i=1,size(mesh%parts)
                mesh%nodes=mesh%nodes+size(mesh%parts(i)%points,1)
                mesh%elements=mesh%elements+size(mesh%parts(i)%cells,1)
            end do
        end associate
        error=''
    end subroutine sample_studio_mesh

    subroutine sampling_failure(geometry,error,diagnostic)
        class(*),intent(in) :: geometry
        character(:),allocatable,intent(out) :: error
        type(debug),optional,intent(out) :: diagnostic
        type(debug) :: issue

        if(.not.studio_native_problem(geometry,issue))then
            call issue%set(code=2033,category='workspace',location='mesh',severity=debug_error, &
                message='The selected geometry is unavailable for mesh sampling.', &
                suggestion='Select the source again and check its assembly members.')
        end if
        error=trim(issue%get_message())
        if(present(diagnostic))diagnostic=issue
    end subroutine

    subroutine build_planned_volume_mesh(samples,joins,native_group,mesh,error,diagnostic)
        type(debug),optional,intent(out) :: diagnostic
        integer,intent(in) :: samples(3)
        type(multipatch_join),intent(in) :: joins(:)
        class(*),intent(in) :: native_group
        type(studio_mesh_t),intent(out) :: mesh
        character(:),allocatable,intent(out) :: error
        type(studio_mesh_t) :: candidate
        class(*), allocatable :: geometry
        integer :: count,i
        type(debug) :: issue

        error='Select a connected ForCAD volume assembly to mesh.'
        count=volume_assembly_size(native_group,size(joins))
        if(count==0)return
        error='Enter at least two samples along each direction.'
        if(any(samples<2))return
        call topology%check_samples(spread(samples,2,count),issue)
        if (.not.issue%ok) then
            error=trim(issue%get_message())
            if(present(diagnostic))diagnostic=issue
            return
        end if

        candidate%kind=3
        candidate%samples=samples
        allocate(geometry,source=native_group)
        allocate(candidate%parts(count))
        do i=1,count
            candidate%parts(i)%variant=i
        end do
        if(.not.sample_forcad_assembly(geometry,3,spread(samples,2,count),candidate%parts))then
            call sampling_failure(geometry,error,diagnostic)
            return
        end if
        call stitch_studio_mesh(candidate,joins,error,diagnostic)
        if(len(error)>0)return
        call move_studio_mesh(candidate,mesh)
    end subroutine build_planned_volume_mesh

    subroutine stitch_studio_mesh(mesh,joins,error,diagnostic)
        type(debug),optional,intent(out) :: diagnostic
        type(studio_mesh_t),intent(inout) :: mesh
        type(multipatch_join),intent(in) :: joins(:)
        character(:),allocatable,intent(out) :: error
        real(rk),allocatable :: points(:,:)
        integer,allocatable :: cells(:,:)

        error='The mesh needs a sampled multipatch with validated joins.'
        if(.not.allocated(mesh%parts).or.size(joins)==0)return
        if(size(mesh%parts)<2)return
        if(count(mesh%parts(1)%samples>1)/=mesh%kind)return

        call join_forcad_mesh(mesh%parts%variant,mesh%parts,joins,points,cells,error,diagnostic)
        if(len(error)>0)return
        mesh%nodes=size(points,1)
        mesh%elements=size(cells,1)
        call move_alloc(points,mesh%connected_points)
        call move_alloc(cells,mesh%connected_cells)
    end subroutine stitch_studio_mesh

end module forcad_studio_mesh
