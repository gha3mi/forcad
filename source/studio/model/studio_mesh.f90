! Keep the sampled mesh returned by ForCAD separate from editable patch geometry.
module studio_mesh
    use, intrinsic :: iso_fortran_env, only: int64
    use, intrinsic :: iso_c_binding, only: c_double
    use studio_dimensions, only: studio_design_t
    use studio_units, only: model_units,display_length
    use forcad_parameters, only: name_index,quantity,expression,compile_expression,evaluate_expression,remap_expression,length_scale
    use fordebug, only: debug,debug_error
    use forcad_multipatch, only: sampling_limit
    use studio_forcad, only: rk, studio_mesh_part=>forcad_mesh_samples,sample_forcad_patch,sample_forcad_assembly, &
        volume_assembly_size,join_forcad_volume_mesh,studio_native_problem,structured_mesh_fits
    use studio_single_patch, only: studio_patch_catalog,copy_single_patch_geometry,single_patch_available,single_patch_mesh_revision
    use studio_multipatch, only: multipatch_join
    implicit none(type, external)
    private
    public :: studio_mesh_t,studio_mesh_part,build_studio_mesh,move_studio_mesh
    public :: build_planned_volume_mesh,stitch_studio_volume_mesh
    public :: mesh_axis_cell_limit, mesh_samples_fit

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

    type :: studio_mesh_t
        integer :: kind=0,variant=0,group=0,samples(3)=0,nodes=0,elements=0
        integer(int64) :: construction_stamp=0_int64,content_revision=0_int64
        real(rk) :: target_size=0.0_rk
        logical :: visible=.true., per_patch_sizing=.false., synchronize=.true.
        logical :: joins_current=.true.
        character(:), allocatable :: name, source_group
        type(mesh_rule_t),allocatable :: rule
        type(studio_mesh_part), allocatable :: parts(:)
        real(rk), allocatable :: connected_points(:,:)
        integer, allocatable :: connected_cells(:,:)
    end type studio_mesh_t

    type :: mesh_sample_job
        class(*),allocatable :: geometry
        integer,allocatable :: resolution(:,:)
        type(studio_mesh_t) :: mesh
    end type
contains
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
                call design%model%read_parameter(id,q%value,found,q%powers)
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
        type(name_index) :: names,latest
        type(quantity),allocatable :: values(:)
        type(quantity) :: value
        type(expression) :: formula
        integer,allocatable :: refs(:),handles(:)
        logical,allocatable :: used(:)
        logical :: found,bound
        integer :: n,i,slot,id,j,fields
        real(rk) :: scale

        cells=1
        target=0
        error='Define project parameters before linking mesh sizing.'
        if(.not.allocated(design))return
        rule%target_unit=merge(unit,-1,physical)
        bound=allocated(rule%inputs)
        n=design%model%definition_count()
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
            call design%model%read_parameter(id,value%value,found,value%powers)
            if(.not.found)then
                if(bound)return
                cycle
            end if
            if(bound)then
                error='Invalid mesh parameter binding.'
                if(any(value%powers/=rule%inputs(i)%original%powers))return
                if(any(rule%inputs(:i-1)%id==rule%inputs(i)%id))return
                call names%insert(rule%inputs(i)%name,slot)
                error='Invalid mesh parameter reference.'
                if(slot/=i)return
                call latest%insert(design%model%name(id),slot)
                if(slot/=i)return
                rule%inputs(i)%name=design%model%name(id)
                rule%inputs(i)%original=value
            else
                call names%insert(design%model%name(id),slot)
            end if
            handles(slot)=id
            values(slot)=value
        end do
        fields=merge(1,size(cells),physical)
        scale=length_scale(trim(model_units(design%unit)))
        do i=1,fields
            call compile_expression(rule%text(i),names,scale,formula,refs,error)
            if(len(error)/=0)return
            do j=1,size(refs)
                used(refs(j))=.true.
            end do
            if(bound)then
                call remap_expression(formula,latest,0)
                error='Mesh expression exceeds 256 characters after renaming.'
                if(len(formula%text)>len(rule%text))return
                rule%text(i)=formula%text
            end if
            call evaluate_expression(formula,values,value,error)
            if(len(error)/=0)return
            if(physical)then
                error='Mesh size must be a positive length.'
                if(any(value%powers/=[1,0]).or.value%value<=0)return
                target=display_length(real(value%value,c_double),design%unit,unit)
                if(target<=0)return
            else
                error='Each mesh division must be a positive whole number.'
                if(any(value%powers/=0).or.value%value<1.or.value%value>mesh_axis_cell_limit(size(cells),1))return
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

    pure integer function mesh_axis_cell_limit(kind,patch_count) result(limit)
        integer, intent(in) :: kind,patch_count
        integer(int64) :: min_cross_section

        limit=0
        if(kind<1.or.kind>3.or.patch_count<1)return
        min_cross_section=int(patch_count,int64)*2**(kind-1)
        limit=max(0,int(int(huge(1),int64)/(3*min_cross_section))-1)
    end function mesh_axis_cell_limit

    pure logical function mesh_samples_fit(kind,samples) result(fits)
        integer, intent(in) :: kind,samples(:,:)
        fits=kind>=1.and.kind<=3.and.size(samples,1)==3
        if(fits)fits=structured_mesh_fits(samples(:kind,:))
    end function mesh_samples_fit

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
        destination%target_size=source%target_size
        destination%synchronize=source%synchronize
        call move_alloc(source%rule,destination%rule)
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
        type(studio_patch_catalog), intent(in), optional :: catalog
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
        type(studio_patch_catalog), intent(in), optional :: catalog
        integer, intent(in), optional :: patch_samples(:,:)
        integer, allocatable :: resolution(:,:)
        integer :: i

        error='Select a curve, surface, volume or multipatch to mesh.'
        if(kind<1.or.kind>3.or.group<0.or.size(members)==0)return
        if(group==0)then
            if(size(members)/=1.or.members(1)/=variant)return
        else if(.not.present(native_group))then
            return
        end if
        if(.not.all([(single_patch_available(kind,members(i),catalog),i=1,size(members))]))return

        error='Enter at least two samples along each active direction for every patch.'
        resolution=spread(samples,2,size(members))
        if(present(patch_samples))then
            if(any(shape(patch_samples)/=shape(resolution)))return
            resolution=patch_samples
        end if
        if(any(resolution(:kind,:)<2))return
        resolution(kind+1:,:)=1
        if (.not.mesh_samples_fit(kind,resolution)) then
            call mesh_limit(error,diagnostic)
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
                mesh%parts(i)%revision=single_patch_mesh_revision(kind,members(i),catalog)
            end do
        end associate
        if(group==0)then
            call copy_single_patch_geometry(kind,variant,job%geometry,catalog)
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

    subroutine mesh_limit(error,diagnostic)
        character(:),allocatable,intent(out) :: error
        type(debug),optional,intent(out) :: diagnostic
        type(debug) :: issue
        call sampling_limit(issue)
        error=trim(issue%get_message())
        if(present(diagnostic))diagnostic=issue
    end subroutine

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

        error='Select a connected ForCAD volume assembly to mesh.'
        count=volume_assembly_size(native_group,size(joins))
        if(count==0)return
        error='Enter at least two samples along each direction.'
        if(any(samples<2))return
        if (.not.mesh_samples_fit(3,spread(samples,2,count))) then
            call mesh_limit(error,diagnostic)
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
        call stitch_studio_volume_mesh(candidate,joins,error,diagnostic)
        if(len(error)>0)return
        call move_studio_mesh(candidate,mesh)
    end subroutine build_planned_volume_mesh

    subroutine stitch_studio_volume_mesh(mesh,joins,error,diagnostic)
        type(debug),optional,intent(out) :: diagnostic
        type(studio_mesh_t),intent(inout) :: mesh
        type(multipatch_join),intent(in) :: joins(:)
        character(:),allocatable,intent(out) :: error
        real(rk),allocatable :: points(:,:)
        integer,allocatable :: cells(:,:)

        error='The mesh needs a sampled volume assembly with validated joins.'
        if(mesh%kind/=3.or..not.allocated(mesh%parts).or.size(joins)==0)return
        if(size(mesh%parts)<2)return

        call join_forcad_volume_mesh(mesh%parts%variant,mesh%parts,joins,points,cells,error,diagnostic)
        if(len(error)>0)return
        mesh%nodes=size(points,1)
        mesh%elements=size(cells,1)
        call move_alloc(points,mesh%connected_points)
        call move_alloc(cells,mesh%connected_cells)
    end subroutine stitch_studio_volume_mesh

end module studio_mesh
