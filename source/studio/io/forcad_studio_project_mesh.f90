module forcad_studio_project_mesh
    use, intrinsic :: iso_fortran_env, only: int64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use forcad_studio_units, only: valid_unit_id
    use forcad_studio_mesh, only: studio_mesh_t,mesh_rule_t,resolve_mesh_rule
    use forcad_core, only: rk
    use forcad_studio_patch, only: studio_patch_catalog, next_patch_revision
    use forcad_studio_project_stream, only: write_text,read_text,remaining_file_units,integer_units,real_units
    implicit none(type, external)
    private
    public :: write_project_meshes,read_project_meshes,rebind_project_meshes
    public :: mesh_design_roots
    public :: write_session_mesh,read_session_mesh

    integer(int64), parameter :: stale_revision=-2_int64, current_part=1_int64

contains

    ! Resolve against a copy, preserving the sampled values of stale meshes.
    subroutine mesh_design_roots(meshes,catalog,model_unit,roots,error,rules,current)
        use, intrinsic :: iso_c_binding,only: c_double
        type(studio_mesh_t),allocatable,intent(in) :: meshes(:)
        type(studio_patch_catalog),intent(in) :: catalog
        integer,intent(in) :: model_unit
        integer,allocatable,intent(inout) :: roots(:)
        character(:),allocatable,intent(out) :: error
        type(mesh_rule_t),optional,intent(out) :: rules(:)
        logical,optional,intent(in) :: current(:)
        type(mesh_rule_t) :: rule
        integer :: i,j,counts(3),n
        integer,allocatable :: handles(:)
        real(c_double) :: target

        error=''
        if(.not.allocated(meshes))return
        n=0
        do i=1,size(meshes)
            if(present(current))then
                if(.not.current(i))cycle
            end if
            if(.not.allocated(meshes(i)%rule))cycle
            error='Invalid mesh parameter links.'
            if(.not.allocated(meshes(i)%rule%inputs))return
            if(size(meshes(i)%rule%inputs)>huge(n)-n)return
            n=n+size(meshes(i)%rule%inputs)
        end do
        error=''
        if(n==0)return
        allocate(handles(n))
        n=0
        do i=1,size(meshes)
            associate(mesh=>meshes(i))
                if(.not.allocated(mesh%rule))cycle
                if(present(current))then
                    if(.not.current(i))cycle
                end if
                error='A linked mesh needs a design and uniform or target sizing.'
                if(mesh%per_patch_sizing.or.mesh%kind<1.or.mesh%kind>3)return
                rule=mesh%rule
                call resolve_mesh_rule(rule,catalog%design,model_unit,mesh%target_size>0,counts(:mesh%kind),target,error)
                if(len(error)>0)return
                if(present(rules))rules(i)=rule
                do j=1,size(rule%inputs)
                    n=n+1
                    handles(n)=catalog%design%local_handle(rule%inputs(j)%id)
                end do
            end associate
        end do
        roots=[roots,handles]
    end subroutine

    subroutine write_project_meshes(unit,meshes,catalog,status)
        integer, intent(in) :: unit
        type(studio_mesh_t), allocatable, intent(in) :: meshes(:)
        type(studio_patch_catalog), intent(in) :: catalog
        integer, intent(out) :: status
        integer :: count,i

        count=0
        if(allocated(meshes))count=size(meshes)
        write(unit,iostat=status)count
        if(status/=0)return
        do i=1,count
            call write_mesh(unit,meshes(i),catalog,status)
            if(status/=0)return
        end do
    end subroutine write_project_meshes

    subroutine write_session_mesh(unit,mesh,status)
        integer, intent(in) :: unit
        type(studio_mesh_t), intent(in) :: mesh
        integer, intent(out) :: status
        integer :: labels(2)

        labels=merge(1,0,[allocated(mesh%name),allocated(mesh%source_group)])
        write(unit,iostat=status)mesh%construction_stamp,mesh%content_revision,mesh%identity, &
            mesh%nodes,mesh%elements,labels,mesh%joins_current
        if(status/=0)return
        call write_mesh(unit,mesh,status=status,labels=labels)
    end subroutine write_session_mesh

    subroutine write_mesh(unit,mesh,catalog,status,labels)
        integer, intent(in) :: unit
        type(studio_mesh_t), intent(in) :: mesh
        type(studio_patch_catalog), intent(in), optional :: catalog
        integer, intent(out) :: status
        integer, intent(in), optional :: labels(2)
        integer :: flags(4),i,current,part_count,names(2)
        integer(int64) :: revision
        logical :: connected

        status=1
        part_count=-1
        if(allocated(mesh%parts))part_count=size(mesh%parts)
        names=[1,merge(1,0,mesh%group>0)]
        if(present(labels))then
            names=labels
        else
            if(part_count<1)return
        end if
        connected=allocated(mesh%connected_cells)
        if(connected.neqv.allocated(mesh%connected_points))return
        flags=merge(1,0,[mesh%visible,mesh%per_patch_sizing,mesh%synchronize,connected])
        if(allocated(mesh%rule))flags(2)=ibset(flags(2),1)
        if(allocated(mesh%requested))then
            if(any(shape(mesh%requested)/=[mesh%kind,part_count]))return
            flags(2)=ibset(flags(2),2)
        end if
        write(unit,iostat=status)mesh%kind,mesh%variant,mesh%group,mesh%samples,flags,part_count,mesh%target_size
        if(status/=0)return
        if(allocated(mesh%rule))then
            write(unit,iostat=status)mesh%rule%text,mesh%rule%target_unit,size(mesh%rule%inputs)
            if(status/=0)return
            do i=1,size(mesh%rule%inputs)
                associate(v=>mesh%rule%inputs(i))
                    write(unit,iostat=status)v%id,v%original
                    if(status/=0)return
                    call write_text(unit,v%name,status)
                    if(status/=0)return
                end associate
            end do
        end if
        if(names(1)==1)then
            status=1
            if(.not.allocated(mesh%name))return
            call write_text(unit,mesh%name,status)
            if(status/=0)return
        end if
        if(names(2)==1)then
            status=1
            if(.not.allocated(mesh%source_group))return
            call write_text(unit,mesh%source_group,status)
            if(status/=0)return
        end if

        do i=1,part_count
            associate(part=>mesh%parts(i))
                status=1
                if(.not.allocated(part%points).or..not.allocated(part%cells))return
                if(present(labels))then
                    write(unit,iostat=status)part%variant,part%samples,part%revision
                else
                    if(.not.present(catalog))return
                    revision=catalog%patch_revision(mesh%kind,part%variant,mesh=.true.)
                    current=merge(1,0,revision>=0_int64.and.part%revision==revision)
                    write(unit,iostat=status)part%variant,part%samples,current
                end if
                if(status/=0)return
                if(allocated(mesh%requested))then
                    write(unit,iostat=status)mesh%requested(:,i)
                    if(status/=0)return
                end if
                call write_mesh_arrays(unit,part%points,part%cells,status)
                if(status/=0)return
            end associate
        end do
        if(connected)call write_mesh_arrays(unit,mesh%connected_points,mesh%connected_cells,status)
    end subroutine write_mesh

    subroutine write_mesh_arrays(unit,points,cells,status)
        integer, intent(in) :: unit,cells(:,:)
        real(rk), intent(in) :: points(:,:)
        integer, intent(out) :: status
        integer :: io

        write(unit,iostat=io)shape(points),size(cells,1),points,cells
        status=merge(0,1,io==0)
    end subroutine write_mesh_arrays

    subroutine read_project_meshes(unit,catalog,meshes,status)
        integer, intent(in) :: unit
        type(studio_patch_catalog), intent(in) :: catalog
        type(studio_mesh_t), allocatable, intent(out) :: meshes(:)
        integer, intent(out) :: status
        integer :: count,i

        read(unit,iostat=status)count
        if(status/=0)return
        status=1
        if(count<0.or.11_int64*count>remaining_file_units(unit)/integer_units)return
        if(count==0)then
            status=0
            return
        end if
        allocate(meshes(count),stat=status)
        if(status/=0)return
        do i=1,count
            call read_mesh(unit,catalog,meshes(i),status)
            if(status/=0)return
        end do
    end subroutine read_project_meshes

    subroutine read_session_mesh(unit,mesh,status)
        integer, intent(in) :: unit
        type(studio_mesh_t), intent(out) :: mesh
        integer, intent(out) :: status
        integer(int64) :: construction_stamp,content_revision,identity
        integer :: nodes,elements,labels(2)
        logical :: joins_current

        read(unit,iostat=status)construction_stamp,content_revision,identity,nodes,elements,labels,joins_current
        if(status/=0)return
        status=1
        if(any(labels<0).or.any(labels>1))return
        call read_mesh(unit,mesh=mesh,status=status,labels=labels)
        if(status/=0)return
        mesh%construction_stamp=construction_stamp
        mesh%content_revision=content_revision
        mesh%identity=identity
        mesh%nodes=nodes
        mesh%elements=elements
        mesh%joins_current=joins_current
    end subroutine read_session_mesh

    subroutine read_mesh(unit,catalog,mesh,status,labels)
        integer, intent(in) :: unit
        type(studio_patch_catalog), intent(in), optional :: catalog
        type(studio_mesh_t), intent(out) :: mesh
        integer, intent(out) :: status
        integer, intent(in), optional :: labels(2)
        integer :: flags(4),part_count,i,width,current,names(2),n,fields
        logical :: requested
        integer(int64) :: nodes,elements

        read(unit,iostat=status)mesh%kind,mesh%variant,mesh%group,mesh%samples,flags,part_count,mesh%target_size
        if(status/=0)return
        status=1
        if(.not.ieee_is_finite(mesh%target_size))return
        if(mesh%target_size<0)return
        requested=btest(flags(2),2)
        if(requested)then
            if(part_count<2.or.mesh%group<=0.or.flags(3)/=1)return
            flags(2)=ibclr(flags(2),2)
        end if
        if(btest(flags(2),1))then
            flags(2)=ibclr(flags(2),1)
            if(flags(2)/=0.or.part_count<1)return
            allocate(mesh%rule)
            read(unit,iostat=status)mesh%rule%text,mesh%rule%target_unit,n
            if(status/=0)return
            status=1
            if(mesh%kind<1.or.mesh%kind>3)return
            if(mesh%target_size>0)then
                if(.not.valid_unit_id(mesh%rule%target_unit))return
            else if(mesh%rule%target_unit/=-1)then
                return
            end if
            fields=merge(1,mesh%kind,mesh%target_size>0)
            if(any(len_trim(mesh%rule%text(:fields))==0).or.any(len_trim(mesh%rule%text(fields+1:))/=0))return
            if(n<1.or.n>sum(len_trim(mesh%rule%text)))return
            allocate(mesh%rule%inputs(n))
            do i=1,n
                associate(v=>mesh%rule%inputs(i))
                    read(unit,iostat=status)v%id,v%original
                    if(status/=0)return
                    call read_text(unit,v%name,status,limit=len(mesh%rule%text))
                    if(status/=0)return
                    status=1
                    if(v%id<1.or.len_trim(v%name)==0.or..not.ieee_is_finite(v%original%value))return
                end associate
            end do
        end if
        if(any(flags<0).or.any(flags>1))return
        if(present(labels))then
            names=labels
            if(part_count< -1)return
        else
            if(part_count<1)return
            names=[1,merge(1,0,mesh%group>0)]
        end if
        if(part_count>0)then
            if(mesh%kind<1.or.mesh%kind>3.or.mesh%group<0.or.mesh%variant<0)return
            if(any(mesh%samples(:mesh%kind)<2).or.any(mesh%samples<0))return
            if((mesh%group==0).neqv.(mesh%variant>0))return
            if(mesh%group==0.and.part_count/=1)return
        end if
        if(flags(4)==1.and.(mesh%group==0.or.part_count<2))return
        if(8_int64*part_count>remaining_file_units(unit)/integer_units)return
        mesh%visible=flags(1)==1
        mesh%per_patch_sizing=flags(2)==1
        mesh%synchronize=flags(3)==1

        if(names(1)==1)then
            call read_text(unit,mesh%name,status)
            if(status/=0)return
        end if
        if(names(2)==1)then
            call read_text(unit,mesh%source_group,status)
            if(status/=0)return
        end if
        if(part_count<0)then
            status=0
            return
        end if
        allocate(mesh%parts(part_count),stat=status)
        if(status/=0.or.part_count==0)return
        if(requested)then
            allocate(mesh%requested(mesh%kind,part_count),stat=status)
            if(status/=0)return
        end if
        width=2**mesh%kind
        nodes=0
        elements=0
        do i=1,part_count
            associate(part=>mesh%parts(i))
                if(present(labels))then
                    read(unit,iostat=status)part%variant,part%samples,part%revision
                else
                    read(unit,iostat=status)part%variant,part%samples,current
                end if
                if(status/=0)return
                status=1
                if(part%variant<1.or.any(part%samples(:mesh%kind)<2).or.any(part%samples(mesh%kind+1:)/=1))return
                if(mesh%group==0.and.mesh%variant/=part%variant)return
                if(.not.present(labels))then
                    if(current<0.or.current>1)return
                    part%revision=stale_revision
                    if(current==1)then
                        if(.not.present(catalog))return
                        if(.not.catalog%is_staged(mesh%kind,part%variant))return
                        part%revision=current_part
                    end if
                end if
                if(requested)then
                    read(unit,iostat=status)mesh%requested(:,i)
                    if(status/=0)return
                    status=1
                    if(any(mesh%requested(:,i)<1).or.any(mesh%requested(:,i)>=huge(1)))return
                end if
                call read_mesh_arrays(unit,width,part%points,part%cells,status,part%samples(:mesh%kind))
                if(status/=0)return
                status=1
                if(size(part%points,2)<mesh%kind)return
                if(size(part%points,2)/=size(mesh%parts(1)%points,2))return
                nodes=nodes+size(part%points,1)
                elements=elements+size(part%cells,1)
            end associate
        end do

        status=1
        if(nodes>huge(mesh%nodes).or.elements>huge(mesh%elements))return
        mesh%nodes=int(nodes)
        mesh%elements=int(elements)
        if(flags(4)==1)then
            call read_mesh_arrays(unit,width,mesh%connected_points,mesh%connected_cells,status)
            if(status/=0)return
            status=1
            if(size(mesh%connected_points,2)/=3.or.size(mesh%connected_points,1)>nodes)return
            if(size(mesh%connected_cells,1)/=elements)return
            mesh%nodes=size(mesh%connected_points,1)
            if(.not.present(labels))then
                if(.not.valid_connected_snapshot(mesh))return
            end if
        end if
        status=0
    end subroutine read_mesh

    ! Validate an untrusted snapshot independently of the current joins. Stale meshes
    ! still own a consistent table, in first-appearance order, with XYZ padding.
    logical function valid_connected_snapshot(mesh) result(valid)
        type(studio_mesh_t),intent(in) :: mesh
        integer,allocatable :: mapping(:)
        integer :: i,j,k,offset,local,node,filled,d,status,width

        valid=.false.
        offset=0
        filled=0
        width=size(mesh%connected_cells,2)
        do i=1,size(mesh%parts)
            associate(part=>mesh%parts(i))
                allocate(mapping(size(part%points,1)),source=0,stat=status)
                if(status/=0)return
                do j=1,size(part%cells,1)
                    do k=1,width
                        local=part%cells(j,k)
                        node=mesh%connected_cells(offset+j,k)
                        if(mapping(local)/=0.and.mapping(local)/=node)return
                        if(any(mesh%connected_cells(offset+j,:k-1)==node))return
                        mapping(local)=node
                    end do
                end do
                d=size(part%points,2)
                do local=1,size(mapping)
                    node=mapping(local)
                    if(node<1)return
                    if(node<=filled)cycle
                    if(node/=filled+1)return
                    if(any(mesh%connected_points(node,:d)/=part%points(local,:)))return
                    if(any(mesh%connected_points(node,d+1:)/=0.0_rk))return
                    filled=node
                end do
                deallocate(mapping)
                offset=offset+size(part%cells,1)
            end associate
        end do
        valid=filled==mesh%nodes
    end function valid_connected_snapshot

    subroutine read_mesh_arrays(unit,width,points,cells,status,samples)
        integer, intent(in) :: unit,width
        real(rk), allocatable, intent(out) :: points(:,:)
        integer, allocatable, intent(out) :: cells(:,:)
        integer, intent(out) :: status
        integer, intent(in), optional :: samples(:)
        integer :: nodes,coordinates,elements
        integer(int64) :: units

        read(unit,iostat=status)nodes,coordinates,elements
        if(status/=0)return
        status=1
        if(nodes<1.or.coordinates<1.or.coordinates>3.or.elements<1)return
        if(present(samples))then
            if(.not.grid_has_size(samples,nodes).or..not.grid_has_size(samples-1,elements))return
        end if
        units=int(nodes,int64)*coordinates*real_units+int(elements,int64)*width*integer_units
        if(units>remaining_file_units(unit))return
        allocate(points(nodes,coordinates),stat=status)
        if(status/=0)return
        allocate(cells(elements,width),stat=status)
        if(status/=0)return
        read(unit,iostat=status)points,cells
        if(status/=0)return
        if(.not.all(ieee_is_finite(points)).or.any(cells<1).or.any(cells>nodes))status=1
    end subroutine read_mesh_arrays

    pure logical function grid_has_size(dimensions,entries) result(matches)
        integer, intent(in) :: dimensions(:),entries
        integer :: remaining,i

        matches=.false.
        remaining=entries
        do i=1,size(dimensions)
            if(mod(remaining,dimensions(i))/=0)return
            remaining=remaining/dimensions(i)
        end do
        matches=remaining==1
    end function grid_has_size

    subroutine rebind_project_meshes(meshes,catalog)
        type(studio_mesh_t), intent(inout) :: meshes(:)
        type(studio_patch_catalog), intent(in) :: catalog
        integer :: i,j

        do i=1,size(meshes)
            meshes(i)%content_revision=next_patch_revision()
            meshes(i)%identity=meshes(i)%content_revision
            do j=1,size(meshes(i)%parts)
                associate(part=>meshes(i)%parts(j))
                    if(part%revision/=current_part)cycle
                    part%revision=catalog%patch_revision(meshes(i)%kind,part%variant,mesh=.true.)
                end associate
            end do
        end do
    end subroutine rebind_project_meshes

end module forcad_studio_project_mesh
