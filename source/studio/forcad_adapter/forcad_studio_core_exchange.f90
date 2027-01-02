module forcad_studio_core_exchange
    use, intrinsic :: iso_fortran_env, only: int64,file_storage_size
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use forcad_core, only: rk, curve_t => curve, surface_t => surface, volume_t => volume, &
        multipatch_curve_t => multipatch_curve, multipatch_surface_t => multipatch_surface, &
        multipatch_volume_t => multipatch_volume, topology, iges_reader
    use forIGES, only: IGES_t,makeGsection,makeTsection,MILLIMETERS,CENTIMETERS,METERS,INCHES,FEET,PARAM15
    use fordebug, only: debug,debug_error
    use forcad_studio_core_transforms, only: studio_native_patch
    use forcad_studio_core_mesh, only: forcad_mesh_samples
    use forcad_studio_units, only: unitless,unit_mm,unit_cm,unit_m,unit_in,unit_ft
    implicit none(type, external)
    private

    public :: write_iges_worker_output, read_iges_worker_output
    public :: write_native_iges, write_iges_units, write_native_vtk, write_native_multipatch_vtk, write_mesh_vtk
    integer, parameter, public :: native_multipatch_vtk_path_limit=512

    character(*), parameter :: worker_signature='FORCAD-IG27'
    integer, parameter :: curve_resolution=81, patch_resolution=17

contains

    integer function write_iges_worker_output(path,output,diagnostic) result(status)
        type(debug),intent(out) :: diagnostic
        type(debug) :: issue
        character(*),intent(in) :: path,output
        type(iges_reader) :: file
        type(curve_t) :: curve
        type(surface_t) :: surface
        real(rk),allocatable :: controls(:,:),weights(:),knots(:),knots_u(:),knots_v(:)
        integer :: n,nc(2),degree(2)
        integer :: unit,io,i,count,skipped,entity_type
        real(rk) :: file_unit_metres,file_scale
        logical :: written

        status=1
        call file%open(path,diagnostic)
        if(.not.diagnostic%ok)return
        file_unit_metres=file%unit_metres
        file_scale=file%scale
        open(newunit=unit,file=output,access='stream',form='unformatted',status='new',action='write',iostat=io)
        if(io/=0)return
        write(unit,iostat=io)worker_signature,0,0,file_unit_metres,file_scale
        count=0; skipped=0
        do i=1,file%count()
            if(io/=0)exit
            entity_type=file%entity_type(i)
            select case(entity_type)
            case(124)
                cycle
            case(126)
                call file%import(i,curve,written,issue)
                if(diagnostic%ok.and..not.issue%ok)diagnostic=issue
                if(written)then
                    controls=curve%control_points(); weights=curve%stored_weights(); knots=curve%knots()
                    n=curve%control_count(); degree(1)=curve%degree()
                    if(size(weights)==0)weights=spread(1.0_rk,1,n)
                    write(unit,iostat=io)1,[degree(1),0],[n,1],curve%parameter_wrapping(),.false.,knots,controls,weights
                    written=io==0
                end if
            case(128)
                call file%import(i,surface,written,issue)
                if(diagnostic%ok.and..not.issue%ok)diagnostic=issue
                if(written)then
                    controls=surface%control_points(); weights=surface%stored_weights()
                    knots_u=surface%knots(1); knots_v=surface%knots(2)
                    nc=surface%control_count(); degree=surface%degree()
                    n=product(nc)
                    if(size(weights)==0)weights=spread(1.0_rk,1,n)
                    write(unit,iostat=io)2,degree,nc,surface%parameter_wrapping(1),surface%parameter_wrapping(2), &
                        knots_u,knots_v,controls,weights
                    written=io==0
                end if
            case default
                written=.false.
            end select
            if(written)then
                count=count+1
            else
                skipped=skipped+1
            end if
        end do
        if(io==0)write(unit,pos=1,iostat=io)worker_signature,count,skipped,file_unit_metres,file_scale
        ! Unsupported entities can coexist with usable ones. Keep a core failure only when nothing could be read.
        if(count>0)call diagnostic%reset()
        if(io==0.and.diagnostic%ok)status=0
        close(unit,iostat=io)
        if(io/=0)status=1
    end function write_iges_worker_output

    subroutine read_iges_worker_output(path,geometries,skipped,error,file_unit_metres,file_scale,diagnostic)
        type(debug),intent(out) :: diagnostic
        character(*),intent(in) :: path
        type(studio_native_patch),allocatable,intent(out) :: geometries(:)
        integer,intent(out) :: skipped
        character(:),allocatable,intent(out) :: error
        real(rk),intent(out) :: file_unit_metres,file_scale
        real(rk),allocatable :: ku(:),kv(:),controls(:,:),weights(:)
        character(len(worker_signature)) :: signature
        integer :: unit,io,count,i,rank,degree(2),nc(2),n,nku,nkv
        integer(int64) :: file_size,nvalues,wide_count
        logical :: wrap(2)

        skipped=0; count=0; file_size=-1
        file_unit_metres=0.0_rk; file_scale=1.0_rk
        error=''
        inquire(file=path,size=file_size,iostat=io)
        if(io/=0.or.file_size<=0)then
            call incomplete_exchange()
            return
        end if
        open(newunit=unit,file=path,status='old',access='stream',form='unformatted',action='read',iostat=io)
        if(io/=0)then
            call incomplete_exchange()
            return
        end if
        read(unit,iostat=io)signature,count,skipped,file_unit_metres,file_scale
        if(io==0)then
            if(signature/=worker_signature.or.count<0.or.count>file_size.or.skipped<0)io=1
        end if
        if(io==0)allocate(geometries(count),stat=io)
        do i=1,merge(count,0,io==0)
            read(unit,iostat=io)rank,degree,nc,wrap
            if(io/=0)exit
            if(rank<1.or.rank>2.or.any(nc<1).or.any(degree<0))then
                io=1
                exit
            end if
            if(rank==1.and.nc(2)/=1)then
                io=1
                exit
            end if
            wide_count=int(nc(1),int64)*int(nc(2),int64)
            nvalues=sum(int(nc(:rank),int64))+sum(int(degree(:rank),int64))+rank
            if(wide_count>huge(n).or.nvalues>huge(n))then
                io=1
                exit
            end if
            if((4_int64*wide_count+nvalues)*(storage_size(0.0_rk)/file_storage_size)>file_size)then
                io=1
                exit
            end if
            n=int(wide_count)
            nku=nc(1)+degree(1)+1
            nkv=0
            if(rank==2)nkv=nc(2)+degree(2)+1
            allocate(ku(nku),stat=io)
            if(io==0)allocate(kv(nkv),stat=io)
            if(io==0)allocate(controls(n,3),stat=io)
            if(io==0)allocate(weights(n),stat=io)
            if(io/=0)exit
            read(unit,iostat=io)ku,kv,controls,weights
            if(io/=0)exit
            if(rank==1)then
                allocate(curve_t :: geometries(i)%geometry)
            else
                allocate(surface_t :: geometries(i)%geometry)
            end if
            select type(patch=>geometries(i)%geometry)
            type is(curve_t)
                call patch%define(knots_u=ku,points=controls,weights=weights,degree=degree(1),wrap_parameters=wrap(1))
                if(.not.patch%err%ok)then
                    diagnostic=patch%err
                    error=trim(diagnostic%get_message())
                    exit
                end if
            type is(surface_t)
                call patch%define(knots_u=ku,knots_v=kv,points=controls,weights=weights,degree=degree,wrap_parameters=wrap)
                if(.not.patch%err%ok)then
                    diagnostic=patch%err
                    error=trim(diagnostic%get_message())
                    exit
                end if
            end select
            deallocate(ku,kv,controls,weights)
        end do
        close(unit)
        if(io/=0)then
            call incomplete_exchange()
        else if(count==0)then
            error='No standalone IGES NURBS curves or surfaces were found.'
            call diagnostic%set(code=2071,category='workspace',location='import_iges',message=error, &
                suggestion='Choose an IGES file with standalone type 126 or 128 entities.',severity=debug_error)
        end if
    contains
        subroutine incomplete_exchange()
            error='The IGES reader returned incomplete geometry.'
            call diagnostic%set(code=2070,category='workspace',location='import_iges',message=error, &
                suggestion='Check the IGES file and available workspace storage.',severity=debug_error)
        end subroutine
    end subroutine read_iges_worker_output

    logical function write_native_iges(geometry,path,diagnostic) result(written)
        type(debug),intent(out) :: diagnostic
        class(*), intent(inout) :: geometry
        character(*), intent(in) :: path

        written=.false.
        select type(geometry)
        type is(curve_t)
            call geometry%export_iges(path)
            written=geometry%err%ok
            if(.not.written)diagnostic=geometry%err
        type is(surface_t)
            call geometry%export_iges(path)
            written=geometry%err%ok
            if(.not.written)diagnostic=geometry%err
        end select
    end function write_native_iges

    logical function write_iges_units(source,destination,model_unit) result(written)
        character(*),intent(in) :: source,destination
        integer,intent(in) :: model_unit
        type(IGES_t) :: model
        character(80),allocatable :: global_records(:)
        character(80) :: termination
        character(11) :: name
        integer(int64) :: bytes
        integer :: flag,file,io,close_status

        written=.false.
        select case(model_unit)
        case(unitless)
            flag=PARAM15
            name='UNSPECIFIED'
        case(unit_mm)
            flag=MILLIMETERS
            name='MM'
        case(unit_cm)
            flag=CENTIMETERS
            name='CM'
        case(unit_m)
            flag=METERS
            name='M'
        case(unit_in)
            flag=INCHES
            name='INCH'
        case(unit_ft)
            flag=FEET
            name='FT'
        case default
            return
        end select
        inquire(file=source,size=bytes,iostat=io)
        if(io/=0)return
        if(bytes<=0)return
        ! Preserve ForCAD's start, directory and parameter records. The
        ! Global section describes the existing coordinates in model units.
        model%filename=source
        call model%makeFileImage()
        call model%splitFileImage()
        call model%G%init(filename='geometry.iges',native_id='ForCAD Studio',units_flag=flag,units_name=trim(name))
        call makeGsection(model%G,global_records)
        call makeTsection(model%numSrecs,size(global_records),model%numDrecs,model%numPrecs,termination)
        open(newunit=file,file=destination,status='new',action='write',iostat=io)
        if(io/=0)return
        write(file,'(a)',iostat=io)model%Srecords,global_records,model%Drecords,model%Precords,termination
        close(file,iostat=close_status)
        written=io==0.and.close_status==0
    end function write_iges_units

    logical function write_native_vtk(geometry,path,generate,diagnostic) result(written)
        type(debug),intent(out) :: diagnostic
        class(*), intent(inout) :: geometry
        character(*), intent(in) :: path
        logical, intent(in) :: generate

        written=.false.
        select type(geometry)
        type is(curve_t)
            if(generate)call geometry%sample(counts=curve_resolution)
            if(geometry%err%ok)call geometry%export_samples(path,encoding='ASCII')
            written=geometry%err%ok
            if(.not.written)diagnostic=geometry%err
        type is(surface_t)
            if(generate)call geometry%sample(counts=[patch_resolution, patch_resolution])
            if(geometry%err%ok)call geometry%export_samples(path,encoding='ASCII')
            written=geometry%err%ok
            if(.not.written)diagnostic=geometry%err
        type is(volume_t)
            if(generate)call geometry%sample(counts=[patch_resolution, patch_resolution, patch_resolution])
            if(geometry%err%ok)call geometry%export_samples(path,encoding='ASCII')
            written=geometry%err%ok
            if(.not.written)diagnostic=geometry%err
        end select
    end function write_native_vtk

    logical function write_native_multipatch_vtk(geometry,prefix,generate,diagnostic) result(written)
        type(debug),intent(out) :: diagnostic
        class(*), intent(inout) :: geometry
        character(*), intent(in) :: prefix
        logical, intent(in) :: generate

        written=.false.
        select type(geometry)
        type is(multipatch_curve_t)
            if(generate)call geometry%sample(counts=curve_resolution)
            if(geometry%err%ok)call geometry%export_samples(prefix,encoding='ASCII',combined=.true.)
            written=geometry%err%ok
            if(.not.written)diagnostic=geometry%err
        type is(multipatch_surface_t)
            if(generate)call geometry%sample(counts=[patch_resolution, patch_resolution])
            if(geometry%err%ok)call geometry%export_samples(prefix,encoding='ASCII',combined=.true.)
            written=geometry%err%ok
            if(.not.written)diagnostic=geometry%err
        type is(multipatch_volume_t)
            if(generate)call geometry%sample(counts=[patch_resolution, patch_resolution, patch_resolution])
            if(geometry%err%ok)call geometry%export_samples(prefix,encoding='ASCII',combined=.true.)
            written=geometry%err%ok
            if(.not.written)diagnostic=geometry%err
        end select
    end function write_native_multipatch_vtk

    logical function write_mesh_vtk(path,kind,parts,connected_points,connected_cells,diagnostic) result(written)
        type(debug),intent(out) :: diagnostic
        character(*), intent(in) :: path
        integer, intent(in) :: kind
        type(forcad_mesh_samples), intent(in) :: parts(:)
        real(rk), allocatable, intent(in) :: connected_points(:,:)
        integer, allocatable, intent(in) :: connected_cells(:,:)
        integer, parameter :: vtk_cell_types(3)=[3,9,12]
        real(rk), allocatable :: points(:,:)
        integer, allocatable :: cells(:,:)
        integer :: i,width,coordinates,node_count,cell_count,node_offset,cell_offset
        integer :: patch_cell_counts(size(parts))
        integer(int64) :: total_nodes,total_cells

        written=.false.
        if(kind<1.or.kind>size(vtk_cell_types).or.size(parts)==0)return
        if(allocated(connected_points).neqv.allocated(connected_cells))return
        width=2**kind
        total_nodes=0
        do i=1,size(parts)
            associate(part=>parts(i))
                if(.not.allocated(part%points).or..not.allocated(part%cells))return
                node_count=size(part%points,1)
                coordinates=size(part%points,2)
                if(node_count==0.or.coordinates<1.or.coordinates>3)return
                if(size(part%cells,1)==0.or.size(part%cells,2)/=width)return
                ! Only unconnected assemblies need local bounds before adding each patch's node offset.
                if(.not.allocated(connected_points).and.size(parts)>1)then
                    if(any(part%cells<1.or.part%cells>node_count))return
                end if
                patch_cell_counts(i)=size(part%cells,1)
                total_nodes=total_nodes+node_count
            end associate
        end do
        total_cells=sum(int(patch_cell_counts,int64))
        if(total_nodes>huge(1).or.total_cells>huge(1)/(width+1))return

        if(allocated(connected_points))then
            if(size(connected_points,2)/=3.or.size(connected_cells,2)/=width)return
            if(size(connected_cells,1)/=total_cells.or.size(connected_points,1)==0)return
            call write_vtk_with_part_ids(path,connected_points,connected_cells,vtk_cell_types(kind),patch_cell_counts,diagnostic)
        else if(size(parts)==1.and.size(parts(1)%points,2)>=2)then
            call parts(1)%export(path,diagnostic,encoding='ASCII')
        else
            allocate(points(int(total_nodes),3),cells(int(total_cells),width))
            points=0.0_rk
            node_offset=0
            cell_offset=0
            do i=1,size(parts)
                associate(part=>parts(i))
                    node_count=size(part%points,1)
                    cell_count=patch_cell_counts(i)
                    coordinates=size(part%points,2)
                    points(node_offset+1:node_offset+node_count,:coordinates)=part%points
                    cells(cell_offset+1:cell_offset+cell_count,:)=part%cells+node_offset
                    node_offset=node_offset+node_count
                    cell_offset=cell_offset+cell_count
                end associate
            end do
            if(size(parts)==1)then
                call topology%export_vtk(path,points,cells,vtk_cell_types(kind),encoding='ASCII',err=diagnostic)
            else
                call write_vtk_with_part_ids(path,points,cells,vtk_cell_types(kind),patch_cell_counts,diagnostic)
            end if
        end if
        written=diagnostic%ok
    end function write_mesh_vtk

    subroutine write_vtk_with_part_ids(path,points,cells,cell_type,patch_cell_counts,diagnostic)
        type(debug),intent(out) :: diagnostic
        character(*), intent(in) :: path
        real(rk), contiguous, intent(in) :: points(:,:)
        integer, contiguous, intent(in) :: cells(:,:)
        integer, intent(in) :: cell_type,patch_cell_counts(:)
        character(8), parameter :: field_names(1)=['patch_id']
        real(rk), allocatable :: patch_ids(:,:)
        integer :: offset,i,count

        allocate(patch_ids(size(cells,1),1))
        offset=0
        do i=1,size(patch_cell_counts)
            count=patch_cell_counts(i)
            patch_ids(offset+1:offset+count,1)=real(i,rk)
            offset=offset+count
        end do
        call topology%export_vtk(path,points,cells,cell_type,encoding='ASCII',cell_data=patch_ids,cell_field_names=field_names,err=diagnostic)
    end subroutine write_vtk_with_part_ids

end module forcad_studio_core_exchange
