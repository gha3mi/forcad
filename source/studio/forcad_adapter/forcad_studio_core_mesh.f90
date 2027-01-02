module forcad_studio_core_mesh
    use, intrinsic :: iso_fortran_env, only: int64
    use forcad_core, only: rk, curve_t => curve, surface_t => surface, volume_t => volume, &
        multipatch_curve_t => multipatch_curve, multipatch_surface_t => multipatch_surface, &
        multipatch_volume_t => multipatch_volume, mesh_t => mesh, topology, mesh_conflict, connection_t => connection
    use fordebug, only: debug
    use forcad_studio_core_assembly, only: multipatch_join,initialize_assembly,append_assembly_patch
    implicit none(type, external)
    private

    public :: forcad_mesh_samples, sample_forcad_patch, sample_forcad_assembly
    public :: volume_assembly_size, join_forcad_mesh, estimate_forcad_mesh_cells

    public :: joined_cells_match, resolve_mesh_interfaces, mesh_conflict

    type, extends(mesh_t) :: forcad_mesh_samples
        integer :: variant=0
        integer(int64) :: revision=0_int64
    end type forcad_mesh_samples

contains

    integer function volume_assembly_size(geometry,connections) result(count)
        class(*),intent(in) :: geometry
        integer,intent(in) :: connections

        count=0
        if(connections<1)return
        select type(geometry)
        type is(multipatch_volume_t)
            if(geometry%patch_count()<2.or.geometry%connection_count()/=connections)return
            count=geometry%patch_count()
        end select
    end function volume_assembly_size

    logical function sample_forcad_patch(geometry,samples,part) result(valid)
        class(*),intent(inout) :: geometry
        integer,intent(in) :: samples(3)
        type(forcad_mesh_samples),intent(inout) :: part

        valid=.false.
        select type(geometry)
        type is(curve_t)
            call part%generate(geometry,samples(:1),valid)
        type is(surface_t)
            call part%generate(geometry,samples(:2),valid)
        type is(volume_t)
            call part%generate(geometry,samples,valid)
        end select
        if(valid)valid=size(part%points,2)<=3
    end function sample_forcad_patch

    logical function sample_forcad_assembly(geometry,kind,samples,parts) result(valid)
        class(*),intent(inout) :: geometry
        integer,intent(in) :: kind
        integer,intent(in),contiguous :: samples(:,:)
        type(forcad_mesh_samples),intent(inout) :: parts(:)
        integer :: i

        valid=.false.
        if(any(shape(samples)/=[3,size(parts)]))return
        select type(geometry)
        type is(multipatch_curve_t)
            if(kind/=1.or.geometry%patch_count()/=size(parts))return
            call geometry%sample(counts=samples(1,:))
            if(.not.geometry%err%ok)return
            do i=1,size(parts)
                call parts(i)%from_samples(geometry%patch(i),valid)
                if(.not.valid)return
                valid=size(parts(i)%points,2)<=3
                if(.not.valid)return
            end do
        type is(multipatch_surface_t)
            if(kind/=2.or.geometry%patch_count()/=size(parts))return
            call geometry%sample(counts=samples(:2,:),synchronize=.false.)
            if(.not.geometry%err%ok)return
            do i=1,size(parts)
                call parts(i)%from_samples(geometry%patch(i),valid)
                if(.not.valid)return
                valid=size(parts(i)%points,2)<=3
                if(.not.valid)return
            end do
        type is(multipatch_volume_t)
            if(kind/=3.or.geometry%patch_count()/=size(parts))return
            call geometry%sample(counts=samples,synchronize=.false.)
            if(.not.geometry%err%ok)return
            do i=1,size(parts)
                call parts(i)%from_samples(geometry%patch(i),valid)
                if(.not.valid)return
                valid=size(parts(i)%points,2)<=3
                if(.not.valid)return
            end do
        class default
            return
        end select
        do i=1,size(parts)
            parts(i)%samples=samples(:,i)
        end do
        valid=.true.
    end function sample_forcad_assembly

    ! Return the original per-patch requests. Apply the interface policy once,
    ! alongside explicit cell counts, after the caller has chosen synchronization.
    subroutine estimate_forcad_mesh_cells(geometry,kind,target_size,cells,error,diagnostic)
        class(*), intent(in) :: geometry
        integer, intent(in) :: kind
        real(rk), intent(in) :: target_size
        integer, allocatable, intent(out) :: cells(:,:)
        character(:), allocatable, intent(out) :: error
        type(debug), intent(out) :: diagnostic
        class(*), allocatable :: single
        integer :: id

        error='The source is unavailable for target-size mesh sampling.'
        if(kind<1.or.kind>3)return
        select type(geometry)
        type is(curve_t)
            call single_patch()
        type is(surface_t)
            call single_patch()
        type is(volume_t)
            call single_patch()
        class default
            call estimate(geometry)
        end select
        if(.not.diagnostic%ok)then
            error=trim(diagnostic%get_message())
        else if(allocated(cells))then
            cells=cells-1
            error=''
        end if
    contains
        subroutine single_patch()
            call initialize_assembly(kind,single)
            if(.not.allocated(single))return
            call append_assembly_patch(single,geometry,id)
            call estimate(single)
        end subroutine

        subroutine estimate(group)
            class(*), intent(in) :: group
            integer, allocatable :: segments(:)

            select type(group)
            type is(multipatch_curve_t)
                if(kind/=1)return
                diagnostic=group%err
                if(.not.diagnostic%ok)return
                call group%target_samples(target_size,segments,diagnostic)
                if(diagnostic%ok)cells=reshape(segments,[1,size(segments)])
            type is(multipatch_surface_t)
                if(kind/=2)return
                diagnostic=group%err
                if(.not.diagnostic%ok)return
                call group%target_samples(target_size,cells,diagnostic)
            type is(multipatch_volume_t)
                if(kind/=3)return
                diagnostic=group%err
                if(.not.diagnostic%ok)return
                call group%target_samples(target_size,cells,diagnostic)
            end select
        end subroutine
    end subroutine

    subroutine resolve_mesh_interfaces(kind,geometry,requested,resolved,conflicts,error,synchronize,diagnostic, &
            total,requested_total,synchronized,conforming)
        integer, intent(in) :: kind
        class(*), intent(in), optional :: geometry
        integer, intent(in) :: requested(:,:)
        integer, allocatable, intent(out) :: resolved(:,:)
        type(mesh_conflict), allocatable, optional, intent(out) :: conflicts(:)
        character(:), allocatable, intent(out) :: error
        logical, optional, intent(in) :: synchronize,conforming
        type(debug), optional, intent(out) :: diagnostic
        integer, optional, intent(out) :: total,requested_total
        integer, allocatable, optional, intent(out) :: synchronized(:,:)
        type(debug) :: status

        if(present(geometry))then
            select type(geometry)
            type is(multipatch_curve_t)
                call geometry%resolve_mesh_cells(requested,resolved,status,synchronize,conflicts,total,requested_total,synchronized,conforming)
            type is(multipatch_surface_t)
                call geometry%resolve_mesh_cells(requested,resolved,status,synchronize,conflicts,total,requested_total,synchronized,conforming)
            type is(multipatch_volume_t)
                call geometry%resolve_mesh_cells(requested,resolved,status,synchronize,conflicts,total,requested_total,synchronized,conforming)
            class default
                error='The assembly is unavailable for mesh sizing.'
                return
            end select
        else
            call topology%resolve_cells(kind,1,nconnection=0,requested=requested,resolved=resolved,err=status, &
                synchronize=synchronize,conflicts=conflicts,total=total,requested_total=requested_total, &
                synchronized=synchronized,conforming=conforming)
        end if
        if(present(diagnostic))diagnostic=status
        error=trim(status%get_message())
    end subroutine

    subroutine mesh_connections(part_ids,joins,connections)
        integer, intent(in) :: part_ids(:)
        type(multipatch_join), intent(in) :: joins(:)
        type(connection_t), allocatable, intent(out) :: connections(:)
        integer :: i,a,b

        allocate(connections(size(joins)))
        do i=1,size(joins)
            associate(join=>joins(i))
                a=findloc(part_ids,join%patch_a,dim=1)
                b=findloc(part_ids,join%patch_b,dim=1)
                call connections(i)%define(a,join%side_a,b,join%side_b,join%continuity, &
                    reverse=join%reverse,swap=join%swap,flip=join%flip)
            end associate
        end do
    end subroutine mesh_connections

    subroutine join_forcad_mesh(part_ids,parts,joins,connected_points,connected_cells,error,diagnostic)
        type(debug), optional, intent(out) :: diagnostic
        integer, intent(in) :: part_ids(:)
        type(forcad_mesh_samples), intent(in) :: parts(:)
        type(multipatch_join), intent(in) :: joins(:)
        real(rk), allocatable, intent(out) :: connected_points(:,:)
        integer, allocatable, intent(out) :: connected_cells(:,:)
        character(:), allocatable, intent(out) :: error
        type(connection_t), allocatable :: connections(:)

        type(mesh_t) :: joined
        type(debug) :: issue
        logical :: ok

        error='The mesh needs a sampled multipatch with validated joins.'
        if (size(part_ids)<2.or.size(part_ids)/=size(parts).or.size(joins)==0) return
        call mesh_connections(part_ids,joins,connections)
        call joined%join(parts,connections,ok,issue)
        if(present(diagnostic))diagnostic=issue
        error=trim(issue%get_message())
        if(.not.ok)return
        call move_alloc(joined%points,connected_points)
        call move_alloc(joined%cells,connected_cells)
    end subroutine join_forcad_mesh

    logical function joined_cells_match(parts,joins,cells) result(matches)
        type(forcad_mesh_samples), intent(in) :: parts(:)
        type(multipatch_join), intent(in) :: joins(:)
        integer, intent(in) :: cells(:,:)
        type(connection_t), allocatable :: connections(:)

        matches=.false.
        if (size(parts)<2.or.size(joins)==0) return
        call mesh_connections(parts%variant,joins,connections)
        matches=topology%matches_connectivity(parts,connections,cells)
    end function joined_cells_match

end module forcad_studio_core_mesh
