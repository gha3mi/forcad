module studio_forcad_mesh
    use, intrinsic :: iso_fortran_env, only: int64
    use forcad, only: rk,nurbs_curve,nurbs_surface,nurbs_volume, &
        nurbs_multipatch_curve,nurbs_multipatch_surface,nurbs_multipatch_volume
    use forcad, only: structured_mesh_part, join_volume_mesh, volume_mesh_matches
    use fordebug, only: debug
    use forcad, only: resolve_mesh_cells, check_mesh_conformity, mesh_axis_conflict, multipatch_connection
    use studio_forcad_assembly, only: multipatch_join,initialize_assembly,append_assembly_patch
    implicit none(type, external)
    private

    public :: forcad_mesh_samples, sample_forcad_patch, sample_forcad_assembly
    public :: volume_assembly_size, join_forcad_volume_mesh, estimate_forcad_mesh_cells

    public :: joined_cells_match, resolve_mesh_interfaces, mesh_axis_conflict, check_mesh_conformity

    type, extends(structured_mesh_part) :: forcad_mesh_samples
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
        type is(nurbs_multipatch_volume)
            if(geometry%get_npatch()<2.or.geometry%get_nconnection()/=connections)return
            count=geometry%get_npatch()
        end select
    end function volume_assembly_size

    logical function sample_forcad_patch(geometry,samples,part) result(valid)
        class(*),intent(inout) :: geometry
        integer,intent(in) :: samples(3)
        type(forcad_mesh_samples),intent(inout) :: part

        select type(geometry)
        type is(nurbs_curve)
            call geometry%create(res=samples(1))
        type is(nurbs_surface)
            call geometry%create(res1=samples(1),res2=samples(2))
        type is(nurbs_volume)
            call geometry%create(res1=samples(1),res2=samples(2),res3=samples(3))
        end select
        valid=read_mesh_part(geometry,part)
        if(valid)part%samples=samples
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
        type is(nurbs_multipatch_curve)
            if(kind/=1.or.geometry%get_npatch()/=size(parts))return
            call geometry%create(res=samples(1,:))
            if(.not.geometry%err%ok)return
            do i=1,size(parts)
                if(.not.read_mesh_part(geometry%get_patch(i),parts(i)))return
            end do
        type is(nurbs_multipatch_surface)
            if(kind/=2.or.geometry%get_npatch()/=size(parts))return
            call geometry%create(res=samples(:2,:),synchronize=.false.)
            if(.not.geometry%err%ok)return
            do i=1,size(parts)
                if(.not.read_mesh_part(geometry%get_patch(i),parts(i)))return
            end do
        type is(nurbs_multipatch_volume)
            if(kind/=3.or.geometry%get_npatch()/=size(parts))return
            call geometry%create(res=samples,synchronize=.false.)
            if(.not.geometry%err%ok)return
            do i=1,size(parts)
                if(.not.read_mesh_part(geometry%get_patch(i),parts(i)))return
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
        type is(nurbs_curve)
            call single_patch()
        type is(nurbs_surface)
            call single_patch()
        type is(nurbs_volume)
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
            type is(nurbs_multipatch_curve)
                if(kind/=1)return
                diagnostic=group%err
                if(.not.diagnostic%ok)return
                call group%target_samples(target_size,segments,diagnostic)
                if(diagnostic%ok)cells=reshape(segments,[1,size(segments)])
            type is(nurbs_multipatch_surface)
                if(kind/=2)return
                diagnostic=group%err
                if(.not.diagnostic%ok)return
                call group%target_samples(target_size,cells,diagnostic)
            type is(nurbs_multipatch_volume)
                if(kind/=3)return
                diagnostic=group%err
                if(.not.diagnostic%ok)return
                call group%target_samples(target_size,cells,diagnostic)
            end select
        end subroutine
    end subroutine

    subroutine resolve_mesh_interfaces(geometry,requested,resolved,conflicts,error,synchronize,diagnostic, &
            total,requested_total,synchronized,conforming)
        class(*), intent(in), optional :: geometry
        integer, intent(in) :: requested(:,:)
        integer, allocatable, intent(out) :: resolved(:,:)
        type(mesh_axis_conflict), allocatable, optional, intent(out) :: conflicts(:)
        character(:), allocatable, intent(out) :: error
        logical, optional, intent(in) :: synchronize,conforming
        type(debug), optional, intent(out) :: diagnostic
        integer, optional, intent(out) :: total,requested_total
        integer, allocatable, optional, intent(out) :: synchronized(:,:)
        type(debug) :: status

        if(present(geometry))then
            select type(geometry)
            type is(nurbs_multipatch_curve)
                call geometry%resolve_mesh_cells(requested,resolved,status,synchronize,conflicts,total,requested_total,synchronized,conforming)
            type is(nurbs_multipatch_surface)
                call geometry%resolve_mesh_cells(requested,resolved,status,synchronize,conflicts,total,requested_total,synchronized,conforming)
            type is(nurbs_multipatch_volume)
                call geometry%resolve_mesh_cells(requested,resolved,status,synchronize,conflicts,total,requested_total,synchronized,conforming)
            class default
                error='The assembly is unavailable for mesh sizing.'
                return
            end select
        else
            call resolve_mesh_cells(size(requested,1),1,nconnection=0,requested=requested,resolved=resolved,err=status, &
                synchronize=synchronize,conflicts=conflicts,total=total,requested_total=requested_total, &
                synchronized=synchronized,conforming=conforming)
        end if
        if(present(diagnostic))diagnostic=status
        error=trim(status%get_message())
    end subroutine

    logical function read_mesh_part(geometry,part) result(valid)
        class(*),intent(in) :: geometry
        type(forcad_mesh_samples),intent(inout) :: part
        integer :: width

        valid=.false.
        select type(geometry)
        type is(nurbs_curve)
            if(.not.geometry%err%ok)return
            part%points=geometry%get_Xg()
            part%cells=geometry%get_elem_Xg_vis()
            width=2
        type is(nurbs_surface)
            if(.not.geometry%err%ok)return
            part%points=geometry%get_Xg()
            part%cells=geometry%get_elem_Xg_vis()
            width=4
        type is(nurbs_volume)
            if(.not.geometry%err%ok)return
            part%points=geometry%get_Xg()
            part%cells=geometry%get_elem_Xg_vis()
            width=8
        class default
            return
        end select
        if(size(part%points,2)<1.or.size(part%points,2)>3.or.size(part%cells,2)/=width)return
        if(size(part%cells,1)==0)return
        ! Native connectivity comes directly from create. The core validates
        ! imported or assembled connectivity before it indexes a node map.
        valid=.true.
    end function read_mesh_part

    subroutine mesh_connections(part_ids,joins,connections)
        integer, intent(in) :: part_ids(:)
        type(multipatch_join), intent(in) :: joins(:)
        type(multipatch_connection), allocatable, intent(out) :: connections(:)
        integer :: i,a,b

        allocate(connections(size(joins)))
        do i=1,size(joins)
            associate(join=>joins(i))
                a=findloc(part_ids,join%patch_a,dim=1)
                b=findloc(part_ids,join%patch_b,dim=1)
                call connections(i)%set(a,join%side_a,b,join%side_b,join%continuity, &
                    reverse=join%reverse,swap=join%swap,flip=join%flip)
            end associate
        end do
    end subroutine mesh_connections

    subroutine join_forcad_volume_mesh(part_ids,parts,joins,connected_points,connected_cells,error,diagnostic)
        type(debug), optional, intent(out) :: diagnostic
        integer, intent(in) :: part_ids(:)
        type(forcad_mesh_samples), intent(in) :: parts(:)
        type(multipatch_join), intent(in) :: joins(:)
        real(rk), allocatable, intent(out) :: connected_points(:,:)
        integer, allocatable, intent(out) :: connected_cells(:,:)
        character(:), allocatable, intent(out) :: error
        type(multipatch_connection), allocatable :: connections(:)

        error='The mesh needs a sampled volume assembly with validated joins.'
        if (size(part_ids)<2.or.size(part_ids)/=size(parts).or.size(joins)==0) return
        call mesh_connections(part_ids,joins,connections)
        call join_volume_mesh(parts,connections,connected_points,connected_cells,error,diagnostic)
    end subroutine join_forcad_volume_mesh

    logical function joined_cells_match(parts,joins,cells) result(matches)
        type(forcad_mesh_samples), intent(in) :: parts(:)
        type(multipatch_join), intent(in) :: joins(:)
        integer, intent(in) :: cells(:,:)
        type(multipatch_connection), allocatable :: connections(:)

        matches=.false.
        if (size(parts)<2.or.size(joins)==0) return
        call mesh_connections(parts%variant,joins,connections)
        matches=volume_mesh_matches(parts,connections,cells)
    end function joined_cells_match

end module studio_forcad_mesh
