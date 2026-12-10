module studio_forcad_mesh
    use, intrinsic :: iso_fortran_env, only: int64
    use forcad, only: rk,nurbs_curve,nurbs_surface,nurbs_volume, &
        nurbs_multipatch_curve,nurbs_multipatch_surface,nurbs_multipatch_volume
    use forcad, only: structured_mesh_part, check_volume_mesh_joins, join_volume_mesh, volume_mesh_matches
    use fordebug, only: debug
    use forcad_multipatch, only: interface_sampling, multipatch_connection, volume_interface_axes
    use studio_forcad_assembly, only: multipatch_join,initialize_assembly,append_assembly_patch
    implicit none(type, external)
    private

    public :: forcad_mesh_samples, sample_forcad_patch, sample_forcad_assembly
    public :: volume_assembly_size, check_forcad_mesh_joins, join_forcad_volume_mesh, estimate_forcad_mesh_samples

    public :: joined_cells_match, resolve_mesh_interfaces, mesh_axis_conflict

    type :: mesh_axis_conflict
        integer :: interface_id, member_a, side_a, axis_a, member_b, side_b, axis_b
    end type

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

    subroutine estimate_forcad_mesh_samples(geometry,kind,target_size,synchronize,probe_limit,samples,error)
        class(*), intent(in) :: geometry
        integer, intent(in) :: kind,probe_limit
        real(rk), intent(in) :: target_size
        logical, intent(in) :: synchronize
        integer, allocatable, intent(out) :: samples(:,:)
        character(:), allocatable, intent(out) :: error
        class(*), allocatable :: group
        integer, allocatable :: requested(:,:),resolved(:,:)
        integer :: i,axis,id,counts(3)

        error='The source is unavailable for target-size mesh sampling.'
        if(kind<1.or.kind>3.or.probe_limit<3)return
        select type(geometry)
        type is(nurbs_multipatch_curve)
            if(kind/=1)return
            allocate(group,source=geometry)
        type is(nurbs_multipatch_surface)
            if(kind/=2)return
            allocate(group,source=geometry)
        type is(nurbs_multipatch_volume)
            if(kind/=3)return
            allocate(group,source=geometry)
        class default
            call initialize_assembly(kind,group)
            if(.not.allocated(group))return
            call append_assembly_patch(group,geometry,id)
            if(id/=1)return
        end select
        error='ForCAD could not sample the selected geometry at the requested target size.'
        select type(group)
        type is(nurbs_multipatch_curve)
            call group%create(target_size=target_size,max_res=probe_limit)
            if(.not.group%err%ok)return
            allocate(requested(1,group%get_npatch()))
            do i=1,size(requested,2)
                associate(patch=>group%get_patch(i))
                    requested(1,i)=patch%get_ng()
                end associate
            end do
            resolved=requested
        type is(nurbs_multipatch_surface)
            allocate(requested(2,group%get_npatch()))
            do axis=1,2
                counts=2
                counts(axis)=probe_limit
                call group%create(target_size=target_size,max_res=counts(:2),synchronize=.false.)
                if(.not.group%err%ok)return
                do i=1,size(requested,2)
                    associate(patch=>group%get_patch(i))
                        counts(:2)=patch%get_ng()
                    end associate
                    requested(axis,i)=counts(axis)
                end do
            end do
            call interface_sampling(2,size(requested,2),[(group%get_connection(i),i=1,group%get_nconnection())], &
                group%get_nconnection(),requested,synchronize,resolved,group%err)
            if(.not.group%err%ok)return
        type is(nurbs_multipatch_volume)
            allocate(requested(3,group%get_npatch()))
            do axis=1,3
                counts=2
                counts(axis)=probe_limit
                call group%create(target_size=target_size,max_res=counts,synchronize=.false.)
                if(.not.group%err%ok)return
                do i=1,size(requested,2)
                    associate(patch=>group%get_patch(i))
                        counts=patch%get_ng()
                    end associate
                    requested(axis,i)=counts(axis)
                end do
            end do
            call interface_sampling(3,size(requested,2),[(group%get_connection(i),i=1,group%get_nconnection())], &
                group%get_nconnection(),requested,synchronize,resolved,group%err)
            if(.not.group%err%ok)return
        class default
            return
        end select
        if(any(resolved>=probe_limit))then
            error='The target size exceeds the preview work budget. Increase the size or enter counts directly.'
            return
        end if
        allocate(samples(3,size(resolved,2)),source=1)
        samples(:kind,:)=resolved
        error=''
    end subroutine estimate_forcad_mesh_samples

    subroutine resolve_mesh_interfaces(geometry,requested,resolved,conflicts,error)
        class(*), intent(in) :: geometry
        integer, intent(in) :: requested(:,:)
        integer, allocatable, intent(out) :: resolved(:,:)
        type(mesh_axis_conflict), allocatable, intent(out) :: conflicts(:)
        character(:), allocatable, intent(out) :: error
        type(multipatch_connection), allocatable :: joins(:)
        type(mesh_axis_conflict), allocatable :: rows(:)
        type(debug) :: diagnostic
        integer :: rank,members,i,d,a,b,tangent_a(3),tangent_b(3),n

        error='The assembly is unavailable for mesh sizing.'
        select type(geometry)
        type is(nurbs_multipatch_curve)
            members=geometry%get_npatch()
            rank=1
            allocate(joins(0))
        type is(nurbs_multipatch_surface)
            members=geometry%get_npatch()
            rank=2
            joins=[(geometry%get_connection(i),i=1,geometry%get_nconnection())]
        type is(nurbs_multipatch_volume)
            members=geometry%get_npatch()
            rank=3
            joins=[(geometry%get_connection(i),i=1,geometry%get_nconnection())]
        class default
            return
        end select
        if(any(shape(requested)/=[rank,members]))return
        call interface_sampling(rank,members,joins,size(joins),requested+1,.true.,resolved,diagnostic)
        if(.not.diagnostic%ok)return
        resolved=resolved-1
        allocate(rows((rank-1)*size(joins)))
        n=0
        do i=1,size(joins)
            associate(join=>joins(i))
                a=join%get_patch_a()
                b=join%get_patch_b()
                call volume_interface_axes(join,tangent_a,tangent_b)
                do d=1,rank-1
                    if(requested(tangent_a(d),a)==requested(tangent_b(d),b))cycle
                    n=n+1
                    rows(n)=mesh_axis_conflict(i,a,join%get_side_a(),tangent_a(d),b,join%get_side_b(),tangent_b(d))
                end do
            end associate
        end do
        conflicts=rows(:n)
        error=''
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
        valid=all(part%cells>=1).and.all(part%cells<=size(part%points,1))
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

    subroutine check_forcad_mesh_joins(samples,part_ids,joins,error)
        integer, intent(in) :: samples(:,:),part_ids(:)
        type(multipatch_join), intent(in) :: joins(:)
        character(:), allocatable, intent(out) :: error
        type(multipatch_connection), allocatable :: connections(:)

        error='The mesh needs a sampled volume assembly with validated joins.'
        if (size(part_ids)<2.or.size(part_ids)/=size(samples,2).or.size(joins)==0) return
        call mesh_connections(part_ids,joins,connections)
        call check_volume_mesh_joins(samples,connections,error)
    end subroutine check_forcad_mesh_joins

    subroutine join_forcad_volume_mesh(part_ids,parts,joins,connected_points,connected_cells,error)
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
        call join_volume_mesh(parts,connections,connected_points,connected_cells,error)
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
