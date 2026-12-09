! Stage and publish patches produced by the native ForCAD construction operators.
module studio_construction
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use studio_forcad, only: rk, studio_native_patch, construction_names, construction_actions, stage_studio_construction, &
        extrude_operation, loft_operation, stage_studio_primitive,point_shape
    use forcad, only: nurbs_curve,nurbs_surface,nurbs_volume
    use studio_selection, only: selection_target_t, selection_patch, pick_edge,pick_face,pick_vertex,patch_edge_boundaries
    use studio_forcad_parameter_parts, only: extract_native_boundaries
    use studio_forcad, only: native_knot_axis,describe_patch,evaluate_patch
    use studio_single_patch, only: studio_patch_catalog, copy_single_patch_geometry, publish_native_patches
    implicit none(type, external)
    private
    public :: construction_names, publish_construction, stage_studio_construction, construction_actions
    public :: publish_selected_construction,resolve_construction_profile,profile_dimension,construction_axis,construction_normal
    public :: construct_studio_primitive,construction_vertex,construction_profile_anchor,construction_is_point

contains
    subroutine publish_construction(operation,kind,sections,name,created_kind,error,vector,axis_point,angle_degrees,spine,degree,catalog)
        integer, intent(in) :: operation,kind,sections(:)
        character(*), intent(in) :: name
        integer, intent(out) :: created_kind
        character(:), allocatable, intent(out) :: error
        real(rk), intent(in), optional :: vector(3),axis_point(3),angle_degrees
        integer, intent(in), optional :: spine,degree
        type(studio_patch_catalog), intent(inout), optional :: catalog
        type(selection_target_t),allocatable :: targets(:)
        type(selection_target_t) :: path
        integer :: i

        targets=[(selection_target_t(selection_patch,sections(i),kind),i=1,size(sections))]
        if(present(spine))path=selection_target_t(selection_patch,spine,1)
        call publish_selected_construction(operation,targets,name,created_kind,error,vector,axis_point,angle_degrees,path,degree,catalog)
    end subroutine publish_construction

    pure integer function profile_dimension(target) result(rank)
        type(selection_target_t), intent(in) :: target
        rank=0
        if(target%category/=selection_patch.or.target%id<1.or.target%rank<1.or.target%rank>3)return
        select case(target%feature)
        case(0)
            rank=target%rank
        case(pick_edge)
            if(target%item>=1.and.target%item<=target%rank*2**(target%rank-1))rank=1
        case(pick_vertex)
            if(target%item>=1.and.target%item<=2**target%rank)rank=1
        case(pick_face)
            if(target%rank>=2.and.target%item>=1.and.target%item<=merge(6,1,target%rank==3))rank=2
        case default
            return
        end select
    end function profile_dimension

    subroutine resolve_construction_profile(target,object,error,catalog)
        type(selection_target_t), intent(in) :: target
        type(studio_native_patch), intent(out) :: object
        character(:),allocatable,intent(out) :: error
        type(studio_patch_catalog),intent(in),optional :: catalog
        integer :: sides(2)
        real(rk) :: xyz(3)
        error='Choose an existing patch, vertex, edge or face.'
        if(profile_dimension(target)<1)return
        if(target%feature==pick_vertex)then
            call construction_vertex(target,xyz,error,catalog)
            if(len(error)>0)return
            call stage_studio_primitive(point_shape,xyz,[0.0_rk,0.0_rk,0.0_rk],object,error)
            return
        end if
        call copy_single_patch_geometry(target%rank,target%id,object%geometry,catalog)
        if(.not.allocated(object%geometry))return
        sides=0
        if(target%feature==pick_face.and.target%rank==3)sides(1)=target%item
        if(target%feature==pick_edge)sides=patch_edge_boundaries(target%rank,target%item)
        call extract_native_boundaries(object%geometry,sides,error)
    end subroutine resolve_construction_profile

    logical function construction_is_point(target,catalog) result(is_point)
        type(selection_target_t),intent(in) :: target
        type(studio_patch_catalog),intent(in),optional :: catalog
        type(studio_native_patch) :: source

        is_point=.false.
        if(target%feature==pick_vertex)then
            is_point=profile_dimension(target)==1
            return
        end if
        if(target%category/=selection_patch.or.target%rank/=1.or.target%feature/=0.or.target%id<1)return
        call copy_single_patch_geometry(1,target%id,source%geometry,catalog)
        if(.not.allocated(source%geometry))return
        select type(geometry=>source%geometry)
        type is(nurbs_curve)
            is_point=geometry%is_valid().and.geometry%get_nc()==1
        end select
    end function construction_is_point

    subroutine construction_normal(target,direction,error,catalog)
        type(selection_target_t),intent(in) :: target
        real(rk),intent(out) :: direction(3)
        character(:),allocatable,intent(out) :: error
        type(studio_patch_catalog),intent(in),optional :: catalog
        type(studio_native_patch) :: profile
        logical :: planar
        direction=0.0_rk
        if(target%rank==3.and.target%feature==pick_face)then
            error='Choose a planar exterior face with a regular centre, or enter a displacement.'
            call copy_single_patch_geometry(3,target%id,profile%geometry,catalog)
            if(.not.allocated(profile%geometry))return
            select type(g=>profile%geometry)
            type is(nurbs_volume)
                call g%outward_face_normal(target%item,direction,planar)
                if(planar)error=''
            end select
            return
        end if
        call resolve_construction_profile(target,profile,error,catalog)
        if(len(error)>0)return
        error='Choose a planar face with a regular centre, or enter a displacement.'
        select type(g=>profile%geometry)
        type is(nurbs_surface)
            call g%plane_normal(direction,planar)
            if(planar)error=''
        end select
    end subroutine construction_normal

    subroutine construction_vertex(target,point,error,catalog)
        type(selection_target_t),intent(in) :: target
        real(rk),intent(out) :: point(3)
        character(:),allocatable,intent(out) :: error
        type(studio_patch_catalog),intent(in),optional :: catalog
        type(studio_native_patch) :: object
        type(native_knot_axis) :: axes(3)
        integer :: axis,degrees(3),counts(3),rank
        real(rk) :: bounds(2,3),parameters(3)
        real(rk),allocatable :: xyz(:)

        error='Choose an existing spline vertex or point.'
        point=0.0_rk
        rank=target%rank
        if(target%category/=selection_patch.or.rank<1.or.rank>3.or.target%id<1)return
        if(target%feature/=pick_vertex.and..not.(rank==1.and.target%feature==0))return
        if(target%feature==pick_vertex.and.(target%item<1.or.target%item>2**rank))return
        call copy_single_patch_geometry(rank,target%id,object%geometry,catalog)
        if(.not.allocated(object%geometry))return
        if(.not.describe_patch(object%geometry,rank,degrees,counts,axes,bounds))return
        if(target%feature==0.and.counts(1)/=1)return
        parameters=0.0_rk
        do axis=1,rank
            parameters(axis)=bounds(1+ibits(max(0,target%item-1),axis-1,1),axis)
        end do
        xyz=evaluate_patch(object%geometry,parameters,[0,0,0])
        if(size(xyz)<1.or.size(xyz)>3.or..not.all(ieee_is_finite(xyz)))return
        point(:size(xyz))=xyz
        error=''
    end subroutine construction_vertex

    subroutine construction_profile_anchor(target,point,error,catalog)
        type(selection_target_t),intent(in) :: target
        real(rk),intent(out) :: point(3)
        character(:),allocatable,intent(out) :: error
        type(studio_patch_catalog),intent(in),optional :: catalog
        type(studio_native_patch) :: object
        type(native_knot_axis) :: axes(3)
        integer :: rank,degrees(3),counts(3)
        real(rk) :: bounds(2,3),parameters(3)
        real(rk),allocatable :: xyz(:)

        point=0.0_rk
        call resolve_construction_profile(target,object,error,catalog)
        if(len(error)>0)return
        rank=profile_dimension(target)
        error='ForCAD could not evaluate the picked profile.'
        if(.not.describe_patch(object%geometry,rank,degrees,counts,axes,bounds))return
        parameters=0.0_rk
        parameters(:rank)=0.5_rk*bounds(1,:rank)+0.5_rk*bounds(2,:rank)
        xyz=evaluate_patch(object%geometry,parameters,[0,0,0])
        if(size(xyz)<1.or.size(xyz)>3.or..not.all(ieee_is_finite(xyz)))return
        point(:size(xyz))=xyz
        error=''
    end subroutine construction_profile_anchor

    subroutine construction_axis(targets,origin,direction,error,catalog)
        type(selection_target_t),intent(in) :: targets(:)
        type(studio_patch_catalog),intent(in),optional :: catalog
        real(rk),intent(out) :: origin(3),direction(3)
        character(:),allocatable,intent(out) :: error
        type(studio_native_patch) :: object
        integer :: i
        real(rk) :: points(3,2),length
        character(:),allocatable :: vertex_error
        logical :: straight

        origin=0.0_rk
        direction=0.0_rk
        if(size(targets)==1)then
            call resolve_construction_profile(targets(1),object,error,catalog)
            if(len(error)>0)return
            error='Choose a straight edge or two distinct vertices.'
            select type(g=>object%geometry)
            type is(nurbs_curve)
                call g%line_axis(origin,direction,straight)
                if(straight)error=''
            end select
            return
        end if
        error='Choose a straight edge or two distinct vertices.'
        if(size(targets)/=2)return
        do i=1,2
            call construction_vertex(targets(i),points(:,i),vertex_error,catalog)
            if(len(vertex_error)>0)return
        end do
        origin=points(:,1)
        direction=points(:,2)-origin
        length=norm2(direction)
        if(length<=0.0_rk)return
        direction=direction/length
        error=''
    end subroutine construction_axis

    subroutine publish_selected_construction(operation,targets,name,created_kind,error,vector,axis_point,angle_degrees,spine,degree,catalog, &
        attachment,follow_tolerance,match_sections,reference,orientations,candidate)
        integer,intent(in) :: operation
        type(selection_target_t),intent(in) :: targets(:)
        character(*),intent(in) :: name
        integer,intent(out) :: created_kind
        character(:),allocatable,intent(out) :: error
        real(rk),intent(in),optional :: vector(3),axis_point(3),angle_degrees,attachment(3),follow_tolerance,reference(3)
        type(selection_target_t),intent(in),optional :: spine
        integer,intent(in),optional :: degree
        integer,intent(in),optional :: orientations(:,:)
        type(studio_native_patch),intent(out),optional :: candidate
        logical,intent(in),optional :: match_sections
        type(studio_patch_catalog),intent(inout),optional :: catalog
        type(studio_native_patch) :: objects(1),path
        type(studio_native_patch),allocatable :: profiles(:)
        integer :: i,variant

        created_kind=0
        error='Choose a curve or surface profile.'
        if(size(targets)==0)return
        error='Enter a name for the result.'
        if(len_trim(name)==0)return
        allocate(profiles(size(targets)))
        do i=1,size(profiles)
            call resolve_construction_profile(targets(i),profiles(i),error,catalog)
            if(len(error)>0)return
        end do
        if(present(spine))then
            if(spine%id>0)then
                call resolve_construction_profile(spine,path,error,catalog)
                if(len(error)>0)return
            end if
        end if
        call stage_studio_construction(operation,profiles,objects(1),error,vector,axis_point,angle_degrees,path,degree, &
            attachment,follow_tolerance,match_sections,reference,orientations)
        if(len(error)>0)return
        if(present(candidate))then
            created_kind=profile_dimension(targets(1))+1
            call move_alloc(objects(1)%geometry,candidate%geometry)
            return
        end if
        call publish_native_patches(objects,[trim(name)],created_kind,variant,error,operation='construction',catalog=catalog)
    end subroutine publish_selected_construction

    subroutine construct_studio_primitive(primitive,name,origin,values,kind,variant,error,catalog)
        integer, intent(in) :: primitive
        character(*), intent(in) :: name
        real(rk), intent(in) :: origin(3),values(3)
        integer, intent(out) :: kind,variant
        character(:), allocatable, intent(out) :: error
        type(studio_patch_catalog), intent(inout), optional :: catalog
        type(studio_native_patch) :: objects(1)

        kind=0; variant=0
        error='Enter a name for the new object.'
        if(len_trim(name)==0)return
        call stage_studio_primitive(primitive,origin,values,objects(1),error)
        if(len(error)>0)return
        call publish_native_patches(objects,[trim(name)],kind,variant,error,operation='primitive creation',catalog=catalog)
    end subroutine construct_studio_primitive

end module studio_construction
