module studio_forcad_construction
    use fordebug, only: debug
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use forcad, only: rk, nurbs_curve, nurbs_surface, nurbs_volume, extrude, revolve, sweep
    use forcad, only: coordinate_frame,place_profile,loft_checked,loft_matched_checked,sweep_follow_checked
    use studio_forcad_transforms, only: studio_native_patch, native_patch_kind
    implicit none(type, external)
    private

    public :: construction_names, construction_actions, stage_studio_construction
    public :: extrude_operation, revolve_operation, sweep_operation, loft_operation

    character(len=7), parameter :: construction_names(4)=[character(len=7)::'Extrude','Revolve','Sweep','Loft']
    character(len=7), parameter :: construction_actions(4)=[character(len=7)::'extrude','revolve','sweep','loft']
    integer, parameter :: extrude_operation=1,revolve_operation=2,sweep_operation=3,loft_operation=4
    real(rk), parameter :: radians_per_degree=acos(-1.0_rk)/180.0_rk
contains
    subroutine stage_studio_construction(operation,profiles,object,error,vector,axis_point,angle_degrees,spine,degree, &
        attachment,follow_tolerance,match_sections,reference,orientations,parameters,profile_frame,diagnostic)
        type(debug),optional,intent(out) :: diagnostic
        integer, intent(in) :: operation
        type(studio_native_patch), intent(in) :: profiles(:)
        type(studio_native_patch), intent(out) :: object
        character(:), allocatable, intent(out) :: error
        real(rk), intent(in), optional :: vector(3),axis_point(3),angle_degrees
        type(studio_native_patch), intent(in), optional :: spine
        integer, intent(in), optional :: degree
        real(rk),optional,intent(in) :: attachment(3),follow_tolerance,reference(3)
        integer,intent(in),optional :: orientations(:,:)
        logical,optional,intent(in) :: match_sections
        type(coordinate_frame),optional,intent(in) :: profile_frame
        real(rk),contiguous,optional,intent(in) :: parameters(:)
        logical :: matched,placed
        type(nurbs_curve), allocatable :: curves(:)
        type(nurbs_surface), allocatable :: surfaces(:)
        type(nurbs_curve) :: path
        type(nurbs_surface) :: surface
        type(nurbs_volume) :: volume
        real(rk) :: origin(3),direction(3),angle
        real(rk), allocatable :: path_start(:,:)
        integer :: i,dimension,kind

        placed=.false.
        matched=.false.
        if(present(match_sections))matched=match_sections
        error='Choose Extrude, Revolve, Sweep, or Loft.'
        if(operation<extrude_operation.or.operation>loft_operation)return
        error='Choose a curve or surface profile.'
        if(size(profiles)==0)return
        if(.not.allocated(profiles(1)%geometry))return
        kind=native_patch_kind(profiles(1)%geometry)
        if(kind<1.or.kind>2)return
        if(present(orientations))then
            error='Give one signed parameter-axis map per matched loft section.'
            if(.not.matched.or.operation/=loft_operation.or.size(orientations,1)/=kind.or.size(orientations,2)/=size(profiles))return
        end if
        if(operation/=loft_operation.and.size(profiles)/=1)then
            error='Choose one profile for '//trim(construction_names(operation))//'.'
            return
        end if

        dimension=3
        origin=0.0_rk
        direction=0.0_rk
        angle=0.0_rk
        select case(operation)
        case(extrude_operation,revolve_operation)
            error='Enter a displacement or an axis direction.'
            if(.not.present(vector))return
            direction=vector
            if(operation==revolve_operation)then
                error='Enter an axis point and a signed angle in degrees.'
                if(.not.present(axis_point).or..not.present(angle_degrees))return
                origin=axis_point
                angle=angle_degrees*radians_per_degree
            end if
        case(sweep_operation)
            error='Choose a curve as the sweep path.'
            if(.not.present(spine))return
            if(.not.load_curve(spine,path))return
            if(present(attachment))then
                origin=attachment
            else if(.not.present(follow_tolerance).and.path%get_nc()>0)then
                ! Only a translation sweep needs an explicit start offset.
                path_start=path%cmp_Xg(Xt=[path%get_knot(path%get_degree()+1)])
                dimension=size(path_start,2)
                if(size(path_start,1)/=1.or.dimension>3.or..not.all(ieee_is_finite(path_start)))return
                origin(:dimension)=path_start(1,:)
            end if
        case default
        end select

        error='All profiles must be available patches of the same dimension.'
        select case(kind)
        case(1)
            allocate(curves(size(profiles)))
            do i=1,size(profiles)
                if(.not.load_curve(profiles(i),curves(i)))return
                if(.not.curves(i)%err%ok)then
                    call rejected(curves(i)%err)
                    return
                end if
                if(present(profile_frame))then
                    if(.not.curves(i)%in_xy_plane())cycle
                    curves(i)=place_profile(curves(i),profile_frame)
                    placed=.true.
                end if
            end do
            if(present(profile_frame).and..not.placed)then
                ! No section qualified for placement. Ask the same core operation for its cause.
                curves(1)=place_profile(curves(1),profile_frame)
                call rejected(curves(1)%err)
                return
            end if
            select case(operation)
            case(extrude_operation)
                surface=extrude(curves(1),direction)
            case(revolve_operation)
                surface=revolve(curves(1),origin,direction,angle,single_turn=.true.)
            case(sweep_operation)
                if(present(follow_tolerance))then
                    call sweep_follow_checked(curves(1),path,follow_tolerance,origin=attachment,reference=reference, &
                        surface=surface,detail=error)
                else
                    surface=sweep(curves(1),path,origin=origin(:dimension))
                end if
            case(loft_operation)
                if(matched)then
                    if(present(orientations))then
                        call loft_matched_checked(curves,parameters=parameters,degree=degree,axes=orientations(1,:),result=surface,detail=error)
                    else
                        call loft_matched_checked(curves,parameters=parameters,degree=degree,result=surface,detail=error)
                    end if
                else
                    call loft_checked(curves,parameters=parameters,degree=degree,surface=surface,detail=error)
                end if
            case default
                return
            end select
            if(.not.surface%err%ok)then
                call rejected(surface%err)
                return
            end if
            allocate(object%geometry,source=surface)
        case(2)
            allocate(surfaces(size(profiles)))
            do i=1,size(profiles)
                if(.not.allocated(profiles(i)%geometry))return
                select type(profile=>profiles(i)%geometry)
                type is(nurbs_surface)
                    surfaces(i)=profile
                    if(.not.surfaces(i)%err%ok)then
                        call rejected(surfaces(i)%err)
                        return
                    end if
                    if(present(profile_frame))then
                        if(.not.profile%in_xy_plane())cycle
                        surfaces(i)=place_profile(profile,profile_frame)
                        placed=.true.
                    end if
                class default
                    return
                end select
            end do
            if(present(profile_frame).and..not.placed)then
                ! No section qualified for placement. Ask the same core operation for its cause.
                surfaces(1)=place_profile(surfaces(1),profile_frame)
                call rejected(surfaces(1)%err)
                return
            end if
            select case(operation)
            case(extrude_operation)
                volume=extrude(surfaces(1),direction)
            case(revolve_operation)
                volume=revolve(surfaces(1),origin,direction,angle,single_turn=.true.)
            case(sweep_operation)
                if(present(follow_tolerance))then
                    call sweep_follow_checked(surfaces(1),path,follow_tolerance,origin=attachment,reference=reference, &
                        volume=volume,detail=error)
                else
                    volume=sweep(surfaces(1),path,origin=origin(:dimension))
                end if
            case(loft_operation)
                if(matched)then
                    call loft_matched_checked(surfaces,parameters=parameters,degree=degree,axes=orientations,result=volume,detail=error)
                else
                    call loft_checked(surfaces,parameters=parameters,degree=degree,volume=volume,detail=error)
                end if
            case default
                return
            end select
            if(.not.volume%err%ok)then
                call rejected(volume%err)
                return
            end if
            allocate(object%geometry,source=volume)
        case default
            return
        end select

        error=''
    contains
        subroutine rejected(cause)
            type(debug),intent(in) :: cause
            error=trim(cause%get_message())
            if(present(diagnostic))diagnostic=cause
        end subroutine
    end subroutine stage_studio_construction

    logical function load_curve(source,curve) result(valid)
        type(studio_native_patch), intent(in) :: source
        type(nurbs_curve), intent(out) :: curve

        valid=.false.
        if(.not.allocated(source%geometry))return
        select type(geometry=>source%geometry)
        type is(nurbs_curve)
            curve=geometry
            valid=.true.
        end select
    end function load_curve
end module studio_forcad_construction
