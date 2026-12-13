module studio_forcad_construction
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
        attachment,follow_tolerance,match_sections,reference,orientations,parameters,profile_frame)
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
        if(operation==loft_operation)then
            error='Choose at least two sections for Loft.'
            if(size(profiles)<2)return
            if(present(parameters))then
                error='Supply one finite loft parameter per section, in strictly increasing order.'
                if(size(parameters)/=size(profiles).or..not.all(ieee_is_finite(parameters)))return
                if(any(parameters(2:)<=parameters(:size(parameters)-1)))return
            end if
            if(present(degree))then
                error='Choose a loft degree lower than the section count.'
                if(degree<1.or.degree>=size(profiles))return
            end if
        else
            error='Choose one profile for '//trim(construction_names(operation))//'.'
            if(size(profiles)/=1)return
        end if

        origin=0.0_rk
        direction=0.0_rk
        angle=0.0_rk
        select case(operation)
        case(extrude_operation,revolve_operation)
            error='Enter a finite, nonzero '//merge('displacement.','axis vector. ',operation==extrude_operation)
            if(.not.present(vector))return
            if(.not.all(ieee_is_finite(vector)).or.all(vector==0.0_rk))return
            direction=vector
            if(operation==revolve_operation)then
                error='Enter a finite axis point and a signed angle up to 360 degrees.'
                if(.not.present(axis_point).or..not.present(angle_degrees))return
                if(.not.all(ieee_is_finite(axis_point)).or..not.ieee_is_finite(angle_degrees))return
                if(angle_degrees==0.0_rk.or.abs(angle_degrees)>360.0_rk)return
                origin=axis_point
                angle=angle_degrees*radians_per_degree
                if(angle==0.0_rk)return
            end if
        case(sweep_operation)
            error='Choose a valid curve as the sweep path.'
            if(.not.present(spine))return
            if(.not.load_curve(spine,path))return
            path_start=path%cmp_Xg(Xt=[path%get_knot(path%get_degree()+1)])
            if(size(path_start,1)/=1.or.size(path_start,2)>3)return
            if(.not.all(ieee_is_finite(path_start)))return
            origin(:size(path_start,2))=path_start(1,:)
            dimension=size(path_start,2)
            if(present(attachment))then
                origin=attachment
                dimension=size(attachment)
            end if
            error='Choose a positive follow-path tolerance in model units.'
            if(present(follow_tolerance))then
                if(.not.ieee_is_finite(follow_tolerance).or.follow_tolerance<=0.0_rk)return
            end if
        case default
        end select

        error='All profiles must be available patches of the same dimension.'
        select case(kind)
        case(1)
            allocate(curves(size(profiles)))
            do i=1,size(profiles)
                if(.not.load_curve(profiles(i),curves(i)))return
                if(present(profile_frame))then
                    if(.not.curves(i)%in_xy_plane())cycle
                    curves(i)=place_profile(curves(i),profile_frame)
                    placed=.true.
                end if
            end do
            if(present(profile_frame).and..not.placed)then
                error='Profile placement requires a profile in the XY plane.'
                return
            end if
            select case(operation)
            case(extrude_operation)
                surface=extrude(curves(1),direction)
            case(revolve_operation)
                surface=revolve(curves(1),origin,direction,angle)
            case(sweep_operation)
                if(present(follow_tolerance))then
                    call sweep_follow_checked(curves(1),path,follow_tolerance,origin=origin,reference=reference,surface=surface,detail=error)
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
            if((present(follow_tolerance).or.operation==loft_operation).and..not.surface%err%ok.and.len(error)>0)return
            if(surface%is_valid())allocate(object%geometry,source=surface)
        case(2)
            allocate(surfaces(size(profiles)))
            do i=1,size(profiles)
                if(.not.allocated(profiles(i)%geometry))return
                select type(profile=>profiles(i)%geometry)
                type is(nurbs_surface)
                    if(.not.profile%is_valid())return
                    surfaces(i)=profile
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
                error='Profile placement requires a profile in the XY plane.'
                return
            end if
            select case(operation)
            case(extrude_operation)
                volume=extrude(surfaces(1),direction)
            case(revolve_operation)
                volume=revolve(surfaces(1),origin,direction,angle)
            case(sweep_operation)
                if(present(follow_tolerance))then
                    call sweep_follow_checked(surfaces(1),path,follow_tolerance,origin=origin,reference=reference,volume=volume,detail=error)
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
            if((present(follow_tolerance).or.operation==loft_operation).and..not.volume%err%ok.and.len(error)>0)return
            if(volume%is_valid())allocate(object%geometry,source=volume)
        case default
            return
        end select

        error=''
        if(.not.allocated(object%geometry))then
            error='ForCAD could not construct the '//trim(construction_names(operation))//' result.'
            if(operation==loft_operation)then
                error='ForCAD rejected the loft. Check the section degrees, control counts, knot vectors, and order.'
            end if
        end if
    end subroutine stage_studio_construction

    logical function load_curve(source,curve) result(valid)
        type(studio_native_patch), intent(in) :: source
        type(nurbs_curve), intent(out) :: curve

        valid=.false.
        if(.not.allocated(source%geometry))return
        select type(geometry=>source%geometry)
        type is(nurbs_curve)
            if(.not.geometry%is_valid())return
            curve=geometry
            valid=.true.
        end select
    end function load_curve
end module studio_forcad_construction
