! Validate and stage ordered native modeling operations without changing the open project.
module forcad_studio_model_plan
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use forcad_studio_units, only: radians_per_degree
    use fordebug, only: debug
    use forcad_core, only: frame_t => frame, rk, transform_t => transform
    use forcad_studio_core_transforms, only: studio_native_patch, native_patch_kind, transform_patch
    use forcad_studio_core_primitives, only: primitive_actions, primitive_names, stage_studio_primitive
    use forcad_studio_core_create, only: construction_actions, construction_names, stage_studio_construction
    use forcad_studio_core_codec, only: native_patch_data, restore_native_patch_data
    use forcad_studio_core_parameters, only: extract_native_side
    use forcad_studio_create_draft, only: boundary_result
    use forcad_studio_boundary_ops, only: boundary_action,stage_boundary_feature
    use forcad_studio_selection,only: selection_target_t
    use forcad_studio_patch,only: studio_patch_catalog
    use forcad_studio_construction,only: resolve_construction_profile
    use forcad_studio_labels, only: integer_text, number_text
    implicit none(type, external)
    private
    public :: model_step, build_model_plan, model_plan_text, model_plan_max_steps

    integer, parameter :: model_plan_max_steps=huge(1)

    type :: model_step
        character(12) :: op=''
        character(64) :: name=''
        real(rk) :: origin(3)=0.0_rk, values(3)=0.0_rk, angle=0.0_rk
        type(selection_target_t) :: target=selection_target_t()
        real(rk),allocatable :: attachment(:),follow_tolerance,reference(:),parameters(:)
        integer,allocatable :: orientations(:,:)
        logical :: match_sections=.false.
        integer :: source=0, spine=0, degree=0
        integer, allocatable :: sections(:)
        type(native_patch_data),allocatable :: spline
        integer :: rank=0,side=0,corner=0
        real(rk) :: corner_size=0
        integer,allocatable :: corners(:)
        real(rk),allocatable :: second_distance
        logical :: auto_arrange=.true.
        integer :: anchor=1
        real(rk),allocatable :: normal(:)
        type(frame_t),allocatable :: frame,profile_frame
        character(:),allocatable :: frame_name
    end type model_step

contains

    subroutine build_model_plan(steps,patches,names,error,catalog,boundaries,diagnostic)
        type(debug), optional, intent(out) :: diagnostic
        type(debug) :: issue
        type(boundary_result),allocatable,optional,intent(out) :: boundaries(:)
        type(boundary_result) :: boundary
        type(studio_patch_catalog),intent(in) :: catalog
        type(model_step), intent(in) :: steps(:)
        type(studio_native_patch), allocatable, intent(out) :: patches(:)
        character(96), allocatable, intent(out) :: names(:)
        character(:), allocatable, intent(out) :: error
        type(studio_native_patch), allocatable :: objects(:)
        integer :: i, primitive, construction

        error='A modeling plan needs at least one operation.'
        if(size(steps)==0)return
        allocate(objects(size(steps)))
        if(present(boundaries))allocate(boundaries(size(steps)))
        do i=1,size(steps)
            associate(step=>steps(i))
                error='Every construction step needs a distinct name.'
                if(len_trim(step%name)==0.or.any(steps(:i-1)%name==step%name))return
                error='Use finite coordinates and dimensions.'
                if(.not.all(ieee_is_finite([step%origin,step%values,step%angle])))return
                if(allocated(step%frame))then
                    error='Choose a valid right-handed coordinate frame.'
                    if(.not.step%frame%is_valid())return
                end if
                primitive=findloc(primitive_actions,step%op,dim=1)
                construction=findloc(construction_actions,step%op,dim=1)
                if(step%op=='existing')then
                    call resolve_construction_profile(step%target,objects(i),error,catalog)
                else if(step%op=='nurbs')then
                    error='A NURBS definition is required.'
                    if(allocated(step%spline))then
                        call restore_native_patch_data(step%rank,step%spline,objects(i)%geometry,issue)
                        if(.not.issue%ok)then
                            error=trim(issue%get_message())
                            if(present(diagnostic))diagnostic=issue
                        else if(allocated(objects(i)%geometry))then
                            error=''
                            if(allocated(step%frame))then
                                if(.not.transform_patch(objects(i)%geometry, &
                                        transform_t(linear=step%frame%axes,offset=step%frame%origin),issue))then
                                    error='Could not place the NURBS geometry in the specified frame.'
                                    if(.not.issue%ok)error=trim(issue%get_message())
                                    if(present(diagnostic))diagnostic=issue
                                end if
                            end if
                        end if
                    end if
                else if(step%op=='boundary')then
                    error='Choose a face or edge of an earlier volume or surface.'
                    if(step%source>0.and.step%source<i)call stage_boundary(step,objects(step%source),objects(i),error)
                else if(any(boundary_action==step%op))then
                    error='Supply boundary sections or a corner profile.'
                    if(allocated(step%sections))then
                        boundary%mode=findloc(boundary_action,step%op,dim=1)
                        call stage_boundary_feature(boundary%mode,objects(:i-1),step%sections,step%corner,step%corner_size,objects(i),error, &
                            corners=step%corners,second_distance=step%second_distance,auto_arrange=step%auto_arrange,anchor=step%anchor, &
                            side_sources=boundary%side_sources,side_axes=boundary%side_axes,trim_points=boundary%trim_points, &
                            diagnostic=diagnostic)
                        if(present(boundaries))then
                            boundaries(i)%mode=boundary%mode
                            boundaries(i)%side_sources=boundary%side_sources
                            boundaries(i)%side_axes=boundary%side_axes
                            if(allocated(boundary%trim_points))then
                                if(allocated(step%corners))then
                                    boundaries(i)%corner_ids=step%corners
                                else
                                    boundaries(i)%corner_ids=[step%corner]
                                end if
                                call move_alloc(boundary%trim_points,boundaries(i)%trim_points)
                            end if
                        end if
                    end if
                else if(primitive>0)then
                    if(allocated(step%normal))then
                        error='Supply three coordinates for the placement normal.'
                        if(size(step%normal)/=3)return
                    end if
                    call stage_studio_primitive(primitive,step%origin,step%values,objects(i),error,step%normal,step%frame)
                else if(construction>0)then
                    call stage_derived_step(step,construction,objects(:i-1),objects(i),error,diagnostic)
                else
                    error='This modeling operation is unavailable.'
                end if
                if(len(error)>0)then
                    error='Step '//integer_text(i)//' · '//trim(step%name)//new_line('a')//error
                    return
                end if
            end associate
        end do
        call move_alloc(objects,patches)
        allocate(names(size(steps)))
        names=steps%name
    end subroutine build_model_plan

    subroutine stage_boundary(step,source,result,error)
        type(model_step),intent(in) :: step
        type(studio_native_patch),intent(in) :: source
        type(studio_native_patch),intent(out) :: result
        character(:),allocatable,intent(out) :: error
        integer :: rank
        error='Choose an available boundary on an earlier surface or volume.'
        if(.not.allocated(source%geometry))return
        rank=native_patch_kind(source%geometry)
        if(rank<2.or.step%side<1.or.step%side>2*rank)return
        call extract_native_side(source%geometry,step%side,result%geometry,error)
    end subroutine

    subroutine stage_derived_step(step,construction,earlier,result,error,diagnostic)
        type(debug),optional,intent(out) :: diagnostic
        type(model_step), intent(in) :: step
        integer, intent(in) :: construction
        type(studio_native_patch), intent(in) :: earlier(:)
        type(studio_native_patch), intent(out) :: result
        character(:), allocatable, intent(out) :: error
        integer :: i
        real(rk) :: vector(3),origin(3)
        real(rk),allocatable :: attachment(:),reference(:)

        if(step%op=='loft')then
            error='Loft needs at least two distinct earlier step numbers as sections.'
            if(.not.allocated(step%sections))return
            if(size(step%sections)<2.or.size(step%sections)>size(earlier))return
            if(any(step%sections<1).or.any(step%sections>size(earlier)))return
            do i=2,size(step%sections)
                if(any(step%sections(:i-1)==step%sections(i)))return
            end do
            if(step%degree==0)then
                call stage_studio_construction(construction,earlier(step%sections),result,error,match_sections=step%match_sections,orientations=step%orientations, &
                    parameters=step%parameters,profile_frame=step%profile_frame,diagnostic=diagnostic)
            else
                call stage_studio_construction(construction,earlier(step%sections),result,error,degree=step%degree,match_sections=step%match_sections,orientations=step%orientations, &
                    parameters=step%parameters,profile_frame=step%profile_frame,diagnostic=diagnostic)
            end if
            return
        end if

        error='The profile must refer to an earlier step.'
        if(step%source<1.or.step%source>size(earlier))return
        if(step%op=='sweep')then
            error='The sweep path must refer to an earlier curve step distinct from the profile.'
            if(step%spine<1.or.step%spine>size(earlier).or.step%spine==step%source)return
            if(allocated(step%attachment))attachment=step%attachment
            if(allocated(step%reference))reference=step%reference
            if(allocated(step%frame))then
                if(allocated(attachment))attachment=step%frame%point_to_world(attachment)
                if(allocated(reference))reference=step%frame%vector_to_world(reference)
            end if
            call stage_studio_construction(construction,earlier(step%source:step%source),result,error, &
                spine=earlier(step%spine),attachment=attachment,follow_tolerance=step%follow_tolerance,reference=reference,profile_frame=step%profile_frame,diagnostic=diagnostic)
        else
            vector=step%values
            origin=step%origin
            if(allocated(step%frame))then
                vector=step%frame%vector_to_world(vector)
                origin=step%frame%point_to_world(origin)
            end if
            call stage_studio_construction(construction,earlier(step%source:step%source),result,error, &
                vector=vector,axis_point=origin,angle=step%angle*radians_per_degree,profile_frame=step%profile_frame,diagnostic=diagnostic)
        end if
    end subroutine stage_derived_step

    function model_plan_text(steps) result(description)
        type(model_step), intent(in) :: steps(:)
        character(:), allocatable :: description, details
        character, parameter :: lf=new_line('a')
        integer :: i, j, primitive, construction

        description=integer_text(size(steps))//' construction steps in model units. Apply creates the requested outputs in one Undo step.'
        do i=1,size(steps)
            associate(step=>steps(i))
                primitive=findloc(primitive_actions,step%op,dim=1)
                construction=findloc(construction_actions,step%op,dim=1)
                description=description//lf//lf//integer_text(i)//'. '//trim(step%name)
                if(primitive>0)description=description//' · '//trim(primitive_names(primitive))
                if(construction>0)description=description//' · '//trim(construction_names(construction))
                select case(step%op)
                case('fillet','chamfer')
                    details='Corners '
                    if(allocated(step%corners))then
                        if(size(step%corners)==1)details='Corner '
                        do j=1,size(step%corners)
                            if(j>1)details=details//', '
                            details=details//integer_text(step%corners(j))
                        end do
                    else
                        details='Corner '//integer_text(step%corner)
                    end if
                    details=details//' · Size '//number_text(step%corner_size)
                    if(allocated(step%second_distance))details=details//' · Outgoing setback '//number_text(step%second_distance)
                case('fill_surface','fill_volume')
                    if(step%auto_arrange)then
                        details='Arrange boundaries · U min from input '//integer_text(step%anchor)
                    else
                        details='Boundaries in parameter-side order'
                    end if
                case('existing')
                    details='Use existing patch '//integer_text(step%target%id)
                    if(step%target%item>0)details=details//' · Boundary '//integer_text(step%target%item)
                case('nurbs')
                    details='NURBS · '//integer_text(step%rank)//' parameter directions'
                case('boundary')
                    details='Boundary '//integer_text(step%side)//' of step '//integer_text(step%source)
                case('point')
                    details='Position '//tuple(step%origin)
                case('line')
                    details='Start '//tuple(step%origin)//' → End '//tuple(step%values)
                case('circle','cylinder')
                    details='Center '//tuple(step%origin)//' · Radius '//number_text(step%values(1))
                    if(step%op=='cylinder')details=details//' · Height '//number_text(step%values(2))
                case('arc')
                    details='Center '//tuple(step%origin)//' · Radius '//number_text(step%values(1))// &
                        ' · Start '//number_text(step%values(2))//'° · Sweep '//number_text(step%values(3))//'°'
                case('rectangle','box')
                    details='Origin '//tuple(step%origin)//' · Size '//tuple(step%values(:merge(2,3,step%op=='rectangle')))
                case('tube')
                    details='Base center '//tuple(step%origin)//' · Inner radius '//number_text(step%values(1))// &
                        ' · Outer radius '//number_text(step%values(2))//' · Height '//number_text(step%values(3))
                case('extrude')
                    details='Profile '//integer_text(step%source)//' · Displacement '//tuple(step%values)
                case('revolve')
                    details='Profile '//integer_text(step%source)//' · Axis point '//tuple(step%origin)// &
                        ' · Direction '//tuple(step%values)//' · Sweep '//number_text(step%angle)//'°'
                case('sweep')
                    details='Profile '//integer_text(step%source)//' · Path '//integer_text(step%spine)
                    if(allocated(step%attachment))details=details//' · Attachment '//tuple(step%attachment)
                    if(allocated(step%follow_tolerance))then
                        if(.not.allocated(step%reference))details=details//' · Minimum twist'
                        details=details//' · Tolerance '//number_text(step%follow_tolerance)
                    end if
                    if(allocated(step%reference))details=details//' · Frame reference '//tuple(step%reference)
                case('loft')
                    details='Sections'
                    if(allocated(step%sections))then
                        do j=1,size(step%sections)
                            if(j>1)details=details//','
                            details=details//' '//integer_text(step%sections(j))
                        end do
                    end if
                    if(allocated(step%parameters))details=details//' · Parameters '//tuple(step%parameters)
                    if(step%match_sections)details=details//' · Match degrees and knots'
                    if(allocated(step%orientations))then
                        do j=1,size(step%orientations,2)
                            details=details//' · Axes '//tuple(real(step%orientations(:,j),rk))
                        end do
                    end if
                    if(step%degree==0)then
                        details=details//' · Automatic degree'
                    else
                        details=details//' · Degree '//integer_text(step%degree)
                    end if
                case default
                    details='Unavailable operation'
                end select
                if(allocated(step%frame_name))details=details//' · Frame '//step%frame_name
                if(allocated(step%normal))details=details//' · Plane normal '//tuple(step%normal)
                description=description//lf//details
            end associate
        end do
    end function model_plan_text

    function tuple(values) result(text)
        real(rk), intent(in) :: values(:)
        character(:), allocatable :: text
        integer :: i

        text='('
        do i=1,size(values)
            if(i>1)text=text//', '
            text=text//number_text(values(i))
        end do
        text=text//')'
    end function tuple
end module forcad_studio_model_plan
