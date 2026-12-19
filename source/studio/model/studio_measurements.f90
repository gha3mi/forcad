module studio_measurements
    use, intrinsic :: iso_c_binding, only: c_double
    use, intrinsic :: iso_fortran_env, only: int64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use forcad, only: coordinate_frame
    use fordebug, only: debug,debug_error
    use forcad_utils, only: accumulate_measure
    use studio_document, only: studio_document_t, document_has_patch
    use studio_edit_history, only: document_undo_stamp
    use studio_forcad, only: rk, measure_native_patch, native_knot_axis, describe_patch, evaluate_patch
    use studio_single_patch, only: copy_single_patch_geometry, single_patch_info, patch_projection, project_single_patch
    use studio_selection, only: selection_target_t, selection_set_t, selection_patch, selection_add, &
        pick_face, pick_edge, pick_vertex, patch_edge_boundaries
    use studio_forcad_parameter_parts, only: extract_native_boundaries
    use studio_units, only: display_length, model_length, unit_symbol, unitless
    use studio_presentation_text, only: integer_text
    implicit none(type, external)
    private
    public :: measure_document_geometry, measure_document_selection, measurement_label, measurement_unit, measurement_warning
    public :: measurement_issue
    public :: vertex_pair, measure_vertices, closest_in_frame, probe_in_frame
    character(6), parameter :: labels(3)=[character(6) :: 'Length','Area','Volume']
    character(*), parameter :: missing_geometry='Select a curve, edge, surface, face, volume, or assembly to measure.'

    type, public :: measurement_t
        real(c_double) :: value=0.0_c_double
        integer :: count=0
        type(debug) :: diagnostic
        real(c_double) :: anchor(3)=0.0_c_double
        logical :: positioned=.false.
    end type measurement_t

    type, public :: measurement_annotation
        real(c_double) :: points(3,2)=0.0_c_double
        logical :: distance=.false.
        integer :: unit=unitless
        integer(int64) :: stamp=0,revision=0
        character(:),allocatable :: text
        type(selection_target_t),allocatable :: targets(:)
    contains
        procedure :: matches => annotation_matches
    end type measurement_annotation

contains
    logical function annotation_matches(self,document,targets) result(current)
        class(measurement_annotation),intent(in) :: self
        type(studio_document_t),intent(in) :: document
        type(selection_target_t),intent(in) :: targets(:)

        current=.false.
        if(.not.allocated(self%text).or..not.allocated(self%targets))return
        if(self%revision/=document%document_revision.or.self%unit/=document%display_unit)return
        if(size(targets)/=size(self%targets))return
        if(any(self%targets%category/=targets%category).or.any(self%targets%rank/=targets%rank))return
        if(any(self%targets%id/=targets%id).or.any(self%targets%feature/=targets%feature))return
        if(any(self%targets%item/=targets%item).or.any(self%targets%part/=targets%part))return
        current=self%stamp==document_undo_stamp(document)
    end function annotation_matches

    pure logical function vertex_pair(targets)
        type(selection_target_t),intent(in) :: targets(:)
        vertex_pair=.false.
        if(size(targets)/=2)return
        vertex_pair=all(targets%category==selection_patch).and.all(targets%feature==pick_vertex)
    end function

    subroutine measure_vertices(document,targets,frame,unit,components,distance,error,points,diagnostic)
        type(studio_document_t),intent(inout) :: document
        type(selection_target_t),intent(in) :: targets(:)
        type(coordinate_frame),intent(in) :: frame
        integer,intent(in) :: unit
        real(c_double),intent(out) :: components(3),distance
        character(:),allocatable,intent(out) :: error
        real(c_double),intent(out),optional :: points(3,2)
        type(debug),optional,intent(out) :: diagnostic
        type(patch_projection) :: hit
        real(rk) :: vertices(3,2)
        integer :: i

        components=0
        distance=0
        if(.not.vertex_pair(targets))then
            error='Select two patch vertices in measurement order.'
            if(present(diagnostic))then
                call diagnostic%set(code=2067,category='workspace',location='measure', &
                    message=error,suggestion='Select the start vertex before the end vertex.',severity=debug_error)
            end if
            return
        end if
        do i=1,2
            associate(t=>targets(i))
                call project_single_patch(t%rank,t%id,0,[0,0,0]*1.0_c_double,document%patches,hit,error,vertex=t%item,diagnostic=diagnostic)
            end associate
            if(len(error)>0)return
            vertices(:,i)=hit%position
        end do
        if(present(points))points=vertices
        call frame%measure_displacement(vertices(:,1),vertices(:,2),components,distance)
        components=display_length(components,document%model_unit,unit)
        distance=display_length(distance,document%model_unit,unit)
        if(.not.all(ieee_is_finite(components)).or..not.ieee_is_finite(distance))then
            call display_range_error('measure',error,diagnostic)
        end if
    end subroutine

    subroutine closest_in_frame(document,kind,id,face,interior,frame,unit,query,hit,position,components,error,diagnostic)
        type(studio_document_t),intent(inout) :: document
        integer,intent(in) :: kind,id,face,unit
        logical,intent(in) :: interior
        type(coordinate_frame),intent(in) :: frame
        real(c_double),intent(in) :: query(3)
        type(patch_projection),intent(out) :: hit
        real(c_double),intent(out) :: position(3),components(3)
        character(:),allocatable,intent(out) :: error
        type(debug),optional,intent(out) :: diagnostic
        real(rk) :: world(3)

        world=frame%point_to_world(model_length(query,document%model_unit,unit))
        call project_single_patch(kind,id,face,world,document%patches,hit,error,include_interior=interior,diagnostic=diagnostic)
        if(len(error)>0)return
        components=display_length(frame%vector_to_local(hit%position-world),document%model_unit,unit)
        position=display_length(frame%point_to_local(hit%position),document%model_unit,unit)
        if(.not.all(ieee_is_finite(position)).or..not.all(ieee_is_finite(components)).or. &
            .not.ieee_is_finite(display_length(hit%distance,document%model_unit,unit)))then
            call display_range_error('closest_point',error,diagnostic)
        end if
    end subroutine

    subroutine display_range_error(location,error,diagnostic)
        character(*),intent(in) :: location
        character(:),allocatable,intent(out) :: error
        type(debug),optional,intent(out) :: diagnostic
        type(debug) :: issue

        call issue%set(code=2012,category='workspace',location=location, &
            message='The measure in display units exceeds the numeric range.', &
            suggestion='Choose a larger display unit.',severity=debug_error)
        if(present(diagnostic))diagnostic=issue
        error=trim(issue%get_message())
    end subroutine display_range_error

    pure subroutine probe_in_frame(info,frame,model_unit,unit,point,derivatives)
        type(single_patch_info),intent(in) :: info
        type(coordinate_frame),intent(in) :: frame
        integer,intent(in) :: model_unit,unit
        real(c_double),intent(out) :: point(3),derivatives(3,3)
        integer :: i

        point=display_length(frame%point_to_local(info%point),model_unit,unit)
        derivatives=0
        do i=1,info%dimension
            derivatives(:,i)=display_length(frame%vector_to_local(info%jacobian(:,i)),model_unit,unit)
        end do
    end subroutine

    subroutine measure_document_geometry(document,kind,patch_ids,measure,error,reversed)
        type(studio_document_t), intent(in) :: document
        integer, intent(in) :: kind,patch_ids(:)
        real(c_double), intent(out) :: measure
        character(:), allocatable, intent(out) :: error
        logical, intent(out), optional :: reversed
        type(measurement_t) :: results(3)
        integer :: i

        measure=0.0_c_double
        if(present(reversed))reversed=.false.
        error=missing_geometry
        if(kind<1.or.kind>3.or.size(patch_ids)==0)return
        if(any(patch_ids<1))then
            error='A selected patch is no longer available.'
            return
        end if
        call measure_document_selection(document,[(selection_target_t(selection_patch,patch_ids(i),kind),i=1,size(patch_ids))],results)
        if(results(kind)%count==0)return
        measure=results(kind)%value
        error=''
        associate(issue=>results(kind)%diagnostic)
            if(issue%has_error())error=trim(issue%get_message())
            if(present(reversed))reversed=issue%get_code()==1301
        end associate
    end subroutine measure_document_geometry

    ! Prefer a failure over a usable result with a warning, in rank order.
    pure function measurement_issue(results) result(issue)
        type(measurement_t),intent(in) :: results(3)
        type(debug) :: issue
        integer :: i

        do i=1,size(results)
            associate(cause=>results(i)%diagnostic)
                if(cause%ok)cycle
                if(cause%has_error())then
                    issue=cause
                    return
                end if
                if(issue%ok)issue=cause
            end associate
        end do
    end function measurement_issue

    subroutine measure_document_selection(document,targets,results,output_unit)
        type(studio_document_t), intent(in) :: document
        type(selection_target_t), intent(in) :: targets(:)
        type(measurement_t), intent(out) :: results(3)
        integer,optional,intent(in) :: output_unit
        integer :: unit
        type(selection_set_t) :: measured
        type(selection_target_t) :: target
        real(rk) :: sums(3),part
        type(debug) :: diagnostic
        integer :: i,kind,sides(2)
        character(:),allocatable :: error

        unit=document%display_unit
        if(present(output_unit))unit=output_unit
        sums=0.0_rk
        do i=1,size(targets)
            target=targets(i)
            if(target%category/=selection_patch.or.target%rank<1.or.target%rank>3.or.target%feature==pick_vertex)cycle
            kind=target%rank
            sides=0
            select case(target%feature)
            case(pick_face)
                if(kind==3.and.target%item>=1.and.target%item<=6) sides(1)=target%item
            case(pick_edge)
                sides=patch_edge_boundaries(kind,target%item)
            case default
                continue
            end select
            if(all(sides==0))then
                target%feature=0
                target%item=0
            end if
            if(measured%contains(target))cycle
            call measured%change(target,selection_add)
            kind=kind-count(sides>0)
            associate(result=>results(kind))
                result%count=result%count+1
                if(result%diagnostic%has_error())cycle
                if(size(targets)==1)then
                    call measure_patch(document,target,sides,part,diagnostic,result)
                else
                    call measure_patch(document,target,sides,part,diagnostic)
                end if
                call accumulate_measure(sums(kind),part,diagnostic)
                if(.not.diagnostic%ok)result%diagnostic=diagnostic
            end associate
        end do

        do kind=1,3
            associate(result=>results(kind))
                if(result%count==0)cycle
                if(result%diagnostic%has_error())cycle
                result%value=display_length(1.0_c_double,document%model_unit,unit)**kind*real(sums(kind),c_double)
                if(.not.ieee_is_finite(result%value))then
                    result%value=0.0_c_double
                    call display_range_error('measure',error,result%diagnostic)
                end if
            end associate
        end do
    end subroutine measure_document_selection

    subroutine measure_patch(document,target,sides,value,diagnostic,placement)
        type(studio_document_t),intent(in) :: document
        type(selection_target_t),intent(in) :: target
        integer,intent(in) :: sides(2)
        real(rk),intent(out) :: value
        type(debug),intent(out) :: diagnostic
        type(measurement_t),intent(inout),optional :: placement
        class(*),allocatable :: geometry
        character(:),allocatable :: error

        value=0.0_rk
        if(document_has_patch(document,target%rank,target%id))then
            call copy_single_patch_geometry(target%rank,target%id,geometry,catalog=document%patches)
        end if
        if(.not.allocated(geometry))then
            call diagnostic%set(code=2013,category='workspace',location='measure', &
                message='A selected patch is no longer available.',suggestion='Select an existing patch.',severity=debug_error)
            return
        end if
        if(sides(1)>0)then
            call extract_native_boundaries(geometry,sides,error,diagnostic)
            if(diagnostic%has_error())return
        end if
        call measure_native_patch(geometry,value,diagnostic)
        if(diagnostic%has_error())return
        if(present(placement))call locate_measurement(geometry,target%rank-count(sides>0),placement)
    end subroutine measure_patch

    subroutine locate_measurement(geometry,rank,measure)
        class(*),intent(in) :: geometry
        integer,intent(in) :: rank
        type(measurement_t),intent(inout) :: measure
        type(native_knot_axis) :: axes(3)
        integer :: degrees(3),counts(3)
        real(rk) :: bounds(2,3)
        real(rk),allocatable :: anchor(:)

        bounds=0
        if(.not.describe_patch(geometry,rank,degrees,counts,axes,bounds))return
        anchor=evaluate_patch(geometry,matmul([0.5_rk,0.5_rk],bounds),[0,0,0])
        if(size(anchor)<1.or.size(anchor)>3.or..not.all(ieee_is_finite(anchor)))return
        measure%anchor(:size(anchor))=anchor
        measure%positioned=.true.
    end subroutine locate_measurement

    function measurement_warning(result) result(text)
        type(measurement_t), intent(in) :: result
        character(:), allocatable :: text

        text=''
        if(result%count>1)text='Sum of '//integer_text(result%count)//' selected measures. Overlaps contribute to the sum.'
        if(result%diagnostic%has_warning())then
            if(len(text)>0)text=text//new_line('a')
            text=text//trim(result%diagnostic%get_message())
        end if
    end function measurement_warning

    pure function measurement_label(kind) result(label)
        integer, intent(in) :: kind
        character(:), allocatable :: label

        label='Measure'
        if(kind>=1.and.kind<=size(labels))label=trim(labels(kind))
    end function measurement_label

    pure function measurement_unit(document,kind,output_unit) result(units)
        type(studio_document_t), intent(in) :: document
        integer, intent(in) :: kind
        character(:), allocatable :: units
        integer :: id
        integer,optional,intent(in) :: output_unit

        units=''
        if(document%model_unit==unitless)return
        id=document%display_unit
        if(present(output_unit))id=output_unit
        if(id==unitless)id=document%model_unit
        units=trim(unit_symbol(id))
        if(kind==2)units=units//'²'
        if(kind==3)units=units//'³'
    end function measurement_unit
end module studio_measurements
