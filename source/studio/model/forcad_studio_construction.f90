! Stage and publish patches produced by the native ForCAD construction operators.
module forcad_studio_construction
    use fordebug, only: debug
    use forcad_core, only: rk, frame_t => frame, curve_t => curve, surface_t => surface, volume_t => volume
    use forcad_studio_core_transforms, only: studio_native_patch
    use forcad_studio_core_create, only: construction_names, construction_actions, stage_studio_construction, extrude_operation, &
        loft_operation, sweep_operation
    use forcad_studio_dimensions, only: dimension_edit,feature_name,field_expression,take_design_error
    use forcad_studio_parametric, only: create_design_patch
    use forcad_studio_core_primitives, only: stage_studio_primitive
    use forcad_studio_selection, only: selection_target_t, selection_set_t, selection_patch, pick_edge,pick_face,pick_vertex,patch_edge_boundaries
    use forcad_studio_core_parameters, only: extract_native_boundaries
    use forcad_studio_core_data, only: native_knot_axis, describe_patch
    use forcad_studio_core_evaluation, only: evaluate_patch
    use forcad_studio_patch, only: studio_patch_catalog
    use forcad_studio_labels, only: integer_text
    implicit none(type, external)
    private
    public :: linked_sections
    public :: construction_names, construction_actions
    public :: publish_selected_construction,resolve_construction_profile,profile_dimension,construction_axis,construction_normal
    public :: selected_coordinate_frame,selected_placement,resolve_pattern_reference,selected_pattern_sources,construct_studio_primitive

    public :: construction_target_label,construction_choices,next_primitive_name

contains
    ! Find the first unused suffix in a single pass, even for large numbered assemblies.
    function next_primitive_name(prefix,catalog) result(name)
        character(*),intent(in) :: prefix
        type(studio_patch_catalog),intent(in) :: catalog
        character(:),allocatable :: name,stem,label
        logical,allocatable :: used(:)
        integer :: rank,item,serial,first,stat,counts(3)

        stem=prefix//' '
        first=len(stem)+1
        counts=[(catalog%patch_count(rank),rank=1,3)]
        allocate(used(sum(counts)+1),source=.false.)
        do rank=1,3
            do item=1,counts(rank)
                label=catalog%patch_name(rank,item)
                if(len(label)<first.or.index(label,stem)/=1)cycle
                if(label(first:first)=='0'.or.verify(label(first:),'0123456789')/=0)cycle
                read(label(first:),*,iostat=stat)serial
                if(stat/=0)cycle
                if(serial>=1.and.serial<=size(used))used(serial)=.true.
            end do
        end do
        name=stem//integer_text(findloc(used,.false.,dim=1))
    end function next_primitive_name

    function construction_target_label(catalog,target) result(text)
        type(studio_patch_catalog),intent(in) :: catalog
        type(selection_target_t),intent(in) :: target
        character(:),allocatable :: text
        text=catalog%patch_name(target%rank,target%id)
        select case(target%feature)
        case(pick_face)
            text=text//' · Face '//integer_text(target%item)
        case(pick_edge)
            text=text//' · Edge '//integer_text(target%item)
        case(pick_vertex)
            text=text//' · Vertex '//integer_text(target%item)
        case default
            return
        end select
    end function

    function construction_choices(catalog,selection,first,rank) result(options)
        type(studio_patch_catalog),intent(in) :: catalog
        type(selection_set_t),intent(in) :: selection
        integer,intent(in) :: first,rank
        type(selection_target_t),allocatable :: options(:)
        logical,allocatable :: listed(:)
        integer :: i,n,used
        n=catalog%patch_count(rank)
        allocate(listed(n),source=.false.)
        allocate(options(n+selection%count()))
        used=0
        do i=1,selection%count()
            associate(t=>selection%at(i))
                if(profile_dimension(t)/=rank.or.t%id<first)cycle
                if(.not.catalog%patch_available(t%rank,t%id))cycle
                if(t%feature==0)listed(t%id)=.true.
                used=used+1
                options(used)=t
            end associate
        end do
        do i=first,n
            if(listed(i).or..not.catalog%patch_available(rank,i))cycle
            used=used+1
            options(used)=selection_target_t(selection_patch,i,rank)
        end do
        options=options(:used)
    end function

    pure integer function profile_dimension(target) result(rank)
        type(selection_target_t), intent(in) :: target
        rank=0
        if(target%is_patch())then
            rank=target%rank
        else if(target%is_patch_feature())then
            if(target%feature==pick_edge)rank=1
            if(target%feature==pick_face)rank=2
        end if
    end function profile_dimension

    subroutine resolve_construction_profile(target,object,error,catalog)
        type(selection_target_t), intent(in) :: target
        type(studio_native_patch), intent(out) :: object
        character(:),allocatable,intent(out) :: error
        type(studio_patch_catalog),intent(in) :: catalog
        integer :: sides(2)
        error='Choose an existing patch, edge or face.'
        if(profile_dimension(target)<1)return
        call catalog%copy_geometry(target%rank,target%id,object%geometry)
        if(.not.allocated(object%geometry))return
        sides=0
        if(target%feature==pick_face.and.target%rank==3)sides(1)=target%item
        if(target%feature==pick_edge)sides=patch_edge_boundaries(target%rank,target%item)
        call extract_native_boundaries(object%geometry,sides,error)
    end subroutine resolve_construction_profile

    subroutine construction_normal(target,direction,error,catalog)
        type(selection_target_t),intent(in) :: target
        real(rk),intent(out) :: direction(3)
        character(:),allocatable,intent(out) :: error
        type(studio_patch_catalog),intent(in) :: catalog
        type(studio_native_patch) :: profile
        logical :: planar
        direction=0.0_rk
        if(target%rank==3.and.target%feature==pick_face)then
            error='Choose a planar exterior face with a regular centre, or enter a displacement.'
            call catalog%copy_geometry(3,target%id,profile%geometry)
            if(.not.allocated(profile%geometry))return
            select type(g=>profile%geometry)
            type is(volume_t)
                call g%outward_face_normal(target%item,direction,planar)
                if(planar)error=''
            end select
            return
        end if
        call resolve_construction_profile(target,profile,error,catalog)
        if(len(error)>0)return
        error='Choose a planar face with a regular centre, or enter a displacement.'
        select type(g=>profile%geometry)
        type is(surface_t)
            call g%plane_normal(direction,planar)
            if(planar)error=''
        end select
    end subroutine construction_normal

    subroutine construction_axis(targets,origin,direction,error,catalog)
        type(selection_target_t),intent(in) :: targets(:)
        type(studio_patch_catalog),intent(in) :: catalog
        real(rk),intent(out) :: origin(3),direction(3)
        character(:),allocatable,intent(out) :: error
        type(studio_native_patch) :: object
        type(native_knot_axis) :: axes(3)
        integer :: i,axis,degrees(3),counts(3),rank
        real(rk) :: bounds(2,3),parameters(3),points(3,2),length
        real(rk),allocatable :: xyz(:)
        logical :: straight

        origin=0.0_rk
        direction=0.0_rk
        if(size(targets)==1)then
            call resolve_construction_profile(targets(1),object,error,catalog)
            if(len(error)>0)return
            error='Choose a straight edge or two distinct vertices.'
            select type(g=>object%geometry)
            type is(curve_t)
                call g%line_axis(origin,direction,straight)
                if(straight)error=''
            end select
            return
        end if
        error='Choose a straight edge or two distinct vertices.'
        if(size(targets)/=2)return
        points=0.0_rk
        do i=1,2
            associate(t=>targets(i))
                rank=t%rank
                if(t%category/=selection_patch.or.rank<1.or.rank>3.or.t%id<1)return
                if(t%feature/=pick_vertex.and..not.(rank==1.and.t%feature==0))return
                if(t%feature==pick_vertex.and.(t%item<1.or.t%item>2**rank))return
                call catalog%copy_geometry(rank,t%id,object%geometry)
                if(.not.allocated(object%geometry))return
                if(.not.describe_patch(object%geometry,rank,degrees,counts,axes,bounds))return
                if(t%feature==0.and.counts(1)/=1)return
                parameters=0.0_rk
                do axis=1,rank
                    parameters(axis)=bounds(1+ibits(max(0,t%item-1),axis-1,1),axis)
                end do
                xyz=evaluate_patch(object%geometry,parameters,[0,0,0])
                if(size(xyz)<1.or.size(xyz)>3)return
                points(:size(xyz),i)=xyz
            end associate
        end do
        origin=points(:,1)
        direction=points(:,2)-origin
        length=norm2(direction)
        if(length<=0.0_rk)return
        direction=direction/length
        error=''
    end subroutine construction_axis

    subroutine selected_pattern_sources(picks,refs,sources,use_reference_parent)
        type(selection_target_t),intent(in) :: picks(:),refs(:)
        type(selection_set_t),intent(out) :: sources
        logical,optional,intent(in) :: use_reference_parent
        type(selection_set_t) :: excluded
        type(selection_target_t),allocatable :: targets(:)
        type(selection_target_t) :: pick
        integer :: i,n
        logical :: whole_objects

        call excluded%replace(refs)
        whole_objects=.false.
        do i=1,size(picks)
            if(picks(i)%feature/=0.or.excluded%contains(picks(i)))cycle
            whole_objects=.true.
            exit
        end do
        allocate(targets(size(picks)))
        n=0
        do i=1,size(picks)
            pick=picks(i)
            if(excluded%contains(pick))cycle
            if(whole_objects.and.pick%feature/=0)cycle
            n=n+1
            targets(n)=selection_target_t(pick%category,pick%id,pick%rank)
        end do
        if(n==0.and.size(picks)==1.and.present(use_reference_parent))then
            if(use_reference_parent.and.picks(1)%feature/=0)then
                n=1
                targets(n)=selection_target_t(picks(1)%category,picks(1)%id,picks(1)%rank)
            end if
        end if
        call sources%replace(targets(:n))
    end subroutine selected_pattern_sources

    subroutine resolve_pattern_reference(catalog,mirror,refs,origin,direction,error)
        type(studio_patch_catalog),intent(in) :: catalog
        logical,intent(in) :: mirror
        type(selection_target_t),intent(in) :: refs(:)
        real(rk),intent(out) :: origin(3),direction(3)
        character(:),allocatable,intent(out) :: error
        type(frame_t) :: frame
        logical :: ok

        if(.not.mirror)then
            call construction_axis(refs,origin,direction,error,catalog)
            return
        end if
        error='Choose a planar face or three distinct, noncollinear points for the mirror plane.'
        select case(size(refs))
        case(1)
            if(profile_dimension(refs(1))/=2)return
            call selected_placement(refs,origin,direction,error,catalog)
        case(3)
            call selected_coordinate_frame(refs,frame,ok,catalog)
            if(.not.ok)return
            origin=frame%origin
            direction=frame%axes(:,3)
            error=''
        case default
            return
        end select
    end subroutine resolve_pattern_reference

    ! The graph can replay whole linked profiles in their native placement.
    ! Explicit axis maps, spacing, reference vectors and subentities still
    ! need the full native constructor. Keep its exact result in those cases.
    subroutine linked_sections(catalog,operation,targets,edit,error,degree,match_sections,attachment,tolerance)
        type(studio_patch_catalog),intent(inout) :: catalog
        integer,intent(in) :: operation
        type(selection_target_t),intent(in) :: targets(:)
        type(dimension_edit),intent(out) :: edit
        character(:),allocatable,intent(out) :: error
        integer,optional,intent(in) :: degree
        logical,optional,intent(in) :: match_sections
        real(rk),optional,intent(in) :: attachment(3),tolerance
        type(curve_t) :: path
        real(rk),allocatable :: start(:)
        integer :: i,n
        character(64) :: value
        character(:),allocatable :: key

        error=''
        if(size(targets)<2.or.any(targets%feature/=0))return
        if(.not.allocated(catalog%design))return
        allocate(edit%profiles(size(targets)))
        do i=1,size(targets)
            edit%profiles(i)=catalog%linked_feature(targets(i)%rank,targets(i)%id)
            if(edit%profiles(i)==0)return
        end do
        edit%kind=targets(1)%rank+1
        edit%variant=catalog%patch_count(edit%kind)+1
        edit%shape=-operation
        edit%source=edit%profiles(1)
        key=feature_name(edit%kind,edit%variant)
        select case(operation)
        case(sweep_operation)
            ! Fix the profile's attachment at the initial path start. Later
            ! path edits then transport the section relative to this point.
            if(present(attachment))then
                edit%base%origin=attachment
            else
                associate(d=>catalog%design)
                    call d%model%curve(d%model%name(edit%profiles(2)),path)
                    call take_design_error(d,error)
                    if(len(error)>0)return
                end associate
                start=path%evaluate(path%knots(path%degree()+1))
                if(size(start)<1.or.size(start)>3)return
                edit%base%origin(:size(start))=start
            end if
            allocate(edit%fields(merge(1,0,present(tolerance))))
            if(present(tolerance))then
                write(value,'(g0)')tolerance
                edit%fields(1)%name=key//'_Tolerance'
                edit%fields(1)%formula=field_expression(value,catalog%design%unit,.false.)
            end if
        case(loft_operation)
            n=min(3,size(targets)-1)
            if(present(degree))n=degree
            if(present(match_sections))edit%matched=match_sections
            allocate(edit%fields(1))
            edit%fields(1)%name=key//'_Degree'
            edit%fields(1)%number=.true.
            edit%fields(1)%formula=integer_text(n)
        case default
            return
        end select
    end subroutine linked_sections

    subroutine publish_selected_construction(operation,targets,name,created_kind,error,vector,axis_point,angle,spine,degree,catalog, &
        attachment,follow_tolerance,match_sections,reference,orientations,candidate,parameters,profile_frame,diagnostic)
        type(debug),optional,intent(out) :: diagnostic
        integer,intent(in) :: operation
        type(selection_target_t),intent(in) :: targets(:)
        character(*),intent(in) :: name
        integer,intent(out) :: created_kind
        character(:),allocatable,intent(out) :: error
        real(rk),intent(in),optional :: vector(3),axis_point(3),angle,attachment(3),follow_tolerance,reference(3)
        type(selection_target_t),intent(in),optional :: spine
        integer,intent(in),optional :: degree
        integer,intent(in),optional :: orientations(:,:)
        real(rk),contiguous,intent(in),optional :: parameters(:)
        type(frame_t),intent(in),optional :: profile_frame
        type(studio_native_patch),intent(out),optional :: candidate
        logical,intent(in),optional :: match_sections
        type(studio_patch_catalog),intent(inout) :: catalog
        type(studio_native_patch) :: objects(1),path
        type(dimension_edit) :: edit
        type(studio_native_patch),allocatable :: profiles(:)
        integer :: i,variant

        created_kind=0
        error='Choose a curve or surface profile.'
        if(size(targets)==0)return
        error='Enter a name for the result.'
        if(len_trim(name)==0)return
        ! Reject malformed batches before copying even the first control lattice.
        error='Choose one curve or surface profile.'
        if(operation/=loft_operation.and.size(targets)/=1)return
        error='Loft needs at least two sections of the same dimension.'
        if(operation==loft_operation.and.size(targets)<2)return
        error='Select existing curves or surfaces of the same dimension, including eligible edges or faces.'
        if(profile_dimension(targets(1))<1.or.profile_dimension(targets(1))>2)return
        do i=1,size(targets)
            if(profile_dimension(targets(i))/=profile_dimension(targets(1)))return
            if(.not.catalog%patch_available(targets(i)%rank,targets(i)%id))return
        end do
        if(operation==sweep_operation)then
            error='Choose an existing curve or edge for the sweep path.'
            if(.not.present(spine))return
            if(profile_dimension(spine)/=1)return
            if(.not.catalog%patch_available(spine%rank,spine%id))return
        end if
        if(.not.present(candidate).and..not.present(profile_frame))then
            error=''
            select case(operation)
            case(sweep_operation)
                if(.not.present(reference))call linked_sections(catalog,operation,[targets,spine],edit,error, &
                    attachment=attachment,tolerance=follow_tolerance)
            case(loft_operation)
                if(.not.present(orientations).and..not.present(parameters))then
                    call linked_sections(catalog,operation,targets,edit,error,degree,match_sections)
                end if
            case default
                continue
            end select
            if(len(error)>0)return
            if(allocated(edit%fields))then
                call create_design_patch(catalog,edit,name,error,diagnostic)
                if(len(error)==0)created_kind=edit%kind
                return
            end if
        end if
        allocate(profiles(size(targets)))
        do i=1,size(profiles)
            call resolve_construction_profile(targets(i),profiles(i),error,catalog)
            if(len(error)>0)return
        end do
        if(operation==sweep_operation)then
            call resolve_construction_profile(spine,path,error,catalog)
            if(len(error)>0)return
        end if
        call stage_studio_construction(operation,profiles,objects(1),error,vector,axis_point,angle,path,degree, &
            attachment,follow_tolerance,match_sections,reference,orientations,parameters,profile_frame,diagnostic)
        if(len(error)>0)return
        if(present(candidate))then
            created_kind=profile_dimension(targets(1))+1
            call move_alloc(objects(1)%geometry,candidate%geometry)
            return
        end if
        call catalog%publish(objects,[trim(name)],created_kind,variant,error,operation='construction')
    end subroutine publish_selected_construction

    subroutine selected_coordinate_frame(targets,frame,ok,catalog)
        type(selection_target_t),intent(in) :: targets(:)
        type(frame_t),intent(out) :: frame
        logical,intent(out) :: ok
        type(studio_patch_catalog),intent(in) :: catalog
        real(rk) :: origin(3),x(3),z(3),base(3)
        integer :: face,edge
        character(:),allocatable :: error

        ok=.false.
        if(size(targets)==3)then
            call construction_axis(targets(:2),origin,x,error,catalog)
            if(len(error)>0)return
            call construction_axis(targets([1,3]),base,z,error,catalog)
            if(len(error)>0)return
            call frame%from_points([0.0_rk,0.0_rk,0.0_rk],x,z,ok)
            if(ok)frame%origin=origin
            return
        end if
        if(size(targets)==2.and.any([(profile_dimension(targets(edge))==2,edge=1,size(targets))]))then
            face=1
            if(profile_dimension(targets(1))/=2)face=2
            edge=3-face
            call selected_placement(targets(face:face),origin,z,error,catalog)
            if(len(error)>0)return
            call construction_axis(targets(edge:edge),base,x,error,catalog)
            if(len(error)>0)return
        else
            call selected_placement(targets,origin,z,error,catalog)
            if(len(error)>0)return
            x=0.0_rk
            x(minloc(abs(z),dim=1))=1.0_rk
        end if
        call frame%define(origin,x,z,ok)
    end subroutine selected_coordinate_frame

    subroutine selected_placement(targets,origin,normal,error,catalog)
        type(selection_target_t), intent(in) :: targets(:)
        type(studio_patch_catalog), intent(in) :: catalog
        real(rk), intent(out) :: origin(3),normal(3)
        character(:), allocatable, intent(out) :: error
        type(studio_native_patch) :: face
        real(rk) :: uv(2)
        real(rk), allocatable :: point(:)
        integer :: degree(2),counts(2),i

        if(size(targets)==1)then
            if(profile_dimension(targets(1))==2)then
                call construction_normal(targets(1),normal,error,catalog)
                if(len(error)>0)return
                call resolve_construction_profile(targets(1),face,error,catalog)
                if(len(error)>0)return
                select type(g=>face%geometry)
                type is(surface_t)
                    degree=g%degree()
                    counts=g%control_count()
                    do i=1,2
                        uv(i)=0.5_rk*g%knots(i,degree(i)+1)+0.5_rk*g%knots(i,counts(i)+1)
                    end do
                    point=g%evaluate(uv)
                    origin=0.0_rk
                    origin(:size(point))=point
                    return
                end select
            end if
        end if
        call construction_axis(targets,origin,normal,error,catalog)
    end subroutine selected_placement

    subroutine construct_studio_primitive(primitive,name,origin,values,kind,variant,error,catalog,normal,frame)
        type(frame_t), intent(in), optional :: frame
        integer, intent(in) :: primitive
        character(*), intent(in) :: name
        real(rk), intent(in) :: origin(3),values(3)
        real(rk), optional, intent(in) :: normal(3)
        integer, intent(out) :: kind,variant
        character(:), allocatable, intent(out) :: error
        type(studio_patch_catalog), intent(inout) :: catalog
        type(studio_native_patch) :: objects(1)

        kind=0; variant=0
        error='Enter a name for the new object.'
        if(len_trim(name)==0)return
        call stage_studio_primitive(primitive,origin,values,objects(1),error,normal,frame)
        if(len(error)>0)return
        call catalog%publish(objects,[trim(name)],kind,variant,error,operation='primitive creation')
    end subroutine construct_studio_primitive

end module forcad_studio_construction
