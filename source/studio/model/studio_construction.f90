! Stage and publish patches produced by the native ForCAD construction operators.
module studio_construction
    use fordebug, only: debug
    use studio_forcad, only: rk, studio_native_patch, construction_names, construction_actions, stage_studio_construction, &
        extrude_operation, loft_operation, stage_studio_primitive
    use forcad, only: coordinate_frame,make_coordinate_frame,frame_from_points,nurbs_curve,nurbs_surface,nurbs_volume
    use studio_selection, only: selection_target_t, selection_set_t, selection_patch, pick_edge,pick_face,pick_vertex,patch_edge_boundaries
    use studio_forcad_parameter_parts, only: extract_native_boundaries
    use studio_forcad, only: native_knot_axis,describe_patch,evaluate_patch
    use studio_single_patch, only: studio_patch_catalog, copy_single_patch_geometry, publish_native_patches
    use studio_single_patch, only: single_patch_available,single_patch_count,single_patch_name
    use studio_presentation_text, only: integer_text
    implicit none(type, external)
    private
    public :: construction_names, publish_construction, stage_studio_construction, construction_actions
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
        counts=[(single_patch_count(rank,catalog),rank=1,3)]
        allocate(used(sum(counts)+1),source=.false.)
        do rank=1,3
            do item=1,counts(rank)
                label=single_patch_name(rank,item,catalog)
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
        text=single_patch_name(target%rank,target%id,catalog)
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
        n=single_patch_count(rank,catalog)
        allocate(listed(n),source=.false.)
        allocate(options(n+selection%count()))
        used=0
        do i=1,selection%count()
            associate(t=>selection%items(i))
                if(profile_dimension(t)/=rank.or.t%id<first)cycle
                if(.not.single_patch_available(t%rank,t%id,catalog))cycle
                if(t%feature==0)listed(t%id)=.true.
                used=used+1
                options(used)=t
            end associate
        end do
        do i=first,n
            if(listed(i).or..not.single_patch_available(rank,i,catalog))cycle
            used=used+1
            options(used)=selection_target_t(selection_patch,i,rank)
        end do
        options=options(:used)
    end function

    subroutine publish_construction(operation,kind,sections,name,created_kind,error,vector,axis_point,angle_degrees,spine,degree,catalog,diagnostic)
        type(debug),optional,intent(out) :: diagnostic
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
        call publish_selected_construction(operation,targets,name,created_kind,error,vector,axis_point,angle_degrees,path,degree,catalog, &
            diagnostic=diagnostic)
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
        error='Choose an existing patch, edge or face.'
        if(profile_dimension(target)<1)return
        call copy_single_patch_geometry(target%rank,target%id,object%geometry,catalog)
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

    subroutine construction_axis(targets,origin,direction,error,catalog)
        type(selection_target_t),intent(in) :: targets(:)
        type(studio_patch_catalog),intent(in),optional :: catalog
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
            type is(nurbs_curve)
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
                call copy_single_patch_geometry(rank,t%id,object%geometry,catalog)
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
        use studio_selection,only: change_selection_batch,selection_replace
        type(selection_target_t),intent(in) :: picks(:),refs(:)
        type(selection_set_t),intent(out) :: sources
        logical,optional,intent(in) :: use_reference_parent
        type(selection_set_t) :: excluded
        type(selection_target_t),allocatable :: targets(:)
        type(selection_target_t) :: pick
        integer :: i,n
        logical :: whole_objects

        excluded%items=refs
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
        call change_selection_batch(sources,targets(:n),selection_replace)
    end subroutine selected_pattern_sources

    subroutine resolve_pattern_reference(catalog,mirror,refs,origin,direction,error)
        type(studio_patch_catalog),intent(in) :: catalog
        logical,intent(in) :: mirror
        type(selection_target_t),intent(in) :: refs(:)
        real(rk),intent(out) :: origin(3),direction(3)
        character(:),allocatable,intent(out) :: error
        type(coordinate_frame) :: frame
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

    subroutine publish_selected_construction(operation,targets,name,created_kind,error,vector,axis_point,angle_degrees,spine,degree,catalog, &
        attachment,follow_tolerance,match_sections,reference,orientations,candidate,parameters,profile_frame,diagnostic)
        type(debug),optional,intent(out) :: diagnostic
        integer,intent(in) :: operation
        type(selection_target_t),intent(in) :: targets(:)
        character(*),intent(in) :: name
        integer,intent(out) :: created_kind
        character(:),allocatable,intent(out) :: error
        real(rk),intent(in),optional :: vector(3),axis_point(3),angle_degrees,attachment(3),follow_tolerance,reference(3)
        type(selection_target_t),intent(in),optional :: spine
        integer,intent(in),optional :: degree
        integer,intent(in),optional :: orientations(:,:)
        real(rk),contiguous,intent(in),optional :: parameters(:)
        type(coordinate_frame),intent(in),optional :: profile_frame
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
            attachment,follow_tolerance,match_sections,reference,orientations,parameters,profile_frame,diagnostic)
        if(len(error)>0)return
        if(present(candidate))then
            created_kind=profile_dimension(targets(1))+1
            call move_alloc(objects(1)%geometry,candidate%geometry)
            return
        end if
        call publish_native_patches(objects,[trim(name)],created_kind,variant,error,operation='construction',catalog=catalog)
    end subroutine publish_selected_construction

    subroutine selected_coordinate_frame(targets,frame,ok,catalog)
        type(selection_target_t),intent(in) :: targets(:)
        type(coordinate_frame),intent(out) :: frame
        logical,intent(out) :: ok
        type(studio_patch_catalog),optional,intent(in) :: catalog
        real(rk) :: origin(3),x(3),z(3),base(3)
        integer :: face,edge
        character(:),allocatable :: error

        ok=.false.
        if(size(targets)==3)then
            call construction_axis(targets(:2),origin,x,error,catalog)
            if(len(error)>0)return
            call construction_axis(targets([1,3]),base,z,error,catalog)
            if(len(error)>0)return
            call frame_from_points([0.0_rk,0.0_rk,0.0_rk],x,z,frame,ok)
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
        call make_coordinate_frame(origin,x,z,frame,ok)
    end subroutine selected_coordinate_frame

    subroutine selected_placement(targets,origin,normal,error,catalog)
        type(selection_target_t), intent(in) :: targets(:)
        type(studio_patch_catalog), intent(in), optional :: catalog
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
                type is(nurbs_surface)
                    degree=g%get_degree()
                    counts=g%get_nc()
                    do i=1,2
                        uv(i)=0.5_rk*g%get_knot(i,degree(i)+1)+0.5_rk*g%get_knot(i,counts(i)+1)
                    end do
                    point=g%cmp_Xg(uv)
                    origin=0.0_rk
                    origin(:size(point))=point
                    return
                end select
            end if
        end if
        call construction_axis(targets,origin,normal,error,catalog)
    end subroutine selected_placement

    subroutine construct_studio_primitive(primitive,name,origin,values,kind,variant,error,catalog,normal,frame)
        type(coordinate_frame), intent(in), optional :: frame
        integer, intent(in) :: primitive
        character(*), intent(in) :: name
        real(rk), intent(in) :: origin(3),values(3)
        real(rk), optional, intent(in) :: normal(3)
        integer, intent(out) :: kind,variant
        character(:), allocatable, intent(out) :: error
        type(studio_patch_catalog), intent(inout), optional :: catalog
        type(studio_native_patch) :: objects(1)

        kind=0; variant=0
        error='Enter a name for the new object.'
        if(len_trim(name)==0)return
        call stage_studio_primitive(primitive,origin,values,objects(1),error,normal,frame)
        if(len(error)>0)return
        call publish_native_patches(objects,[trim(name)],kind,variant,error,operation='primitive creation',catalog=catalog)
    end subroutine construct_studio_primitive

end module studio_construction
