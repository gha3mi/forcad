module studio_selection_status
    use studio_document, only: document_has_patch
    use studio_knot_interaction, only: knot_selection
    use studio_multipatch_collection, only: count_multipatches
    use studio_mesh, only: studio_mesh_t
    use studio_presentation_text, only: entity_name,integer_text,number_text
    use studio_scene, only: studio_scene_is_visible
    use studio_selection, only: selection_target_t,selection_patch,selection_control,selection_assembly,selection_mesh, &
        pick_face,pick_edge,pick_vertex
    use studio_single_patch, only: patch_inspection,read_patch_inspection,single_patch_name
    use studio_state, only: studio_t,dp,studio_mesh_count,studio_mesh_valid,studio_mesh_cell_label
    use studio_units, only: display_length,unit_symbol,unitless
    use studio_viewport_scene, only: viewport_feature_text,corner_sample
    use studio_workspace_selection, only: primary_workspace_target
    implicit none(type,external)
    private

    public :: selection_status_text,probe_status_text,knot_status_text,mesh_counts_text,position_text

    character(*),parameter :: separator=' · ',axes='UVW'

contains

    subroutine selection_status_text(s,text,compact)
        type(studio_t),intent(in) :: s
        character(:),allocatable,intent(out) :: text,compact
        type(selection_target_t) :: target
        character(:),allocatable :: summary
        integer :: n,hidden,i
        logical :: controls,cells

        text=''
        compact=''
        if(s%home_active)return
        target=primary_workspace_target(s)
        if(target%id<1)return
        n=s%selection%count()
        summary=selected_item_text(s,target,compact)
        if(n<=1)then
            text=summary
            if(len(text)==0)return
            if(target_hidden(s,target))then
                text=text//separator//'Hidden'
                compact=compact//separator//'Hidden'
            end if
            return
        end if

        ! Both captions share one pass over the selection, including visibility checks.
        controls=.true.
        cells=.true.
        hidden=0
        do i=1,n
            associate(item=>s%selection%items(i))
                controls=controls.and.item%category==selection_control
                cells=cells.and.item%category==selection_mesh.and.item%item>0
                if(target_hidden(s,item))hidden=hidden+1
            end associate
        end do
        compact=integer_text(n)//' selected'
        if(controls)compact=integer_text(n)//' control points'
        if(cells)compact=integer_text(n)//' mesh cells'
        text=compact
        if(controls.or.cells)text=text//' selected'
        if(hidden>0)then
            text=text//separator//integer_text(hidden)//' hidden'
            compact=integer_text(n)//' selected'//separator//integer_text(hidden)//' hidden'
        end if
        if(len(summary)>0)text=text//separator//'Active: '//summary
    end subroutine selection_status_text

    logical function target_hidden(s,target) result(hidden)
        type(studio_t),intent(in) :: s
        type(selection_target_t),intent(in) :: target
        integer :: i,member

        hidden=.false.
        if(target%id<1)return
        select case(target%category)
        case(selection_patch,selection_control)
            if(.not.document_has_patch(s%document,target%rank,target%id))return
            hidden=.not.studio_scene_is_visible(s%document%scene,target%rank,target%id,catalog=s%document%patches)
        case(selection_assembly)
            if(target%id>count_multipatches(s%document%multipatches))return
            associate(definition=>s%document%multipatches%groups(target%id)%definition)
                if(.not.allocated(definition%members))return
                do i=1,size(definition%members)
                    member=definition%members(i)
                    if(.not.document_has_patch(s%document,definition%kind,member))cycle
                    hidden=.not.studio_scene_is_visible(s%document%scene,definition%kind,member,catalog=s%document%patches)
                    if(.not.hidden)return
                end do
            end associate
        case(selection_mesh)
            if(target%id>studio_mesh_count(s))return
            hidden=.not.s%document%meshes(target%id)%visible
        case default
            continue
        end select
    end function target_hidden

    function selected_item_text(s,target,compact) result(text)
        type(studio_t),intent(in) :: s
        type(selection_target_t),intent(in) :: target
        character(:),allocatable,intent(out) :: compact
        character(:),allocatable :: text,name

        text=''
        compact=''
        if(target%id<1)return
        select case(target%category)
        case(selection_patch,selection_control)
            if(.not.document_has_patch(s%document,target%rank,target%id))return
            name=single_patch_name(target%rank,target%id,catalog=s%document%patches)
            if(target%category==selection_control)then
                text=control_status(s,target,name,compact)
            else
                text=patch_status(s,target,name,compact)
            end if
        case(selection_assembly)
            if(target%id>count_multipatches(s%document%multipatches))return
            text=multipatch_status(s,target%id,compact)
        case(selection_mesh)
            if(target%id>studio_mesh_count(s))return
            text=mesh_status(s,target,compact)
        case default
            continue
        end select
    end function selected_item_text

    function control_status(s,target,name,compact) result(text)
        type(studio_t),intent(in) :: s
        type(selection_target_t),intent(in) :: target
        character(*),intent(in) :: name
        character(:),allocatable,intent(out) :: compact
        character(:),allocatable :: text
        type(patch_inspection) :: control
        real(dp) :: point(3)

        text=''
        compact=''
        if(target%item<1)return
        text='Control point '//integer_text(target%item)
        compact=text
        call read_patch_inspection(target%rank,target%id,s%document%patches,control,0,0,target%item-1,1)
        if(.not.control%valid.or.target%item>control%control_count)then
            text=text//separator//'Control data unavailable'
            return
        end if
        point=real(control%points(:,1),dp)
        if(s%control_dragging.and.s%selected_control==target%item.and. &
            s%entity_kind==target%rank.and.s%live_scene%variant==target%id)point=s%control_preview
        text=text//separator//position_text(s,point)//separator//'Weight '//number_text(real(control%weights(1),dp))//separator//name
    end function control_status

    function patch_status(s,target,name,compact) result(text)
        type(studio_t),intent(in) :: s
        type(selection_target_t),intent(in) :: target
        character(*),intent(in) :: name
        character(:),allocatable,intent(out) :: compact
        character(:),allocatable :: text,kind,feature,orientation,degrees
        integer :: element,item,i,node,orientation_start
        logical :: active

        active=s%live_scene%valid.and.s%live_scene%dimension==target%rank.and.s%live_scene%variant==target%id
        kind=entity_name(target%rank)
        if(active.and.target%rank==1.and.s%live_scene%control_counts(1)==1)kind='Point'
        element=target%feature
        item=target%item
        if(element==0.and.active.and.all(s%viewport_feature(:2)==[target%rank,target%id]))then
            element=s%viewport_feature(3)
            item=s%viewport_feature(4)
        end if
        feature=''
        if(item>0.and.kind/='Point')then
            select case(element)
            case(pick_face); feature='Face'
            case(pick_edge); feature='Edge'
            case(pick_vertex)
                feature='Vertex'
                if(target%rank==1)feature='Endpoint'
            case default; continue
            end select
            if(len(feature)>0)feature=feature//' '//integer_text(item)
        end if

        compact=name
        if(len(feature)>0)then
            compact=feature//separator//name
            text=feature
            if(all(s%viewport_feature==[target%rank,target%id,element,item]))then
                orientation=viewport_feature_text(s)
                orientation_start=index(orientation,separator)
                if(orientation_start>0)text=text//' ('//orientation(orientation_start+len(separator):)//')'
            end if
            if(active.and.element==pick_vertex.and.item<=2**target%rank.and.allocated(s%live_scene%points))then
                node=corner_sample(s%live_scene%sample_counts,target%rank,item)
                if(node<=size(s%live_scene%points,2))text=text//separator//position_text(s,s%live_scene%points(:,node))
            end if
            text=text//separator//kind//separator//name
        else
            text=kind//separator//name
            if(active.and.kind=='Point'.and.allocated(s%live_scene%controls))then
                if(size(s%live_scene%controls,2)==1)text=text//separator//position_text(s,s%live_scene%controls(:,1))
            else if(active)then
                degrees=integer_text(s%live_scene%degree(1))
                do i=2,target%rank
                    degrees=degrees//'×'//integer_text(s%live_scene%degree(i))
                end do
                text=text//separator//'Degree '//degrees//separator//integer_text(product(s%live_scene%control_counts))//' control points'
            end if
        end if
    end function patch_status

    function multipatch_status(s,id,compact) result(text)
        type(studio_t),intent(in) :: s
        integer,intent(in) :: id
        character(:),allocatable,intent(out) :: compact
        character(:),allocatable :: text
        integer :: members,interfaces,point,hover,selected

        associate(group=>s%document%multipatches%groups(id),definition=>s%document%multipatches%groups(id)%definition)
            text='Multipatch'
            compact=text//' '//integer_text(id)
            if(allocated(definition%name))then
                compact=definition%name
                text=text//separator//definition%name
            end if
            point=s%selected_control
            hover=s%canvas_gesture%viewport_shared_hover
            if(hover>0.and..not.s%control_dragging)point=hover
            if(s%selected_multipatch==id.and.s%shared_controls%valid.and.point>0)then
                if(point<=size(s%shared_controls%weights))then
                    text='Control '//integer_text(point)
                    if(s%shared_controls%copies(point)>1)text='Shared control '//integer_text(point)
                    compact=text
                    text=text//separator//shared_control_owners(s,point)
                    selected=0
                    if(allocated(s%selected_shared_controls))selected=size(s%selected_shared_controls)
                    if(selected>1)then
                        compact=integer_text(selected)//' controls selected'
                        text=compact//separator//text
                    end if
                    text=text//separator//position_text(s,s%shared_controls%points(:,point))// &
                        separator//'Weight '//number_text(s%shared_controls%weights(point))
                    return
                end if
            end if
            members=0
            if(allocated(definition%members))members=size(definition%members)
            interfaces=0
            if(allocated(definition%joins))interfaces=size(definition%joins)
            text=text//separator//integer_text(members)//' patch'
            if(members/=1)text=text//'es'
            text=text//separator//integer_text(interfaces)
            if(group%validation%valid.and.interfaces>0)text=text//' valid'
            text=text//' interface'
            if(interfaces/=1)text=text//'s'
            if(.not.group%validation%valid)text=text//separator//'Needs review'
        end associate
    end function multipatch_status

    function shared_control_owners(s,point) result(text)
        type(studio_t),intent(in) :: s
        integer,intent(in) :: point
        character(:),allocatable :: text,name
        integer :: i,owners

        text=''
        owners=0
        associate(controls=>s%shared_controls)
            do i=1,size(controls%members)
                if(.not.any(controls%map(controls%offsets(i)+1:controls%offsets(i+1))==point))cycle
                owners=owners+1
                if(owners>2)cycle
                name=single_patch_name(controls%kind,controls%members(i),catalog=s%document%patches)
                if(owners==2)text=text//' / '
                text=text//name
            end do
        end associate
        if(owners>2)text=integer_text(owners)//' linked patches'
    end function shared_control_owners

    function mesh_status(s,target,compact) result(text)
        type(studio_t),intent(in) :: s
        type(selection_target_t),intent(in) :: target
        character(:),allocatable,intent(out) :: compact
        character(:),allocatable :: text,cell,name

        cell=studio_mesh_cell_label(s,target)
        name='Mesh '//integer_text(target%id)
        associate(mesh=>s%document%meshes(target%id))
            if(allocated(mesh%name))name=mesh%name
            if(len(cell)>0)then
                if(target%feature>0)then
                    cell=cell//separator//'Face '//integer_text(target%feature)
                else if(mesh%kind==3.and.s%section%mode>0)then
                    cell=cell//separator//'Cut face'
                end if
                compact=cell
                text=cell//separator//name
            else
                compact=integer_text(mesh%elements)//' cells'//separator//integer_text(mesh%nodes)//' nodes'
                text='Mesh'//separator//name
            end if
            text=text//separator//mesh_counts_text(mesh)
            if(.not.studio_mesh_valid(s,target%id))then
                text=text//separator//'Needs update'
                compact='Mesh needs update'
            end if
        end associate
    end function mesh_status

    function mesh_counts_text(mesh) result(text)
        type(studio_mesh_t),intent(in) :: mesh
        character(:),allocatable :: text

        text=integer_text(mesh%elements)//' cells'//separator//integer_text(mesh%nodes)//' nodes'
        if(allocated(mesh%connected_cells))text=text//separator//'Conforming hex mesh'
    end function mesh_counts_text

    function probe_status_text(s) result(text)
        type(studio_t),intent(in) :: s
        character(:),allocatable :: text
        integer :: i

        text=''
        if(s%home_active.or.s%selected_mesh>0.or.s%selected_multipatch>0.or..not.s%live_scene%valid.or..not.s%live_probe%valid)return
        if(s%live_probe%dimension/=s%live_scene%dimension.or.s%live_probe%dimension<1.or.s%live_probe%dimension>len(axes))return
        text='Probe'
        do i=1,s%live_probe%dimension
            text=text//separator//axes(i:i)//' '//number_text(s%live_probe%parameters(i))
        end do
        text=text//separator//position_text(s,s%live_probe%point)
        if(allocated(s%live_probe%name))text=text//separator//s%live_probe%name
    end function probe_status_text

    function knot_status_text(s) result(text)
        type(studio_t),intent(in) :: s
        character(:),allocatable :: text
        integer :: axis
        real(dp) :: value

        text=''
        axis=s%knot_axis
        if(s%home_active.or.s%selected_mesh>0.or.s%selected_multipatch>0.or.axis<1.or.axis>len(axes))return
        if(.not.knot_selection(s,value))return
        text=axes(axis:axis)//' knot '//number_text(value)//separator//'Multiplicity '//integer_text(count(s%live_knots==value))
        text=text//separator//single_patch_name(s%live_scene%dimension,s%live_scene%variant,catalog=s%document%patches)
    end function knot_status_text

    function position_text(s,point) result(text)
        use forcad, only: coordinate_frame
        type(coordinate_frame) :: frame
        type(studio_t),intent(in) :: s
        real(dp),intent(in) :: point(3)
        character(:),allocatable :: text,units
        real(dp) :: coordinate(3)
        integer :: unit

        unit=s%document%display_unit
        if(unit==unitless)unit=s%document%model_unit
        units=trim(unit_symbol(unit))
        coordinate=display_length(point,s%document%model_unit,unit)
        text='XYZ ('//number_text(coordinate(1))//', '//number_text(coordinate(2))//', '//number_text(coordinate(3))//')'
        if(len(units)>0)text=text//' '//units
        if(s%document%frames%active>0)then
            frame=s%document%frames%current()
            coordinate=display_length(frame%point_to_local(point),s%document%model_unit,unit)
            text='World '//text//separator//s%document%frames%name_at(s%document%frames%active)//' ('// &
                number_text(coordinate(1))//', '//number_text(coordinate(2))//', '//number_text(coordinate(3))//')'
            if(len(units)>0)text=text//' '//units
        end if
    end function position_text

end module studio_selection_status
