! Publish only changed Core outputs into a document's native patch catalog.
module forcad_studio_parametric
    use, intrinsic :: iso_c_binding, only: c_double
    use forcad_studio_mesh, only: mesh_rule_t,resolve_mesh_rule
    use fordebug, only: debug,debug_error
    use forcad_core, only: rk, frame_t => frame,sketch_constraint,feature
    use forcad_studio_core_primitives, only: point_shape, line_shape, circle_shape, arc_shape, rectangle_shape, box_shape, &
        cylinder_shape, tube_shape
    use forcad_studio_core_create, only: revolve_operation
    use forcad_studio_dimensions, only: resolve_fields, add_parameter, rename_parameter, delete_parameter, take_design_error, &
        dimension_edit, apply_design_change, read_design_geometry, field_expression, store_design_change
    use forcad_studio_document, only: studio_document_t,publish_changes,regeneration_listener
    use forcad_studio_lights, only: light_set,move_lights,driven_lights,same_lights,resolve_lights
    use forcad_studio_materials, only: material_library,material_slots,resolve_materials,material_is_driven
    use forcad_studio_textures, only: texture_count,truncate_textures
    use forcad_studio_scene, only: studio_material_replay,push_material_edit,release_unused_textures,check_material_boundaries
    use forcad_studio_property_stream, only: studio_property_values,save_property_history
    use forcad_studio_patch, only: studio_patch_catalog, studio_native_patch
    use forcad_studio_history_storage, only: history_blob,release_history_blob
    use forcad_studio_units, only: display_length,unit_symbol,unitless,model_units
    use forcad_studio_labels, only: compact_scalar,integer_text
    implicit none(type,external)
    private

    public :: primitive_fields,profile_dimension_input,sketch_input,sketch_edge_input
    public :: manage_parameter,create_design_patch,edit_dimension,dimension_ids,describe_dimension

contains

    subroutine primitive_fields(op,endpoint,names,origin,defaults)
        integer,intent(in) :: op
        logical,intent(in) :: endpoint
        character(10),intent(out) :: names(3),origin
        real(rk),intent(out) :: defaults(3)
        names=''
        origin='Origin'
        defaults=1
        select case(op)
        case(point_shape)
            origin='Position'
        case(line_shape)
            origin='Start'
            defaults(2:)=0
            if(endpoint)then
                names=[character(10)::'End X','End Y','End Z']
            else
                names(:2)=[character(10)::'Length','Angle °']
            end if
        case(circle_shape)
            origin='Center'
            names(1)='Radius'
        case(arc_shape)
            origin='Center'
            names=[character(10)::'Radius','Start °','Sweep °']
            defaults=[1.0_rk,0.0_rk,90.0_rk]
        case(rectangle_shape)
            names(:2)=[character(10)::'Width','Height']
        case(box_shape)
            names=[character(10)::'Width','Depth','Height']
        case(cylinder_shape)
            origin='Base'
            names(:2)=[character(10)::'Radius','Height']
        case(tube_shape)
            origin='Base'
            names=[character(10)::'Inner R','Outer R','Height']
            defaults(1)=0.5_rk
        case default
            return
        end select
    end subroutine

    subroutine profile_dimension_input(d,op,kind,id,text,unit,direction,origin,edit,value,error)
        type(studio_document_t),intent(inout) :: d
        integer,intent(in) :: op,kind,id,unit
        character(*),intent(in) :: text
        real(rk),intent(in) :: direction(3),origin(3)
        type(dimension_edit),intent(out) :: edit
        real(rk),intent(out) :: value
        character(:),allocatable,intent(out) :: error
        type(frame_t) :: frame
        character(12) :: label
        real(rk) :: values(1)

        value=0
        error=''
        edit%source=d%patches%linked_feature(kind,id)
        if(edit%source==0)return
        edit%kind=kind+1
        edit%shape=-op
        edit%variant=d%patches%patch_count(edit%kind)+1
        label='Distance'
        if(op==revolve_operation)label='Angle °'
        call resolve_fields(d%patches%design,d%model_unit,edit%kind,edit%variant,[label],[text], &
            unit,edit%fields,values,error)
        if(len(error)>0)return
        value=display_length(values(1),d%model_unit,unit)
        if(op==revolve_operation)value=values(1)*180/acos(-1.0_rk)
        associate(model=>d%patches%design%model)
            call model%frame(model%name(edit%source),frame)
        end associate
        edit%axis=frame%vector_to_local(direction)
        edit%origin=frame%point_to_local(origin)
    end subroutine

    ! Keep local coordinates as solver seeds. Only named dimensions are
    ! editable parameters, so solving never overwrites a user's input.
    subroutine sketch_input(d,points,constraints,edit,error,dimensions,closed,frame)
        use forcad_studio_dimensions, only: sketch_shape
        use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
        type(studio_document_t),intent(inout) :: d
        real(rk),intent(in) :: points(:,:)
        type(sketch_constraint),intent(in) :: constraints(:)
        type(dimension_edit),intent(out) :: edit
        character(:),allocatable,intent(out) :: error
        character(*),optional,intent(in) :: dimensions(:),frame
        logical,optional,intent(in) :: closed
        real(rk),allocatable :: values(:)
        character(32),allocatable :: labels(:)
        integer :: i,j,n

        error='Choose a working frame and supply finite local XY or XYZ sketch vertices.'
        if(size(points,1)<2.or..not.any(size(points,2)==[2,3]))return
        if(.not.all(ieee_is_finite(points)))return
        edit%frame_index=d%frames%active
        if(present(frame))edit%frame_index=d%frames%index_of(frame)
        if(edit%frame_index<0)return
        edit%base=d%frames%placement_at(edit%frame_index)
        edit%kind=1
        edit%shape=sketch_shape
        edit%variant=d%patches%patch_count(1)+1
        n=0
        if(present(dimensions))n=size(dimensions)
        allocate(labels(n),values(n))
        do i=1,n
            labels(i)='Driver'//integer_text(i)
        end do
        do i=1,size(constraints)
            j=constraints(i)%driver
            if(j<1.or.j>n)cycle
            if(index(constraints(i)%kind,'angle')==1)labels(j)='Driver'//integer_text(j)//' °'
        end do
        if(present(dimensions))then
            call resolve_fields(d%patches%design,d%model_unit,1,edit%variant,labels,dimensions,d%model_unit,edit%fields,values,error)
        else
            call resolve_fields(d%patches%design,d%model_unit,1,edit%variant,labels,[character(1)::],d%model_unit,edit%fields,values,error)
        end if
        if(len(error)>0)return
        edit%vertices=points
        edit%constraints=constraints
        if(present(closed))edit%closed=closed
    end subroutine sketch_input

    subroutine sketch_edge_input(d,curve,index,edit,error)
        use forcad_studio_dimensions, only: sketch_edge_shape
        type(studio_document_t),intent(inout) :: d
        integer,intent(in) :: curve,index
        type(dimension_edit),intent(out) :: edit
        character(:),allocatable,intent(out) :: error
        type(feature) :: definition

        error='Choose a linked sketch and a current segment in sketch order.'
        edit%source=d%patches%linked_feature(1,curve)
        if(edit%source<1.or.index<1)return
        call d%patches%design%model%feature(edit%source,definition)
        if(definition%operation()/='sketch')return
        edit%kind=1
        edit%shape=sketch_edge_shape
        edit%variant=d%patches%patch_count(1)+1
        edit%handle=index
        allocate(edit%fields(0))
        error=''
    end subroutine sketch_edge_input

    subroutine create_design_patch(catalog,edit,name,error,diagnostic)
        type(debug),optional,intent(out) :: diagnostic
        type(studio_patch_catalog),intent(inout) :: catalog
        type(dimension_edit),intent(inout) :: edit
        character(*),intent(in) :: name
        character(:),allocatable,intent(out) :: error
        type(studio_native_patch) :: objects(1)
        type(history_blob) :: blob
        integer :: kind,id,output
        character(:),allocatable :: detail

        error='The construction has changed. Check its dimensions.'
        if(.not.allocated(catalog%design).or..not.allocated(edit%fields))return
        if(edit%variant/=catalog%patch_count(edit%kind)+1)return
        associate(design=>catalog%design)
            edit%keep=design%model%feature_count()
            call apply_design_change(design,edit,.true.,error,diagnostic=diagnostic)
            if(len(error)>0)return
            output=design%model%feature_count()
            call read_design_geometry(design,output,edit%kind,objects(1),error)
            edit%outputs=[output]
            if(len(error)==0)call store_design_change(edit,catalog%history_path(),blob,error)
            if(len(error)==0)call catalog%publish(objects,[name],kind,id,error,operation='construction')
            if(len(error)>0)then
                call release_history_blob(blob)
                call apply_design_change(design,edit,.false.,detail)
                return
            end if
            call catalog%bind_dimensions(edit,blob)
        end associate
    end subroutine

    ! Follow only the selected definition's inputs. A shared parameter is
    ! listed once even when it drives several dimensions of the same feature.
    subroutine dimension_ids(catalog,kind,variant,ids)
        type(studio_patch_catalog),intent(inout) :: catalog
        integer,intent(in) :: kind,variant
        integer,allocatable,intent(out) :: ids(:)
        integer,allocatable :: queue(:),parents(:),grown(:)
        integer :: i,j,n,id

        id=catalog%linked_feature(kind,variant)
        if(id==0)then
            allocate(ids(0))
            return
        end if
        allocate(queue(8))
        queue(1)=id
        i=1
        n=1
        associate(d=>catalog%design)
            do while(i<=n)
                call d%model%dependencies(d%model%name(queue(i)),inputs=parents)
                do j=1,size(parents)
                    if(any(queue(:n)==parents(j)))cycle
                    if(n==size(queue))then
                        allocate(grown(2*n))
                        grown(:n)=queue
                        call move_alloc(grown,queue)
                    end if
                    n=n+1
                    queue(n)=parents(j)
                end do
                i=i+1
            end do
            ids=pack(queue(:n),d%links(queue(:n))%kind==0)
        end associate
    end subroutine

    subroutine describe_dimension(catalog,id,display,name,formula,value,driving,detail,used)
        type(studio_patch_catalog),intent(inout) :: catalog
        integer,intent(in) :: id,display
        character(:),allocatable,intent(out) :: name,formula,value
        character(:),allocatable,optional,intent(out) :: detail
        logical,intent(out) :: driving
        logical,optional,intent(out) :: used
        real(rk) :: x
        integer,allocatable :: inputs(:),users(:)
        integer :: powers(2)

        associate(d=>catalog%design)
            name=d%model%name(id)
            call d%model%parameter(name,x,formula,powers,driving)
            if(d%links(id)%number)then
                value=compact_scalar(x)
            else if(d%links(id)%angle)then
                value=compact_scalar(x*180/acos(-1.0_rk))//'°'
            else
                value=trim(compact_scalar(display_length(x,d%unit,display))//' '//unit_symbol(display))
            end if
            if(.not.present(detail).and..not.present(used))return
            call d%model%dependencies(name,inputs,users)
            if(present(used))used=size(users)>0
            if(.not.present(detail))return
            detail=''
            if(size(inputs)>0)detail='Uses '//describe(inputs)
            if(size(inputs)>0.and.size(users)>0)detail=detail//new_line('a')
            if(size(users)>0)detail=detail//'Drives '//describe(users)
        end associate
    contains
        function describe(nodes) result(text)
            integer,intent(in) :: nodes(:)
            character(:),allocatable :: text
            integer :: i
            text=''
            do i=1,size(nodes)
                if(i>1)text=text//', '
                if(i>8)then
                    text=text//'+'//integer_text(size(nodes)-i+1)//' more'
                    exit
                end if
                associate(link=>catalog%design%links(nodes(i)))
                    if(link%kind>0.and.link%variant>0)then
                        text=text//catalog%patch_name(link%kind,link%variant)
                    else
                        text=text//catalog%design%model%name(nodes(i))
                    end if
                end associate
            end do
        end function
    end subroutine

    ! Stage the entire dependency chain before publishing any geometry or Undo entry.
    subroutine publish_parameter_edit(document,edit,error,diagnostic,listener)
        class(regeneration_listener),optional,intent(inout) :: listener
        type(studio_document_t),intent(inout) :: document
        type(dimension_edit),intent(in) :: edit
        character(:),allocatable,intent(out) :: error
        type(debug),optional,intent(inout) :: diagnostic
        type(material_library) :: pending
        type(light_set) :: sources
        type(studio_property_values) :: before
        type(studio_material_replay) :: previous
        integer :: i,n
        logical :: linked,materials

        type(mesh_rule_t) :: rule
        integer :: divisions(3)
        real(c_double) :: target

        if(present(listener))call listener%report(0,0)
        ! Validate before publishing. Retain the old values on the sampled mesh
        ! so that the normal stale check and undo continue to work.
        if(allocated(document%meshes))then
            do i=1,size(document%meshes)
                associate(mesh=>document%meshes(i))
                    if(.not.allocated(mesh%rule))cycle
                    rule=mesh%rule
                    call resolve_mesh_rule(rule,document%patches%design,document%model_unit,mesh%target_size>0, &
                        divisions(:mesh%kind),target,error)
                    if(len(error)>0)then
                        if(present(diagnostic))call diagnostic%set(code=2047,category='workspace',location='publish_parameter_edit', &
                            message=error,suggestion='Check the expression and units in Mesh sizing.',severity=debug_error)
                        return
                    end if
                end associate
            end do
        end if

        ! Resolve driven sources atomically with the geometry, even when the
        ! parameter has no geometric dependents. Undo uses the same stamp.
        associate(lights=>document%scene%lights)
            if(driven_lights(lights))then
                sources=lights
                call resolve_lights(sources,document%patches%design,document%model_unit,document%frames,error,edit)
                if(len(error)>0)then
                    if(present(diagnostic))call diagnostic%set(code=2047,category='workspace',location='publish_parameter_edit', &
                        message=error,suggestion='Check the expression and units in View → Lighting.',severity=debug_error)
                    return
                end if
                if(.not.same_lights(sources,lights))before%lights=lights
            end if
        end associate
        associate(library=>document%scene%library,textures=>document%scene%textures)
            do i=1,material_slots(library)
                if(material_is_driven(library%items(i)))exit
            end do
            materials=i<=material_slots(library)
            if(.not.materials.and..not.allocated(before%lights))then
                call publish_changes(document,edit,error,listener)
                return
            end if

            ! Sample changed recipes before publishing any geometry. Store image
            ! IDs, not pixels, and reuse the patch stamp for one atomic Undo.
            n=texture_count(textures)
            error=''
            linked=.false.
            if(materials)then
                if(present(listener))call listener%report(0,0)
                pending=library
                call resolve_materials(pending,document%patches%design,error,textures,linked,model_unit=document%model_unit)
                if(len(error)==0)call check_material_boundaries(document%scene,pending,document%patches,error)
            end if
            if(len(error)>0)then
                if(present(diagnostic))call diagnostic%set(code=2047,category='workspace',location='publish_parameter_edit', &
                    message=error,suggestion='Check parameter links and texture formulas in View → Material.', &
                    severity=debug_error)
            else if(linked.or.allocated(before%lights))then
                if(linked)before%library=library
                if(.not.save_property_history(before,previous%payload,document%patches%history_path()))then
                    error='Could not record the linked appearance change.'
                end if
            end if
            if(len(error)==0)call publish_changes(document,edit,error,listener)
            if(len(error)>0)then
                call release_history_blob(previous%payload)
                call truncate_textures(textures,n)
                call release_unused_textures(document%scene)
                return
            end if
            if(materials)call move_alloc(pending%items,library%items)
            if(allocated(before%lights))call move_lights(sources,document%scene%lights)
            if(linked.or.allocated(before%lights))then
                previous%stamp=document%patches%undo_stamp()
                call push_material_edit(document%scene,previous)
                if(linked)call release_unused_textures(document%scene)
            end if
        end associate
    end subroutine

    ! Project-wide parameter operations share the same history as patch edits.
    ! IDs are local to the active design. Copies retain their formula and unit.
    subroutine manage_parameter(document,action,id,name,expression,quantity,display,changed,error,outputs,diagnostic,listener)
        class(regeneration_listener),optional,intent(inout) :: listener
        type(studio_document_t),intent(inout) :: document
        character(*),intent(in) :: action,name,expression,quantity
        integer,intent(inout) :: id
        integer,intent(in) :: display
        logical,intent(out) :: changed
        character(:),allocatable,intent(out) :: error
        integer,allocatable,optional,intent(out) :: outputs(:)
        type(debug),optional,intent(out) :: diagnostic
        type(dimension_edit) :: edit
        character(:),allocatable :: detail
        integer :: powers(2)
        real(rk) :: value

        changed=.false.
        if(action=='set')then
            call edit_dimension(document,id,expression,display,changed,error,outputs,diagnostic,listener)
            return
        end if
        if(.not.allocated(document%patches%design))allocate(document%patches%design)
        associate(d=>document%patches%design)
            edit%keep=d%model%feature_count()
            if(edit%keep==0)then
                d%unit=document%model_unit
                call d%model%set_length_unit(trim(model_units(d%unit)))
                call take_design_error(d,error,diagnostic)
                if(len(error)>0)return
            end if
            error='Restore the original model units before editing parameters.'
            if(d%unit/=document%model_unit)return
            allocate(edit%outputs(0))
            edit%before=''
            edit%after=''
            if(action/='create')then
                error='Select an existing parameter.'
                if(id<1.or.id>edit%keep)return
                if(d%links(id)%kind/=0)return
                edit%parameter=d%model%name(id)
                edit%source=id
                edit%angle=d%links(id)%angle
                edit%number=d%links(id)%number
                call d%model%parameter(edit%parameter,value,edit%before)
            end if
            select case(action)
            case('create','duplicate')
                edit%management=add_parameter
                edit%parameter=trim(adjustl(name))
                if(action=='create')then
                    error='Choose length, angle or number.'
                    if(quantity/='length'.and.quantity/='angle'.and.quantity/='number')return
                    edit%angle=quantity=='angle'
                    edit%number=quantity=='number'
                    edit%after=field_expression(expression,merge(unitless,display,edit%number),edit%angle)
                else
                    edit%after=edit%before
                end if
            case('rename')
                edit%management=rename_parameter
                edit%after=trim(adjustl(name))
                error=''
                if(edit%after==edit%parameter)return
            case('delete')
                edit%management=delete_parameter
            case default
                error='Choose create, set, rename, duplicate or delete.'
                return
            end select
            call apply_design_change(d,edit,.true.,error,diagnostic=diagnostic)
            if(len(error)>0)return
            if(edit%management==add_parameter)then
                call d%model%parameter(edit%parameter,value,powers=powers)
                error=unit_error(powers,edit%angle,edit%number,diagnostic)
            end if
        end associate
        if(len(error)==0)call publish_parameter_edit(document,edit,error,diagnostic,listener)
        if(len(error)>0)then
            call apply_design_change(document%patches%design,edit,.false.,detail)
            return
        end if
        if(edit%management==add_parameter)id=edit%keep+1
        if(edit%management==delete_parameter)id=0
        changed=.true.
    end subroutine

    function unit_error(powers,angle,number,diagnostic) result(error)
        type(debug),optional,intent(out) :: diagnostic
        integer,intent(in) :: powers(2)
        logical,intent(in) :: angle,number
        character(:),allocatable :: error
        error=''
        if(all(powers==0))return
        if(number)then
            error='Expected a unitless number.'
        else if(angle)then
            if(any(powers/=[0,1]))error='Expected an angle.'
        else
            if(any(powers/=[1,0]))error='Expected a length.'
        end if
        if(len(error)>0.and.present(diagnostic))call diagnostic%set(code=2045,category='workspace', &
            location='edit_dimension',message=error,suggestion='Use an expression with the same units as the dimension.',severity=debug_error)
    end function

    subroutine edit_dimension(document,id,expression,display,changed,error,outputs,diagnostic,listener)
        class(regeneration_listener),optional,intent(inout) :: listener
        type(studio_document_t),intent(inout) :: document
        integer,intent(in) :: id,display
        character(*),intent(in) :: expression
        logical,intent(out) :: changed
        character(:),allocatable,intent(out) :: error
        integer,allocatable,optional,intent(out) :: outputs(:)
        type(debug),optional,intent(out) :: diagnostic
        type(dimension_edit) :: edit
        integer,allocatable :: nodes(:)
        real(rk) :: original,current
        integer :: powers(2)
        logical :: was_literal,literal
        character(:),allocatable :: detail

        if(present(outputs))allocate(outputs(0))
        changed=.false.
        error='Choose an active dimension.'
        if(.not.allocated(document%patches%design))return
        associate(d=>document%patches%design)
            if(id<1.or.id>d%model%feature_count())return
            if(d%links(id)%kind/=0)return
            error='Model units have changed. Restore the original model units before editing dimensions.'
            if(d%unit/=document%model_unit)return
            edit%parameter=d%model%name(id)
            call d%model%parameter(edit%parameter,original,edit%before,editable=was_literal)
            edit%after=field_expression(expression,merge(unitless,display,d%links(id)%number),d%links(id)%angle)
            error=''
            if(edit%before==edit%after)return
            call apply_design_change(d,edit,.true.,error,nodes,diagnostic)
            if(len(error)>0)return
            edit%outputs=pack(nodes,d%links(nodes)%kind>0.and.d%links(nodes)%variant>0)
            call d%model%parameter(edit%parameter,current,powers=powers,editable=literal)
            error=unit_error(powers,d%links(id)%angle,d%links(id)%number,diagnostic)
            if(len(error)>0)then
                call apply_design_change(d,edit,.false.,detail)
                return
            end if
            if(size(edit%outputs)==0.and.literal.and.was_literal.and.original==current)then
                call apply_design_change(d,edit,.false.,error,diagnostic=diagnostic)
                return
            end if
        end associate
        call publish_parameter_edit(document,edit,error,diagnostic,listener)
        if(len(error)>0)then
            call apply_design_change(document%patches%design,edit,.false.,detail)
            return
        end if
        if(present(outputs))call move_alloc(edit%outputs,outputs)
        changed=.true.
    end subroutine

end module forcad_studio_parametric
