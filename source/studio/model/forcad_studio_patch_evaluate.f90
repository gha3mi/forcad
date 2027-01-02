submodule (forcad_studio_patch) forcad_studio_patch_evaluate
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use forcad_core, only: topology, curve_t=>curve, surface_t=>surface, volume_t=>volume
    use forcad_studio_selection, only: patch_edge_boundaries,edge_total
    use forcad_studio_core_queries, only: closest_point_on_patch
    use forcad_studio_core_evaluation, only: evaluate_patch, evaluate_patch_basis, sample_patch_basis, check_patch_jacobian
    use forcad_studio_core_data, only: get_native_controls, read_native_control_page, sample_patch_geometry, &
        sample_volume_slice
    implicit none(type, external)

contains

    subroutine report_probe_issue(info,code,message,suggestion)
        use fordebug, only: debug_error,debug_warning
        type(single_patch_info),intent(inout) :: info
        integer,intent(in) :: code
        character(*),intent(in) :: message,suggestion

        allocate(info%diagnostic)
        call info%diagnostic%set(code=code,category='workspace',location='catalog_read_info', &
            message=message,suggestion=suggestion,severity=merge(debug_warning,debug_error,info%valid))
    end subroutine report_probe_issue

    module procedure catalog_read_info
        type(patch_entry) :: patch
        type(debug) :: issue
        real(rk) :: parameters(3)

        allocate(info%knots(0))
        info%name=''
        if (kind<1.or.kind>3.or.axis<1.or.axis>kind) then
            call report_probe_issue(info,2090,'The probe direction is unavailable.','Choose a direction present on this patch.')
            return
        end if
        if (.not.valid_normalized(kind,normalized)) then
            call report_probe_issue(info,2091,'The probe is outside the patch domain.','Use finite coordinates between 0 and 1.')
            return
        end if
        if (.not.resolve_patch_snapshot(kind,patch,patch_id,catalog)) then
            if (allocated(patch%geometry)) then
                if (studio_native_problem(patch%geometry,issue)) then
                    info%diagnostic=issue
                    return
                end if
            end if
            call report_probe_issue(info,2092,'The reference patch is unavailable.','Select an existing patch and try again.')
            return
        end if
        parameters=mapped_parameters(patch,normalized)
        call inspect_patch(patch,parameters,axis,info)
    end procedure catalog_read_info

    module procedure catalog_project
        use fordebug, only: debug_error
        type(patch_entry) :: template
        type(debug) :: issue
        integer :: first,last,selected_edge
        logical :: whole_volume

        if(.not.catalog%patch_available(kind,id))then
            call missing_patch()
            return
        end if
        selected_edge=0
        if(present(edge))selected_edge=edge
        if(selected_edge<0.or.selected_edge>edge_total(kind).or. &
            (selected_edge/=0.and.(present(vertex).or.face/=0)))then
            call fail(2280,'The selected patch edge is unavailable.', &
                'Choose one edge of the selected patch and omit the vertex and face.')
            return
        end if
        if(present(vertex))then
            if(vertex<1.or.vertex>2**kind.or.face/=0)then
                call fail(2062,'The selected patch vertex is unavailable.', &
                    'Choose a patch vertex from 1 to 2**rank and omit the face.')
                return
            end if
        end if
        whole_volume=.false.
        if(present(include_interior))whole_volume=include_interior
        if(whole_volume.and.(kind/=3.or.face/=0.or.selected_edge/=0.or.present(vertex)))then
            call fail(2063,'An interior search requires a whole volume.', &
                'Select a volume without a face or vertex.')
            return
        end if
        if(face<0.or.face>6.or.(face/=0.and.kind/=3))then
            call fail(2064,'Only a volume takes a face number.', &
                'Choose a volume face from 1 to 6, or omit face to search the boundary.')
            return
        end if
        first=face
        last=face
        if(kind==3.and.face==0.and.selected_edge==0.and..not.whole_volume)then
            first=1
            last=6
        end if
        if(allocated(catalog%catalogs(kind)%entries))then
            associate(entry=>catalog%catalogs(kind)%entries(id))
                if(allocated(entry%geometry))then
                    call project_entry(entry)
                    return
                end if
            end associate
        end if
        if(read_catalog_patch(kind,id,template,catalog))then
            call project_entry(template)
        else
            call missing_patch()
        end if
    contains
        subroutine missing_patch()
            call fail(2061,'That patch is unavailable in this project.','Select an existing patch.')
        end subroutine missing_patch

        subroutine fail(code,message,suggestion)
            integer,intent(in) :: code
            character(*),intent(in) :: message,suggestion

            call issue%set(code=code,category='workspace',location='closest_point', &
                message=message,suggestion=suggestion,severity=debug_error)
            if(present(diagnostic))diagnostic=issue
            error=trim(issue%get_message())
        end subroutine fail

        subroutine project_entry(entry)
            type(patch_entry), intent(inout) :: entry
            real(c_double) :: position(3),parameters(3),distance
            real(rk),allocatable :: value(:)
            integer :: side,axis
            logical :: exterior(6),found,ok

            if(present(vertex))then
                parameters=0.0_c_double
                do axis=1,kind
                    parameters(axis)=real(entry%bounds(merge(2,1,btest(vertex-1,axis-1)),axis),c_double)
                end do
                value=evaluate_patch(entry%geometry,real(parameters,rk),[0,0,0])
                if(size(value)<1.or.size(value)>3.or..not.all(ieee_is_finite(value)))then
                    call fail(2065,'The vertex has no representable position.','Select a vertex with finite XYZ coordinates.')
                    return
                end if
                position=0.0_c_double
                position(:size(value))=real(value,c_double)
                first=0
                last=0
            end if

            found=.false.
            exterior=.true.
            if(first/=last)then
                select type(g=>entry%geometry)
                type is(volume_t)
                    exterior=topology%exterior_faces(g%parameter_wrapping([1,2,3]))
                end select
            end if
            do side=first,last
                if(side>0)then
                    if(.not.exterior(side))cycle
                end if
                if(.not.present(vertex))then
                    if(selected_edge>0.and.kind>1)then
                        ok=closest_point_on_patch(entry%geometry,0,real(entry%bounds,c_double),normalized,query, &
                            position,parameters,issue,patch_edge_boundaries(kind,selected_edge))
                    else
                        ok=closest_point_on_patch(entry%geometry,side,real(entry%bounds,c_double),normalized,query, &
                            position,parameters,issue)
                    end if
                    if(.not.ok)then
                        if(present(diagnostic))diagnostic=issue
                        error=trim(issue%get_message())
                        return
                    end if
                end if
                distance=norm2(query-position)
                if(.not.ieee_is_finite(distance))then
                    call fail(2066,'The physical distance exceeds the numeric range.', &
                        'Use a finite query point closer to the selected patch.')
                    return
                end if
                if(.not.found.or.distance<projection%distance)then
                    projection=patch_projection(position,parameters,distance,side)
                    found=.true.
                end if
            end do
            if(.not.found)then
                call fail(2281,'The volume has no exterior faces.', &
                    'Choose an explicit face or include the volume interior.')
                return
            end if
            error=''
        end subroutine project_entry
    end procedure catalog_project

    module procedure catalog_inspect
        type(patch_entry) :: template

        if(kind<1.or.kind>3.or.min(knot_offset,knot_limit,control_offset,control_limit)<0)return
        if(.not.catalog%patch_available(kind,id))return
        if(allocated(catalog%catalogs(kind)%entries))then
            associate(entry=>catalog%catalogs(kind)%entries(id))
                if(allocated(entry%geometry))then
                    call read_entry(entry)
                    return
                end if
            end associate
        end if
        if(read_catalog_patch(kind,id,template,catalog))call read_entry(template)
    contains
        subroutine read_entry(entry)
            type(patch_entry), intent(in) :: entry
            integer :: axis,count,first,last

            select type(g=>entry%geometry)
            type is(curve_t)
                data%wrap(1)=g%parameter_wrapping()
                data%coordinate_count=g%coordinate_count()
            type is(surface_t)
                data%wrap(:2)=g%parameter_wrapping([1,2])
                data%coordinate_count=g%coordinate_count()
            type is(volume_t)
                data%wrap=g%parameter_wrapping([1,2,3])
                data%coordinate_count=g%coordinate_count()
            end select
            data%degree=entry%degree
            data%control_counts=entry%controls
            data%bounds=real(entry%bounds,c_double)
            do axis=1,kind
                count=size(entry%axes(axis)%knots)
                data%knot_counts(axis)=count
                if(knot_limit==0)cycle
                first=min(knot_offset,count)
                last=first+min(knot_limit,count-first)
                data%axes(axis)%knots=real(entry%axes(axis)%knots(first+1:last),c_double)
            end do
            data%control_count=product(int(entry%controls(:kind),int64))
            if(control_limit>0)then
                first=int(min(int(control_offset,int64),data%control_count))
                count=int(min(int(control_limit,int64),data%control_count-first,int(huge(first)-first,int64)))
                allocate(data%points(3,count),data%weights(count))
                if(.not.read_native_control_page(entry%geometry,first,data%points,data%weights))return
            end if
            data%valid=.true.
        end subroutine read_entry
    end procedure catalog_inspect

    module procedure catalog_read_scene
        type(patch_entry) :: patch
        type(debug) :: issue
        logical :: valid
        allocate(scene%points(3,0),scene%controls(3,0))
        if (kind<1.or.kind>3) return
        if (.not.resolve_patch_snapshot(kind,patch,variant,catalog)) then
            if (allocated(patch%geometry)) then
                if (studio_native_problem(patch%geometry,issue)) scene%diagnostic=issue
            end if
            return
        end if
        valid=sample_scene(patch,scene)
        scene%valid=valid
    end procedure catalog_read_scene

    module procedure catalog_read_plot
        type(patch_entry) :: patch
        allocate(plot%parameters(0),plot%values(0,0))
        if (kind<1.or.kind>3.or.axis<1.or.axis>kind) return
        if (.not.valid_normalized(kind,normalized)) return
        if (.not.resolve_patch_snapshot(kind,patch,patch_id,catalog)) return
        call sample_basis_plot(patch%geometry,mapped_parameters(patch,normalized),axis,patch%bounds(:,axis),patch%controls,derivative,plot)
    end procedure catalog_read_plot

    module procedure sample_basis_plot
        real(rk) :: lo,hi,samples(plot_samples)
        real(rk),allocatable :: samples_u(:),samples_v(:),samples_w(:),values(:,:)
        integer :: i
        allocate(plot%parameters(0),plot%values(0,0))
        lo=bounds(1)
        hi=bounds(2)
        samples=[(lo+(hi-lo)*(real(i-1,rk)/real(plot_samples-1,rk)),i=1,plot_samples)]
        samples(plot_samples)=hi
        samples_u=[parameters(1)]
        samples_v=[parameters(2)]
        samples_w=[parameters(3)]
        select case(axis)
        case(1)
            samples_u=samples
        case(2)
            samples_v=samples
        case(3)
            samples_w=samples
        case default
            return
        end select
        if (.not.sample_patch_basis(geometry,samples_u,samples_v,samples_w,axis,derivative,values)) return
        if (.not.valid_matrix(values,plot_samples,product(controls))) return
        plot%parameters=real(samples,c_double)
        plot%values=real(values,c_double)
        plot%valid=.true.
    end procedure sample_basis_plot

    module procedure catalog_read_slice
        type(patch_entry) :: patch
        real(rk) :: parameters(3)
        real(rk), allocatable :: native_points(:,:)
        integer :: counts(2)

        allocate(points(3,0))
        if(direction<1.or.direction>3)return
        counts=pack(scene%sample_counts,[1,2,3]/=direction)
        if (.not.scene%valid.or.scene%dimension/=3) return
        if (scene%variant/=catalog%active_id(3)) return
        if (.not.valid_normalized(3,normalized)) return
        if (any(counts<2)) return
        if (.not.resolve_patch_snapshot(3,patch,scene%variant,catalog)) return
        parameters=mapped_parameters(patch,normalized)
        if (.not.sample_volume_slice(patch%geometry,parameters(direction),counts,native_points,direction)) return
        if (.not.valid_matrix(native_points,product(counts),3)) return
        points=transpose(real(native_points,c_double))
    end procedure catalog_read_slice

    module procedure catalog_read_controls
        type(patch_entry) :: patch
        real(rk), allocatable :: points(:,:),weights(:)
        controls%name=''
        allocate(controls%points(3,0),controls%weights(0))
        if (kind<1.or.kind>3) return
        if (.not.resolve_patch_snapshot(kind,patch,variant,catalog)) return
        if (.not.get_native_controls(patch%geometry,product(patch%controls),points,weights)) return
        controls%points=transpose(real(points,c_double))
        controls%weights=real(weights,c_double)
        if (.not.all(ieee_is_finite(controls%points)).or..not.all(ieee_is_finite(controls%weights))) return
        controls%dimension=kind
        controls%counts=patch%controls
        controls%name=patch%name
        controls%valid=.true.
    end procedure catalog_read_controls

    logical function valid_normalized(kind,normalized) result(valid)
        integer, intent(in) :: kind
        real(c_double), intent(in) :: normalized(3)
        valid=.false.
        if (.not.all(ieee_is_finite(normalized(:kind)))) return
        valid=all(normalized(:kind)>=0.0_c_double.and.normalized(:kind)<=1.0_c_double)
    end function valid_normalized

    module procedure can_sample_patch
        type(patch_entry) :: validation

        ! Keep saved geometry and undo snapshots independent of display caches.
        validation=candidate
        valid=sample_scene(validation,scene)
        if(present(scene))scene%valid=valid
    end procedure can_sample_patch

    ! The resident grid seeds screen-space refinement. Budget XYZ storage across
    ! the patch, so a long, thin sweep need not lose samples along its path.
    function base_sample_counts(patch) result(counts)
        use forcad_core, only: splines
        use forcad_studio_system_memory, only: indexable_shape
        type(patch_entry), intent(in) :: patch
        integer, parameter :: capacity=(tensor_intervals+1)**3
        integer :: counts(3),axis,spans
        integer(int64) :: intervals,budget
        real(rk), allocatable :: points(:,:),weights(:)
        logical :: linear(3)

        counts=reference_grid_counts(patch%dimension,patch%resolution)
        if(.not.indexable_shape(counts))then
            counts=0
            return
        end if
        budget=max(int(capacity,int64),product(int(counts,int64)))
        linear=patch%resolution<2.and.patch%degree==1.and.patch%controls==2
        if(any(linear).and.product(int(patch%controls,int64))<=capacity)then
            if(get_native_controls(patch%geometry,product(patch%controls),points,weights))then
                do axis=1,patch%dimension
                    if(linear(axis))linear(axis)=uniform_translation(points,weights,product(patch%controls(:axis-1)))
                end do
            else
                linear=.false.
            end if
        else
            linear=.false.
        end if

        do axis=1,patch%dimension
            if(patch%resolution(axis)>=2)cycle
            if(linear(axis).or.patch%controls(axis)==1)then
                counts(axis)=2
            else
                spans=splines%active_span_count(patch%axes(axis)%knots,patch%controls(axis),patch%degree(axis))
                ! Keep a dense seed for curved and rational directions. Additional
                ! spans or high degree can hide changes between widely spaced nodes.
                intervals=max(int(tensor_intervals,int64),2_int64*max(1,patch%degree(axis))*spans)
                if(patch%dimension==1)intervals=max(intervals,int(curve_intervals,int64))
                counts(axis)=int(min(int(capacity,int64),intervals+1))
            end if
        end do
        do while(product(int(counts,int64))>budget)
            axis=maxloc(counts,dim=1,mask=patch%resolution<2.and.counts>tensor_intervals+1)
            if(axis==0)exit
            counts(axis)=max(tensor_intervals+1,1+counts(axis)/2)
        end do
    end function base_sample_counts

    ! Paired controls must move by the same vector with unchanged weights.
    ! Degree one alone does not exclude a twisted bilinear face.
    pure logical function uniform_translation(points,weights,stride) result(uniform)
        real(rk), intent(in) :: points(:,:),weights(:)
        integer, intent(in) :: stride
        real(rk) :: delta(3)
        integer :: first,i

        uniform=.false.
        delta=points(1+stride,:)-points(1,:)
        do first=1,size(weights),2*stride
            do i=first,first+stride-1
                if(weights(i+stride)/=weights(i))return
                if(any(points(i+stride,:)-points(i,:)/=delta))return
            end do
        end do
        uniform=.true.
    end function uniform_translation

    logical function sample_scene(patch,scene) result(valid)
        use fordebug, only: debug_error
        type(debug) :: issue
        type(patch_entry), intent(inout) :: patch
        type(single_patch_scene), intent(inout), optional :: scene
        real(rk), allocatable :: native_points(:,:),native_controls(:,:)
        integer :: kind,direction,counts(3)

        valid=.false.
        kind=patch%dimension
        counts=base_sample_counts(patch)
        if(any(counts<1))return
        if(present(scene))scene%sample_counts=counts
        ! A validation-only edit needs the sampling result, not copies of both grids.
        if(.not.present(scene).and.rk==c_double)then
            valid=sample_patch_geometry(patch%geometry,counts,expected_controls=patch%controls)
            return
        end if
        if(.not.sample_patch_geometry(patch%geometry,counts,native_points,native_controls,diagnostic=issue))then
            if(present(scene))then
                if(issue%ok)call issue%set(code=2097,category='workspace',location='sample_scene',severity=debug_error, &
                    message='The patch cannot be sampled for display.',suggestion='Check the patch and its display resolution.')
                scene%diagnostic=issue
            end if
            return
        end if
        ! Core create checks finite samples. Studio needs XYZ and representable display values.
        valid=all(shape(native_points)==[product(counts),3]).and.all(shape(native_controls)==[product(patch%controls),3])
        if(valid.and.rk/=c_double)then
            valid=all(ieee_is_finite(real(native_points,c_double))).and.all(ieee_is_finite(real(native_controls,c_double)))
        end if
        if(.not.valid)then
            if(present(scene))then
                allocate(scene%diagnostic)
                call scene%diagnostic%set(code=2098,category='workspace',location='sample_scene',severity=debug_error, &
                    message='Patch samples cannot be represented in the viewport.',suggestion='Check the XYZ coordinates and resolution.')
            end if
            return
        end if
        if(.not.present(scene))return
        scene%points=transpose(real(native_points,c_double))
        scene%controls=transpose(real(native_controls,c_double))
        scene%world_bounds(:,1)=minval(scene%controls,dim=2)
        scene%world_bounds(:,2)=maxval(scene%controls,dim=2)
        scene%dimension=kind
        scene%variant=patch%patch_id
        scene%degree=patch%degree
        scene%control_counts=patch%controls
        scene%bounds=real(patch%bounds,c_double)
        do direction=1,kind
            scene%axes(direction)%knots=real(patch%axes(direction)%knots,c_double)
        end do
    end function sample_scene

    function mapped_parameters(patch,normalized) result(parameters)
        type(patch_entry), intent(in) :: patch
        real(c_double), intent(in) :: normalized(3)
        real(rk) :: parameters(3)
        integer :: n
        parameters=0.0_rk
        n=patch%dimension
        parameters(:n)=patch%bounds(1,:n)+(patch%bounds(2,:n)-patch%bounds(1,:n))*real(normalized(:n),rk)
        where (normalized(:n)>=1.0_c_double) parameters(:n)=patch%bounds(2,:n)
    end function mapped_parameters

    subroutine inspect_patch(patch,parameters,axis,info)
        type(patch_entry), intent(inout) :: patch
        real(rk), intent(in) :: parameters(3)
        integer, intent(in) :: axis
        type(single_patch_info), intent(inout) :: info
        type(debug) :: issue
        real(rk), allocatable :: value(:), weights(:),knots(:)
        logical :: inverted,regular
        integer :: direction,order(3),strongest,control,span,i,p,nc
        info%name=patch%name
        info%dimension=patch%dimension
        info%degree=patch%degree
        info%controls(:patch%dimension)=patch%controls(:patch%dimension)
        info%bounds=real(patch%bounds,c_double)
        info%parameters=real(parameters,c_double)
        info%knots=real(patch%axes(axis)%knots,c_double)
        order=0
        value=evaluate_patch(patch%geometry,parameters,order)
        if (.not.valid_value()) return
        info%point=real(value,c_double)
        do direction=1,patch%dimension
            order=0
            order(direction)=1
            value=evaluate_patch(patch%geometry,parameters,order)
            if (.not.valid_value()) return
            info%jacobian(:,direction)=real(value,c_double)
        end do

        call evaluate_patch_basis(patch%geometry,parameters,weights)
        if (studio_native_problem(patch%geometry,issue)) then
            info%diagnostic=issue
            return
        end if
        if (.not.allocated(weights)) then
            call invalid_basis()
            return
        end if
        if (size(weights)/=product(patch%controls).or..not.all(ieee_is_finite(weights))) then
            call invalid_basis()
            return
        end if
        strongest=maxloc(weights,dim=1)-1
        do direction=1,patch%dimension
            nc=patch%controls(direction)
            p=patch%degree(direction)
            knots=patch%axes(direction)%knots
            span=0
            do i=p+1,nc
                if (knots(i+1)<=knots(i).or.parameters(direction)<knots(i)) cycle
                if (parameters(direction)>=knots(i+1).and.knots(i+1)<patch%bounds(2,direction)) cycle
                span=i
                exit
            end do
            if (span==0) then
                call invalid_basis()
                return
            end if
            info%cell(:,direction)=real(knots(span:span+1),c_double)
            ! Convert the strongest native tensor-basis index to its axis index.
            control=mod(strongest,nc)+1
            strongest=strongest/nc
            info%support(:,direction)=real([max(knots(control),patch%bounds(1,direction)), &
                min(knots(control+p+1),patch%bounds(2,direction))],c_double)
        end do
        info%valid=.true.
        ! Use ForCAD's geometry frame check, scoped to this probe rather than the whole patch.
        call check_patch_jacobian(real(info%jacobian(:,:patch%dimension),rk),inverted,regular)
        if (.not.regular) then
            call report_probe_issue(info,2095,'The local Jacobian is singular or cannot be represented.', &
                'Inspect the controls or try a nearby parameter.')
        else if (inverted) then
            call report_probe_issue(info,2096,'The volume orientation is reversed at this point.', &
                'Check the intended orientation before analysis.')
        end if
    contains
        logical function valid_value()
            valid_value=size(value)==3.and.all(ieee_is_finite(value))
            if (.not.valid_value) call report_probe_issue(info,2093,'The probe returned an invalid point or derivative.', &
                'Try a nearby parameter.')
        end function valid_value

        subroutine invalid_basis()
            call report_probe_issue(info,2094,'The probe returned invalid basis or span data.', &
                'Review the knot vector at this probe.')
        end subroutine invalid_basis
    end subroutine inspect_patch

    logical function valid_matrix(values,rows,columns) result(valid)
        real(rk), intent(in) :: values(:,:)
        integer, intent(in) :: rows,columns
        valid=all(shape(values)==[rows,columns]).and.all(ieee_is_finite(values))
    end function valid_matrix

end submodule forcad_studio_patch_evaluate
