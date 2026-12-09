submodule (studio_single_patch) studio_single_patch_edits
    use studio_patch_dependencies, only: order_affected_patches
    use studio_link_recipe_types, only: linked_profile_t,linked_source_rank,stage_linked_geometry, &
        linked_current,linked_missing,linked_replaced,linked_changed,joined_face_operation,matched_loft_operation
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use studio_selection, only: selection_patch
    use studio_forcad, only: parameter_parts, get_native_controls, replace_native_controls, replace_native_knot_values, &
        edit_native_knots, insert_native_knots, edit_native_degree, reparameterize_patch, reverse_patch, &
        sweep_operation,revolve_operation
    implicit none(type, external)

contains

    module procedure commit_single_patch_controls
        type(patch_entry) :: candidate
        real(rk), allocatable :: old_points(:,:),old_weights(:),points(:,:),weights(:)
        logical :: points_changed,weights_changed
        changed=.false.
        error='The controls do not match the selected patch.'
        if (kind<1.or.kind>3) return
        if (.not.controls%valid.or.controls%dimension/=kind) return
        if (.not.allocated(controls%points).or..not.allocated(controls%weights)) return
        if (.not.resolve_patch_snapshot(kind,candidate,patch_id,catalog)) return
        if (.not.get_native_controls(candidate%geometry,product(candidate%controls),old_points,old_weights)) return
        if (any(controls%counts/=candidate%controls)) return
        if (any(shape(controls%points)/=[3,size(old_points,1)]).or.size(controls%weights)/=size(old_weights)) return
        error='Enter finite coordinates and weights greater than zero.'
        if (.not.all(ieee_is_finite(controls%points)).or..not.all(ieee_is_finite(controls%weights))) return
        if (any(controls%weights<=0.0_c_double)) return
        points=transpose(real(controls%points,rk))
        weights=real(controls%weights,rk)
        if (.not.all(ieee_is_finite(points)).or..not.all(ieee_is_finite(weights))) return
        if (any(weights<=0.0_rk)) return
        points_changed=any(points/=old_points)
        weights_changed=any(weights/=old_weights)
        error=''
        if (.not.points_changed.and..not.weights_changed) return

        if (.not.replace_native_controls(candidate%geometry,points,weights,points_changed,weights_changed)) then
            error='ForCAD rejected the control edit.'
            return
        end if
        error='ForCAD could not sample the edited patch.'
        changed=publish_edit(candidate,'control edit',0,catalog,error)
    end procedure commit_single_patch_controls

    module procedure commit_single_patch_knot
        type(patch_entry) :: candidate
        real(rk) :: value,lo,hi
        integer :: multiplicity,controls,applied,difference
        character(:), allocatable :: operation

        accepted=0
        error='Choose a parameter direction of the current patch.'
        if (kind<1.or.kind>3.or.axis<1.or.axis>kind) return
        error='Enter a finite knot value and a positive count.'
        if (.not.ieee_is_finite(knot).or.repeats<1) return
        error='ForCAD could not load the patch.'
        if (.not.resolve_patch_snapshot(kind,candidate,patch_id,catalog)) return
        value=real(knot,rk)
        lo=candidate%bounds(1,axis)
        hi=candidate%bounds(2,axis)
        error='Enter a knot in the active parameter interval.'
        if (.not.ieee_is_finite(value).or.value<lo.or.value>hi) return
        multiplicity=count(candidate%axes(axis)%knots==value)
        controls=candidate%controls(axis)

        if (remove) then
            operation='knot removal'
            error='Select a stored knot strictly inside the active interval.'
            if (value<=lo.or.value>=hi.or.multiplicity==0) return
            error='The removal count must fit the knot multiplicity.'
            if (repeats>multiplicity) return
        else
            operation='knot insertion'
            error='The requested insertion exceeds the knot multiplicity limit.'
            if (repeats>candidate%degree(axis)+1-multiplicity) return
        end if

        error='ForCAD rejected the '//operation//'.'
        if (.not.edit_native_knots(candidate%geometry,axis,value,repeats,remove,applied)) return
        if (remove.and.applied==0) then
            error='ForCAD could not remove this knot while preserving the patch geometry.'
            return
        end if
        if (applied<1.or.applied>repeats) return
        if (.not.refresh_patch_metadata(candidate)) return

        difference=merge(-applied,applied,remove)
        if (candidate%controls(axis)/=controls+difference) return
        if (count(candidate%axes(axis)%knots==value)/=multiplicity+difference) return
        error='ForCAD could not sample the edited patch.'
        if (.not.publish_edit(candidate,operation,axis,catalog,error)) return
        accepted=applied
        error=''
    end procedure commit_single_patch_knot

    module procedure commit_single_patch_degree
        type(patch_entry) :: candidate
        integer :: applied,expected_degree(3)
        real(rk) :: tol,bound,bounds(2,3)
        character(:), allocatable :: operation

        accepted=0
        error_bound=0.0_c_double
        error='Choose a parameter direction of the current patch.'
        if (kind<1.or.kind>3.or.axis<1.or.axis>kind) return
        error='Enter a positive number of degree steps.'
        if (steps<1) return
        error='ForCAD could not load the patch.'
        if (.not.resolve_patch_snapshot(kind,candidate,patch_id,catalog)) return
        expected_degree=candidate%degree
        bounds=candidate%bounds

        tol=0.0_rk
        if (reduce) then
            operation='degree reduction'
            error='The reduction cannot go below degree zero.'
            if (steps>expected_degree(axis)) return
            error='Enter a finite, nonnegative tolerance in model units.'
            if (.not.ieee_is_finite(tolerance).or.tolerance<0.0_c_double) return
            tol=real(tolerance,rk)
            if (.not.ieee_is_finite(tol)) return
        else
            operation='degree elevation'
            error='The requested degree is too large.'
            if (steps>=huge(steps)-expected_degree(axis)) return
            error='The elevated patch would exceed the supported index range.'
            if (.not.refinement_fits_indices(candidate,axis,1,steps)) return
        end if

        error='ForCAD rejected the '//operation//'.'
        if (.not.edit_native_degree(candidate%geometry,axis,steps,reduce,tol,applied,bound)) return
        if (reduce.and.applied==0) then
            error='ForCAD could not reduce the degree within this tolerance.'
            return
        end if
        if (applied<1.or.applied>steps) return
        if (.not.ieee_is_finite(bound).or.bound<0.0_rk.or.bound>tol) return
        if (.not.ieee_is_finite(real(bound,c_double))) return
        if (.not.refresh_patch_metadata(candidate)) return
        expected_degree(axis)=expected_degree(axis)+merge(-applied,applied,reduce)
        if (any(candidate%degree/=expected_degree).or.any(candidate%bounds/=bounds)) return
        error='ForCAD could not sample the edited patch.'
        if (.not.publish_edit(candidate,operation,axis,catalog,error)) return
        accepted=applied
        error_bound=real(bound,c_double)
        error=''
    end procedure commit_single_patch_degree

    module procedure read_single_patch_bounds
        type(patch_entry) :: snapshot

        bounds=0.0_rk
        valid=copy_patch_snapshot(kind,variant,snapshot,catalog)
        if(valid)bounds=snapshot%bounds
    end procedure read_single_patch_bounds

    module procedure stage_native_patch_refinement
        type(patch_entry) :: candidate
        real(rk) :: bounds(2,3)
        integer :: axis
        character(3), parameter :: axes='UVW'

        error='ForCAD could not load the member patch.'
        if(.not.copy_patch_snapshot(kind,variant,candidate,catalog))return
        bounds=candidate%bounds
        do axis=1,kind
            if(.not.directions(axis))cycle
            if(present(knot_values))then
                call stage_member_knot(candidate,axis,knot_values(axis),mapped(axis),steps,error)
            else
                call stage_member_elevation(candidate,axis,steps,error)
            end if
            if(len(error)>0)then
                error=axes(axis:axis)//' · '//error
                return
            end if
        end do
        error='The refinement changed the active parameter interval.'
        if(any(candidate%bounds/=bounds))return
        call move_alloc(candidate%geometry,staged%geometry)
        error=''
    end procedure stage_native_patch_refinement

    subroutine stage_member_knot(candidate,axis,knot,mapped,steps,error)
        type(patch_entry), intent(inout) :: candidate
        integer, intent(in) :: axis,steps
        real(rk), intent(inout) :: knot
        logical, intent(in) :: mapped
        character(:), allocatable, intent(out) :: error
        real(rk) :: value,nearest
        integer(int64) :: projected
        integer :: multiplicity,controls,remaining_count,direction

        value=knot
        error='The mapped knot must be inside the active interval.'
        if(.not.ieee_is_finite(value))return
        if(value<=candidate%bounds(1,axis).or.value>=candidate%bounds(2,axis))return
        associate(knots=>candidate%axes(axis)%knots)
            if(mapped)then
                nearest=knots(minloc(abs(knots-value),dim=1))
                if(abs(nearest-value)<=2.0_rk*max(spacing(nearest),spacing(value)))then
                    if(nearest>candidate%bounds(1,axis).and.nearest<candidate%bounds(2,axis))value=nearest
                end if
            end if
            multiplicity=count(knots==value)
        end associate
        error='The requested insertion exceeds the knot multiplicity limit.'
        if(steps>candidate%degree(axis)+1-multiplicity)return
        controls=candidate%controls(axis)
        error='The refined patch would exceed the supported index range.'
        remaining_count=huge(remaining_count)
        do direction=1,candidate%dimension
            projected=int(candidate%controls(direction),int64)+merge(steps,0,direction==axis)
            if(projected>remaining_count.or.projected+candidate%degree(direction)+1_int64>huge(controls))return
            remaining_count=remaining_count/int(projected)
        end do
        error='ForCAD rejected the knot insertion.'
        if(.not.insert_native_knots(candidate%geometry,axis,[value],[steps]))return
        if(.not.refresh_patch_metadata(candidate))return
        if(candidate%controls(axis)/=controls+steps)return
        if(count(candidate%axes(axis)%knots==value)/=multiplicity+steps)return
        knot=value
        error=''
    end subroutine stage_member_knot

    subroutine stage_member_elevation(candidate,axis,steps,error)
        type(patch_entry), intent(inout) :: candidate
        integer, intent(in) :: axis,steps
        character(:), allocatable, intent(out) :: error
        integer :: applied,expected_degree(3)
        real(rk) :: bound

        error='The elevated patch would exceed the supported index range.'
        if(.not.refinement_fits_indices(candidate,axis,1,steps))return
        expected_degree=candidate%degree
        expected_degree(axis)=expected_degree(axis)+steps
        error='ForCAD rejected the degree elevation.'
        if(.not.edit_native_degree(candidate%geometry,axis,steps,.false.,0.0_rk,applied,bound))return
        if(.not.refresh_patch_metadata(candidate))return
        if(applied/=steps.or.any(candidate%degree/=expected_degree))return
        error=''
    end subroutine stage_member_elevation

    module procedure commit_single_patch_refinement
        type(patch_entry) :: candidate
        real(rk), allocatable :: insertions(:)
        real(rk) :: bounds(2,3),unused_bound
        integer :: direction,last,old_degree,old_count,applied,expected_degree
        character(3), parameter :: axes='UVW'
        character :: name

        changed=.false.
        error='Choose one direction or all directions of the current patch.'
        if (kind<1.or.kind>3.or.axis<0.or.axis>kind) return
        error='Enter a positive span division count and a nonnegative degree increase.'
        if (subdivisions<1.or.degree_steps<0) return
        error=''
        if (subdivisions==1.and.degree_steps==0) return
        error='ForCAD could not load the patch.'
        if (.not.resolve_patch_snapshot(kind,candidate,patch_id,catalog)) return
        error='The refined patch would exceed the supported index range.'
        if (.not.refinement_fits_indices(candidate,axis,subdivisions,degree_steps)) return
        bounds=candidate%bounds
        last=merge(kind,axis,axis==0)

        ! Refine a private copy so all selected directions share one transaction.
        do direction=max(1,axis),last
            name=axes(direction:direction)
            old_degree=candidate%degree(direction)
            error='The requested '//name//' degree is too large.'
            if (degree_steps>=huge(old_degree)-old_degree) return
            expected_degree=old_degree+degree_steps
            if (degree_steps>0) then
                error='ForCAD could not elevate degree along '//name//'.'
                if (.not.edit_native_degree(candidate%geometry,direction,degree_steps,.false.,0.0_rk,applied,unused_bound)) return
                if (.not.refresh_patch_metadata(candidate)) return
                if (applied/=degree_steps.or.candidate%degree(direction)/=expected_degree) return
            end if
            if (subdivisions>1) then
                error='The '//name//' spans cannot represent the requested subdivision.'
                if (.not.span_subdivisions(candidate,direction,subdivisions,insertions)) return
                error='ForCAD could not subdivide the '//name//' spans.'
                old_count=candidate%controls(direction)
                if (.not.insert_native_knots(candidate%geometry,direction,insertions,spread(1,1,size(insertions)))) return
                if (.not.refresh_patch_metadata(candidate)) return
                if (candidate%controls(direction)/=old_count+size(insertions)) return
                if (candidate%degree(direction)/=expected_degree) return
            end if
        end do
        error='The refinement changed the active parameter interval.'
        if (any(candidate%bounds/=bounds)) return
        error='ForCAD could not sample the refined patch.'
        changed=publish_edit(candidate,'refinement',axis,catalog,error)
        if (changed) error=''
    end procedure commit_single_patch_refinement

    module procedure single_patch_refinement_limits
        type(patch_entry) :: patch

        if(present(max_divisions))max_divisions=1
        if(present(max_steps))max_steps=0
        if(kind<1.or.kind>3.or.axis<0.or.axis>kind)return
        if(.not.resolve_patch_snapshot(kind,patch,patch_id,catalog))return
        if(present(max_divisions))max_divisions=1+refinement_limit(patch,axis,degree_increase=.false.)
        if(present(max_steps))max_steps=refinement_limit(patch,axis,degree_increase=.true.)
    end procedure single_patch_refinement_limits

    integer function refinement_limit(patch,axis,degree_increase) result(limit)
        type(patch_entry), intent(in) :: patch
        integer, intent(in) :: axis
        logical, intent(in) :: degree_increase
        integer :: upper,midpoint,divisions,steps

        limit=0
        upper=huge(upper)
        do while(upper-limit>1)
            midpoint=limit+(upper-limit)/2
            divisions=1+merge(0,midpoint,degree_increase)
            steps=merge(midpoint,0,degree_increase)
            if(refinement_fits_indices(patch,axis,divisions,steps))then
                limit=midpoint
            else
                upper=midpoint
            end if
        end do
    end function refinement_limit

    logical function refinement_fits_indices(patch,axis,divisions,steps) result(fits)

        type(patch_entry), intent(in) :: patch
        integer, intent(in) :: axis,divisions,steps
        integer :: direction,remaining,count_,degree,spans,elevation_spans
        integer(int64) :: projected

        fits=.false.
        remaining=huge(remaining)
        do direction=1,patch%dimension
            count_=patch%controls(direction)
            if(count_<1)return
            degree=patch%degree(direction)
            projected=count_
            if (axis==0.or.axis==direction) then
                associate(knots=>patch%axes(direction)%knots)
                    spans=count(knots(degree+1:count_)<knots(degree+2:count_+1))
                    elevation_spans=spans
                    if (any(knots(1:degree+1)/=knots(degree+1)).or. &
                        any(knots(count_+1:)/=knots(count_+1))) elevation_spans=spans+1
                end associate
                ! Periodic elevation also extends the repeated control rows by the degree increment.
                projected=projected+int(spans,int64)*(divisions-1)+int(elevation_spans,int64)*steps
            end if
            if (projected>remaining) return
            if (projected+degree+1_int64+merge(steps,0,axis==0.or.axis==direction)>huge(count_))return
            remaining=remaining/int(projected)
        end do
        fits=.true.
    end function refinement_fits_indices

    logical function span_subdivisions(patch,axis,divisions,insertions) result(valid)
        type(patch_entry), intent(in) :: patch
        integer, intent(in) :: axis,divisions
        real(rk), allocatable, intent(out) :: insertions(:)
        integer :: first,last,span,part,nspan,n,maximum,status
        real(rk) :: left,right,fraction,previous

        valid=.false.
        ! Propose evenly spaced values only inside the stored active spans.
        first=patch%degree(axis)+1
        last=patch%controls(axis)+1
        associate(knots=>patch%axes(axis)%knots)
            nspan=count(knots(first:last-1)<knots(first+1:last))
            if (nspan==0) return
            maximum=huge(n)-size(knots)
            if (divisions-1>maximum/nspan) return
            allocate(insertions(nspan*(divisions-1)),stat=status)
            if(status/=0)return
            n=0
            do span=first,last-1
                left=knots(span)
                right=knots(span+1)
                if (left==right) cycle
                previous=left
                do part=1,divisions-1
                    fraction=real(part,rk)/real(divisions,rk)
                    n=n+1
                    insertions(n)=(1.0_rk-fraction)*left+fraction*right
                    if (.not.ieee_is_finite(insertions(n))) return
                    if (insertions(n)<=previous.or.insertions(n)>=right) return
                    previous=insertions(n)
                end do
            end do
        end associate
        valid=.true.
    end function span_subdivisions

    module procedure commit_single_patch_interval
        type(patch_entry) :: candidate
        real(rk) :: lo,hi

        changed=.false.
        error='Choose a parameter direction of the current patch.'
        if (kind<1.or.kind>3.or.axis<1.or.axis>kind) return
        error='Enter finite bounds with the lower value below the upper value.'
        if (.not.all(ieee_is_finite([lower,upper])).or.lower>=upper) return
        lo=real(lower,rk)
        hi=real(upper,rk)
        if (.not.all(ieee_is_finite([lo,hi])).or.lo>=hi) return
        if (.not.ieee_is_finite(hi-lo)) return
        error='ForCAD could not load the patch.'
        if (.not.resolve_patch_snapshot(kind,candidate,patch_id,catalog)) return
        error=''
        if (all(candidate%bounds(:,axis)==[lo,hi])) return

        call reparameterize_patch(candidate%geometry,axis,lo,hi)
        error='ForCAD could not represent this parameter interval.'
        if (.not.refresh_patch_metadata(candidate)) return
        if (any(candidate%bounds(:,axis)/=[lo,hi])) return
        error='ForCAD could not sample the reparameterized patch.'
        if (.not.publish_edit(candidate,'parameter interval edit',axis,catalog,error)) return
        changed=.true.
        error=''
    end procedure commit_single_patch_interval

    module procedure commit_single_patch_knot_values
        type(patch_entry) :: candidate
        real(rk), allocatable :: values(:)
        integer :: n

        changed=.false.
        error='Choose a parameter direction of the current patch.'
        if (kind<1.or.kind>3.or.axis<1.or.axis>kind) return
        error='ForCAD could not load the patch.'
        if (.not.resolve_patch_snapshot(kind,candidate,patch_id,catalog)) return
        error='Supply the complete knot vector with finite values.'
        n=size(candidate%axes(axis)%knots)
        if (size(knots)/=n.or..not.all(ieee_is_finite(knots))) return
        values=real(knots,rk)
        if (.not.all(ieee_is_finite(values))) return

        associate(old=>candidate%axes(axis)%knots,bounds=>candidate%bounds(:,axis))
        error='Use the parameter interval editor to change the bounds.'
        if (any((old<=bounds(1).or.old>=bounds(2)).and.values/=old)) return
        error='Keep the knot groups in order and preserve their multiplicities.'
        if (any(values(2:)<values(:n-1))) return
        if (any((old(2:)==old(:n-1)).neqv.(values(2:)==values(:n-1)))) return
        error=''
        if (all(values==old)) return
        end associate

        candidate%axes(axis)%knots=values
        error='ForCAD rejected the edited knot vector.'
        if (.not.replace_native_knot_values(candidate%geometry,candidate%axes,candidate%degree)) return
        if (.not.refresh_patch_metadata(candidate)) return
        if (any(candidate%axes(axis)%knots/=values)) return
        error='ForCAD could not sample the edited patch.'
        if (.not.publish_edit(candidate,'knot value edit',axis,catalog,error)) return
        changed=.true.
        error=''
    end procedure commit_single_patch_knot_values

    module procedure commit_single_patch_split


        call publish_parameter_parts(kind,axis,value,value,created,error,split=.true.,catalog=catalog,patch_id=patch_id)
    end procedure commit_single_patch_split

    module procedure commit_single_patch_extract


        call publish_parameter_parts(kind,axis,lower,upper,created,error,split=.false.,catalog=catalog,patch_id=patch_id)
    end procedure commit_single_patch_extract

    subroutine publish_parameter_parts(kind,axis,lower,upper,created,error,split,catalog,patch_id)
        integer,intent(in) :: kind,axis
        real(c_double),intent(in) :: lower,upper
        integer,intent(out) :: created
        character(:),allocatable,intent(out) :: error
        logical,intent(in) :: split
        type(studio_patch_catalog), intent(inout), optional :: catalog
        integer, intent(in), optional :: patch_id
        type(patch_entry) :: source,left,right
        type(patch_entry),allocatable :: resized(:)
        type(patch_edit) :: edit
        real(rk) :: lo,hi,start,finish
        integer :: count,variant
        character(*),parameter :: directions='UVW'
        character(:),allocatable :: suffix

        created=0
        error='Choose a parameter direction of the current patch.'
        if(kind<1.or.kind>3.or.axis<1.or.axis>kind)return
        error='ForCAD could not load the patch.'
        if(present(catalog))then
            call publish(catalog)
        else
            call publish(default_catalog)
        end if

    contains

        subroutine publish(owner)
            type(studio_patch_catalog), intent(inout) :: owner

            if(.not.resolve_patch_snapshot(kind,source,patch_id,owner))return
            lo=real(lower,rk); hi=real(upper,rk)
            start=source%bounds(1,axis); finish=source%bounds(2,axis)
            if(split)then
                if(kind==3)then
                    error='This split would change a face used by a linked extension.'
                    if(joined_extension_participant(owner,source%patch_id))return
                end if
                error='Enter a finite split parameter strictly inside the active interval.'
                if(.not.ieee_is_finite(lo).or.lo<=start.or.lo>=finish)return
                suffix=' · Upper '//directions(axis:axis)
                edit%operation='split'
                error='ForCAD could not split the patch at this parameter.'
            else
                error='Enter finite increasing bounds inside the active interval.'
                if(.not.all(ieee_is_finite([lo,hi])).or.lo<start.or.hi>finish.or.lo>=hi)return
                suffix=' · '//directions(axis:axis)//' extract'
                edit%operation='parameter extraction'
                error='ForCAD could not extract geometry in this range.'
            end if
            call parameter_parts(source%geometry,axis,lo,hi,split,left%geometry,right%geometry)
            right%dimension=kind
            right%resolution=source%resolution
            if(.not.refresh_patch_metadata(right))return
            if(.not.can_sample_patch(right))return
            if(split)then
                left%dimension=kind
                left%patch_id=source%patch_id
                left%name=source%name
                left%resolution=source%resolution
                if(.not.refresh_patch_metadata(left))return
                if(.not.can_sample_patch(left))return
            end if

            ! Stage sampled results before changing the catalog. Both split outputs
            ! share one history record. The lower piece keeps the source slot, not its lineage.
            count=owner%patch_count(kind)
            variant=count+1
            allocate(resized(variant))
            if(allocated(owner%catalogs(kind)%entries))resized(:count)=owner%catalogs(kind)%entries
            right%patch_id=variant
            right%name=available_patch_name(source%name//suffix,resized(:0),owner)
            call advance_patch_revision(right)
            resized(variant)=right
            edit%kind=kind
            edit%axis=axis
            edit%created_patch_id=variant
            edit%previous_selection=owner%selection(kind)
            if(split)then
                call advance_patch_revision(left)
                resized(source%patch_id)=left
                call record_undo(edit,owner,error,source)
            else
                call record_undo(edit,owner,error)
            end if
            if(len(error)>0)return
            call move_alloc(resized,owner%catalogs(kind)%entries)
            owner%selection(kind)=variant
            created=variant
            error=''
        end subroutine publish
    end subroutine publish_parameter_parts

    module procedure commit_single_patch_reverse
        type(patch_entry) :: candidate

        changed=.false.
        error='Choose a parameter direction of the current patch.'
        if(kind<1.or.kind>3.or.axis<1.or.axis>kind)return
        error='ForCAD could not load the patch.'
        if(.not.resolve_patch_snapshot(kind,candidate,patch_id,catalog))return
        call reverse_patch(candidate%geometry,axis)
        error='ForCAD could not reverse the patch in this direction.'
        if(.not.refresh_patch_metadata(candidate))return
        changed=publish_edit(candidate,'reverse direction',axis,catalog,error)
        if(changed)error=''
    end procedure commit_single_patch_reverse

    logical function publish_edit(candidate,operation,axis,catalog,error) result(published)
        type(patch_entry), intent(in) :: candidate
        character(*), intent(in) :: operation
        integer, intent(in) :: axis
        type(studio_patch_catalog), intent(inout), optional :: catalog
        character(:), allocatable, intent(inout) :: error
        type(patch_entry) :: previous
        integer :: kind,variant

        published=can_sample_patch(candidate)
        if (.not.published) return

        kind=candidate%dimension
        variant=candidate%patch_id
        if(present(catalog))then
            call publish(catalog)
        else
            call publish(default_catalog)
        end if

    contains

        subroutine publish(owner)
            type(studio_patch_catalog), intent(inout) :: owner
            type(patch_entry),allocatable :: staged(:)
            type(patch_edit) :: edit,stored
            integer,allocatable :: targets(:,:)
            integer :: i,rank,id

            published=read_catalog_patch(kind,variant,previous,owner)
            if (.not.published) return
            if(allocated(previous%link%profiles))then
                error='Edit the source profiles of a linked shape rather than its result.'
                published=.false.
                return
            end if
            staged=[candidate]
            call advance_patch_revision(staged(1))
            call stage_linked_dependents(owner,staged,required_error=error)
            if(len(error)>0)then
                published=.false.
                return
            end if
            call store_patch_template(previous,owner)
            if(size(staged)==1)then
                call record_undo(patch_edit(kind=kind,axis=axis,operation=operation),owner,error,previous)
            else
                allocate(targets(2,size(staged)))
                do i=1,size(staged)
                    targets(:,i)=[staged(i)%dimension,staged(i)%patch_id]
                end do
                edit=patch_edit(kind=kind,axis=axis,operation=operation)
                call prepare_patch_set_undo(edit,owner,targets,stored,error)
                if(len(error)==0)call append_patch_undo(owner,stored)
            end if
            published=len(error)==0
            if(.not.published)return
            do i=1,size(staged)
                rank=staged(i)%dimension
                id=staged(i)%patch_id
                call move_patch_entry(staged(i),owner%catalogs(rank)%entries(id))
            end do
        end subroutine publish
    end function publish_edit

    module procedure patch_has_source_link
        linked=.false.
        if(single_patch_lineage(catalog,kind,id)<=0_int64)return
        linked=allocated(catalog%catalogs(kind)%entries(id)%link%profiles)
    end procedure patch_has_source_link

    module procedure commit_link_detach
        type(patch_edit) :: stored

        error='The linked object changed. Review Make independent again.'
        if(lineage<=0.or.single_patch_lineage(catalog,kind,id)/=lineage)return
        if(.not.patch_has_source_link(catalog,kind,id))return
        call prepare_patch_set_undo(patch_edit(kind=kind,axis=0,operation='make independent'),catalog, &
            reshape([kind,id],[2,1]),stored,error)
        if(len(error)>0)return
        call append_patch_undo(catalog,stored)
        ! Only the construction recipe changes. Keep identity, controls, geometry revision and mesh revision.
        catalog%catalogs(kind)%entries(id)%link=linked_recipe_t()
    end procedure commit_link_detach

    module procedure commit_link_replacement
        type(patch_entry) :: previous,output
        type(patch_entry),allocatable :: staged(:)
        type(patch_edit) :: stored
        integer,allocatable :: targets(:,:)
        integer :: i,rank,variant
        logical :: all_rebuilt,sources_changed

        error='The linked result changed. Review the replacement again.'
        if(.not.read_catalog_patch(kind,id,previous,catalog))return
        if(previous%lineage/=lineage.or.previous%revision/=revision)return
        if(.not.allocated(previous%link%profiles).or..not.allocated(recipe%profiles))return
        if(size(previous%link%profiles)/=size(recipe%profiles).or.size(recipe%profiles)==0)return
        if(previous%link%operation/=recipe%operation.or.previous%link%degree/=recipe%degree)return
        if(any(previous%link%vector/=recipe%vector).or.previous%link%revolve_angle/=recipe%revolve_angle)return
        if(previous%link%flip_last.neqv.recipe%flip_last)return
        if(previous%link%section_axis/=recipe%section_axis.or.previous%link%section_parameter/=recipe%section_parameter)return
        error='Use a current, distinct whole profile for each replacement.'
        sources_changed=.false.
        do i=1,size(recipe%profiles)
            associate(ref=>recipe%profiles(i),old=>previous%link%profiles(i))
                if(ref%target%category/=selection_patch.or.ref%target%rank/=linked_source_rank(recipe%operation,kind,i))return
                if(ref%target%item/=0.or.ref%target%feature/=0.or.ref%target%part/=0.or.ref%lineage<=0)return
                if(any(recipe%profiles(:i-1)%target%id==ref%target%id.and. &
                    recipe%profiles(:i-1)%target%rank==ref%target%rank))return
                if(single_patch_lineage(catalog,ref%target%rank,ref%target%id)/=ref%lineage)return
                if(single_patch_revision(ref%target%rank,ref%target%id,catalog)/=ref%revision)return
                sources_changed=sources_changed.or.ref%lineage/=old%lineage.or.ref%target%id/=old%target%id
            end associate
        end do
        error='Choose a different source profile.'
        if(.not.sources_changed)return
        error='That source depends on this result. Choose a source that does not create a circular link.'
        if(link_would_cycle(catalog,kind,id,recipe))return
        if(size(protected,1)/=2)then
            error='Could not check the assembly membership of edited patches.'
            return
        end if

        error='The reviewed geometry is unavailable. Preview the replacement again.'
        if(.not.allocated(candidate%geometry))return
        if(native_patch_kind(candidate%geometry)/=kind)return
        if(allocated(previous%geometry))deallocate(previous%geometry)
        output=previous
        allocate(output%geometry,source=candidate%geometry)
        output%link=recipe
        if(.not.refresh_patch_metadata(output))return
        if(.not.can_sample_patch(output))return
        call advance_patch_revision(output)
        staged=[output]
        call stage_linked_dependents(catalog,staged,all_rebuilt,required_error=error)
        if(len(error)>0)return
        error='A downstream linked result cannot rebuild with this replacement. Repair its sources first.'
        if(.not.all_rebuilt)return
        allocate(targets(2,size(staged)))
        error='The replacement affects an assembly member. Repair its joins in an assembly-aware transaction.'
        do i=1,size(staged)
            targets(:,i)=[staged(i)%dimension,staged(i)%patch_id]
            if(any(protected(1,:)==targets(1,i).and.protected(2,:)==targets(2,i)))return
        end do
        call prepare_patch_set_undo(patch_edit(kind=kind,axis=0,operation='replace linked source'),catalog,targets,stored,error)
        if(len(error)>0)return
        call append_patch_undo(catalog,stored)
        do i=1,size(staged)
            rank=targets(1,i)
            variant=targets(2,i)
            call move_patch_entry(staged(i),catalog%catalogs(rank)%entries(variant))
        end do
    end procedure commit_link_replacement

    module procedure stage_linked_dependents
        type(patch_entry),allocatable :: combined(:),compact(:)
        type(patch_entry) :: output
        character(:),allocatable :: join_problem
        integer,allocatable :: starts(:),ends(:),roots(:),order(:),staged_index(:)
        logical,allocatable :: blocked(:)
        type(patch_link_health_cache) :: provenance
        integer :: offsets(0:3),rank,id,from,to,i,j,edges,n,initial,written
        integer(int64) :: capacity
        logical :: ready,complete,preview_only

        preview_only=.false.
        if(present(preview))preview_only=preview
        if(present(all_rebuilt))all_rebuilt=.true.
        if(present(required_error))required_error=''
        if(size(staged)==0)return
        offsets=0
        capacity=0_int64
        do rank=1,3
            offsets(rank)=offsets(rank-1)
            if(.not.allocated(owner%catalogs(rank)%entries))cycle
            if(size(owner%catalogs(rank)%entries)>huge(n)-offsets(rank))then
                if(present(all_rebuilt))all_rebuilt=.false.
                return
            end if
            offsets(rank)=offsets(rank)+size(owner%catalogs(rank)%entries)
            do id=1,size(owner%catalogs(rank)%entries)
                associate(entry=>owner%catalogs(rank)%entries(id))
                    if(entry%removed.or..not.allocated(entry%link%profiles))cycle
                    capacity=capacity+int(size(entry%link%profiles),int64)
                end associate
            end do
        end do
        do i=1,size(staged)
            if(.not.allocated(staged(i)%link%profiles))cycle
            capacity=capacity+int(size(staged(i)%link%profiles),int64)
        end do
        if(capacity==0_int64)return
        if(capacity>int(huge(edges),int64))then
            if(present(all_rebuilt))all_rebuilt=.false.
            return
        end if

        initial=size(staged)
        allocate(roots(initial),staged_index(offsets(3)),source=0)
        do i=1,initial
            from=patch_node(staged(i)%dimension,staged(i)%patch_id,offsets)
            if(from==0)then
                if(present(all_rebuilt))all_rebuilt=.false.
                return
            end if
            roots(i)=from
            staged_index(from)=i
        end do
        allocate(starts(int(capacity)),ends(int(capacity)))
        edges=0
        do rank=1,3
            if(.not.allocated(owner%catalogs(rank)%entries))cycle
            do id=1,size(owner%catalogs(rank)%entries)
                to=offsets(rank-1)+id
                j=staged_index(to)
                if(j>0)then
                    call append_refs(staged(j),to)
                else
                    call append_refs(owner%catalogs(rank)%entries(id),to)
                end if
            end do
        end do
        call order_affected_patches(offsets(3),starts(:edges),ends(:edges),roots,order,complete)
        if(.not.complete)then
            if(present(all_rebuilt))all_rebuilt=.false.
            if(present(required_error))required_error='The edit could not resolve the linked construction order.'
            return
        end if
        n=count(staged_index(order)==0)
        if(n==0)return
        allocate(combined(initial+n))
        allocate(blocked(offsets(3)),source=.false.)
        do i=1,initial
            call move_patch_entry(staged(i),combined(i))
        end do
        written=initial
        do i=1,size(order)
            to=order(i)
            if(staged_index(to)>0)cycle
            rank=findloc(to<=offsets(1:),.true.,dim=1)
            id=to-offsets(rank-1)
            associate(entry=>owner%catalogs(rank)%entries(id))
                ready=.true.
                join_problem=''
                do j=1,size(entry%link%profiles)
                    associate(ref=>entry%link%profiles(j))
                        from=patch_node(ref%target%rank,ref%target%id,offsets)
                    end associate
                    if(from==0)cycle
                    if(.not.blocked(from))cycle
                    ready=.false.
                    exit
                end do
                if(ready)call rebuild_link(owner,entry,combined(:written),offsets,staged_index,provenance,output,ready, &
                    validator,join_problem)
                if(.not.ready.and.entry%link%operation==joined_face_operation)then
                    if(len(join_problem)==0)join_problem='A linked face extension could not follow this edit. '// &
                        'Keep its original seam and use an assembly edit.'
                    if(present(required_error))required_error=join_problem

                    if(present(all_rebuilt))all_rebuilt=.false.
                    exit
                end if
                if(.not.ready.and.len(join_problem)>0.and. &
                    any(entry%link%operation==[sweep_operation,revolve_operation,matched_loft_operation]))then
                    if(present(required_error))required_error='Linked '//entry%name//' could not follow this edit. '//join_problem
                    if(present(all_rebuilt))all_rebuilt=.false.
                    exit
                end if
            end associate
            if(.not.ready)then
                blocked(to)=.true.
                if(present(all_rebuilt))all_rebuilt=.false.
                cycle
            end if
            if(preview_only)then
                output%revision=preview_revision
            else
                call advance_patch_revision(output)
            end if
            written=written+1
            staged_index(to)=written
            call move_patch_entry(output,combined(written))
        end do
        if(written==size(combined))then
            call move_alloc(combined,staged)
        else
            allocate(compact(written))
            do i=1,written
                call move_patch_entry(combined(i),compact(i))
            end do
            call move_alloc(compact,staged)
        end if
    contains
        subroutine append_refs(entry,node)
            type(patch_entry),intent(in) :: entry
            integer,intent(in) :: node
            integer :: i,parent

            if(entry%removed.or..not.allocated(entry%link%profiles))return
            do i=1,size(entry%link%profiles)
                parent=current_ref_node(entry%link%profiles(i),offsets)
                if(parent==0)cycle
                edges=edges+1
                starts(edges)=parent
                ends(edges)=node
            end do
        end subroutine append_refs

        integer function current_ref_node(ref,offsets) result(node)
            type(linked_profile_t),intent(in) :: ref
            integer,intent(in) :: offsets(0:3)
            integer :: at,rank,id

            rank=ref%target%rank
            id=ref%target%id
            node=patch_node(rank,id,offsets)
            if(node==0)return
            at=staged_index(node)
            if(at>0)then
                if(staged(at)%lineage/=ref%lineage)node=0
            else
                associate(entry=>owner%catalogs(rank)%entries(id))
                    if(entry%removed.or.entry%lineage/=ref%lineage)node=0
                end associate
            end if
        end function current_ref_node
    end procedure stage_linked_dependents

    pure integer function patch_node(rank,id,offsets) result(node)
        integer,intent(in) :: rank,id,offsets(0:3)
        node=0
        if(rank<1.or.rank>3)return
        if(id<1.or.id>offsets(rank)-offsets(rank-1))return
        node=offsets(rank-1)+id
    end function patch_node

    module procedure read_patch_link_health
        health=patch_link_health()
        if(.not.catalog%patch_available(kind,id))return
        if(.not.allocated(catalog%catalogs(kind)%entries))return
        if(.not.allocated(catalog%catalogs(kind)%entries(id)%link%profiles))return
        call resolve_link_health(catalog,kind,id,cache,health)
    end procedure read_patch_link_health

    subroutine resolve_link_health(owner,kind,id,cache,health,staged,staged_index)
        type(studio_patch_catalog),target,intent(in) :: owner
        integer,intent(in) :: kind,id
        type(patch_link_health_cache),intent(inout) :: cache
        type(patch_link_health),intent(out) :: health
        type(patch_entry),optional,target,intent(in) :: staged(:)
        integer,optional,intent(in) :: staged_index(:)
        type(patch_entry),pointer :: entry,source
        integer :: rank,root,n,depth,node,slot,child,reason,from_kind,from_id

        health=patch_link_health()
        if(.not.allocated(cache%memo))then
            do rank=1,3
                cache%offsets(rank)=cache%offsets(rank-1)
                if(.not.allocated(owner%catalogs(rank)%entries))cycle
                n=size(owner%catalogs(rank)%entries)
                if(n>huge(n)-cache%offsets(rank))then
                    health=patch_link_health(linked_changed,kind,id,0)
                    return
                end if
                cache%offsets(rank)=cache%offsets(rank)+n
            end do
            n=cache%offsets(3)
            allocate(cache%memo(n),cache%stack(n),cache%slots(n))
        end if
        root=patch_node(kind,id,cache%offsets)
        if(root==0)return
        if(cache%memo(root)%visit==2)then
            health=cache%memo(root)%health
            return
        end if
        depth=1
        cache%stack(1)=root
        cache%slots(1)=1
        cache%memo(root)%visit=1
        do while(depth>0)
            node=cache%stack(depth)
            slot=cache%slots(depth)
            call locate_entry(node,entry)
            if(.not.allocated(entry%link%profiles))then
                call finish_node(patch_link_health())
                cycle
            end if
            if(slot>size(entry%link%profiles))then
                call finish_node(cache%memo(node)%health)
                cycle
            end if
            associate(ref=>entry%link%profiles(slot))
                from_kind=ref%target%rank
                from_id=ref%target%id
                child=patch_node(from_kind,from_id,cache%offsets)
                reason=linked_missing
                if(child>0)then
                    call locate_entry(child,source)
                    if(.not.source%removed.and.source%lineage>0_int64)then
                        reason=linked_replaced
                        if(source%lineage==ref%lineage)then
                            reason=linked_changed
                            if(source%revision==ref%revision)reason=linked_current
                        end if
                    end if
                end if
            end associate
            if(reason==linked_missing.or.reason==linked_replaced)then
                call finish_node(patch_link_health(reason,entry%dimension,entry%patch_id,slot))
                cycle
            end if
            if(reason==linked_changed.and.cache%memo(node)%health%state==linked_current)then
                cache%memo(node)%health=patch_link_health(reason,entry%dimension,entry%patch_id,slot)
            end if
            select case(cache%memo(child)%visit)
            case(0)
                cache%memo(child)%visit=1
                depth=depth+1
                cache%stack(depth)=child
                cache%slots(depth)=1
            case(1)
                ! An invalid legacy cycle is never a usable input.
                call finish_node(patch_link_health(linked_changed,entry%dimension,entry%patch_id,slot))
            case(2)
                select case(cache%memo(child)%health%state)
                case(linked_missing,linked_replaced)
                    call finish_node(cache%memo(child)%health)
                case(linked_changed)
                    if(cache%memo(node)%health%state==linked_current.or.cache%memo(node)%health%kind==entry%dimension.and. &
                        cache%memo(node)%health%id==entry%patch_id)cache%memo(node)%health=cache%memo(child)%health
                    cache%slots(depth)=slot+1
                case default
                    cache%slots(depth)=slot+1
                end select
            case default
                call finish_node(patch_link_health(linked_changed,entry%dimension,entry%patch_id,slot))
            end select
        end do
        health=cache%memo(root)%health
    contains
        subroutine locate_entry(node,item)
            integer,intent(in) :: node
            type(patch_entry),pointer,intent(out) :: item
            integer :: rank,id,at
            if(present(staged_index).and.present(staged))then
                at=staged_index(node)
                if(at>0)then
                    item=>staged(at)
                    return
                end if
            end if
            rank=findloc(node<=cache%offsets(1:),.true.,dim=1)
            id=node-cache%offsets(rank-1)
            item=>owner%catalogs(rank)%entries(id)
        end subroutine locate_entry

        subroutine finish_node(verdict)
            type(patch_link_health),value,intent(in) :: verdict
            cache%memo(node)%health=verdict
            cache%memo(node)%visit=2
            depth=depth-1
        end subroutine finish_node
    end subroutine resolve_link_health

    subroutine rebuild_link(owner,entry,staged,offsets,staged_index,provenance,output,ready,validator,join_problem)
        type(studio_patch_catalog),intent(in) :: owner
        type(patch_entry),intent(in) :: entry,staged(:)
        integer,intent(in) :: offsets(0:3),staged_index(:)
        type(patch_link_health_cache),intent(inout) :: provenance
        type(patch_link_health) :: health
        type(patch_entry),intent(out) :: output
        logical,intent(out) :: ready
        class(staged_patch_validator),optional,intent(inout) :: validator
        character(:),allocatable,intent(out) :: join_problem
        type(studio_native_patch),allocatable :: profiles(:)
        type(studio_native_patch) :: result
        type(patch_entry) :: profile
        character(:),allocatable :: problem
        integer :: i,j,rank,id,node

        ready=.false.
        join_problem=''
        do i=1,size(entry%link%profiles)
            associate(ref=>entry%link%profiles(i))
                rank=ref%target%rank
                id=ref%target%id
                if(rank/=linked_source_rank(entry%link%operation,entry%dimension,i))return
                if(patch_node(rank,id,offsets)==0)return
                call resolve_link_health(owner,rank,id,provenance,health,staged,staged_index)
                if(health%state/=linked_current)return
            end associate
        end do
        output=entry
        allocate(profiles(size(output%link%profiles)))
        do i=1,size(profiles)
            associate(ref=>output%link%profiles(i))
                rank=ref%target%rank
                id=ref%target%id
                node=patch_node(rank,id,offsets)
                j=staged_index(node)
                if(j>0)then
                    profile=staged(j)
                else
                    if(.not.read_catalog_patch(rank,id,profile,owner))return
                end if
                if(profile%lineage/=ref%lineage.or..not.allocated(profile%geometry))return
                call move_alloc(profile%geometry,profiles(i)%geometry)
                ref%revision=profile%revision
            end associate
        end do
        if(output%link%operation==joined_face_operation)then
            if(size(profiles)/=1)return
            if(.not.present(validator))return
            call validator%rebuild_joined(owner,output%link%profiles(1)%target%id,output%link%extension_side, &
                entry%patch_id,profiles(1)%geometry,output%link%vector,result%geometry,problem)
            join_problem=problem
        else
            call stage_linked_geometry(output%link,profiles,result,problem)
            if(any(output%link%operation==[sweep_operation,revolve_operation,matched_loft_operation]))join_problem=problem
        end if
        if(len(problem)>0.or..not.allocated(result%geometry))return
        call move_alloc(result%geometry,output%geometry)
        if(.not.refresh_patch_metadata(output))return
        ready=can_sample_patch(output)
    end subroutine rebuild_link
end submodule studio_single_patch_edits
