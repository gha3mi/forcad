submodule (studio_single_patch) studio_single_patch_edits
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use forcad_utils, only: check_interior_parameter,refinement_growth,refinement_fits,refinement_overflow
    use studio_forcad, only: parameter_parts, replace_native_controls, replace_native_knot_values, &
        edit_native_knots, insert_native_knots, edit_native_degree, reparameterize_patch, reverse_patch
    implicit none(type, external)

contains

    module procedure commit_single_patch_controls
        type(patch_entry) :: candidate
        type(debug) :: issue
        logical :: edited
        integer :: count

        changed=.false.
        error='The controls do not match the selected patch.'
        if (kind<1.or.kind>3) return
        if (.not.controls%valid.or.controls%dimension/=kind) return
        if (.not.allocated(controls%points).or..not.allocated(controls%weights)) return
        count=size(controls%points,2)
        if (size(controls%points,1)/=3) return
        if (.not.resolve_patch_snapshot(kind,candidate,patch_id,catalog)) return
        if (any(controls%counts/=candidate%controls).or.count/=product(candidate%controls)) return
        if (.not.replace_native_controls(candidate%geometry,transpose(real(controls%points,rk)), &
            real(controls%weights,rk),.true.,.true.,issue,edited)) then
            error=trim(issue%get_message())
            if (present(diagnostic)) diagnostic=issue
            return
        end if
        if (.not.edited) then
            error=''
            return
        end if
        error='ForCAD could not sample the edited patch.'
        changed=publish_edit(candidate,'control edit',0,catalog,error)
    end procedure commit_single_patch_controls

    module procedure commit_single_patch_knot
        type(patch_entry) :: candidate
        character(:),allocatable :: operation
        call prepare_knot_count(kind,axis,knot,repeats,remove,candidate,accepted,operation,error,catalog,patch_id,diagnostic)
        if(accepted==0)return
        error='ForCAD could not sample the edited patch.'
        if(.not.publish_edit(candidate,operation,axis,catalog,error))accepted=0
    end procedure commit_single_patch_knot

    module procedure stage_single_patch_knot
        type(patch_entry) :: candidate
        character(:),allocatable :: operation
        call prepare_knot_count(kind,axis,knot,repeats,remove,candidate,accepted,operation,error,catalog,patch_id,diagnostic)
        if(accepted>0)call move_alloc(candidate%geometry,patch%geometry)
    end procedure stage_single_patch_knot

    subroutine prepare_knot_count(kind,axis,knot,repeats,remove,candidate,accepted,operation,error,catalog,patch_id,diagnostic)
        type(debug), optional, intent(out) :: diagnostic
        integer,intent(in) :: kind,axis,repeats
        real(c_double),intent(in) :: knot
        logical,intent(in) :: remove
        type(patch_entry),intent(out) :: candidate
        integer,intent(out) :: accepted
        character(:),allocatable,intent(out) :: operation,error
        type(studio_patch_catalog),optional,intent(in) :: catalog
        integer,optional,intent(in) :: patch_id
        type(debug) :: issue
        integer :: controls,applied

        accepted=0
        error='Choose a parameter direction of the current patch.'
        if (kind<1.or.kind>3.or.axis<1.or.axis>kind) return
        error='Enter a positive knot count.'
        if (repeats<1) return
        error='ForCAD could not load the patch.'
        if (.not.resolve_patch_snapshot(kind,candidate,patch_id,catalog)) return
        controls=candidate%controls(axis)
        operation=trim(merge('knot removal  ','knot insertion',remove))
        if (.not.edit_native_knots(candidate%geometry,axis,real(knot,rk),repeats,remove,applied,issue)) then
            error=trim(issue%get_message())
            if (present(diagnostic)) diagnostic=issue
            return
        end if
        error=''
        if (applied==0) return
        error='ForCAD could not read the edited patch.'
        if (.not.refresh_patch_metadata(candidate)) return
        if (candidate%controls(axis)/=controls+merge(-applied,applied,remove)) return
        accepted=applied
        error=''
    end subroutine prepare_knot_count

    module procedure read_single_patch_bounds
        type(patch_inspection) :: patch

        call read_patch_inspection(kind,variant,catalog,patch,0,0,0,0)
        valid=patch%valid
        bounds=real(patch%bounds,rk)
    end procedure read_single_patch_bounds

    module procedure stage_native_patch_refinement
        type(patch_entry) :: candidate
        type(debug) :: issue
        real(rk) :: bound
        integer :: axis,applied,parts,growth(2,3)
        character(3), parameter :: axes='UVW'

        if (present(accepted)) accepted=0
        if (present(error_bound)) error_bound=0.0_rk
        applied=0
        error='ForCAD could not load the member patch.'
        if (.not.copy_patch_snapshot(kind,variant,candidate,catalog)) return
        ! Check the combined tensor size before allocating any of its intermediate nets.
        if (.not.present(knot_values).and..not.present(tolerance).and.count(directions)>1) then
            parts=1
            if (present(divisions)) parts=divisions
            call patch_growth(candidate,directions,growth)
            if (.not.fits_patch(candidate,growth,parts,steps)) then
                call refinement_overflow(issue,'refine')
                error=trim(issue%get_message())
                if (present(diagnostic)) diagnostic=issue
                return
            end if
        end if
        error=''
        do axis=1,kind
            if (.not.directions(axis)) cycle
            if (present(knot_values)) then
                call stage_member_knot(candidate,axis,knot_values(axis),mapped(axis),steps,error,issue)
            else
                call edit_native_degree(candidate%geometry,axis,steps,applied,bound,issue,divisions,tolerance)
                if (issue%has_error()) error=trim(issue%get_message())
                if (present(accepted)) accepted=applied
                if (present(error_bound)) error_bound=bound
            end if
            if (present(diagnostic)) diagnostic=issue
            if (len(error)>0) then
                error=axes(axis:axis)//' · '//error
                return
            end if
            if (present(tolerance)) then
                if (applied==0) return
            end if
        end do
        call move_alloc(candidate%geometry,staged%geometry)
    end procedure stage_native_patch_refinement

    subroutine stage_member_knot(candidate,axis,knot,mapped,steps,error,diagnostic)
        type(debug), optional, intent(out) :: diagnostic
        type(patch_entry), intent(inout) :: candidate
        integer, intent(in) :: axis,steps
        real(rk), intent(inout) :: knot
        logical, intent(in) :: mapped
        character(:), allocatable, intent(out) :: error
        real(rk) :: value,nearest
        integer(int64) :: projected
        integer :: controls,remaining_count,direction
        type(debug) :: issue

        value=knot
        if(mapped)then
            call check_interior_parameter(value,candidate%bounds(1,axis),candidate%bounds(2,axis),'insert_knots',issue)
            if(.not.issue%ok)then
                error=trim(issue%get_message())
                if(present(diagnostic))diagnostic=issue
                return
            end if
            associate(knots=>candidate%axes(axis)%knots)
                nearest=knots(minloc(abs(knots-value),dim=1))
                if(abs(nearest-value)<=2.0_rk*max(spacing(nearest),spacing(value)))then
                    if(nearest>candidate%bounds(1,axis).and.nearest<candidate%bounds(2,axis))value=nearest
                end if
            end associate
        end if
        controls=candidate%controls(axis)
        error='The refined patch would exceed the supported index range.'
        remaining_count=huge(remaining_count)
        do direction=1,candidate%dimension
            projected=int(candidate%controls(direction),int64)+merge(steps,0,direction==axis)
            if(projected>remaining_count.or.projected+candidate%degree(direction)+1_int64>huge(controls))return
            remaining_count=remaining_count/int(projected)
        end do
        error='ForCAD rejected the knot insertion.'
        if(.not.insert_native_knots(candidate%geometry,axis,[value],[steps],issue))then
            error=trim(issue%get_message())
            if(present(diagnostic))diagnostic=issue
            return
        end if
        if(.not.refresh_patch_metadata(candidate))return
        if(candidate%controls(axis)/=controls+steps)return
        knot=value
        error=''
    end subroutine stage_member_knot

    module procedure single_patch_refinement_limits
        type(patch_entry) :: patch
        integer :: growth(2,3)
        logical :: directions(3)

        if (present(max_divisions)) max_divisions=1
        if (present(max_steps)) max_steps=0
        if (kind<1.or.kind>3.or.axis<0.or.axis>kind) return
        if (.not.resolve_patch_snapshot(kind,patch,patch_id,catalog)) return
        directions=axis==0.or.[1,2,3]==axis
        call patch_growth(patch,directions,growth)
        if (present(max_divisions)) max_divisions=1+refinement_limit(patch,growth,degree_increase=.false.)
        if (present(max_steps)) max_steps=refinement_limit(patch,growth,degree_increase=.true.)
    end procedure single_patch_refinement_limits

    subroutine patch_growth(patch,directions,growth)
        type(patch_entry), intent(in) :: patch
        logical, intent(in) :: directions(3)
        integer, intent(out) :: growth(2,3)
        integer :: d

        growth=0
        do d=1,patch%dimension
            if (directions(d)) growth(:,d)=refinement_growth(patch%axes(d)%knots,patch%controls(d),patch%degree(d))
        end do
    end subroutine

    integer function refinement_limit(patch,growth,degree_increase) result(limit)
        type(patch_entry), intent(in) :: patch
        integer, intent(in) :: growth(2,3)
        logical, intent(in) :: degree_increase
        integer :: upper,midpoint,divisions,steps

        limit=0
        upper=huge(upper)
        do while(upper-limit>1)
            midpoint=limit+(upper-limit)/2
            divisions=1+merge(0,midpoint,degree_increase)
            steps=merge(midpoint,0,degree_increase)
            if (fits_patch(patch,growth,divisions,steps)) then
                limit=midpoint
            else
                upper=midpoint
            end if
        end do
    end function refinement_limit

    logical function fits_patch(patch,growth,divisions,steps) result(fits)
        type(patch_entry), intent(in) :: patch
        integer, intent(in) :: growth(2,3),divisions,steps
        integer :: d,remaining

        remaining=huge(remaining)
        do d=1,patch%dimension
            call refinement_fits(patch%controls(d),patch%degree(d),growth(:,d),divisions,merge(steps,0,growth(1,d)>0),remaining)
            if (remaining==0) exit
        end do
        fits=remaining>0
    end function fits_patch

    module procedure commit_single_patch_interval
        type(patch_entry) :: candidate
        type(debug) :: issue
        real(rk) :: lo,hi

        changed=.false.
        error='Choose a parameter direction of the current patch.'
        if (kind<1.or.kind>3.or.axis<1.or.axis>kind) return
        lo=real(lower,rk)
        hi=real(upper,rk)
        error='ForCAD could not load the patch.'
        if (.not.resolve_patch_snapshot(kind,candidate,patch_id,catalog)) return
        error=''
        if (all(candidate%bounds(:,axis)==[lo,hi])) return

        call reparameterize_patch(candidate%geometry,axis,lo,hi,issue)
        if (.not.issue%ok) then
            error=trim(issue%get_message())
            if (present(diagnostic)) diagnostic=issue
            return
        end if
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
        call prepare_knot_values(kind,axis,knots,candidate,changed,error,catalog,patch_id,diagnostic)
        if (.not.changed) return
        error='ForCAD could not sample the edited patch.'
        changed=publish_edit(candidate,'knot value edit',axis,catalog,error)
    end procedure commit_single_patch_knot_values

    module procedure stage_single_patch_knot_values
        type(patch_entry) :: candidate
        logical :: changed
        call prepare_knot_values(kind,axis,knots,candidate,changed,error,catalog,patch_id,diagnostic)
        if (changed) call move_alloc(candidate%geometry,patch%geometry)
    end procedure stage_single_patch_knot_values

    subroutine prepare_knot_values(kind,axis,knots,candidate,changed,error,catalog,patch_id,diagnostic)
        type(debug), optional, intent(out) :: diagnostic
        integer,intent(in) :: kind,axis
        real(c_double),intent(in) :: knots(:)
        type(patch_entry), intent(out) :: candidate
        logical,intent(out) :: changed
        character(:),allocatable,intent(out) :: error
        type(studio_patch_catalog),optional,intent(in) :: catalog
        integer,optional,intent(in) :: patch_id
        type(debug) :: issue

        changed=.false.
        error='Choose a parameter direction of the current patch.'
        if (kind<1.or.kind>3.or.axis<1.or.axis>kind) return
        error='ForCAD could not load the patch.'
        ! A drag often ends at its starting point. Compare the stored axis before copying a large control net.
        if (present(catalog).and.present(patch_id)) then
            if (same_knots(catalog,kind,patch_id,axis,knots)) then
                error=''
                return
            end if
        end if
        if (.not.resolve_patch_snapshot(kind,candidate,patch_id,catalog)) return
        if (.not.replace_native_knot_values(candidate%geometry,axis,real(knots,rk),changed,issue)) then
            error=trim(issue%get_message())
            if (present(diagnostic)) diagnostic=issue
            return
        end if
        if (changed) candidate%axes(axis)%knots(:)=real(knots,rk)
        error=''
    end subroutine prepare_knot_values

    logical function same_knots(catalog,kind,id,axis,values) result(same)
        type(studio_patch_catalog), intent(in) :: catalog
        integer, intent(in) :: kind,id,axis
        real(c_double), intent(in) :: values(:)

        same=.false.
        if (.not.allocated(catalog%catalogs(kind)%entries)) return
        if (.not.catalog%patch_available(kind,id)) return
        associate(entry=>catalog%catalogs(kind)%entries(id))
            if (.not.allocated(entry%axes(axis)%knots)) return
            if (size(entry%axes(axis)%knots)/=size(values)) return
            same=all(entry%axes(axis)%knots==values)
        end associate
    end function same_knots

    module procedure commit_single_patch_split
        call publish_parameter_parts(kind,axis,value,value,created,error,split=.true.,catalog=catalog,patch_id=patch_id,diagnostic=diagnostic)
    end procedure commit_single_patch_split

    module procedure commit_single_patch_extract
        call publish_parameter_parts(kind,axis,lower,upper,created,error,split=.false.,catalog=catalog,patch_id=patch_id,diagnostic=diagnostic)
    end procedure commit_single_patch_extract

    subroutine publish_parameter_parts(kind,axis,lower,upper,created,error,split,catalog,patch_id,diagnostic)
        type(debug), optional, intent(out) :: diagnostic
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
        type(debug) :: issue
        real(rk) :: lo,hi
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
            if(split)then
                suffix=' · Upper '//directions(axis:axis)
                edit%operation='split'
                error='ForCAD could not split the patch at this parameter.'
            else
                suffix=' · '//directions(axis:axis)//' extract'
                edit%operation='parameter extraction'
                error='ForCAD could not extract geometry in this range.'
            end if
            call parameter_parts(source%geometry,axis,lo,hi,split,left%geometry,right%geometry,issue)
            if(.not.issue%ok)then
                error=trim(issue%get_message())
                if(present(diagnostic))diagnostic=issue
                return
            end if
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
            ! share one history record, and the lower piece keeps the source identity.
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

            published=read_catalog_patch(kind,variant,previous,owner)
            if (.not.published) return
            call store_patch_template(previous,owner)
            call record_undo(patch_edit(kind=kind,axis=axis,operation=operation),owner,error,previous)
            published=len(error)==0
            if(.not.published)return
            owner%catalogs(kind)%entries(variant)=candidate
            call advance_patch_revision(owner%catalogs(kind)%entries(variant))
        end subroutine publish
    end function publish_edit

end submodule studio_single_patch_edits
