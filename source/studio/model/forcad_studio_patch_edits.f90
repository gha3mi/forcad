submodule (forcad_studio_patch) forcad_studio_patch_edits
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use forcad_core, only: splines
    use forcad_studio_core_parameters, only: parameter_parts
    use forcad_studio_core_edits, only: replace_native_controls, replace_native_knot_values, edit_native_knots, &
        insert_native_knots, edit_native_degree, reparameterize_patch, reverse_patch
    implicit none(type, external)

contains

    module procedure catalog_commit_controls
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
    end procedure catalog_commit_controls

    module procedure catalog_commit_knot
        type(patch_entry) :: candidate
        character(:),allocatable :: operation
        call prepare_knot_count(kind,axis,knot,repeats,remove,candidate,accepted,operation,error,catalog,patch_id,diagnostic,tolerance,error_bound)
        if(accepted==0)return
        error='ForCAD could not sample the edited patch.'
        if(.not.publish_edit(candidate,operation,axis,catalog,error))then
            accepted=0
            if(present(error_bound))error_bound=0.0_rk
        end if
    end procedure catalog_commit_knot

    module procedure catalog_stage_knot
        type(patch_entry) :: candidate
        character(:),allocatable :: operation
        call prepare_knot_count(kind,axis,knot,repeats,remove,candidate,accepted,operation,error,catalog,patch_id,diagnostic,tolerance,error_bound)
        if(accepted>0)call move_alloc(candidate%geometry,patch%geometry)
    end procedure catalog_stage_knot

    subroutine prepare_knot_count(kind,axis,knot,repeats,remove,candidate,accepted,operation,error,catalog,patch_id,diagnostic,tolerance,error_bound)
        type(debug), optional, intent(out) :: diagnostic
        integer,intent(in) :: kind,axis,repeats
        real(c_double),intent(in) :: knot
        logical,intent(in) :: remove
        type(patch_entry),intent(out) :: candidate
        integer,intent(out) :: accepted
        character(:),allocatable,intent(out) :: operation,error
        type(studio_patch_catalog),intent(in) :: catalog
        integer,optional,intent(in) :: patch_id
        type(debug) :: issue
        real(rk), optional, intent(in) :: tolerance
        real(rk), optional, intent(out) :: error_bound
        real(rk) :: bound
        integer :: controls,applied

        accepted=0
        if(present(error_bound))error_bound=0.0_rk
        error='Choose a parameter direction of the current patch.'
        if (kind<1.or.kind>3.or.axis<1.or.axis>kind) return
        error='Enter a positive knot count.'
        if (repeats<1) return
        error='ForCAD could not load the patch.'
        if (.not.resolve_patch_snapshot(kind,candidate,patch_id,catalog)) return
        controls=candidate%controls(axis)
        operation=trim(merge('knot removal  ','knot insertion',remove))
        if (.not.edit_native_knots(candidate%geometry,axis,real(knot,rk),repeats,remove,applied,issue,tolerance,bound)) then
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
        if(present(error_bound))error_bound=bound
        error=''
    end subroutine prepare_knot_count

    module procedure catalog_read_bounds
        type(patch_inspection) :: patch

        call catalog%inspect(kind,variant,patch,0,0,0,0)
        valid=patch%valid
        bounds=real(patch%bounds,rk)
    end procedure catalog_read_bounds

    module procedure catalog_stage_refinement
        type(patch_entry) :: candidate
        type(debug) :: issue
        real(rk) :: bound
        integer :: axis,applied,parts,growth(2,3)
        character(3), parameter :: axes='UVW'

        if (present(accepted)) accepted=0
        if (present(error_bound)) error_bound=0.0_rk
        applied=0
        error='ForCAD could not load the member patch.'
        if (.not.read_catalog_patch(kind,variant,candidate,catalog)) return
        ! Check the combined tensor size before allocating any of its intermediate nets.
        if (.not.present(knot_values).and..not.present(tolerance).and.count(directions)>1) then
            parts=1
            if (present(divisions)) parts=divisions
            call patch_growth(candidate,directions,growth)
            call splines%check_refinement(candidate%controls(:kind),candidate%degree(:kind), &
                growth(:,:kind),parts,steps,issue)
            if (.not.issue%ok) then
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
    end procedure catalog_stage_refinement

    subroutine stage_member_knot(candidate,axis,knot,mapped,steps,error,diagnostic)
        type(debug), optional, intent(out) :: diagnostic
        type(patch_entry), intent(inout) :: candidate
        integer, intent(in) :: axis,steps
        real(rk), intent(inout) :: knot
        logical, intent(in) :: mapped
        character(:), allocatable, intent(out) :: error
        real(rk) :: value,nearest
        integer :: controls
        type(debug) :: issue

        value=knot
        if(mapped)then
            call splines%check_interior_parameter(value,candidate%bounds(1,axis),candidate%bounds(2,axis),'insert_knots',issue)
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

    module procedure catalog_refinement_limits
        type(patch_entry) :: patch
        integer :: growth(2,3)
        logical :: directions(3)

        if (present(max_divisions)) max_divisions=1
        if (present(max_steps)) max_steps=0
        if (kind<1.or.kind>3.or.axis<0.or.axis>kind) return
        if (.not.resolve_patch_snapshot(kind,patch,patch_id,catalog)) return
        directions=axis==0.or.[1,2,3]==axis
        call patch_growth(patch,directions,growth)
        call splines%refinement_limits(patch%controls(:kind),patch%degree(:kind),growth(:,:kind), &
            max_divisions,max_steps)
    end procedure catalog_refinement_limits

    subroutine patch_growth(patch,directions,growth)
        type(patch_entry), intent(in) :: patch
        logical, intent(in) :: directions(3)
        integer, intent(out) :: growth(2,3)
        integer :: d

        growth=0
        do d=1,patch%dimension
            if (directions(d)) growth(:,d)=splines%refinement_growth(patch%axes(d)%knots,patch%controls(d),patch%degree(d))
        end do
    end subroutine

    module procedure catalog_commit_interval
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
    end procedure catalog_commit_interval

    module procedure catalog_commit_knot_values
        type(patch_entry) :: candidate
        call prepare_knot_values(kind,axis,knots,candidate,changed,error,catalog,patch_id,diagnostic)
        if (.not.changed) return
        error='ForCAD could not sample the edited patch.'
        changed=publish_edit(candidate,'knot value edit',axis,catalog,error)
    end procedure catalog_commit_knot_values

    module procedure catalog_stage_knot_values
        type(patch_entry) :: candidate
        logical :: changed
        call prepare_knot_values(kind,axis,knots,candidate,changed,error,catalog,patch_id,diagnostic)
        if (changed) call move_alloc(candidate%geometry,patch%geometry)
    end procedure catalog_stage_knot_values

    subroutine prepare_knot_values(kind,axis,knots,candidate,changed,error,catalog,patch_id,diagnostic)
        type(debug), optional, intent(out) :: diagnostic
        integer,intent(in) :: kind,axis
        real(c_double),intent(in) :: knots(:)
        type(patch_entry), intent(out) :: candidate
        logical,intent(out) :: changed
        character(:),allocatable,intent(out) :: error
        type(studio_patch_catalog),intent(in) :: catalog
        integer,optional,intent(in) :: patch_id
        type(debug) :: issue

        changed=.false.
        error='Choose a parameter direction of the current patch.'
        if (kind<1.or.kind>3.or.axis<1.or.axis>kind) return
        error='ForCAD could not load the patch.'
        ! A drag often ends at its starting point. Compare the stored axis before copying a large control net.
        if (present(patch_id)) then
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

    module procedure catalog_split
        call publish_parameter_parts(kind,axis,value,value,created,error,split=.true.,catalog=catalog,patch_id=patch_id,diagnostic=diagnostic)
    end procedure catalog_split

    module procedure catalog_extract
        call publish_parameter_parts(kind,axis,lower,upper,created,error,split=.false.,catalog=catalog,patch_id=patch_id,diagnostic=diagnostic)
    end procedure catalog_extract

    subroutine publish_parameter_parts(kind,axis,lower,upper,created,error,split,catalog,patch_id,diagnostic)
        type(debug), optional, intent(out) :: diagnostic
        integer,intent(in) :: kind,axis
        real(c_double),intent(in) :: lower,upper
        integer,intent(out) :: created
        character(:),allocatable,intent(out) :: error
        logical,intent(in) :: split
        type(studio_patch_catalog), intent(inout) :: catalog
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
        if(.not.resolve_patch_snapshot(kind,source,patch_id,catalog))return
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
        count=catalog%patch_count(kind)
        variant=count+1
        allocate(resized(variant))
        if(allocated(catalog%catalogs(kind)%entries))resized(:count)=catalog%catalogs(kind)%entries
        right%patch_id=variant
        right%name=available_patch_name(source%name//suffix,resized(:0),catalog)
        call advance_patch_revision(right)
        resized(variant)=right
        edit%kind=kind
        edit%axis=axis
        edit%created_patch_id=variant
        edit%previous_selection=catalog%selection(kind)
        if(split)then
            call advance_patch_revision(left)
            resized(source%patch_id)=left
            call record_undo(edit,catalog,error,source)
        else
            call record_undo(edit,catalog,error)
        end if
        if(len(error)>0)return
        call move_alloc(resized,catalog%catalogs(kind)%entries)
        catalog%selection(kind)=variant
        created=variant
        error=''
    end subroutine publish_parameter_parts

    module procedure catalog_reverse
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
    end procedure catalog_reverse

    logical function publish_edit(candidate,operation,axis,catalog,error) result(published)
        type(patch_entry), intent(in) :: candidate
        character(*), intent(in) :: operation
        integer, intent(in) :: axis
        type(studio_patch_catalog), intent(inout) :: catalog
        character(:), allocatable, intent(inout) :: error
        type(patch_entry) :: previous
        integer :: kind,variant

        published=can_sample_patch(candidate)
        if (.not.published) return

        kind=candidate%dimension
        variant=candidate%patch_id
        published=read_catalog_patch(kind,variant,previous,catalog)
        if (.not.published) return
        call store_patch_template(previous,catalog)
        call record_undo(patch_edit(kind=kind,axis=axis,operation=operation),catalog,error,previous)
        published=len(error)==0
        if(.not.published)return
        catalog%catalogs(kind)%entries(variant)=candidate
        call advance_patch_revision(catalog%catalogs(kind)%entries(variant))
    end function publish_edit

end submodule forcad_studio_patch_edits
