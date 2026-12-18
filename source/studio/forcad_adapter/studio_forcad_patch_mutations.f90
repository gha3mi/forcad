module studio_forcad_patch_mutations
    use fordebug, only: debug,debug_error
    use forcad, only: rk, nurbs_curve, nurbs_surface, nurbs_volume
    implicit none(type, external)
    private

    public :: replace_native_controls, replace_native_knot_values, edit_native_knots, insert_native_knots, edit_native_degree
    public :: reparameterize_patch, reverse_patch, translate_patch

contains

    ! Only a private candidate is edited. Publish it after both core calls succeed.
    logical function replace_native_controls(geometry,points,weights,points_changed,weights_changed,diagnostic,changed) result(valid)
        class(*), intent(inout) :: geometry
        real(rk), intent(in), contiguous :: points(:,:),weights(:)
        logical, intent(in) :: points_changed,weights_changed
        type(debug), optional, intent(out) :: diagnostic
        logical, optional, intent(out) :: changed
        type(debug) :: issue
        logical :: moved,reweighted

        moved=.false.
        reweighted=.false.
        select type (geometry)
        type is(nurbs_curve)
            if (points_changed) call geometry%modify_Xc(Xc=points,changed=moved)
            if (weights_changed) call geometry%modify_Wc(Wc=weights,changed=reweighted)
            issue=geometry%err
        type is(nurbs_surface)
            if (points_changed) call geometry%modify_Xc(Xc=points,changed=moved)
            if (weights_changed) call geometry%modify_Wc(Wc=weights,changed=reweighted)
            issue=geometry%err
        type is(nurbs_volume)
            if (points_changed) call geometry%modify_Xc(Xc=points,changed=moved)
            if (weights_changed) call geometry%modify_Wc(Wc=weights,changed=reweighted)
            issue=geometry%err
        class default
            call issue%set(code=2015,category='workspace',location='edit_controls', &
                message='The selected object has no editable control net.', &
                suggestion='Select a curve, surface or volume.',severity=debug_error)
        end select
        valid=.not.issue%has_error()
        if (present(changed)) changed=valid.and.(moved.or.reweighted)
        if (present(diagnostic)) diagnostic=issue
    end function replace_native_controls

    logical function replace_native_knot_values(geometry,axis,knots,changed,diagnostic) result(valid)
        class(*), intent(inout) :: geometry
        integer, intent(in) :: axis
        real(rk), intent(in) :: knots(:)
        logical, intent(out) :: changed
        type(debug), optional, intent(out) :: diagnostic
        type(debug) :: issue

        changed=.false.
        select type (geometry)
        type is(nurbs_curve)
            call geometry%modify_knots(knots,changed)
            issue=geometry%err
        type is(nurbs_surface)
            call geometry%modify_knots(axis,knots,changed)
            issue=geometry%err
        type is(nurbs_volume)
            call geometry%modify_knots(axis,knots,changed)
            issue=geometry%err
        class default
            valid=.false.
            return
        end select
        valid=issue%ok
        if (present(diagnostic)) diagnostic=issue
    end function replace_native_knot_values

    logical function edit_native_knots(geometry,axis,value,repeats,remove,applied,diagnostic) result(valid)
        type(debug), optional, intent(out) :: diagnostic
        class(*), intent(inout) :: geometry
        integer, intent(in) :: axis,repeats
        real(rk), intent(in) :: value
        logical, intent(in) :: remove
        integer, intent(out) :: applied
        integer, allocatable :: removed(:)

        valid=.false.
        applied=0
        if (.not.remove) then
            valid=insert_native_knots(geometry,axis,[value],[repeats],diagnostic)
            if (valid) applied=repeats
            return
        end if
        select type (geometry)
        type is(nurbs_curve)
            call geometry%remove_knots(Xth=[value],r=[repeats],removed=removed)
            if (present(diagnostic)) diagnostic=geometry%err
            valid=geometry%err%ok
        type is(nurbs_surface)
            call geometry%remove_knots(dir=axis,Xth=[value],r=[repeats],removed=removed)
            if (present(diagnostic)) diagnostic=geometry%err
            valid=geometry%err%ok
        type is(nurbs_volume)
            call geometry%remove_knots(dir=axis,Xth=[value],r=[repeats],removed=removed)
            if (present(diagnostic)) diagnostic=geometry%err
            valid=geometry%err%ok
        end select
        if (.not.valid) return
        valid=allocated(removed)
        if (.not.valid) return
        valid=size(removed)==1
        if (valid) applied=removed(1)
    end function edit_native_knots

    logical function insert_native_knots(geometry,axis,values,repeats,diagnostic) result(valid)
        type(debug), optional, intent(out) :: diagnostic
        class(*), intent(inout) :: geometry
        integer, intent(in) :: axis
        real(rk), contiguous, intent(in) :: values(:)
        integer, contiguous, intent(in) :: repeats(:)

        valid=.false.
        select type (geometry)
        type is(nurbs_curve)
            call geometry%insert_knots(Xth=values,r=repeats)
            if (present(diagnostic)) diagnostic=geometry%err
            valid=geometry%err%ok
        type is(nurbs_surface)
            call geometry%insert_knots(dir=axis,Xth=values,r=repeats)
            if (present(diagnostic)) diagnostic=geometry%err
            valid=geometry%err%ok
        type is(nurbs_volume)
            call geometry%insert_knots(dir=axis,Xth=values,r=repeats)
            if (present(diagnostic)) diagnostic=geometry%err
            valid=geometry%err%ok
        end select
    end function insert_native_knots

    subroutine edit_native_degree(geometry,axis,steps,applied,bound,issue,divisions,tolerance)
        class(*), intent(inout) :: geometry
        integer, intent(in) :: axis,steps
        integer, intent(out) :: applied
        real(rk), intent(out) :: bound
        type(debug), intent(out) :: issue
        integer, optional, intent(in) :: divisions
        real(rk), optional, intent(in) :: tolerance

        applied=steps
        bound=0.0_rk
        select type (geometry)
        type is(nurbs_curve)
            if (present(tolerance)) then
                call geometry%reduce_degree(steps,tolerance,applied,bound,issue)
            else
                if (present(divisions)) then
                    call geometry%refine(divisions,steps)
                else
                    call geometry%elevate_degree(steps)
                end if
                issue=geometry%err
            end if
        type is(nurbs_surface)
            if (present(tolerance)) then
                call geometry%reduce_degree(axis,steps,tolerance,applied,bound,issue)
            else
                if (present(divisions)) then
                    call geometry%refine(axis,divisions,steps)
                else
                    call geometry%elevate_degree(axis,steps)
                end if
                issue=geometry%err
            end if
        type is(nurbs_volume)
            if (present(tolerance)) then
                call geometry%reduce_degree(axis,steps,tolerance,applied,bound,issue)
            else
                if (present(divisions)) then
                    call geometry%refine(axis,divisions,steps)
                else
                    call geometry%elevate_degree(axis,steps)
                end if
                issue=geometry%err
            end if
        class default
            call issue%set(code=2016,category='workspace',location='refine',severity=debug_error, &
                message='The selected object has no editable spline.',suggestion='Select a curve, surface or volume.')
        end select
        if (issue%has_error()) applied=0
    end subroutine edit_native_degree

    subroutine reparameterize_patch(geometry,axis,lower,upper,diagnostic)
        type(debug), optional, intent(out) :: diagnostic
        class(*), intent(inout) :: geometry
        integer, intent(in) :: axis
        real(rk), intent(in) :: lower,upper

        select type (geometry)
        type is(nurbs_curve)
            geometry=geometry%reparameterize(a=lower,b=upper)
            if (present(diagnostic)) diagnostic=geometry%err
        type is(nurbs_surface)
            geometry=geometry%reparameterize(dir=axis,a=lower,b=upper)
            if (present(diagnostic)) diagnostic=geometry%err
        type is(nurbs_volume)
            geometry=geometry%reparameterize(dir=axis,a=lower,b=upper)
            if (present(diagnostic)) diagnostic=geometry%err
        end select
    end subroutine reparameterize_patch

    subroutine reverse_patch(geometry,axis)
        class(*), intent(inout) :: geometry
        integer, intent(in) :: axis

        select type(geometry)
        type is(nurbs_curve)
            geometry=geometry%reverse()
        type is(nurbs_surface)
            geometry=geometry%reverse(axis)
        type is(nurbs_volume)
            geometry=geometry%reverse(axis)
        end select
    end subroutine reverse_patch

    subroutine translate_patch(geometry,translation)
        class(*), intent(inout) :: geometry
        real(rk), intent(in) :: translation(3)

        select type(geometry)
        type is(nurbs_curve)
            call geometry%translate_Xc(translation)
        type is(nurbs_surface)
            call geometry%translate_Xc(translation)
        type is(nurbs_volume)
            call geometry%translate_Xc(translation)
        end select
    end subroutine translate_patch
end module studio_forcad_patch_mutations
