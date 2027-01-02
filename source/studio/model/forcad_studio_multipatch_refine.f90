module forcad_studio_multipatch_refine
    use fordebug, only: debug
    use, intrinsic :: iso_c_binding, only: c_double
    use, intrinsic :: iso_fortran_env, only: int64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use forcad_core, only: splines, rk
    use forcad_studio_document, only: studio_document_t
    use forcad_studio_multipatch_tools, only: joined_patch_assembly
    use forcad_studio_core_transforms, only: studio_native_patch
    use forcad_studio_core_assembly, only: multipatch_join_directions
    use forcad_studio_multipatch, only: multipatch_draft,multipatch_result,inspect_multipatch
    use forcad_studio_patch_groups, only: count_multipatches,commit_multipatch_patch_edits,validate_multipatch_patch_edits
    implicit none(type, external)
    private

    public :: edit_document_knots,move_document_knots,edit_document_degree,plan_document_degree
    public :: commit_multipatch_refinement,multipatch_refinement_bounds,plan_multipatch_refinement

    type, public :: multipatch_refinement_row_t
        integer :: member=0,axis=0
        real(c_double) :: knot=0.0_c_double
    end type multipatch_refinement_row_t

    type, public :: multipatch_refinement_plan_t
        integer :: kind=0,assembly=0,steps=0
        logical :: inserting=.false.
        type(multipatch_refinement_row_t), allocatable :: rows(:)
    end type multipatch_refinement_plan_t

    type :: degree_edit
        integer :: group=0,accepted=0
        real(rk) :: bound=0.0_rk
        integer, allocatable :: targets(:)
        type(studio_native_patch), allocatable :: candidates(:)
    end type

contains

    ! Approval checks a private candidate. Execution always stages from the current revision.
    subroutine plan_document_degree(document,kind,id,axis,op,steps,parts,tolerance,accepted,bound,members,error,diagnostic)
        type(studio_document_t), intent(in) :: document
        integer, intent(in) :: kind,id,axis,steps,parts
        character(*), intent(in) :: op
        real(c_double), intent(in) :: tolerance
        real(c_double), intent(out) :: bound
        integer, intent(out) :: accepted,members
        character(:), allocatable, intent(out) :: error
        type(debug), intent(out) :: diagnostic
        type(degree_edit) :: edit
        type(debug) :: issue

        members=0
        accepted=0
        bound=0
        call stage_degree_edit(document,kind,id,axis,op,steps,parts,tolerance,edit,error,diagnostic)
        if (len(error)>0.or..not.allocated(edit%targets)) return
        if (edit%group>0) then
            call validate_multipatch_patch_edits(document%multipatches,edit%group,kind,edit%targets,edit%candidates, &
                document%patches,error,diagnostic=issue)
            if (len(error)>0) then
                diagnostic=issue
                return
            end if
        end if
        members=size(edit%targets)
        accepted=edit%accepted
        bound=real(edit%bound,c_double)
    end subroutine

    subroutine edit_document_degree(document,kind,id,axis,op,steps,parts,tolerance,accepted,bound,changed,error,diagnostic,mask)
        logical, optional, intent(in) :: mask(3)
        type(studio_document_t), intent(inout) :: document
        integer, intent(in) :: kind,id,axis,steps,parts
        character(*), intent(in) :: op
        real(c_double), intent(in) :: tolerance
        real(c_double), intent(out) :: bound
        integer, intent(out) :: accepted
        logical, intent(out) :: changed
        character(:), allocatable, intent(out) :: error
        type(debug), intent(out) :: diagnostic
        type(degree_edit) :: edit
        type(debug) :: issue
        character(:), allocatable :: operation

        changed=.false.
        accepted=0
        bound=0
        call stage_degree_edit(document,kind,id,axis,op,steps,parts,tolerance,edit,error,diagnostic,mask)
        if (len(error)>0.or..not.allocated(edit%targets)) return
        select case(op)
        case('reduce_degree')
            operation='degree reduction'
        case('elevate_degree')
            operation='degree elevation'
        case default
            operation='refinement'
        end select
        if (edit%group>0) then
            call commit_multipatch_patch_edits(document%multipatches,edit%group,kind,edit%targets,edit%candidates, &
                operation,document%patches,changed,error,preserve_mesh=op/='reduce_degree',diagnostic=issue)
            if (.not.issue%ok) diagnostic=issue
        else
            call document%patches%commit_edits(kind,edit%targets,edit%candidates,0,changed,error,operation, &
                preserve_mesh=op/='reduce_degree')
        end if
        if (.not.changed) return
        accepted=edit%accepted
        bound=real(edit%bound,c_double)
    end subroutine

    subroutine stage_degree_edit(document,kind,id,axis,op,steps,parts,tolerance,edit,error,diagnostic,mask)
        logical, optional, intent(in) :: mask(3)
        type(studio_document_t), intent(in) :: document
        integer, intent(in) :: kind,id,axis,steps,parts
        character(*), intent(in) :: op
        real(c_double), intent(in) :: tolerance
        type(degree_edit), intent(out) :: edit
        character(:), allocatable, intent(out) :: error
        type(debug), intent(out) :: diagnostic
        type(multipatch_refinement_plan_t) :: plan
        real(rk), allocatable :: budget
        integer, allocatable :: divisions
        logical :: directions(3)

        error='Choose a parameter direction of the selected patch.'
        if (kind<1.or.kind>3.or.axis<0.or.axis>kind) return
        directions=[1,2,3]<=kind.and.(axis==0.or.[1,2,3]==axis)
        if (present(mask)) then
            if (.not.any(mask).or.any(mask.and..not.directions)) return
            directions=mask
        else if (axis==0.and.op/='refine') then
            return
        end if
        error='Use a nonnegative degree change and at least one span division.'
        if (steps<0.or.parts<1) return
        if (op=='reduce_degree') then
            error='Use a finite nonnegative degree reduction tolerance.'
            if (.not.ieee_is_finite(tolerance)) return
            if (tolerance<0) return
        end if
        error=''
        if (op=='refine') divisions=parts
        if (op=='reduce_degree') budget=real(tolerance,rk)
        if (steps==0.and.parts==1) return
        edit%group=joined_patch_assembly(document,kind,id)
        if (edit%group>0.and.op/='reduce_degree') then
            call stage_multipatch_refinement(document,edit%group,id,axis,steps,plan,edit%targets,edit%candidates,error, &
                diagnostic=diagnostic,divisions=divisions,mask=mask)
            if (len(error)==0) edit%accepted=steps
            return
        end if
        allocate(edit%candidates(1))
        call document%patches%stage_refinement(kind,id,directions,steps,edit%candidates(1),error, &
            mapped=directions,diagnostic=diagnostic,divisions=divisions,tolerance=budget,accepted=edit%accepted,error_bound=edit%bound)
        if (allocated(edit%candidates(1)%geometry)) edit%targets=[id]
    end subroutine

    subroutine edit_document_knots(document,kind,id,axis,knot,count,remove,accepted,error,diagnostic,tolerance,error_bound)
        type(debug), optional, intent(out) :: diagnostic
        type(studio_document_t),intent(inout) :: document
        integer,intent(in) :: kind,id,axis,count
        real(rk),optional,intent(in) :: tolerance
        real(rk),optional,intent(out) :: error_bound
        real(c_double),intent(in) :: knot
        logical,intent(in) :: remove
        integer,intent(out) :: accepted
        character(:),allocatable,intent(out) :: error
        type(studio_native_patch) :: candidate(1)
        integer :: group
        logical :: changed

        if(present(error_bound))error_bound=0.0_rk
        group=joined_patch_assembly(document,kind,id)
        if(group==0)then
            call document%patches%commit_knot(kind,axis,knot,count,remove,accepted,error,id,diagnostic,tolerance,error_bound)
        else if(remove)then
            call document%patches%stage_knot(kind,axis,knot,count,.true.,accepted,candidate(1),error,id,diagnostic,tolerance,error_bound)
            if(accepted==0)return
            call commit_multipatch_patch_edits(document%multipatches,group,kind,[id],candidate,'knot removal',document%patches,changed,error,diagnostic=diagnostic)
            if(.not.changed)then
                accepted=0
                if(present(error_bound))error_bound=0.0_rk
            end if
        else
            call commit_multipatch_refinement(document,group,id,axis,count,error,changed,knot,diagnostic)
            accepted=merge(count,0,changed)
        end if
    end subroutine

    subroutine move_document_knots(document,kind,id,axis,knots,changed,error,diagnostic)
        type(debug), optional, intent(out) :: diagnostic
        type(studio_document_t),intent(inout) :: document
        integer,intent(in) :: kind,id,axis
        real(c_double),intent(in) :: knots(:)
        logical,intent(out) :: changed
        character(:),allocatable,intent(out) :: error
        type(studio_native_patch) :: candidate(1)
        integer :: group

        group=joined_patch_assembly(document,kind,id)
        if(group==0)then
            call document%patches%commit_knot_values(kind,axis,knots,changed,error,id,diagnostic)
        else
            changed=.false.
            call document%patches%stage_knot_values(kind,axis,knots,candidate(1),error,id,diagnostic)
            if(.not.allocated(candidate(1)%geometry))return
            call commit_multipatch_patch_edits(document%multipatches,group,kind,[id],candidate,'knot value edit',document%patches,changed,error,diagnostic=diagnostic)
        end if
    end subroutine

    logical function multipatch_refinement_bounds(document,assembly,member,axis,bounds) result(valid)
        type(studio_document_t), intent(in) :: document
        integer, intent(in) :: assembly,member,axis
        real(c_double), intent(out) :: bounds(2)
        real(rk) :: ranges(2,3)

        valid=.false.
        bounds=0.0_c_double
        if(assembly<1.or.assembly>count_multipatches(document%multipatches))return
        associate(definition=>document%multipatches%groups(assembly)%definition)
            if(axis<1.or.axis>definition%kind)return
            if(.not.any(definition%members==member))return
            if(.not.document%patches%read_bounds(definition%kind,member,ranges))return
        end associate
        bounds=real(ranges(:,axis),c_double)
        valid=all(ieee_is_finite(bounds)).and.bounds(1)<bounds(2)
    end function multipatch_refinement_bounds

    subroutine plan_multipatch_refinement(document,assembly,member,axis,steps,plan,error,knot,diagnostic)
        type(debug), optional, intent(out) :: diagnostic
        type(studio_document_t), intent(in) :: document
        integer, intent(in) :: assembly,member,axis,steps
        type(multipatch_refinement_plan_t), intent(out) :: plan
        character(:), allocatable, intent(out) :: error
        real(c_double), intent(in), optional :: knot
        type(multipatch_refinement_plan_t) :: staged
        type(studio_native_patch), allocatable :: candidates(:)
        integer, allocatable :: targets(:)

        call stage_multipatch_refinement(document,assembly,member,axis,steps,staged,targets,candidates,error,knot,diagnostic)
        if(len(error)>0)return
        call validate_multipatch_patch_edits(document%multipatches,assembly,staged%kind,targets,candidates,document%patches,error,diagnostic=diagnostic)
        if(len(error)==0)plan=staged
    end subroutine plan_multipatch_refinement

    subroutine commit_multipatch_refinement(document,assembly,member,axis,steps,error,changed,knot,diagnostic)
        type(debug), optional, intent(out) :: diagnostic
        type(studio_document_t), intent(inout) :: document
        integer, intent(in) :: assembly,member,axis,steps
        character(:), allocatable, intent(out) :: error
        logical, intent(out) :: changed
        real(c_double), intent(in), optional :: knot
        type(multipatch_refinement_plan_t) :: plan
        type(studio_native_patch), allocatable :: candidates(:)
        integer, allocatable :: targets(:)

        changed=.false.
        call stage_multipatch_refinement(document,assembly,member,axis,steps,plan,targets,candidates,error,knot,diagnostic)
        if(len(error)>0)return
        call commit_multipatch_patch_edits(document%multipatches,assembly,plan%kind,targets,candidates, &
            trim(merge('multipatch knot insertion  ','multipatch degree elevation',plan%inserting)), &
            document%patches,changed,error,preserve_mesh=.true.,diagnostic=diagnostic)
    end subroutine commit_multipatch_refinement

    subroutine stage_multipatch_refinement(document,assembly,member,axis,steps,plan,targets,candidates,error,knot,diagnostic,divisions,mask)
        logical, optional, intent(in) :: mask(3)
        integer, optional, intent(in) :: divisions
        type(debug), optional, intent(out) :: diagnostic
        type(studio_document_t), intent(in) :: document
        integer, intent(in) :: assembly,member,axis,steps
        type(multipatch_refinement_plan_t), intent(out) :: plan
        integer, allocatable, intent(out) :: targets(:)
        type(studio_native_patch), allocatable, intent(out) :: candidates(:)
        character(:), allocatable, intent(out) :: error
        real(c_double), intent(in), optional :: knot
        type(debug) :: issue
        integer, allocatable :: orientations(:,:)
        integer :: kind,i,j,first,index,row
        real(rk) :: fraction,value,bounds(2,3),mapped_fraction,knot_values(3)
        logical :: directions(3),mapped(3),check_orientation

        error='Select a multipatch member and one of its parameter directions.'
        if(assembly<1.or.assembly>count_multipatches(document%multipatches))return
        associate(definition=>document%multipatches%groups(assembly)%definition)
            kind=definition%kind
            if(axis<0.or.axis>kind.or..not.allocated(definition%members))return
            if(axis==0.and..not.present(divisions).and..not.present(mask))return
            first=findloc(definition%members,member,dim=1)
            if(first<1)return
        end associate
        error='Enter a positive refinement count.'
        if(steps<1.and..not.present(divisions))return
        error='Validate the multipatch and resolve its interfaces before refining it.'
        if(.not.current_multipatch_valid(document,assembly))return

        value=0.0_rk
        fraction=0.5_rk
        if(present(knot))then
            error='ForCAD could not read the parameter interval.'
            if(.not.document%patches%read_bounds(kind,member,bounds))return
            value=real(knot,rk)
            call splines%check_interior_parameter(value,bounds(1,axis),bounds(2,axis),'insert_knots',issue)
            if(.not.issue%ok)then
                error=trim(issue%get_message())
                if(present(diagnostic))diagnostic=issue
                return
            end if
            error='The normalized knot cannot be represented inside this interval.'
            fraction=splines%interval_ratio(bounds(1,axis),value,bounds(1,axis),bounds(2,axis))
            if(fraction<=0.0_rk.or.fraction>=1.0_rk)return
        end if
        check_orientation=present(knot).and.fraction/=0.5_rk
        plan%assembly=assembly
        plan%kind=kind
        plan%steps=steps
        plan%inserting=present(knot)

        associate(definition=>document%multipatches%groups(assembly)%definition)
            if(.not.refinement_directions(definition,first,axis,check_orientation,orientations,error,mask))return
            targets=pack(definition%members,any(orientations/=0,dim=1))
            allocate(candidates(size(targets)),plan%rows(count(orientations/=0)))
            index=0
            row=0
            do i=1,size(definition%members)
                directions=orientations(:,i)/=0
                if(.not.any(directions))cycle
                index=index+1
                knot_values=0.0_rk
                if(plan%inserting)then
                    error='Could not read the parameter interval of '//document%patches%patch_name(kind,targets(index))//'.'
                    if(.not.document%patches%read_bounds(kind,targets(index),bounds))return
                    mapped=directions
                    do j=1,kind
                        if(.not.directions(j))cycle
                        mapped_fraction=merge(fraction,1.0_rk-fraction,orientations(j,i)>0)
                        knot_values(j)=(1.0_rk-mapped_fraction)*bounds(1,j)+mapped_fraction*bounds(2,j)
                    end do
                    if(i==first)then
                        knot_values(axis)=value
                        mapped(axis)=.false.
                    end if
                    call document%patches%stage_refinement(kind,targets(index),directions,steps, &
                        candidates(index),error,knot_values,mapped,diagnostic)
                else
                    call document%patches%stage_refinement(kind,targets(index),directions,steps, &
                        candidates(index),error,mapped=directions,diagnostic=diagnostic,divisions=divisions)
                end if
                if(len(error)>0)then
                    error=document%patches%patch_name(kind,targets(index))//' · '//error
                    return
                end if
                do j=1,kind
                    if(.not.directions(j))cycle
                    row=row+1
                    plan%rows(row)=multipatch_refinement_row_t(targets(index),j,real(knot_values(j),c_double))
                end do
            end do
        end associate
    end subroutine stage_multipatch_refinement

    logical function current_multipatch_valid(document,assembly) result(valid)
        type(studio_document_t), intent(in) :: document
        integer, intent(in) :: assembly
        type(multipatch_result) :: checked
        integer(int64), allocatable :: revisions(:)
        integer :: i

        associate(group=>document%multipatches%groups(assembly),definition=>document%multipatches%groups(assembly)%definition)
            if(allocated(group%revisions))then
                revisions=[(document%patches%patch_revision(definition%kind,definition%members(i)), &
                    i=1,size(definition%members))]
                if(size(group%revisions)==size(revisions))then
                    if(all(group%revisions==revisions))then
                        valid=group%validation%valid
                        return
                    end if
                end if
            end if
            call inspect_multipatch(definition,checked,catalog=document%patches)
            valid=checked%valid
        end associate
    end function current_multipatch_valid

    logical function refinement_directions(definition,member,axis,check_orientation,directions,error,mask) result(valid)
        logical, optional, intent(in) :: mask(3)
        type(multipatch_draft), intent(in) :: definition
        integer, intent(in) :: member,axis
        logical, intent(in) :: check_orientation
        integer, allocatable, intent(out) :: directions(:,:)
        character(:), allocatable, intent(out) :: error
        integer, allocatable :: endpoints(:,:),orientation(:)
        integer :: join,a,b,i,n,left_axes(3),right_axes(3),left,right,left_sign,right_sign,reflection
        logical :: expanded

        valid=.false.
        error='An interface does not identify valid member directions.'
        allocate(directions(3,size(definition%members)),source=0)
        if (present(mask)) then
            directions(:,member)=merge(1,0,mask)
        else if (axis==0) then
            directions(:definition%kind,member)=1
        else
            directions(axis,member)=1
        end if
        if(allocated(definition%joins).and.definition%kind>1)then
            allocate(endpoints(2,(definition%kind-1)*size(definition%joins)))
            allocate(orientation(size(endpoints,dim=2)))
            n=0
            do join=1,size(definition%joins)
                associate(seam=>definition%joins(join))
                    if(seam%continuity<0)cycle
                    a=findloc(definition%members,seam%patch_a,dim=1)
                    b=findloc(definition%members,seam%patch_b,dim=1)
                    if(min(a,b)<1)return
                    call multipatch_join_directions(definition%kind,seam,left_axes,right_axes)
                    do i=1,definition%kind-1
                        left=left_axes(i)
                        right=abs(right_axes(i))
                        if(min(left,right)<1.or.max(left,right)>definition%kind)return
                        n=n+1
                        endpoints(:,n)=[3*(a-1)+left,3*(b-1)+right]
                        orientation(n)=sign(1,right_axes(i))
                    end do
                end associate
            end do
            error='This knot maps to both orientations around a closed chain of joins. Use the midpoint or separate the joins.'
            do
                expanded=.false.
                do join=1,n
                    left=endpoints(1,join)
                    right=endpoints(2,join)
                    reflection=orientation(join)
                    left_sign=direction_at(left)
                    right_sign=direction_at(right)
                    if(left_sign==0.and.right_sign==0)cycle
                    if(left_sign==0)then
                        call set_direction(left,reflection*right_sign)
                        expanded=.true.
                    else if(right_sign==0)then
                        call set_direction(right,reflection*left_sign)
                        expanded=.true.
                    else if(check_orientation.and.left_sign/=reflection*right_sign)then
                        return
                    end if
                end do
                if(.not.expanded)exit
            end do
        end if
        valid=.true.
        error=''
    contains
        integer function direction_at(node) result(value)
            integer, intent(in) :: node

            value=directions(mod(node-1,3)+1,(node-1)/3+1)
        end function direction_at

        subroutine set_direction(node,value)
            integer, intent(in) :: node,value

            directions(mod(node-1,3)+1,(node-1)/3+1)=value
        end subroutine set_direction
    end function refinement_directions

end module forcad_studio_multipatch_refine
