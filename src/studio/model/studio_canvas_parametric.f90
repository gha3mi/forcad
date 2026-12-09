! Exact edits for the on-canvas NURBS workbench. No new geometry algorithms.
module studio_canvas_parametric
    use, intrinsic :: iso_c_binding, only: c_double
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use forcad, only: rk
    use studio_document, only: studio_document_t
    use studio_forcad_evaluation, only: evaluate_patch
    use studio_forcad, only: studio_native_patch,replace_native_knot_values
    use studio_forcad_patch_data, only: native_knot_axis,describe_patch,sample_display_grid
    use studio_forcad_parameter_parts, only: extract_native_slice
    use studio_selection, only: selection_target_t,selection_patch,pick_face
    use studio_single_patch, only: read_single_patch_bounds,read_patch_inspection,patch_inspection, &
        commit_single_patch_knot,commit_single_patch_degree,copy_single_patch_geometry
    use studio_multipatch_collection, only: count_multipatches,multipatch_contains,commit_multipatch_patch_edits
    use studio_multipatch_refinement, only: commit_multipatch_refinement,commit_multipatch_knot_removal, &
        commit_multipatch_degree_reduction
    use studio_geometry_operations, only: commit_patch_range
    implicit none(type,external)
    private
    public :: canvas_native_parameter,nearest_editable_knot,commit_canvas_parametric
    public :: canvas_insert,canvas_remove,canvas_elevate,canvas_reduce,canvas_split,sample_canvas_section
    public :: canvas_knot_handle,stage_canvas_knot_move,commit_canvas_knot_move

    integer,parameter :: canvas_insert=1,canvas_remove=2,canvas_elevate=3,canvas_split=4,canvas_reduce=5

contains

    logical function canvas_native_parameter(document,target,axis,fraction,value) result(valid)
        type(studio_document_t),intent(in) :: document
        type(selection_target_t),intent(in) :: target
        integer,intent(in) :: axis
        real(c_double),intent(in) :: fraction
        real(c_double),intent(out) :: value
        real(rk) :: bounds(2,3)

        valid=.false.
        value=0.0_c_double
        if(target%category/=selection_patch.or.axis<1.or.axis>target%rank.or.target%rank>3)return
        if(.not.ieee_is_finite(fraction).or.fraction<0.0_c_double.or.fraction>1.0_c_double)return
        if(.not.read_single_patch_bounds(target%rank,target%id,document%patches,bounds))return
        value=(1.0_c_double-fraction)*real(bounds(1,axis),c_double)+fraction*real(bounds(2,axis),c_double)
        valid=ieee_is_finite(value)
    end function canvas_native_parameter

    logical function nearest_editable_knot(document,target,axis,parameter,value) result(valid)
        type(studio_document_t),intent(in) :: document
        type(selection_target_t),intent(in) :: target
        integer,intent(in) :: axis
        real(c_double),intent(in) :: parameter
        real(c_double),intent(out) :: value
        type(patch_inspection) :: data
        integer :: i
        real(c_double) :: best,trial,knot

        valid=.false.
        value=0.0_c_double
        if(target%category/=selection_patch.or.axis<1.or.axis>target%rank.or.target%rank>3)return
        call read_patch_inspection(target%rank,target%id,document%patches,data,0,huge(1),0,0)
        if(.not.data%valid.or..not.allocated(data%axes(axis)%knots))return
        best=huge(1.0_c_double)
        do i=1,size(data%axes(axis)%knots)
            knot=data%axes(axis)%knots(i)
            if(knot<=data%bounds(1,axis).or.knot>=data%bounds(2,axis))cycle
            trial=abs(knot-parameter)
            if(trial>=best)cycle
            best=trial
            value=knot
            valid=.true.
        end do
    end function nearest_editable_knot

    ! At most 102 world-space samples. This is presentation only; Apply still uses exact Core geometry.
    subroutine sample_canvas_section(document,target,axis,fraction,guide,candidate)
        type(studio_document_t),intent(in) :: document
        type(selection_target_t),intent(in) :: target
        integer,intent(in) :: axis
        real(c_double),intent(in) :: fraction
        real(c_double),allocatable,intent(out) :: guide(:,:,:)
        integer,parameter :: steps=17
        class(*),allocatable :: source,section
        type(studio_native_patch),intent(in),optional :: candidate
        type(native_knot_axis) :: axes(3)
        integer :: degrees(3),counts(3),rank,i
        real(c_double) :: native
        real(rk) :: bounds(2,3)
        real(rk),allocatable :: point(:),grid(:,:),cross(:,:)
        character(:),allocatable :: error

        if(.not.canvas_native_parameter(document,target,axis,fraction,native))return
        if(present(candidate))then
            if(allocated(candidate%geometry))allocate(source,source=candidate%geometry)
        else
            call copy_single_patch_geometry(target%rank,target%id,source,document%patches)
        end if
        if(.not.allocated(source))return
        if(target%rank==1)then
            point=evaluate_patch(source,[real(native,rk),0.0_rk,0.0_rk],[0,0,0])
            if(.not.allocated(point))return
            if(size(point)<1.or.size(point)>3.or..not.all(ieee_is_finite(point)))return
            allocate(guide(3,1,1),source=0.0_c_double)
            guide(:size(point),1,1)=real(point,c_double)
            return
        end if

        call extract_native_slice(source,axis,real(native,rk),section,error)
        if(len(error)>0.or..not.allocated(section))return
        rank=target%rank-1
        bounds=0.0_rk
        degrees=0
        counts=0
        if(.not.describe_patch(section,rank,degrees,counts,axes,bounds))return
        if(rank==1)then
            if(.not.sample_display_grid(section,[steps,1,1],bounds,1,grid))return
            allocate(guide(3,steps,1))
            guide(:,:,1)=real(grid,c_double)
            return
        end if

        if(.not.sample_display_grid(section,[steps,3,1],bounds,1,grid))return
        if(.not.sample_display_grid(section,[3,steps,1],bounds,1,cross))return
        allocate(guide(3,steps,6))
        do i=1,3
            guide(:,:,i)=real(grid(:,1+(i-1)*steps:i*steps),c_double)
            guide(:,:,i+3)=real(cross(:,i:3*steps:3),c_double)
        end do
    end subroutine sample_canvas_section

    subroutine canvas_knot_handle(document,target,axis,fraction,at,direction,neighbors,bounds,valid,parameters)
        type(studio_document_t),intent(in) :: document
        type(selection_target_t),intent(in) :: target
        integer,intent(in) :: axis
        real(c_double),intent(in) :: fraction
        real(c_double),intent(out) :: at(3),direction(3),neighbors(3),bounds(2)
        logical,intent(out) :: valid
        real(c_double),optional,intent(in) :: parameters(3)
        class(*),allocatable :: native
        type(native_knot_axis) :: axes(3)
        real(rk) :: range(2,3),t(3),value
        real(rk),allocatable :: data(:),derivative(:)
        real(c_double) :: desired,chosen
        integer :: degree(3),counts(3),order(3),normal

        valid=.false.
        if(target%category/=selection_patch.or.axis<1.or.axis>target%rank.or.target%rank>3)return
        if(present(parameters))then
            chosen=parameters(axis)
        else
            if(.not.canvas_native_parameter(document,target,axis,fraction,desired))return
            if(.not.nearest_editable_knot(document,target,axis,desired,chosen))return
        end if
        call copy_single_patch_geometry(target%rank,target%id,native,document%patches)
        if(.not.allocated(native))return
        degree=0
        counts=0
        range=0.0_rk
        if(.not.describe_patch(native,target%rank,degree,counts,axes,range))return
        value=real(chosen,rk)
        if(value<=range(1,axis).or.value>=range(2,axis))return
        bounds=real(range(:,axis),c_double)
        associate(k=>axes(axis)%knots)
            if(.not.any(k==value))return
            neighbors=[real(max(range(1,axis),maxval(k,mask=k<value)),c_double),chosen, &
                real(min(range(2,axis),minval(k,mask=k>value)),c_double)]
        end associate
        t=0.5_rk*(range(1,:)+range(2,:))
        t(axis)=value
        if(present(parameters))then
            t(:target%rank)=max(range(1,:target%rank),min(range(2,:target%rank),real(parameters(:target%rank),rk)))
        else if(target%rank==3)then
            normal=mod(axis,3)+1
            if(target%feature==pick_face.and.target%item>0)then
                if((target%item+1)/2/=axis)normal=(target%item+1)/2
            end if
            t(normal)=range(1,normal)
            if(target%feature==pick_face.and.(target%item+1)/2==normal)then
                t(normal)=range(1+mod(target%item+1,2),normal)
            end if
        end if
        order=0
        data=evaluate_patch(native,t,order)
        order(axis)=1
        derivative=evaluate_patch(native,t,order)
        if(size(data)/=3.or.size(derivative)/=3)return
        if(.not.all(ieee_is_finite([data,derivative])))return
        at=real(data,c_double)
        direction=real(derivative,c_double)
        valid=neighbors(1)<neighbors(2).and.neighbors(2)<neighbors(3)
    end subroutine canvas_knot_handle

    subroutine stage_canvas_knot_move(document,target,axis,old,new,candidate,error)
        type(studio_document_t),intent(in) :: document
        type(selection_target_t),intent(in) :: target
        integer,intent(in) :: axis
        real(c_double),intent(in) :: old,new
        type(studio_native_patch),intent(out) :: candidate
        character(:),allocatable,intent(out) :: error
        type(native_knot_axis) :: axes(3)
        integer :: degree(3),counts(3)
        real(rk) :: bounds(2,3),value,replacement

        error='Choose an editable interior knot on the selected shape.'
        if(target%category/=selection_patch.or.axis<1.or.axis>target%rank.or.target%rank>3)return
        if(.not.all(ieee_is_finite([old,new])))return
        call copy_single_patch_geometry(target%rank,target%id,candidate%geometry,document%patches)
        if(.not.allocated(candidate%geometry))return
        degree=0
        counts=0
        bounds=0.0_rk
        if(.not.describe_patch(candidate%geometry,target%rank,degree,counts,axes,bounds))return
        value=real(old,rk)
        replacement=real(new,rk)
        if(value<=bounds(1,axis).or.value>=bounds(2,axis))return
        associate(k=>axes(axis)%knots)
            if(.not.any(k==value))return
            error='An interior knot must stay between its neighboring distinct knots.'
            if(replacement<=maxval(k,mask=k<value).or.replacement>=minval(k,mask=k>value))return
            where(k==value)k=replacement
        end associate
        error='ForCAD could not move that knot without invalidating the spline.'
        if(.not.replace_native_knot_values(candidate%geometry,axes,degree))return
        error=''
    end subroutine stage_canvas_knot_move

    subroutine commit_canvas_knot_move(document,target,axis,old,new,changed,error)
        type(studio_document_t),intent(inout) :: document
        type(selection_target_t),intent(in) :: target
        integer,intent(in) :: axis
        real(c_double),intent(in) :: old,new
        logical,intent(out) :: changed
        character(:),allocatable,intent(out) :: error
        type(studio_native_patch) :: candidate(1)

        changed=.false.
        error=''
        if(old==new)return
        call stage_canvas_knot_move(document,target,axis,old,new,candidate(1),error)
        if(len(error)>0)return
        call commit_multipatch_patch_edits(document%multipatches,0,target%rank,[target%id],candidate, &
            'move canvas knot',document%patches,changed,error)
    end subroutine commit_canvas_knot_move

    subroutine commit_canvas_parametric(document,target,axis,operation,fraction,created,assembly,changed,error,tolerance)
        type(studio_document_t),intent(inout) :: document
        type(selection_target_t),intent(in) :: target
        integer,intent(in) :: axis,operation
        real(c_double),intent(in) :: fraction
        integer,intent(out) :: created,assembly
        logical,intent(out) :: changed
        character(:),allocatable,intent(out) :: error
        real(c_double),intent(in),optional :: tolerance
        real(c_double) :: value,knot,error_bound,limit
        integer :: group,accepted

        changed=.false.
        created=0
        assembly=0
        error='Choose a live patch and a direction before editing its spline.'
        if(.not.canvas_native_parameter(document,target,axis,fraction,value))return
        do group=1,count_multipatches(document%multipatches)
            if(.not.multipatch_contains(document%multipatches,group,target%rank,target%id))cycle
            if(assembly/=0)then
                error='This patch belongs to more than one assembly. Choose its assembly context before refining it.'
                return
            end if
            assembly=group
        end do
        select case(operation)
        case(canvas_insert)
            if(assembly>0)then
                call commit_multipatch_refinement(document,assembly,target%id,axis,1,error,changed,knot=value)
            else
                call commit_single_patch_knot(target%rank,axis,value,1,.false.,accepted,error, &
                    catalog=document%patches,patch_id=target%id)
                changed=accepted>0
            end if
        case(canvas_remove)
            error='This direction has no interior knot to remove.'
            if(.not.nearest_editable_knot(document,target,axis,value,knot))return
            if(assembly>0)then
                call commit_multipatch_knot_removal(document,assembly,target%id,axis,1,knot,error,changed)
            else
                call commit_single_patch_knot(target%rank,axis,knot,1,.true.,accepted,error, &
                    catalog=document%patches,patch_id=target%id)
                changed=accepted>0
            end if
        case(canvas_elevate)
            if(assembly>0)then
                call commit_multipatch_refinement(document,assembly,target%id,axis,1,error,changed)
            else
                call commit_single_patch_degree(target%rank,axis,1,.false.,0.0_c_double,accepted,error_bound,error, &
                    catalog=document%patches,patch_id=target%id)
                changed=accepted>0
            end if
        case(canvas_reduce)
            limit=1.0e-10_c_double
            if(present(tolerance))limit=tolerance
            error='Enter a finite, nonnegative maximum shape error in model units.'
            if(.not.ieee_is_finite(limit).or.limit<0.0_c_double)return
            if(assembly>0)then
                call commit_multipatch_degree_reduction(document,assembly,target%id,axis,limit,changed,error)
            else
                call commit_single_patch_degree(target%rank,axis,1,.true.,limit,accepted,error_bound,error, &
                    catalog=document%patches,patch_id=target%id)
                changed=accepted>0
            end if
        case(canvas_split)
            call commit_patch_range(document,target%rank,target%id,axis,value,value,.true.,created,error)
            changed=created>0.and.len(error)==0
        case default
            error='Choose Insert knot, Remove knot, Elevate degree, Reduce degree or Split.'
            return
        end select
        if(len(error)==0.and..not.changed)error='ForCAD did not accept this edit. The original shape is unchanged.'
    end subroutine commit_canvas_parametric
end module studio_canvas_parametric
