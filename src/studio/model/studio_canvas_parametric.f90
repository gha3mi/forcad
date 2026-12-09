! Exact edits for the on-canvas NURBS workbench. No new geometry algorithms.
module studio_canvas_parametric
    use, intrinsic :: iso_c_binding, only: c_double
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use forcad, only: rk
    use studio_document, only: studio_document_t
    use studio_forcad_evaluation, only: evaluate_patch
    use studio_forcad_patch_data, only: native_knot_axis,describe_patch,sample_display_grid
    use studio_forcad_parameter_parts, only: extract_native_slice
    use studio_selection, only: selection_target_t,selection_patch
    use studio_single_patch, only: read_single_patch_bounds,read_patch_inspection,patch_inspection, &
        commit_single_patch_knot,commit_single_patch_degree,copy_single_patch_geometry
    use studio_multipatch_collection, only: count_multipatches,multipatch_contains
    use studio_multipatch_refinement, only: commit_multipatch_refinement,commit_multipatch_knot_removal, &
        commit_multipatch_degree_reduction
    use studio_geometry_operations, only: commit_patch_range
    implicit none(type,external)
    private
    public :: canvas_native_parameter,nearest_editable_knot,commit_canvas_parametric
    public :: canvas_insert,canvas_remove,canvas_elevate,canvas_reduce,canvas_split,sample_canvas_section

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
    subroutine sample_canvas_section(document,target,axis,fraction,guide)
        type(studio_document_t),intent(in) :: document
        type(selection_target_t),intent(in) :: target
        integer,intent(in) :: axis
        real(c_double),intent(in) :: fraction
        real(c_double),allocatable,intent(out) :: guide(:,:,:)
        integer,parameter :: steps=17
        class(*),allocatable :: source,section
        type(native_knot_axis) :: axes(3)
        integer :: degrees(3),counts(3),rank,i
        real(c_double) :: native
        real(rk) :: bounds(2,3)
        real(rk),allocatable :: point(:),grid(:,:),cross(:,:)
        character(:),allocatable :: error

        if(.not.canvas_native_parameter(document,target,axis,fraction,native))return
        call copy_single_patch_geometry(target%rank,target%id,source,document%patches)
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
