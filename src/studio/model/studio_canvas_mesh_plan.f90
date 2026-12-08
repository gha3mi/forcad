! A canvas sizing preview computes counts, never publishes mesh data.
module studio_canvas_mesh_plan
    use, intrinsic :: iso_fortran_env, only: int64
    use, intrinsic :: iso_c_binding, only: c_double
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use studio_document, only: studio_document_t
    use studio_edit_history, only: document_undo_stamp
    use studio_multipatch_collection, only: count_multipatches
    use studio_mesh_operations, only: mesh_source_t,estimate_document_mesh_samples,mesh_source_revisions
    implicit none(type,external)
    private
    public :: canvas_mesh_plan_t,begin_canvas_mesh_plan,adjust_canvas_mesh_plan,review_canvas_mesh_plan,canvas_mesh_plan_current
    integer,parameter,public :: canvas_mesh_min_step=-6,canvas_mesh_max_step=6
    type :: canvas_mesh_plan_t
        type(mesh_source_t) :: source
        integer(int64),allocatable :: revisions(:)
        integer,allocatable :: cells(:,:)
        integer(int64) :: document=0_int64,stamp=0_int64,total=0_int64
        real(c_double) :: base=1.0_c_double,target=1.0_c_double
        integer :: step=0
        logical :: conforming=.false.,dragging=.false.
    end type canvas_mesh_plan_t
contains

    subroutine begin_canvas_mesh_plan(document,source,base,plan,error)
        type(studio_document_t),intent(in) :: document
        type(mesh_source_t),intent(in) :: source
        real(c_double),intent(in) :: base
        type(canvas_mesh_plan_t),intent(out) :: plan
        character(:),allocatable,intent(out) :: error
        error='Choose an available geometry patch or assembly to size its mesh.'
        if(.not.allocated(source%members).or..not.allocated(source%name))return
        if(size(source%members)==0.or.source%kind<1.or.source%kind>3)return
        if(source%assembly_id<0.or.source%assembly_id>count_multipatches(document%multipatches))return
        if(.not.ieee_is_finite(base).or.base<=0.0_c_double)return
        plan%source=source
        plan%base=base
        plan%target=base
        plan%document=document%document_revision
        plan%stamp=document_undo_stamp(document)
        plan%revisions=mesh_source_revisions(document,source)
        if(source%kind==3.and.source%assembly_id>0)then
            associate(assembly=>document%multipatches%groups(source%assembly_id)%definition)
                if(allocated(assembly%joins))plan%conforming=size(assembly%joins)>0
            end associate
        end if
        error=''
    end subroutine begin_canvas_mesh_plan

    subroutine adjust_canvas_mesh_plan(plan,requested_step)
        type(canvas_mesh_plan_t),intent(inout) :: plan
        integer,intent(in) :: requested_step
        integer :: step
        step=max(canvas_mesh_min_step,min(canvas_mesh_max_step,requested_step))
        if(step==plan%step)return
        plan%step=step
        plan%target=plan%base*(sqrt(2.0_c_double)**step)
        plan%total=0_int64
        if(allocated(plan%cells))deallocate(plan%cells)
    end subroutine adjust_canvas_mesh_plan

    logical function canvas_mesh_plan_current(document,plan) result(current)
        type(studio_document_t),intent(in) :: document
        type(canvas_mesh_plan_t),intent(in) :: plan
        current=allocated(plan%revisions).and.plan%document==document%document_revision.and. &
            plan%stamp==document_undo_stamp(document)
    end function canvas_mesh_plan_current

    subroutine review_canvas_mesh_plan(document,plan,error)
        type(studio_document_t),intent(in) :: document
        type(canvas_mesh_plan_t),intent(inout) :: plan
        character(:),allocatable,intent(out) :: error
        integer,allocatable :: cells(:,:)
        integer :: i
        error='The mesh source changed. Start another sizing preview.'
        if(.not.canvas_mesh_plan_current(document,plan))return
        call estimate_document_mesh_samples(document,plan%source,plan%target,.true.,cells,error)
        if(len(error)>0)return
        if(.not.allocated(cells))then
            error='ForCAD did not return cell counts.'
            return
        end if
        plan%total=sum([(product(int(cells(:plan%source%kind,i),int64)),i=1,size(cells,2))])
        call move_alloc(cells,plan%cells)
    end subroutine review_canvas_mesh_plan
end module studio_canvas_mesh_plan
