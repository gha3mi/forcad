! A canvas sizing preview computes counts, never publishes mesh data.
module studio_canvas_mesh_plan
    use, intrinsic :: iso_fortran_env, only: int64
    use, intrinsic :: iso_c_binding, only: c_double
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use forcad_utils, only: boundary_axes
    use studio_forcad, only: check_forcad_mesh_joins
    use studio_document, only: studio_document_t
    use studio_edit_history, only: document_undo_stamp
    use studio_multipatch_collection, only: count_multipatches
    use studio_mesh_operations, only: mesh_source_t,estimate_document_mesh_samples,mesh_source_revisions,mesh_target_fits_memory
    implicit none(type,external)
    private
    public :: canvas_mesh_plan_t,begin_canvas_mesh_plan,adjust_canvas_mesh_plan,review_canvas_mesh_plan,canvas_mesh_plan_current
    public :: lock_canvas_mesh_interfaces
    integer,parameter,public :: canvas_mesh_min_step=-6,canvas_mesh_max_step=6
    type :: mesh_step_result
        integer,allocatable :: cells(:,:)
        integer(int64) :: total=0_int64
    end type mesh_step_result

    type :: canvas_mesh_plan_t
        type(mesh_source_t) :: source
        integer(int64),allocatable :: revisions(:)
        integer,allocatable :: cells(:,:)
        type(mesh_step_result) :: estimates(canvas_mesh_min_step:canvas_mesh_max_step,0:1)
        integer(int64) :: document=0_int64,stamp=0_int64,total=0_int64
        real(c_double) :: base=1.0_c_double,target=1.0_c_double
        integer :: step=0
        logical :: conforming=.false.,dragging=.false.,locked=.false.,can_lock=.false.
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
        plan%can_lock=plan%conforming.and.source%mesh_id>0
        error=''
    end subroutine begin_canvas_mesh_plan

    subroutine adjust_canvas_mesh_plan(plan,requested_step)
        type(canvas_mesh_plan_t),intent(inout) :: plan
        integer,intent(in) :: requested_step
        integer :: step
        step=max(canvas_mesh_min_step,min(canvas_mesh_max_step,requested_step))
        if(step==plan%step)return
        call store_mesh_estimate(plan)
        plan%step=step
        plan%target=plan%base*(sqrt(2.0_c_double)**step)
        call restore_mesh_estimate(plan)
    end subroutine adjust_canvas_mesh_plan

    subroutine store_mesh_estimate(plan)
        type(canvas_mesh_plan_t),intent(inout) :: plan
        integer :: lock_index

        if(.not.allocated(plan%cells))return
        lock_index=merge(1,0,plan%locked)
        call move_alloc(plan%cells,plan%estimates(plan%step,lock_index)%cells)
        plan%estimates(plan%step,lock_index)%total=plan%total
    end subroutine store_mesh_estimate

    subroutine restore_mesh_estimate(plan)
        type(canvas_mesh_plan_t),intent(inout) :: plan
        integer :: lock_index

        lock_index=merge(1,0,plan%locked)
        call move_alloc(plan%estimates(plan%step,lock_index)%cells,plan%cells)
        plan%total=0_int64
        if(allocated(plan%cells))plan%total=plan%estimates(plan%step,lock_index)%total
    end subroutine restore_mesh_estimate

    subroutine lock_canvas_mesh_interfaces(plan)
        type(canvas_mesh_plan_t),intent(inout) :: plan
        if(.not.plan%can_lock)return
        call store_mesh_estimate(plan)
        plan%locked=.not.plan%locked
        call restore_mesh_estimate(plan)
    end subroutine lock_canvas_mesh_interfaces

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
        ! A rejected recheck must not leave the previous estimate eligible for Generate.
        if(allocated(plan%cells))deallocate(plan%cells)
        plan%total=0_int64
        error='The mesh source changed. Start another sizing preview.'
        if(.not.canvas_mesh_plan_current(document,plan))return
        call estimate_document_mesh_samples(document,plan%source,plan%target,.true.,cells,error)
        if(len(error)>0)return
        if(.not.allocated(cells))then
            error='ForCAD did not return cell counts.'
            return
        end if
        if(plan%locked)then
            call preserve_mesh_seam_counts(document,plan,cells,error)
            if(len(error)>0)return
        end if
        plan%total=sum([(product(int(cells(:plan%source%kind,i),int64)),i=1,size(cells,2))])
        call move_alloc(cells,plan%cells)
    end subroutine review_canvas_mesh_plan
    subroutine preserve_mesh_seam_counts(document,plan,cells,error)
        type(studio_document_t),intent(in) :: document
        type(canvas_mesh_plan_t),intent(in) :: plan
        integer,intent(inout) :: cells(:,:)
        character(:),allocatable,intent(out) :: error
        integer :: i,a,b,axes_a(3),axes_b(3),mesh_id,group

        error='Cannot lock interfaces: the old mesh does not match the current assembly members.'
        mesh_id=plan%source%mesh_id
        group=plan%source%assembly_id
        if(mesh_id<=0.or.group<=0)return
        associate(old=>document%meshes(mesh_id),definition=>document%multipatches%groups(group)%definition)
            if(.not.allocated(old%parts).or..not.allocated(definition%joins))return
            if(size(old%parts)/=size(cells,2).or.size(definition%joins)==0)return
            if(any(old%parts%variant/=plan%source%members))return
            do i=1,size(definition%joins)
                associate(join=>definition%joins(i))
                    a=findloc(plan%source%members,join%patch_a,dim=1)
                    b=findloc(plan%source%members,join%patch_b,dim=1)
                    if(a<1.or.b<1)return
                    axes_a=boundary_axes(join%side_a)
                    axes_b=abs(boundary_axes(join%side_b,join%swap,join%flip,join%reverse))
                    cells(axes_a(:2),a)=old%parts(a)%samples(axes_a(:2))-1
                    cells(axes_b(:2),b)=old%parts(b)%samples(axes_b(:2))-1
                end associate
            end do
            call check_forcad_mesh_joins(cells+1,plan%source%members,definition%joins,error)
            if(len(error)>0)then
                error='Locked interface conflict. '//error//' Unlock the interface counts to find a conforming grid.'
                return
            end if
        end associate
        if(.not.mesh_target_fits_memory(3,cells+1))error='Locked interface counts exceed the available mesh memory.'
    end subroutine preserve_mesh_seam_counts
end module studio_canvas_mesh_plan
