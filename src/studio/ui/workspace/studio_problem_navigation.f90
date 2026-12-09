module studio_problem_navigation
    use studio_problem_scan, only: problem_interface_targets
    use studio_selection, only: selection_target_t,selection_replace
    use studio_state, only: studio_t,scene_patch_drawn
    use studio_ui, only: apply_workspace_selection_batch
    use studio_viewport_camera, only: fit_workspace_selection
    implicit none(type,external)
    private
    public :: focus_problem_interface

contains

    subroutine focus_problem_interface(s,group,index,error,framed,detail,keep_camera)
        type(studio_t),intent(inout),target :: s
        integer,intent(in) :: group,index
        character(:),allocatable,intent(out) :: error
        logical,intent(out) :: framed
        character(*),optional,intent(in) :: detail
        logical,optional,intent(in) :: keep_camera
        type(selection_target_t) :: boundaries(2)
        character(:),allocatable :: breadcrumb
        integer :: i
        logical :: visible,fit

        framed=.false.
        error='The interface does not have two available members and valid boundary numbers.'
        if(.not.problem_interface_targets(s%document,group,index,boundaries,breadcrumb))return
        error='Open the 3D canvas and finish any active edit first.'
        if(s%surface%isNull().or.s%home_active.or.s%curve_sketch%active.or.s%presenting)return
        if(allocated(s%construction).or.allocated(s%deformation%draft).or.s%dragging.or.s%control_dragging)return
        call apply_workspace_selection_batch(s,boundaries,selection_replace)
        visible=s%geometry_layer_on.and..not.s%mesh_only
        do i=1,size(boundaries)
            visible=visible.and.scene_patch_drawn(s,boundaries(i)%rank,boundaries(i)%id)
        end do
        fit=.true.
        if(present(keep_camera))fit=.not.keep_camera
        if(visible)then
            if(fit)framed=fit_workspace_selection(s,boundaries)
            call s%surface%update()
        else
            breadcrumb=breadcrumb//' · Some geometry is not shown'
        end if
        call s%status%showMessage(breadcrumb,9000,detail=detail)
        error=''
    end subroutine focus_problem_interface

end module studio_problem_navigation
