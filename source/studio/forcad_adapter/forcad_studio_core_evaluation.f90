module forcad_studio_core_evaluation
    use forcad_core, only: rk, curve_t => curve, surface_t => surface, volume_t => volume, &
        multipatch_curve_t => multipatch_curve, multipatch_surface_t => multipatch_surface, &
        multipatch_volume_t => multipatch_volume, integration
    implicit none(type, external)
    private

    public :: evaluate_patch, evaluate_patch_basis, sample_patch_basis, check_patch_jacobian, studio_native_problem

contains

    function evaluate_patch(geometry,parameters,order) result(value)
        class(*), intent(in) :: geometry
        real(rk), intent(in) :: parameters(3)
        integer, intent(in) :: order(3)
        real(rk), allocatable :: value(:)

        select type(geometry)
        type is(curve_t)
            value=geometry%evaluate(parameters(1),order=order(1))
        type is(surface_t)
            value=geometry%evaluate(parameters(:2),order=order(:2))
        type is(volume_t)
            value=geometry%evaluate(parameters,order=order)
        class default
            allocate(value(0))
        end select
    end function evaluate_patch

    subroutine evaluate_patch_basis(geometry,parameters,weights)
        class(*), intent(inout) :: geometry
        real(rk), intent(in) :: parameters(3)
        real(rk), allocatable, intent(out) :: weights(:)

        select type(geometry)
        type is(curve_t)
            call geometry%basis(parameters=parameters(1),Tgc=weights)
        type is(surface_t)
            call geometry%basis(parameters=parameters(:2),Tgc=weights)
        type is(volume_t)
            call geometry%basis(parameters=parameters,Tgc=weights)
        class default
            return
        end select
    end subroutine evaluate_patch_basis

    logical function sample_patch_basis(geometry,samples_u,samples_v,samples_w,axis,derivative,values) result(valid)
        class(*), intent(inout) :: geometry
        real(rk), contiguous, intent(in) :: samples_u(:),samples_v(:),samples_w(:)
        integer, intent(in) :: axis
        logical, intent(in) :: derivative
        real(rk), allocatable, intent(out) :: values(:,:)
        real(rk), allocatable :: partials(:,:,:)
        integer :: dimension

        valid=.false.
        select type(geometry)
        type is(curve_t)
            dimension=1
            if (derivative) then
                call geometry%derivative(parameters=samples_u,dTgc=values)
            else
                call geometry%basis(parameters=samples_u,Tgc=values)
            end if
        type is(surface_t)
            dimension=2
            if (derivative) then
                call geometry%derivative(u=samples_u,v=samples_v,dTgc=partials)
            else
                call geometry%basis(u=samples_u,v=samples_v,Tgc=values)
            end if
        type is(volume_t)
            dimension=3
            if (derivative) then
                call geometry%derivative(u=samples_u,v=samples_v,w=samples_w,dTgc=partials)
            else
                call geometry%basis(u=samples_u,v=samples_v,w=samples_w,Tgc=values)
            end if
        class default
            return
        end select
        if (studio_native_problem(geometry)) return
        if (derivative.and.dimension>1) then
            if (axis<1.or.axis>dimension.or..not.allocated(partials)) return
            if (size(partials,3)/=dimension) return
            values=partials(:,:,axis)
        end if
        valid=allocated(values)
    end function sample_patch_basis

    subroutine check_patch_jacobian(jacobian,inverted,regular)
        real(rk), intent(in) :: jacobian(:,:)
        logical, intent(out) :: inverted,regular
        real(rk) :: frame(3,size(jacobian,2)),measure

        call integration%jacobian_frame(jacobian,frame,measure,inverted,regular)
    end subroutine check_patch_jacobian

    logical function studio_native_problem(geometry,diagnostic) result(reported)
        use fordebug, only: debug
        class(*), intent(in) :: geometry
        type(debug), optional, intent(out) :: diagnostic

        select type(geometry)
        type is(curve_t)
            reported=.not.geometry%err%ok
            if(present(diagnostic))diagnostic=geometry%err
        type is(surface_t)
            reported=.not.geometry%err%ok
            if(present(diagnostic))diagnostic=geometry%err
        type is(volume_t)
            reported=.not.geometry%err%ok
            if(present(diagnostic))diagnostic=geometry%err
        type is(multipatch_curve_t)
            reported=.not.geometry%err%ok
            if(present(diagnostic))diagnostic=geometry%err
        type is(multipatch_surface_t)
            reported=.not.geometry%err%ok
            if(present(diagnostic))diagnostic=geometry%err
        type is(multipatch_volume_t)
            reported=.not.geometry%err%ok
            if(present(diagnostic))diagnostic=geometry%err
        class default
            reported=.false.
        end select
    end function studio_native_problem

end module forcad_studio_core_evaluation
