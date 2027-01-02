module test_studio_model_plan
    use forunittest, only: unit_tests
    use forcad_core, only: rk, volume_t => volume, curve_t => curve, surface_t => surface, radial_station
    use forcad_studio_core_volumes, only: stage_radial_volume
    use forcad_studio_core_assembly, only: multipatch_join
    use forcad_studio_mcp_construction, only: preview_model
    use forcad_studio_state, only: studio_t, initialize_state
    use qt, only: QJsonDocument, QJsonDocument_fromJson, QJsonObject
    use forcad_studio_model_plan, only: model_step, build_model_plan, model_plan_text
    use forcad_studio_core_transforms, only: native_patch_kind
    use forcad_studio_core_create, only: stage_studio_construction, sweep_operation
    use forcad_studio_patch, only: studio_native_patch
    implicit none(type, external)
    private
    integer, parameter, public :: model_plan_checks = 15
    public :: run_model_plan_tests

contains

    subroutine run_model_plan_tests(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(radial_station) :: levels(2)
        type(multipatch_join), allocatable :: joins(:)
        type(model_step) :: steps(3)
        type(studio_native_patch), allocatable :: patches(:)
        character(96), allocatable :: names(:)
        character(:), allocatable :: error, review
        real(rk) :: corner(3)
        integer :: ranks(2),i
        type(model_step) :: many(13)
        character(8) :: label

        type(studio_t), target :: state
        type(QJsonDocument) :: json
        type(QJsonObject) :: args, result
        real(rk), allocatable :: controls(:,:)
        logical :: correct

        type(studio_native_patch) :: profile(1), rail, swept
        type(curve_t) :: line
        real(rk), parameter :: knots(4) = [0.0_rk,0.0_rk,1.0_rk,1.0_rk]
        real(rk), allocatable :: endpoint(:)

        call initialize_state(state)
        levels(1)%radius=2.0_rk
        levels(2)%z=1.0_rk
        levels(2)%radius=1.0_rk
        call stage_radial_volume(levels,patches,names,joins,error)
        correct=len(error)==0
        if (correct) correct=size(patches)==12.and.size(joins)==20.and.names(1)=='Span 1 · Core 1'.and. &
            names(12)=='Span 1 · Sector 8'.and.any([(joins(i)%flip(1),i=1,size(joins))])
        call ut%test(ti)%check(name='Studio retains core radial patch names and oriented joins', &
            group='studio_model_plan',res=correct,expected=.true.)
        ti=ti+1
        call line%define(knots_u=knots,points=reshape([0.0_rk,1.0_rk,0.0_rk,0.0_rk],[2,2]),degree=1)
        allocate(profile(1)%geometry,source=line)
        call line%define(knots_u=knots,points=reshape([0.0_rk,0.0_rk,0.0_rk,2.0_rk],[2,2]),degree=1)
        allocate(rail%geometry,source=line)
        call stage_studio_construction(sweep_operation,profile,swept,error,spine=rail,attachment=[0.0_rk,0.0_rk,3.0_rk])
        correct=.false.
        if(allocated(swept%geometry))then
            select type(surface=>swept%geometry)
            type is(surface_t)
                endpoint=surface%evaluate([1.0_rk,1.0_rk])
                if(size(endpoint)==3)correct=all(abs(endpoint-[1.0_rk,2.0_rk,-3.0_rk])<=epsilon(1.0_rk))
            end select
        end if
        call ut%test(ti)%check(name='Studio preserves sweep attachment Z',group='studio_model_plan',res=correct,expected=.true.)
        ti=ti+1

        json=QJsonDocument_fromJson('{"steps":[{"op":"nurbs","name":"Profile","degrees":[2],'// &
            '"knots":[[0,0,0,1,1,1]],"points":[[1],[2,3],[4,5,6]]}]}')
        args=json%object()
        result=QJsonObject()
        call preview_model(state,args,result,error)
        correct=.false.
        if(len(error)==0.and.allocated(state%construction))then
            select type(curve=>state%construction%patches(1)%geometry)
            type is(curve_t)
                controls=curve%control_points()
                if(all(shape(controls)==[3,3]))correct=all(controls==reshape([1,2,4,0,3,5,0,0,6],[3,3]))
            end select
        end if
        call ut%test(ti)%check(name='Assistant accepts X, XY and XYZ controls',group='studio_model_plan',res=correct, &
            expected=.true.)
        ti=ti+1
        call result%delete()
        call args%delete()
        call json%delete()

        json=QJsonDocument_fromJson('{"steps":[{"op":"box","name":"Tilted","origin":[3,4,5],"values":[1,2,5],"normal":[0,3,-4]}]}')
        args=json%object()
        result=QJsonObject()
        call preview_model(state,args,result,error)
        correct=.false.
        if(len(error)==0.and.allocated(state%construction))then
            select type(box=>state%construction%patches(1)%geometry)
            type is(volume_t)
                endpoint=box%evaluate([0.0_rk,0.0_rk,1.0_rk])
                correct=all(abs(endpoint-[3.0_rk,7.0_rk,1.0_rk])<1.0e-12_rk)
            end select
        end if
        call ut%test(ti)%check(name='Assistant places box on tilted axis',group='studio_model_plan',res=correct,expected=.true.)
        ti=ti+1
        call result%delete()
        call args%delete()
        call json%delete()

        steps(1) = model_step('rectangle','Base', origin=[-1.0_rk, -2.0_rk, 0.0_rk], values=[2.0_rk, 4.0_rk, 0.0_rk])
        steps(2) = model_step('extrude','Solid', source=1, values=[0.0_rk, 0.0_rk, 3.0_rk])
        call build_model_plan(steps(:2), patches, names, error,state%document%patches)
        call ut%test(ti)%check(name="Extrusion plan resolves its source profile", group="studio_model_plan", &
            res=len(error), expected=0)
        ti = ti + 1
        ranks = 0
        corner = 0.0_rk
        if (allocated(patches)) then
            if (size(patches)==2) then
                ranks = [native_patch_kind(patches(1)%geometry), native_patch_kind(patches(2)%geometry)]
                select type (volume => patches(2)%geometry)
                type is (volume_t)
                    corner = volume%evaluate([1.0_rk, 1.0_rk, 1.0_rk])
                end select
            end if
        end if
        call ut%test(ti)%check(name="Planned native patch ranks", group="studio_model_plan", &
            res=ranks, expected=[2, 3])
        ti = ti + 1
        call ut%test(ti)%check(name="Extruded upper corner", group="studio_model_plan", &
            res=corner, expected=[1.0_rk, 2.0_rk, 3.0_rk], tol=1.0e-10_rk)
        ti = ti + 1
        review = model_plan_text(steps(:2))
        call ut%test(ti)%check(name="Preview includes extrusion displacement", group="studio_model_plan", &
            res=index(review,'Displacement (0, 0, 3)')>0, expected=.true.)
        ti = ti + 1
        steps(2)%source = 3
        call build_model_plan(steps(:2), patches, names, error,state%document%patches)
        call ut%test(ti)%check(name="Forward reference rejected without partial output", group="studio_model_plan", &
            res=len(error)>0 .and. .not.allocated(patches), expected=.true.)
        ti = ti + 1
        steps(2) = model_step('rectangle','Top', origin=[-1.0_rk, -2.0_rk, 3.0_rk], values=[2.0_rk, 4.0_rk, 0.0_rk])
        steps(3) = model_step('loft','Body', sections=[1, 2], degree=1)
        call build_model_plan(steps, patches, names, error,state%document%patches)
        call ut%test(ti)%check(name="Loft accepts distinct compatible sections", group="studio_model_plan", &
            res=len(error), expected=0)
        ti = ti + 1
        steps(3)%sections = [2, 2]
        call build_model_plan(steps, patches, names, error,state%document%patches)
        call ut%test(ti)%check(name="Repeated loft sections do not publish partial geometry", group="studio_model_plan", &
            res=len(error)>0 .and. .not.allocated(patches), expected=.true.)
        ti = ti + 1
        steps(1)=model_step('nurbs','Weighted profile',rank=1)
        allocate(steps(1)%spline)
        associate(curve=>steps(1)%spline)
            curve%degree(1)=1
            curve%axes(1)%knots=[0.0_rk,0.0_rk,1.0_rk,1.0_rk]
            allocate(curve%points(2,3),source=0.0_rk)
            curve%points(2,1)=2.0_rk
            curve%weights=[1.0_rk,0.5_rk]
        end associate
        steps(2)=model_step('extrude','Panel',source=1,values=[0.0_rk,2.0_rk,0.0_rk])
        steps(3)=model_step('boundary','Trace',source=2,side=2)
        call build_model_plan(steps,patches,names,error,state%document%patches)
        call ut%test(ti)%check(name="Weighted NURBS and exact boundary construction",group="studio_model_plan",res=len(error), &
            expected=0)
        ti=ti+1
        do i=1,size(many)
            write(label,'(i0)')i
            many(i)=model_step('line','Edge '//trim(label),origin=[0.0_rk,0.0_rk,0.0_rk],values=[1.0_rk,0.0_rk,0.0_rk])
        end do
        call build_model_plan(many,patches,names,error,state%document%patches)
        call ut%test(ti)%check(name="Ordered plan with thirteen operations",group="studio_model_plan",res=len(error),expected=0)
        ti=ti+1
        many(1)=model_step('box','Source volume',values=[2.0_rk,3.0_rk,4.0_rk])
        do i=1,6
            write(label,'(i0)')i
            many(i+1)=model_step('boundary','Face '//trim(label),source=1,side=i)
        end do
        many(8)=model_step('fill_volume','Filled block',sections=[2,3,4,5,6,7])
        call build_model_plan(many(:8),patches,names,error,state%document%patches)
        call ut%test(ti)%check(name='Volume fill accepts ordered native faces',group='studio_model_plan',res=len(error),expected=0)
        ti=ti+1
        many(8)%sections=[2,3,4,5,6,6]
        call build_model_plan(many(:8),patches,names,error,state%document%patches)
        call ut%test(ti)%check(name='Inconsistent faces discard the candidate',group='studio_model_plan', &
            res=len(error)>0.and..not.allocated(patches),expected=.true.)
        ti=ti+1

    end subroutine run_model_plan_tests

end module test_studio_model_plan
