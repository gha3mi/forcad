module forcad_test_model
    use, intrinsic :: iso_fortran_env, only: int64
    use forcad, only: rk, parametric_model, coordinate_frame, make_coordinate_frame, &
        nurbs_curve, nurbs_surface, nurbs_volume, nurbs_multipatch_volume
    use forunittest, only: unit_tests
    implicit none
    private
    public :: run_model_tests

    real(rk), parameter :: tol=1000*epsilon(1.0_rk)
    character(*), parameter :: group='forcad_model'

contains

    subroutine run_model_tests(ut,ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        call check_parameters(ut,ti)
        call check_transactions(ut,ti)
        call check_value_edits(ut,ti)
        call check_construction(ut,ti)
        call check_dependencies(ut,ti)
    end subroutine

    subroutine check_parameters(ut,ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(parametric_model) :: design,unitless
        real(rk) :: value
        integer :: powers(2)
        character(:), allocatable :: formula
        logical :: ok
        integer :: i
        character(32), parameter :: invalid(*)=[character(32) :: '', '(', '1 +', '2 ** 3', '1e-', '1.2.3', '3 2', &
            '1/0', 'min(1)', 'sin(1,2)', 'sqrt(-1)', 'sqrt(1 mm)', 'tan(10 cm)', '1 mm + 1 rad', '1/unknown', &
            '2 yard', '4;5', 'oops(7)', '3.2e10000', 'pi()', '.', '+.', '1,2', '1 mm)']

        call design%set_length_unit('cm')
        call design%set_parameters([character(12) :: 'Area','Width','Height'], &
            [character(24) :: 'Width * height','20 mm','2*width'])
        call design%get_parameter('area',value,formula,powers)
        ok=design%err%ok.and.formula=='Width * height'.and.all(powers==[2,0])
        call ut%test(ti)%check(name='Forward references and area units',group=group,res=ok.and.abs(value-8)<tol,expected=.true.)
        ti=ti+1
        call design%set_parameter('Diagonal','sqrt(Width*Width + Height*Height)')
        call design%get_parameter('Diagonal',value,powers=powers)
        call ut%test(ti)%check(name='Square root recovers a length',group=group, &
            res=all(powers==[1,0]).and.abs(value-sqrt(20.0_rk))<tol,expected=.true.)
        ti=ti+1
        call design%set_parameter('Span','1 ft - 2 in + 1.5e-2 m')
        call design%get_parameter('Span',value)
        call ut%test(ti)%check(name='Metric and imperial units in one expression',group=group,res=value,expected=26.9_rk,tol=tol)
        ti=ti+1
        call design%set_parameter('Ratio','-2 + 3 * (4 - 1) / 2 + sin(90 deg) + cos(pi) + abs(-.5)')
        call design%get_parameter('Ratio',value)
        call ut%test(ti)%check(name='Precedence, angles and unary signs',group=group,res=value,expected=3.0_rk,tol=tol)
        ti=ti+1
        call design%set_parameter('Depth','max(Width,min(Height,Span))')
        call design%set_parameter('Capacity','Depth*Area')
        call design%get_parameter('Capacity',value,powers=powers)
        call ut%test(ti)%check(name='Nested functions and volume units',group=group, &
            res=all(powers==[3,0]).and.abs(value-32)<tol,expected=.true.)
        ti=ti+1
        call design%set_length_unit('m')
        call ut%test(ti)%check(name='Changing model units cannot rescale an existing design',group=group, &
            res=design%err%ok,expected=.false.)
        ti=ti+1

        ok=.true.
        do i=1,size(invalid)
            call design%err%reset()
            call design%set_parameter('Bad',invalid(i))
            ok=ok.and..not.design%err%ok.and.len(design%message())>0.and.design%revision('Bad')==0
        end do
        call ut%test(ti)%check(name='Reject malformed, nonfinite and incompatible expressions',group=group,res=ok,expected=.true.)
        ti=ti+1
        call design%err%reset()
        call design%set_parameter('Bad',repeat('(',200)//'1'//repeat(')',200))
        call ut%test(ti)%check(name='Reject excessive expression depth',group=group,res=design%err%ok,expected=.false.)
        ti=ti+1
        call unitless%set_length_unit('unitless')
        call unitless%set_parameter('Side','10 mm')
        ok=.not.unitless%err%ok
        call unitless%err%reset()
        call unitless%set_parameter('Side','10')
        call unitless%box('Block','Side','2 * Side','1')
        call ut%test(ti)%check(name='Unitless design accepts bare dimensions only',group=group, &
            res=ok.and.unitless%err%ok,expected=.true.)
        ti=ti+1
    end subroutine

    subroutine check_transactions(ut,ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(parametric_model) :: design
        integer(int64) :: before
        real(rk) :: value
        character(:), allocatable :: formula
        integer :: evaluated,rebuilt
        logical :: ok

        call design%set_parameter('Width','20 mm')
        call design%set_parameter('Length','Width + Width')
        before=design%revision()
        call design%set_parameter('Width','Length/2')
        ok=.not.design%err%ok.and.index(design%message(),'Circular')/=0
        call design%get_parameter('Width',value,formula)
        call ut%test(ti)%check(name='Cycle keeps earlier value, formula and revision',group=group, &
            res=ok.and.formula=='20 mm'.and.value==20.and.design%revision()==before,expected=.true.)
        ti=ti+1

        call design%err%reset()
        call design%set_parameters(['A','B'],['B','A'])
        call ut%test(ti)%check(name='Cycle in a new batch leaves no new names',group=group, &
            res=.not.design%err%ok.and.design%revision('A')==0.and.design%revision('B')==0,expected=.true.)
        ti=ti+1
        call design%err%reset()
        call design%set_parameters(['A','a'],['1','2'])
        call ut%test(ti)%check(name='Reject repeated parameter in a single transaction',group=group, &
            res=.not.design%err%ok.and.design%revision()==before,expected=.true.)
        ti=ti+1

        call design%err%reset()
        call design%set_parameters([character(6) :: 'Width','Length'],[character(12) :: 'Length / 2','60 mm'])
        call design%get_parameter('Width',value)
        call ut%test(ti)%check(name='Reverse a dependency without a transient cycle',group=group, &
            res=design%err%ok.and.value==30.and.design%revision()==before+1,expected=.true.)
        ti=ti+1
        before=design%revision()
        call design%set_parameter('Length','60 mm')
        call design%statistics(evaluated,rebuilt)
        call ut%test(ti)%check(name='Identical edit does no work',group=group, &
            res=design%revision()==before.and.evaluated==0.and.rebuilt==0,expected=.true.)
        ti=ti+1
        call design%set_parameter('Length','80 mm')
        call design%get_parameter('Width',value)
        call ut%test(ti)%check(name='Rewired dependency recalculates',group=group,res=value,expected=40.0_rk,tol=tol)
        ti=ti+1
    end subroutine

    subroutine check_value_edits(ut,ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(parametric_model) :: design
        integer :: cells,i
        integer(int64) :: before
        logical :: ok
        character(:), allocatable :: formula
        character(12) :: item
        real(rk) :: value

        call design%set_parameter('Width','2 cm')
        call design%set_parameter('Length','Width*2')
        call design%set_parameter('Elements','Length / 5 mm')
        call design%box('Plate','Width','Length','5 mm')
        call design%set_value('Width',30.0_rk)
        call design%get_count('Elements',cells)
        call ut%test(ti)%check(name='Live edit uses model units and updates count',group=group,res=cells,expected=12)
        ti=ti+1
        call design%get_parameter('Width',value,formula)
        call design%set_parameter('Copy',formula)
        call design%set_parameter('Ratio','Copy / Width')
        call design%get_parameter('Ratio',value)
        call ut%test(ti)%check(name='Numeric edit yields a reusable expression with units',group=group, &
            res=design%err%ok.and.abs(value-1)<tol,expected=.true.)
        ti=ti+1
        before=design%revision()
        call design%set_value('Length',15.0_rk)
        call design%get_parameter('Length',value,formula)
        ok=.not.design%err%ok.and.design%revision()==before.and.formula=='Width*2'
        call ut%test(ti)%check(name='Dragging cannot overwrite a formula',group=group,res=ok,expected=.true.)
        ti=ti+1
        call design%err%reset()
        call design%set_value('Width',-5.0_rk)
        call design%get_parameter('Width',value)
        call ut%test(ti)%check(name='An invalid numeric drag preserves its earlier value',group=group, &
            res=.not.design%err%ok.and.value==30.and.design%revision()==before,expected=.true.)
        ti=ti+1
        call design%err%reset()
        call design%set_value('Width',31.0_rk)
        call design%get_count('Elements',cells)
        call ut%test(ti)%check(name='Fractional counts cannot be silently rounded',group=group, &
            res=.not.design%err%ok.and.cells==0,expected=.true.)
        ti=ti+1
        call design%err%reset()
        call design%set_parameter('Width','25 mm')
        call design%get_count('Elements',cells)
        call ut%test(ti)%check(name='An expression can replace a live numeric value',group=group,res=cells,expected=10)
        ti=ti+1
        do i=1,10
            write(item,'(a,i0)') 'Side',i
            call design%set_parameter(item,'1')
        end do
        before=design%revision()
        call design%set_parameters([character(6) :: 'Width','New','WIDTH'],['1','2','3'])
        call ut%test(ti)%check(name='Growing the name table preserves duplicate detection',group=group, &
            res=.not.design%err%ok.and.design%revision()==before.and.design%revision('New')==0,expected=.true.)
        ti=ti+1
    end subroutine

    subroutine check_construction(ut,ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(parametric_model) :: design
        type(coordinate_frame) :: frame
        type(nurbs_volume) :: first,second
        type(nurbs_surface) :: face
        type(nurbs_multipatch_volume) :: assembly
        integer, allocatable :: cells(:,:)
        real(rk), allocatable :: points(:,:)
        character(:), allocatable :: error
        real(rk) :: volume,local(3)
        integer(int64) :: before,independent
        integer :: evaluated,rebuilt,a,b,i
        logical :: ok

        call make_coordinate_frame([1.0_rk,-3.0_rk,4.0_rk],[1.0_rk,1.0_rk,0.0_rk], &
            [1.0_rk,-1.0_rk,2.0_rk],frame,ok)
        call design%set_parameters([character(12) :: 'Width','Length','Thickness'], &
            [character(12) :: '20 mm','2 * Width','5 mm'])
        call design%rectangle('Profile','Width','Length',frame)
        call design%extrude('First','Profile','Thickness')
        call design%end_face('Joint','First')
        call design%extrude('Second','Joint','Thickness')
        call design%box('Independent','10','20','30')
        independent=design%revision('Independent')
        call design%get_volume('First',first)
        call first%cmp_volume(volume)
        call ut%test(ti)%check(name='Initial tilted extrusion volume',group=group,res=volume,expected=4000.0_rk,tol=4000*tol)
        ti=ti+1

        call design%set_parameter('Width','30 mm')
        call design%statistics(evaluated,rebuilt)
        call ut%test(ti)%check(name='Width updates only two parameters and four dependent features',group=group, &
            res=evaluated==6.and.rebuilt==4.and.design%revision('Independent')==independent,expected=.true.)
        ti=ti+1
        call design%get_volume('First',first)
        call design%get_volume('Second',second)
        call design%get_surface('Joint',face)
        call first%cmp_volume(volume)
        call ut%test(ti)%check(name='Parameter change updates exact solid',group=group,res=volume,expected=9000.0_rk,tol=9000*tol)
        ti=ti+1
        local=frame%point_to_local(face%cmp_Xg([1.0_rk,1.0_rk]))
        call ut%test(ti)%check(name='End face follows its tilted source',group=group, &
            res=local,expected=[30.0_rk,60.0_rk,5.0_rk],tol=tol)
        ti=ti+1
        local=frame%point_to_local(second%cmp_Xg([1.0_rk,1.0_rk,1.0_rk]))
        call ut%test(ti)%check(name='Second extrusion follows the same local axis',group=group, &
            res=local,expected=[30.0_rk,60.0_rk,10.0_rk],tol=tol)
        ti=ti+1

        call assembly%add_patch(first,a)
        call assembly%add_patch(second,b)
        call assembly%connect(a,'w_max',b,'w_min',0)
        call assembly%create(res=[2,2,2])
        call assembly%get_conforming_mesh(points,cells,error)
        ok=assembly%err%ok.and.len(error)==0
        if (ok) ok=all(shape(points)==[12,3]).and.all(shape(cells)==[2,8])
        if (ok) ok=count([(any(cells(1,:)==cells(2,i)),i=1,8)])==4
        call ut%test(ti)%check(name='Rebuilt volumes mesh with four shared node IDs',group=group,res=ok,expected=.true.)
        ti=ti+1

        before=design%revision()
        call design%set_parameters([character(12) :: 'Width','Thickness'],[character(8) :: '12 mm','0 mm'])
        ok=.not.design%err%ok.and.index(design%message(),'First')>0.and.before==design%revision()
        call design%get_surface('Profile',face)
        local=frame%point_to_local(face%cmp_Xg([1.0_rk,1.0_rk]))
        call ut%test(ti)%check(name='Failed downstream edit restores already rebuilt profile',group=group, &
            res=ok.and.norm2(local-[30.0_rk,60.0_rk,0.0_rk])<tol,expected=.true.)
        ti=ti+1
        call design%err%reset()
        call design%set_parameter('Thickness','7 mm')
        call design%statistics(evaluated,rebuilt)
        call design%get_volume('Second',second)
        local=frame%point_to_local(second%cmp_Xg([1.0_rk,1.0_rk,1.0_rk]))
        call ut%test(ti)%check(name='Edit after rollback reuses the first profile',group=group, &
            res=rebuilt==3.and.norm2(local-[30.0_rk,60.0_rk,14.0_rk])<tol,expected=.true.)
        ti=ti+1
        before=design%revision()
        call design%extrude('First','Joint','Thickness')
        call ut%test(ti)%check(name='Reject a solid attached to its own end face',group=group, &
            res=.not.design%err%ok.and.design%revision()==before,expected=.true.)
        ti=ti+1
    end subroutine

    subroutine check_dependencies(ut,ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(parametric_model) :: design
        type(nurbs_curve) :: curve
        type(nurbs_surface) :: surface
        type(coordinate_frame) :: frame
        integer :: i,evaluated,rebuilt
        integer(int64) :: before
        character(16) :: name
        real(rk) :: xyz(3)

        call design%set_parameter('R','3 mm')
        call design%circle('Base','min(5 mm, R)')
        call design%extrude('Wall','Base','-8 mm')
        do i=1,512
            write(name,'(a,i0)') 'Side',i
            call design%set_parameter(name,'10')
        end do
        call design%set_parameter('R','6 mm')
        call design%statistics(evaluated,rebuilt)
        call design%get_curve('Base',curve)
        xyz=curve%cmp_Xg(0.0_rk)
        call ut%test(ti)%check(name='Independent branches stay out of the recalculation',group=group, &
            res=design%err%ok.and.evaluated==3.and.rebuilt==2.and.abs(norm2(xyz)-5)<tol,expected=.true.)
        ti=ti+1
        call design%get_surface('Wall',surface)
        xyz=surface%cmp_Xg([0.0_rk,1.0_rk])
        call ut%test(ti)%check(name='Rational profile with signed extrusion distance',group=group, &
            res=xyz(3),expected=-8.0_rk,tol=tol)
        ti=ti+1
        before=design%revision('Base')
        call design%set_parameter('R','7 mm')
        call design%statistics(evaluated,rebuilt)
        call ut%test(ti)%check(name='Clamped dimensions reuse unchanged geometry',group=group, &
            res=rebuilt==0.and.design%revision('Base')==before,expected=.true.)
        ti=ti+1
        frame%origin=[1.0_rk,2.0_rk,3.0_rk]
        call design%circle('Base','min(5 mm, R)',frame)
        call design%get_surface('Wall',surface)
        xyz=surface%cmp_Xg([0.0_rk,1.0_rk])
        call ut%test(ti)%check(name='Moving profile frame updates its extrusion',group=group, &
            res=xyz(3),expected=-5.0_rk,tol=tol)
        ti=ti+1
        call design%circle('Base','min(5 mm, R)',frame)
        call design%statistics(evaluated,rebuilt)
        call ut%test(ti)%check(name='Identical frame and inputs do not rebuild geometry',group=group, &
            res=evaluated==0.and.rebuilt==0,expected=.true.)
        ti=ti+1
        call design%circle('Other','Wall')
        call ut%test(ti)%check(name='Reject geometry as a numeric argument',group=group, &
            res=.not.design%err%ok.and.design%revision('Other')==0,expected=.true.)
        ti=ti+1
    end subroutine
end module forcad_test_model
