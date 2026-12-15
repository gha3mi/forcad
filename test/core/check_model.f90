module forcad_test_model
    use, intrinsic :: iso_fortran_env, only: int64
    use forcad, only: rk, parametric_model, geometry_pattern, linear_pattern, coordinate_frame, make_coordinate_frame, &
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
        call check_names(ut,ti)
        call check_references(ut,ti)
        call check_instances(ut,ti)
        call check_storage(ut,ti)
        call check_snapshots(ut,ti)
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

    subroutine check_names(ut,ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(parametric_model) :: design
        integer :: id,visited,rebuilt
        integer, allocatable :: inputs(:),users(:)
        integer(int64) :: before
        character(:), allocatable :: formula
        real(rk) :: value

        call design%set_parameter('mm','2 mm')
        call design%set_parameter('min','4 mm')
        call design%set_parameter('Size','min(mm + MM, min) + 1 mm')
        call design%rectangle('Base','mm','mm')
        id=design%id('mM')
        before=design%revision('Base')
        call design%rename('mm','Width')
        call design%rename('min','Limit')
        call design%rename('base','Base plate')
        call design%statistics(visited,rebuilt)
        call design%get_parameter('Size',value,formula)
        call ut%test(ti)%check(name='Rename bound operands only, retaining units and functions',group=group, &
            res=formula=='min(Width + Width, Limit) + 1 mm'.and.design%err%ok,expected=.true.)
        ti=ti+1
        call ut%test(ti)%check(name='Renamed definition retains its model ID',group=group, &
            res=design%id('width')==id.and.design%name(id)=='Width'.and.design%id('mm')==0,expected=.true.)
        ti=ti+1
        call ut%test(ti)%check(name='Rename leaves evaluated geometry unchanged',group=group, &
            res=visited==0.and.rebuilt==0.and.design%revision('Base plate')==before,expected=.true.)
        ti=ti+1
        call design%dependencies('Width',users=users)
        call design%dependencies('Size',inputs=inputs)
        call ut%test(ti)%check(name='Repeated references create one link per definition',group=group, &
            res=size(users)==2.and.size(inputs)==2.and.any(inputs==id).and.any(users==design%id('Size')),expected=.true.)
        ti=ti+1
        call design%rename('Limit','wIdTh')
        call ut%test(ti)%check(name='Reject ambiguous rename without changing the table',group=group, &
            res=.not.design%err%ok.and.design%id('Limit')/=id.and.design%id('Width')==id,expected=.true.)
        ti=ti+1
        call design%err%reset()
        call design%set_value('Width',1.0_rk)
        call design%get_parameter('Size',value)
        call ut%test(ti)%check(name='Renamed driver updates its consumers',group=group,res=value,expected=3.0_rk,tol=tol)
        ti=ti+1
    end subroutine

    subroutine check_references(ut,ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(parametric_model) :: design
        type(coordinate_frame) :: frame,top
        type(nurbs_volume) :: solid
        real(rk) :: xyz(3),expected(3)
        integer :: id
        integer(int64) :: before
        logical :: ok
        integer, allocatable :: inputs(:)
        real(rk), parameter :: zero(3)=0.0_rk

        call make_coordinate_frame(zero,[1,0,0]*1.0_rk,[0,1,1]*1.0_rk,frame,ok)
        call design%set_frame('Fixture',frame)
        call design%set_parameter('W','20 mm')
        call design%box('Block','W','2*W','5 mm',frame_name='Fixture')
        call design%boundary('Top','Block','w_max')
        call design%boundary('Edge','Top','v_max')
        call design%boundary('Corner','Edge','max')
        call design%point('Middle','Top',[0.5_rk,0.5_rk])
        call design%set_frame('Seat',source='Middle')
        call design%box('Cap','1','2','3',frame_name='Seat')
        call design%get_point('Corner',xyz)
        expected=matmul(frame%axes,[20,40,5]*1.0_rk)
        call ut%test(ti)%check(name='Follow a tilted face, edge and endpoint',group=group, &
            res=ok.and.design%err%ok.and.norm2(xyz-expected)<tol,expected=.true.)
        ti=ti+1
        call design%rename('Fixture','Datum')
        call design%rename('Block','Body')
        frame%origin=[4,5,6]*1.0_rk
        call design%set_frame('Datum',frame)
        call design%set_value('W',30.0_rk)
        call design%get_frame('Seat',top)
        call design%get_volume('Cap',solid)
        expected=frame%origin+matmul(frame%axes,[15,30,5]*1.0_rk)
        call ut%test(ti)%check(name='Moved datum and resized solid drive a linked local frame',group=group, &
            res=design%err%ok.and.norm2(top%origin-expected)<tol.and.norm2(solid%cmp_Xg(zero)-expected)<tol,expected=.true.)
        ti=ti+1
        call design%boundary('Side','Body','u_min')
        call design%get_frame('Side',top)
        call ut%test(ti)%check(name='Side face frame points out of the volume',group=group, &
            res=norm2(top%axes(:,3)+frame%axes(:,1)),expected=0.0_rk,tol=tol)
        ti=ti+1
        before=design%revision()
        call design%boundary('Edge','Top','w_max')
        call ut%test(ti)%check(name='A surface cannot provide a W boundary',group=group, &
            res=.not.design%err%ok.and.design%revision()==before,expected=.true.)
        ti=ti+1
        call design%err%reset()
        call design%point('Middle','Top',[1.1_rk,0.0_rk])
        call ut%test(ti)%check(name='Reject out of range parametric anchors',group=group, &
            res=.not.design%err%ok.and.design%revision()==before,expected=.true.)
        ti=ti+1
        call design%err%reset()
        call design%set_frame('Datum',source='Top')
        call ut%test(ti)%check(name='Detect cyclic placement through face and frame',group=group, &
            res=.not.design%err%ok.and.design%revision()==before,expected=.true.)
        ti=ti+1
        call design%err%reset()
        call design%boundary('Top','Side','v_max')
        call ut%test(ti)%check(name='Changing a referenced face into an edge is atomic',group=group, &
            res=.not.design%err%ok.and.design%revision()==before,expected=.true.)
        ti=ti+1
        call design%err%reset()
        call design%boundary('Top','Edge','min')
        call ut%test(ti)%check(name='Reject cycle through a dependent edge',group=group, &
            res=.not.design%err%ok.and.design%revision()==before,expected=.true.)
        ti=ti+1
        call design%err%reset()
        id=design%id('Top')
        call design%detach('Top')
        call design%dependencies('Top',inputs=inputs)
        before=design%revision('Cap')
        call design%set_value('W',40.0_rk)
        call design%get_point('Middle',xyz)
        call ut%test(ti)%check(name='Detached face freezes descendants without invalidating them',group=group, &
            res=size(inputs)==0.and.design%revision('Cap')==before.and.norm2(xyz-expected)<tol,expected=.true.)
        ti=ti+1
        call design%boundary('Top','Body','w_max')
        call design%get_point('Middle',xyz)
        expected=frame%origin+matmul(frame%axes,[20,40,5]*1.0_rk)
        call ut%test(ti)%check(name='Reattach the named face in place',group=group, &
            res=design%err%ok.and.design%id('Top')==id.and.norm2(xyz-expected)<tol,expected=.true.)
        ti=ti+1
        call design%point('Center','Body',[0.5_rk,0.5_rk,0.5_rk])
        call design%get_point('Center',xyz)
        call ut%test(ti)%check(name='Volume anchor follows its true parametric position',group=group, &
            res=norm2(xyz-expected+2.5_rk*frame%axes(:,3)),expected=0.0_rk,tol=tol)
        ti=ti+1
    end subroutine

    subroutine check_instances(ut,ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(parametric_model) :: design
        type(geometry_pattern) :: copies
        integer :: visited,rebuilt
        integer(int64) :: before
        real(rk) :: xyz(3)

        call design%set_parameter('Pitch','4')
        call design%rectangle('Tile','min(2,Pitch)','4')
        copies=geometry_pattern(mode=linear_pattern,copies=1000000,direction=[10,0,0]*1.0_rk)
        call design%pattern('Tiles','Tile',copies)
        call design%instance('Last tile','Tiles',copies%copies)
        call design%statistics(visited,rebuilt)
        call ut%test(ti)%check(name='Resolve only the named copy of a million placements',group=group, &
            res=design%err%ok.and.rebuilt==1.and.visited==1,expected=.true.)
        ti=ti+1
        call design%point('Center','Last tile',[0.5_rk,0.5_rk])
        before=design%revision('Last tile')
        call design%set_value('Pitch',3.0_rk)
        call design%statistics(visited,rebuilt)
        call ut%test(ti)%check(name='An unchanged pattern source reuses its placed geometry',group=group, &
            res=rebuilt==0.and.design%revision('Last tile')==before,expected=.true.)
        ti=ti+1
        before=design%revision()
        copies%copies=2
        call design%pattern('Tiles','Tile',copies)
        call ut%test(ti)%check(name='Missing instance rolls back the pattern change',group=group, &
            res=.not.design%err%ok.and.index(design%message(),'Last tile')>0.and.design%revision()==before,expected=.true.)
        ti=ti+1
        call design%err%reset()
        call design%get_point('Center',xyz)
        call ut%test(ti)%check(name='Preserve previous placement on failure',group=group, &
            res=xyz(1),expected=10000001.0_rk,tol=tol)
        ti=ti+1
        call design%boundary('Ambiguous','Tiles','u_max')
        call ut%test(ti)%check(name='Whole pattern cannot stand in for one member',group=group, &
            res=.not.design%err%ok.and.index(design%message(),'Ambiguous pattern reference')>0,expected=.true.)
        ti=ti+1
        call design%err%reset()
        call design%instance('Last tile','Tiles',2)
        call design%pattern('Tiles','Tile',copies)
        call design%get_point('Center',xyz)
        call ut%test(ti)%check(name='Explicit instance reassignment permits shrinking the pattern',group=group, &
            res=xyz(1),expected=21.0_rk,tol=tol)
        ti=ti+1
    end subroutine

    subroutine check_storage(ut,ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(parametric_model) :: design,restored,other,duplicate
        type(coordinate_frame) :: frame
        type(geometry_pattern) :: copies
        integer :: unit,id
        integer, allocatable :: ids(:)
        real(rk) :: xyz(3),value
        integer(int64) :: before
        character(:), allocatable :: formula

        open(newunit=unit,status='scratch',access='stream',form='unformatted')
        call design%set_parameters([character(6) :: 'Length','W'],[character(6) :: '2 * W','20 mm'])
        call design%rename('W','Width')
        call design%set_value('Width',30.0_rk)
        frame%origin=[1,2,3]*1.0_rk
        call design%set_frame('Fixture',frame)
        call design%rectangle('Base','Width','Length',frame_name='Fixture')
        call design%extrude('Solid','Base','5 mm')
        copies=geometry_pattern(mode=linear_pattern,copies=2,direction=[10,0,0]*1.0_rk)
        call design%pattern('Row','Solid',copies)
        call design%instance('Copy','Row',2)
        call design%boundary('Top','Copy','w_max')
        call design%point('Tip','Top',[1,1]*1.0_rk)
        call design%rename('Copy','Last')
        id=design%id('Tip')
        duplicate=design
        call duplicate%set_value('Width',10.0_rk)
        call duplicate%get_point('Tip',xyz)
        call ut%test(ti)%check(name='Copied model has independent graph and results',group=group, &
            res=duplicate%id('Tip')==id.and.norm2(xyz-[31,22,8])<tol,expected=.true.)
        ti=ti+1
        call design%write_design(unit)
        rewind(unit)
        call restored%read_design(unit)
        call restored%get_point('Tip',xyz)
        call ut%test(ti)%check(name='Restore handles, typed edits, forward references and named instances',group=group, &
            res=restored%err%ok.and.restored%id('Tip')==id.and.norm2(xyz-[51,62,8])<tol,expected=.true.)
        ti=ti+1
        rewind(unit)
        call restored%read_design(unit,'R_',ids)
        call restored%set_value('R_Width',12.0_rk)
        call restored%get_point('R_Tip',xyz)
        call restored%get_parameter('R_Length',value,formula)
        call ut%test(ti)%check(name='Import remaps geometry and formula bindings',group=group, &
            res=restored%err%ok.and.ids(id)==restored%id('R_Tip').and.formula=='2 * R_Width'.and. &
            norm2(xyz-[33,26,8])<tol,expected=.true.)
        ti=ti+1
        call restored%get_point('Tip',xyz)
        call ut%test(ti)%check(name='Imported edits never affect the original branch',group=group, &
            res=norm2(xyz-[51,62,8]),expected=0.0_rk,tol=tol)
        ti=ti+1
        before=restored%revision()
        rewind(unit)
        call restored%read_design(unit,'r_')
        call ut%test(ti)%check(name='Name collisions reject the whole import',group=group, &
            res=.not.restored%err%ok.and.restored%revision()==before,expected=.true.)
        ti=ti+1
        call restored%err%reset()
        call restored%rename('R_Width','W2')
        call restored%get_parameter('R_Length',value,formula)
        call ut%test(ti)%check(name='Renamed imported expression retains its source spans',group=group, &
            res=formula=='2 * W2',expected=.true.)
        ti=ti+1
        call other%set_length_unit('unitless')
        call other%set_parameter('Ratio','1')
        rewind(unit)
        call other%read_design(unit)
        call ut%test(ti)%check(name='Reject incompatible model units on import',group=group, &
            res=.not.other%err%ok.and.other%id('Tip')==0,expected=.true.)
        ti=ti+1
        close(unit)
        open(newunit=unit,status='scratch',access='stream',form='unformatted')
        call other%err%reset()
        call other%write_design(unit)
        rewind(unit)
        call other%read_design(unit,'Copy_')
        call ut%test(ti)%check(name='Unitless models retain their unit policy',group=group, &
            res=other%err%ok.and.other%id('Copy_Ratio')>0,expected=.true.)
        ti=ti+1
        close(unit)
        open(newunit=unit,status='scratch',access='stream',form='unformatted')
        call design%write_design(unit)
        rewind(unit)
        endfile(unit)
        rewind(unit)
        before=design%revision()
        call design%read_design(unit,'Partial_')
        call ut%test(ti)%check(name='Incomplete stream leaves all existing results untouched',group=group, &
            res=.not.design%err%ok.and.before==design%revision().and.design%id('Partial_Width')==0,expected=.true.)
        ti=ti+1
        close(unit)
    end subroutine

    subroutine check_snapshots(ut,ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(parametric_model) :: design,restored
        type(nurbs_curve) :: curve
        type(nurbs_surface) :: face
        type(nurbs_volume) :: solid
        type(geometry_pattern) :: copies
        integer :: unit
        real(rk) :: xyz(3),t(3)
        integer, allocatable :: inputs(:)

        call design%box('Block','10','20','30')
        call design%circle('Hole','4')
        copies=geometry_pattern(mode=linear_pattern,copies=1,direction=[5,0,0]*1.0_rk)
        call design%pattern('Shapes','Block',copies)
        call design%instance('Copy','Shapes',1)
        call design%detach('Copy')
        call design%boundary('Face','Block','w_max')
        call design%detach('Face')
        call design%pattern('Holes','Hole',copies)
        call design%instance('Rim','Holes',1)
        call design%detach('Rim')
        call design%point('Anchor','Rim',[0.0_rk])
        call design%detach('Anchor')
        call design%box('Block','2','3','4')
        open(newunit=unit,status='scratch',access='stream',form='unformatted')
        call design%write_design(unit)
        rewind(unit)
        call restored%read_design(unit)
        close(unit)
        call restored%get_point('Anchor',xyz)
        call restored%get_curve('Rim',curve)
        call restored%dependencies('Rim',inputs)
        call ut%test(ti)%check(name='Detached rational geometry and points survive reload',group=group, &
            res=restored%err%ok.and.size(inputs)==0.and.norm2(xyz-[9,0,0])<tol.and. &
            norm2(curve%cmp_Xg(0.0_rk)-xyz)<tol,expected=.true.)
        ti=ti+1
        t=1
        call restored%get_surface('Face',face)
        call restored%get_volume('Copy',solid)
        call ut%test(ti)%check(name='Frozen non-rational surface and volume preserve their exact shapes',group=group, &
            res=norm2(face%cmp_Xg(t(:2))-[10,20,30])<tol.and.norm2(solid%cmp_Xg(t)-[15,20,30])<tol,expected=.true.)
        ti=ti+1
        call restored%boundary('Face','Block','w_max')
        call restored%get_surface('Face',face)
        call ut%test(ti)%check(name='Reattach a frozen reference after reopening the design',group=group, &
            res=norm2(face%cmp_Xg(t(:2))-[2,3,4]),expected=0.0_rk,tol=tol)
        ti=ti+1
    end subroutine
end module forcad_test_model
