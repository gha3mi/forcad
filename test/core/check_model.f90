module forcad_test_model
    use, intrinsic :: iso_fortran_env, only: int64
    use forcad, only: rk, parametric_model, sketch_constraint, geometry_pattern, linear_pattern, coordinate_frame, make_coordinate_frame, &
        nurbs_curve, nurbs_surface, nurbs_volume, nurbs_multipatch_volume, multipatch_connection
    use forcad, only: design_response, design_definition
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

        call check_dimension_inputs(ut,ti)
        call check_feature_lifecycle(ut,ti)
        call check_parameters(ut,ti)
        call check_parameter_removal(ut,ti)
        call check_transactions(ut,ti)
        call check_value_edits(ut,ti)
        call check_construction(ut,ti)
        call check_dependencies(ut,ti)
        call check_assemblies(ut,ti)
        call check_spatial_frame(ut,ti)
        call check_spatial_angles(ut,ti)
        call check_spatial_lines(ut,ti)
        call check_spatial_rank(ut,ti)
        call check_spatial_errors(ut,ti)
        call check_study_spatial(ut,ti)
        call check_study_inputs(ut,ti)


        call check_sketch_profile(ut,ti)
        call check_sketch_solver(ut,ti)
        call check_sketch_errors(ut,ti)

        call check_mesh_rules(ut,ti)
        call check_oriented_mesh(ut,ti)
        call check_profiles(ut,ti)
        call check_sections(ut,ti)
        call check_placements(ut,ti)
        call check_edits(ut,ti)
        call check_names(ut,ti)
        call check_references(ut,ti)
        call check_instances(ut,ti)
        call check_storage(ut,ti)
        call check_snapshots(ut,ti)
    end subroutine

    subroutine check_dimension_inputs(ut,ti)
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(parametric_model) :: design
        type(coordinate_frame) :: frame
        integer :: dims(2,2),n
        integer,allocatable :: changed(:)
        integer(int64) :: rev
        real(rk) :: values(2),x
        logical :: driving,found

        call design%set_parameter('Width','20 mm')
        rev=design%revision()
        n=design%definition_count()
        call design%evaluate_inputs(['Span','Half'],[character(12)::'Half*4','Width/2'],values,dims)
        call ut%test(ti)%check(name='Live dimensions allow forward references without saving temporary names',group=group, &
            res=design%err%ok.and.all(values==[40,10]).and.all(dims(1,:)==1).and.design%revision()==rev.and. &
            design%id('Half')==0.and.design%definition_count()==n,expected=.true.)
        ti=ti+1
        call design%evaluate_inputs(['Width','Other'],['2','3'],values,dims)
        call ut%test(ti)%check(name='Live inputs cannot overwrite a parameter',group=group, &
            res=.not.design%err%ok.and.design%revision()==rev,expected=.true.)
        ti=ti+1
        call design%err%reset()
        call design%set_parameter('Height','2*Width')
        call design%get_parameter('Height',x,editable=driving)
        call design%rectangle('Face','Width','Height')
        call design%read_parameter(design%id('Height'),values(1),found,dims(:,1))
        call ut%test(ti)%check(name='Read an evaluated scalar directly by handle',group=group, &
            res=found.and.values(1)==x.and.all(dims(:,1)==[1,0]),expected=.true.)
        ti=ti+1
        call design%read_parameter(design%id('Face'),values(2),found)
        call ut%test(ti)%check(name='A feature cannot be read as a scalar',group=group, &
            res=.not.found.and.design%err%ok,expected=.true.)
        ti=ti+1
        rev=design%revision()
        call design%extrude('Plate','Face',5,direction=[0,0,0])
        call ut%test(ti)%check(name='Rejected extrusion keeps its cause and revision',group=group, &
            res=design%err%get_code()==1206.and.design%revision()==rev.and.design%id('Plate')==0,expected=.true.)
        ti=ti+1
        call design%err%reset()
        call design%extrude('Plate','Face',5,direction=[3,0,4])
        call design%end_face('Top','Plate')
        call design%get_frame('Top',frame)
        call ut%test(ti)%check(name='Oblique extrusion carries its end frame with it',group=group, &
            res=design%err%ok.and..not.driving.and.norm2(frame%origin-[3,0,4])<tol,expected=.true.)
        ti=ti+1
        call design%set_parameter('Width','30 mm',changed)
        call ut%test(ti)%check(name='Edit reports updated identifiers including dependent geometry',group=group, &
            res=design%err%ok.and.size(changed)==5.and.any(changed==design%id('Plate')),expected=.true.)
        ti=ti+1
        call design%discard_appended(n)
        call design%set_parameter('Height','5 mm')
        call design%set_parameter('Width','4*Height')
        call design%discard_appended(n)
        call ut%test(ti)%check(name='Removing a suffix cannot break retained dependencies',group=group, &
            res=.not.design%err%ok.and.design%definition_count()==2,expected=.true.)
        ti=ti+1
    end subroutine

    subroutine check_feature_lifecycle(ut,ti)
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(parametric_model) :: design,copy,rebuilt
        type(design_definition) :: info
        type(nurbs_volume) :: original,replayed
        class(*),allocatable :: fixed
        type(coordinate_frame) :: base,local,pose
        integer,allocatable :: ids(:),changes(:)
        integer :: face,solid,unit,status

        call design%set_parameter('Width','20 mm')
        call design%set_parameter('Unrelated','6 mm')
        call design%set_frame('Base',base)
        local%origin=[1,2,3]
        call design%rectangle('Face','Width','Width*2',local,'Base')
        call design%extrude('Plate','Face',5)
        face=design%id('Face')
        solid=design%id('Plate')
        base%origin=[4,5,6]
        base%axes=reshape([1,0,0,0,0,1,0,-1,0],[3,3])
        call design%set_frame('Base',base,changed=changes)
        call design%get_frame('Face',pose)
        call ut%test(ti)%check(name='Relative placement follows a rotated and translated frame',group=group, &
            res=design%err%ok.and.norm2(pose%origin-[5,2,8])<tol.and.any(changes==solid),expected=.true.)
        ti=ti+1
        open(newunit=unit,status='scratch',access='stream',form='unformatted')
        call design%write_branch(unit,[solid,face,solid],ids,status)
        rewind(unit)
        call copy%read_design(unit,'Part_')
        close(unit)
        call copy%set_parameter('Part_Width','25 mm',changes)
        call ut%test(ti)%check(name='A compact branch has its own frame and only its own inputs',group=group, &
            res=status==0.and.copy%err%ok.and.size(ids)==4.and.copy%id('Part_Unrelated')==0.and. &
            any(changes==copy%id('Part_Plate')),expected=.true.)
        ti=ti+1
        call design%freeze_features([design%id('Width')],.true.)
        call ut%test(ti)%check(name='Scalar parameters cannot be detached as geometry',group=group, &
            res=.not.design%err%ok,expected=.true.)
        ti=ti+1
        call design%err%reset()
        call design%freeze_features([face,face],.true.)
        call ut%test(ti)%check(name='Duplicate detach handles are rejected atomically',group=group, &
            res=.not.design%err%ok,expected=.true.)
        ti=ti+1
        call design%err%reset()
        call design%freeze_features([face],.true.)
        call design%set_parameter('Width','30 mm',changes)
        call ut%test(ti)%check(name='A detached profile keeps its exact shape',group=group, &
            res=design%err%ok.and.size(changes)==1,expected=.true.)
        ti=ti+1
        open(newunit=unit,status='scratch',access='stream',form='unformatted')
        call design%write_branch(unit,[solid],ids,status)
        rewind(unit)
        call copy%read_design(unit,'Fixed_')
        close(unit)
        call ut%test(ti)%check(name='Copy stops at a frozen profile and includes its NURBS snapshot',group=group, &
            res=status==0.and.copy%err%ok.and.size(ids)==2.and.copy%id('Fixed_Plate')>0,expected=.true.)
        ti=ti+1
        call design%get_definition(face,info,fixed)
        call rebuilt%add_snapshot('Sheet',fixed,info%placement)
        call rebuilt%extrude('Plate','Sheet',5)
        call rebuilt%get_volume('Plate',replayed)
        call design%get_volume('Plate',original)
        call ut%test(ti)%check(name='Fixed geometry and local axes reconstruct an identical extrusion',group=group, &
            res=rebuilt%err%ok.and.info%detached.and.info%rank==2.and. &
                maxval(abs(original%get_Xc()-replayed%get_Xc()))<tol,expected=.true.)
        ti=ti+1
        call rebuilt%add_snapshot('Sheet',fixed)
        call ut%test(ti)%check(name='A duplicate fixed input cannot replace another definition',group=group, &
            res=.not.rebuilt%err%ok.and.rebuilt%definition_count()==2,expected=.true.)
        ti=ti+1
        call design%freeze_features([face],.false.)
        call design%set_parameter('Width','40 mm',changes)
        call ut%test(ti)%check(name='Restoring a profile reinstates its consumers',group=group, &
            res=design%err%ok.and.any(changes==solid),expected=.true.)
        ti=ti+1
    end subroutine

    subroutine check_sketch_profile(ut,ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(parametric_model) :: design,restored
        type(coordinate_frame) :: frame
        type(nurbs_volume) :: solid
        type(nurbs_curve) :: curve
        type(sketch_constraint), parameter :: rules(*)=[sketch_constraint('fix',1), &
            sketch_constraint('horizontal',1,2),sketch_constraint('vertical',2,3), &
            sketch_constraint('horizontal',3,4),sketch_constraint('vertical',4,1), &
            sketch_constraint('dx',1,2,driver=1),sketch_constraint('dy',2,3,driver=2)]
        character(5), parameter :: sides(*)=['South','East ','North','West ']
        character(8), parameter :: dimensions(*)=[character(8) :: 'Width','2*Width']
        integer, parameter :: seed(4,2)=reshape([0,8,7,1,0,1,15,14],[4,2])
        integer :: i,free,unit,n,m,evaluated,rebuilt
        type(design_response) :: targets(4)
        real(rk), allocatable :: values(:),table(:,:)
        real(rk) :: slope
        integer(int64) :: rev
        integer, allocatable :: redundant(:)
        logical :: ok
        real(rk) :: volume,xyz(3)
        real(rk), allocatable :: points(:,:)

        call make_coordinate_frame([3,5,7]*1.0_rk,[1,0,0]*1.0_rk,[0,1,1]*1.0_rk,frame,ok)
        call design%set_frame('Datum',frame)
        call design%set_parameter('Width','20 mm')
        call design%sketch('Outline',seed,rules,dimensions,closed=.true.,frame_name='Datum')
        call design%get_sketch('Outline',points,free,redundant)
        ok=ok.and.design%err%ok
        if (ok) ok=free==0.and.size(redundant)==0.and.all(shape(points)==[4,2])
        if (ok) ok=maxval(abs(points-reshape([0,20,20,0,0,0,40,40],[4,2])))<tol
        call ut%test(ti)%check(name='Fully constrained rectangle in local XY',group=group,res=ok,expected=.true.)
        ti=ti+1
        call design%get_curve('Outline',curve)
        ok=design%err%ok
        if (ok) ok=curve%get_nc()==5.and.all(curve%get_Xc(1)==curve%get_Xc(5))
        if (ok) ok=norm2(frame%point_to_local(curve%get_Xc(3))-[20,40,0])<tol
        call ut%test(ti)%check(name='Closed sketch maps to a tilted NURBS curve',group=group,res=ok,expected=.true.)
        ti=ti+1
        rev=design%revision()
        call design%sketch('Outline',seed,rules,dimensions,closed=.true.,frame_name='Datum')
        call ut%test(ti)%check(name='Unchanged sketch definition skips rebuild',group=group, &
            res=design%err%ok.and.design%revision()==rev,expected=.true.)
        ti=ti+1
        do i=1,4
            call design%sketch_edge(sides(i),'Outline',i)
        end do
        call design%fill('Face',sides)
        call design%set_parameter('Depth','5 mm')
        call design%extrude('Plate','Face','Depth')
        call design%get_volume('Plate',solid)
        volume=0
        if (design%err%ok) call solid%cmp_volume(volume)
        call ut%test(ti)%check(name='Tilted sketch edges drive a 20 by 40 by 5 plate',group=group, &
            res=volume,expected=4000.0_rk,tol=4000*tol)
        ti=ti+1
        rev=design%revision()
        call design%statistics(n,m)
        call design%design_sweep('Width',[10,20,20,30]*1.0_rk,'Plate',values)
        ok=design%err%ok
        if (ok) ok=norm2(values-[1000,4000,4000,9000])<10000*tol
        call ut%test(ti)%check(name='Ordered sweep of a tilted sketch, fill and extrusion',group=group,res=ok,expected=.true.)
        ti=ti+1
        call design%sensitivity('Width','Plate',slope)
        call ut%test(ti)%check(name='Plate volume follows both constrained sides',group=group,res=slope, &
            expected=400.0_rk,tol=400*sqrt(epsilon(slope)))
        ti=ti+1
        targets(1)=design_response('Outline')
        targets(2)=design_response('Outline',axis=2,vertex=3)
        targets(3)=design_response('Face')
        targets(4)=design_response('Plate')
        call design%design_sweep(['Width','Depth'],reshape([10,30,3,7]*1.0_rk,[2,2]),targets,table)
        ok=design%err%ok
        if (ok) ok=all(shape(table)==[2,4])
        if (ok) ok=norm2(table-reshape([60,180,20,60,200,1800,600,12600],[2,4]))<15000*tol
        call ut%test(ti)%check(name='One row sets both drivers and reads four dependent results',group=group,res=ok,expected=.true.)
        ti=ti+1
        call design%sensitivity(['Width','Depth'],targets,table,steps=[0.1_rk,0.2_rk])
        ok=design%err%ok
        if (ok) ok=all(shape(table)==[4,2])
        if (ok) ok=norm2(table-reshape([6,2,80,400,0,0,0,800],[4,2]))<800*sqrt(epsilon(slope))
        call ut%test(ti)%check(name='Jacobian of perimeter, local Y, area and volume',group=group,res=ok,expected=.true.)
        ti=ti+1
        call design%statistics(evaluated,rebuilt)
        ok=design%err%ok.and.design%revision()==rev.and.design%revision('Plate')==rev.and.evaluated==n.and.rebuilt==m
        call design%get_volume('Plate',solid)
        if (design%err%ok) call solid%cmp_volume(volume)
        call ut%test(ti)%check(name='Studies preserve live solid, revisions and edit statistics',group=group, &
            res=ok.and.abs(volume-4000)<4000*tol,expected=.true.)
        ti=ti+1
        call design%box('Unrelated',1,2,3)
        rev=design%revision('Unrelated')
        call design%rename('Width','Span')
        call design%set_value('Span',30.0_rk)
        call design%statistics(n,m)
        call design%get_volume('Plate',solid)
        if (design%err%ok) call solid%cmp_volume(volume)
        call ut%test(ti)%check(name='Renamed dimension resizes plate and leaves other branches unchanged',group=group, &
            res=design%err%ok.and.design%revision('Unrelated')==rev.and.n==8.and.m==7.and.abs(volume-9000)<9000*tol,expected=.true.)
        ti=ti+1
        frame%origin=frame%origin+frame%vector_to_world([0,0,5]*1.0_rk)
        call design%set_frame('Datum',frame)
        call design%boundary('Corner','North','left')
        call design%get_point('Corner',xyz)
        call ut%test(ti)%check(name='Shared datum moves the linked sketch corners',group=group, &
            res=design%err%ok.and.norm2(frame%point_to_local(xyz)-[30,60,0])<tol,expected=.true.)
        ti=ti+1
        rev=design%revision()
        call design%set_value('Span',0.0_rk)
        ok=.not.design%err%ok.and.design%revision()==rev
        call design%err%reset()
        call design%get_volume('Plate',solid)
        if (design%err%ok) call solid%cmp_volume(volume)
        call ut%test(ti)%check(name='Collapsed edge restores the previous solid and dimensions',group=group, &
            res=ok.and.design%err%ok.and.abs(volume-9000)<9000*tol,expected=.true.)
        ti=ti+1
        call design%sketch('Outline',seed(:3,:),rules(:3),closed=.true.,frame_name='Datum')
        call ut%test(ti)%check(name='Reject topology change with dependent sketch edges',group=group, &
            res=.not.design%err%ok.and.design%revision()==rev,expected=.true.)
        ti=ti+1
        call design%err%reset()
        open(newunit=unit,status='scratch',access='stream',form='unformatted')
        call design%write_design(unit)
        rewind(unit)
        call restored%rectangle('Outline',5,5)
        call restored%read_design(unit,prefix='Copy')
        close(unit)
        call restored%set_value('CopySpan',10.0_rk)
        call restored%get_volume('CopyPlate',solid)
        if (restored%err%ok) call solid%cmp_volume(volume)
        call ut%test(ti)%check(name='Imported sketch rebinds dimensions, frame and filled solid',group=group, &
            res=design%err%ok.and.restored%err%ok.and.abs(volume-1000)<1000*tol,expected=.true.)
        ti=ti+1
        call design%sketch_edge('Fixed','Outline',2)
        call design%detach('Fixed')
        call design%set_value('Span',10.0_rk)
        call design%get_curve('Fixed',curve)
        ok=design%err%ok
        if (ok) ok=norm2(frame%point_to_local(curve%get_Xc(2))-[30,60,0])<tol
        call ut%test(ti)%check(name='Detached segment keeps its previous endpoints',group=group,res=ok,expected=.true.)
        ti=ti+1
    end subroutine

    subroutine check_sketch_solver(ut,ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(parametric_model) :: design
        integer, parameter :: seed(2,2)=reshape([0,2,0,2],[2,2])
        type(sketch_constraint), parameter :: length_rule=sketch_constraint('distance',1,2,driver=1)
        type(sketch_constraint), parameter :: fixed=sketch_constraint('fix',1)
        real(rk), allocatable :: p(:,:)
        integer, allocatable :: redundant(:)
        integer :: free
        logical :: ok
        integer(int64) :: rev

        call design%set_parameter('Slope','30 deg')
        call design%sketch('Ray',seed,[fixed,length_rule,sketch_constraint('angle',1,2,driver=2)], &
            [character(6) :: '10 mm','Slope'])
        call design%get_sketch('Ray',p,free,redundant)
        ok=design%err%ok
        if (ok) ok=free==0.and.size(redundant)==0.and.norm2(p(2,:)-[sqrt(75.0_rk),5.0_rk])<10*tol
        call ut%test(ti)%check(name='Solve a dimensioned angle and distance together',group=group,res=ok,expected=.true.)
        ti=ti+1
        call design%set_parameter('Slope','-45 deg')
        call design%get_sketch('Ray',p)
        ok=design%err%ok
        if (ok) ok=norm2(p(2,:)-sqrt(50.0_rk)*[1,-1])<10*tol
        call ut%test(ti)%check(name='Signed sketch angle follows a parameter edit',group=group,res=ok,expected=.true.)
        ti=ti+1
        call design%sketch('Corner',reshape([0,5,7,0,0,4],[3,2]),[fixed,sketch_constraint('fix',2), &
            sketch_constraint('equal',1,2,2,3),sketch_constraint('perpendicular',1,2,2,3)])
        call design%get_sketch('Corner',p,free)
        ok=design%err%ok
        if (ok) ok=free==0.and.norm2(p(3,:)-[5,5])<5*tol
        call ut%test(ti)%check(name='Equal perpendicular edges share a corner',group=group,res=ok,expected=.true.)
        ti=ti+1
        call design%sketch('Turn',reshape([0,0,-3,0,4,5],[3,2]),[fixed,sketch_constraint('fix',2), &
            sketch_constraint('angle',1,2,2,3,driver=1),sketch_constraint('distance',2,3,driver=2)], &
            [character(8) :: '90 deg','3 mm'])
        call design%get_sketch('Turn',p,free)
        ok=design%err%ok
        if (ok) ok=free==0.and.norm2(p(3,:)-[-3,4])<5*tol
        call ut%test(ti)%check(name='Directed angle between two sketch segments',group=group,res=ok,expected=.true.)
        ti=ti+1
        call design%sketch('Return',reshape([0,4,4,1,0,0,3,2],[4,2]),[fixed,sketch_constraint('fix',2), &
            sketch_constraint('fix',3),sketch_constraint('parallel',1,2,3,4),sketch_constraint('x',4,driver=1)],[0])
        call design%get_sketch('Return',p,free)
        ok=design%err%ok
        if (ok) ok=free==0.and.norm2(p(4,:)-[0,3])<5*tol
        call ut%test(ti)%check(name='Parallel edges can point in opposite directions',group=group,res=ok,expected=.true.)
        ti=ti+1
        call design%sketch('Open',seed,[length_rule],[6])
        call design%get_sketch('Open',p,free)
        ok=design%err%ok
        if (ok) ok=free==3.and.abs(norm2(p(2,:)-p(1,:))-6)<tol.and.norm2(sum(p,dim=1)-[2,2])<tol
        call ut%test(ti)%check(name='Underconstrained length reports three free motions',group=group,res=ok,expected=.true.)
        ti=ti+1
        call design%sketch('Repeat',seed,[fixed,sketch_constraint('horizontal',1,2),length_rule,length_rule, &
            sketch_constraint('dy',1,2,driver=2)],[3,0])
        call design%get_sketch('Repeat',p,free,redundant)
        ok=design%err%ok
        if (ok) ok=size(redundant)==2.and.free==0
        if (ok) ok=all(redundant==[4,5]).and.norm2(p(2,:)-[3,0])<tol
        call ut%test(ti)%check(name='Redundant linear and nonlinear constraints identified by index',group=group,res=ok,expected=.true.)
        ti=ti+1
        call design%sketch('Joint',reshape([0,3,3,1,0,0,2,3],[4,2]),[fixed,sketch_constraint('coincident',1,4)])
        call design%get_sketch('Joint',p,free)
        ok=design%err%ok
        if (ok) ok=free==4.and.all(p(1,:)==p(4,:))
        call ut%test(ti)%check(name='Coincident vertices share coordinates',group=group,res=ok,expected=.true.)
        ti=ti+1
        call design%sketch('Pairs',reshape([0,4,9,10,0,1,3,5],[4,2]),[length_rule,sketch_constraint('distance',3,4,driver=1)],[2.5_rk])
        call design%get_sketch('Pairs',p,free)
        ok=design%err%ok
        if (ok) ok=free==6.and.abs(norm2(p(1,:)-p(2,:))-2.5_rk)<tol.and.abs(norm2(p(3,:)-p(4,:))-2.5_rk)<tol
        call ut%test(ti)%check(name='Independent systems share one dimension',group=group,res=ok,expected=.true.)
        ti=ti+1
        call design%set_parameter('Length','5 mm')
        call design%sketch('Span',seed,[fixed,sketch_constraint('horizontal',1,2), &
            sketch_constraint('dx',1,2,driver=1),length_rule],[character(6) :: 'Length'])
        rev=design%revision()
        call design%set_value('Length',-3.0_rk)
        ok=design%err%get_code()==1691.and.index(design%message(),'Constraint 4')>0.and.design%revision()==rev
        call design%err%reset()
        call design%get_sketch('Span',p)
        if (design%err%ok) ok=ok.and.norm2(p(2,:)-[5,0])<tol
        call ut%test(ti)%check(name='Infeasible edit names the offending rule and preserves previous sketch',group=group, &
            res=ok.and.design%err%ok,expected=.true.)
        ti=ti+1
    end subroutine

    subroutine check_sketch_errors(ut,ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(parametric_model) :: design
        integer, parameter :: seed(2,2)=reshape([0,2,0,2],[2,2])
        type(sketch_constraint), parameter :: fixed=sketch_constraint('fix',1), &
            length_rule=sketch_constraint('distance',1,2,driver=1),slope=sketch_constraint('angle',1,2,driver=1)
        type(sketch_constraint), parameter :: invalid(*)=[sketch_constraint('vertical',1,3),sketch_constraint('dx',1,2), &
            sketch_constraint('fix',1,2),sketch_constraint('unknown',1),sketch_constraint('parallel',1,2,1), &
            sketch_constraint('coincident',1,1),sketch_constraint('horizontal',1,2,driver=1)]
        integer :: i,free
        logical :: ok
        real(rk), allocatable :: p(:,:)
        real(rk), parameter :: distant(3,2)=reshape([0.0_rk,2.0_rk,1.0e15_rk,0.0_rk,0.0_rk,0.0_rk],[3,2])

        ok=.true.
        do i=1,size(invalid)
            call design%sketch('Bad',seed,[invalid(i)])
            ok=ok.and..not.design%err%ok.and.design%id('Bad')==0.and.index(design%message(),'Constraint 1')>0
            call design%err%reset()
        end do
        call ut%test(ti)%check(name='Reject malformed constraints before evaluating vertices',group=group,res=ok,expected=.true.)
        ti=ti+1
        call design%sketch('Bad',seed,[length_rule],['90 deg'])
        ok=.not.design%err%ok
        call design%err%reset()
        call design%sketch('Bad',seed,[slope],['10 mm'])
        ok=ok.and..not.design%err%ok
        call design%err%reset()
        call design%sketch('Bad',seed,[slope,length_rule],[1])
        call ut%test(ti)%check(name='Sketch validates angular and length units including shared dimensions',group=group, &
            res=ok.and..not.design%err%ok,expected=.true.)
        ti=ti+1
        call design%err%reset()
        call design%sketch('Bad',seed,[fixed,sketch_constraint('x',1,driver=1)],[1])
        call ut%test(ti)%check(name='Conflicting fixed coordinate reports constraint index',group=group, &
            res=.not.design%err%ok.and.index(design%message(),'Constraint 2')>0,expected=.true.)
        ti=ti+1
        call design%err%reset()
        call design%sketch('Bad',seed,[length_rule,sketch_constraint('distance',1,2,driver=2)],[1,2])
        call ut%test(ti)%check(name='Different lengths on one edge cannot silently average',group=group, &
            res=.not.design%err%ok.and.design%id('Bad')==0,expected=.true.)
        ti=ti+1
        call design%err%reset()
        call design%sketch('Bad',seed,[fixed],closed=.true.)
        ok=.not.design%err%ok
        call design%err%reset()
        call design%sketch('Bad',seed,[fixed],[1])
        call ut%test(ti)%check(name='Reject two point closed sketch and unused dimensions',group=group, &
            res=ok.and..not.design%err%ok,expected=.true.)
        ti=ti+1
        call design%err%reset()
        call design%set_parameter('Pitch','2 cm')
        call design%sketch('Edge',reshape([character(6) :: 'Pitch','5 mm','2 mm','6 mm'],[2,2]), &
            [fixed,sketch_constraint('dx',1,2,driver=1),sketch_constraint('horizontal',1,2)],['-Pitch'])
        call design%set_value('Pitch',25.0_rk)
        call design%get_sketch('Edge',p,free)
        ok=design%err%ok
        if (ok) ok=free==0.and.maxval(abs(p-reshape([25,0,2,2],[2,2])))<tol
        call ut%test(ti)%check(name='Fixed local point and signed offset share a parameter',group=group,res=ok,expected=.true.)
        ti=ti+1
        call design%sketch_edge('Missing','Edge',2)
        call ut%test(ti)%check(name='Open profile has no closing edge',group=group,res=design%err%ok,expected=.false.)
        ti=ti+1
        call design%err%reset()
        call design%sketch('Aligned',reshape([0,0,0,2],[2,2]),[fixed,sketch_constraint('horizontal',1,2),length_rule],[4])
        ok=design%err%ok
        if (ok) call design%get_sketch('Aligned',p,free)
        if (ok) ok=free==0.and.norm2(p(2,:)-[4,0])<tol
        call ut%test(ti)%check(name='Horizontal distance can start from a vertical seed',group=group,res=ok,expected=.true.)
        ti=ti+1
        call design%err%reset()
        call design%sketch('Conflict',distant,[fixed,sketch_constraint('x',1,driver=1)],[1])
        ok=.not.design%err%ok
        call design%err%reset()
        call design%sketch('Local',distant,[fixed,length_rule,sketch_constraint('angle',1,2,driver=2)],[character(6) :: '5 mm','90 deg'])
        if (design%err%ok) call design%get_sketch('Local',p,free)
        if (design%err%ok) ok=ok.and.free==2.and.norm2(p(2,:)-[0,5])<tol
        call ut%test(ti)%check(name='Distant vertex cannot mask a local constraint error',group=group, &
            res=ok.and.design%err%ok,expected=.true.)
        ti=ti+1
    end subroutine

    subroutine check_spatial_frame(ut,ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(parametric_model) :: design,restored
        type(coordinate_frame) :: frame
        type(nurbs_curve) :: curve
        type(sketch_constraint), parameter :: rules(*)=[sketch_constraint('fix',1), &
            sketch_constraint('dx',1,2,driver=1),sketch_constraint('distance_xy',1,2,driver=2), &
            sketch_constraint('distance',1,2,driver=3)]
        integer, parameter :: seed(2,3)=reshape([0,3,0,4,0,10],[2,3])
        character(6), parameter :: dimensions(*)=[character(6) :: '3 mm','5 mm','Length']
        integer :: free,unit
        integer(int64) :: rev
        real(rk), allocatable :: p(:,:)
        logical :: ok

        call make_coordinate_frame([3,5,7]*1.0_rk,[1,1,0]*1.0_rk,[1,-1,2]*1.0_rk,frame,ok)
        call design%set_frame('Datum',frame)
        call design%set_parameter('Length','13 mm')
        call design%sketch('Brace',seed,rules,dimensions,frame_name='Datum')
        call design%get_sketch('Brace',p,free)
        ok=ok.and.design%err%ok
        if (ok) ok=free==0.and.all(shape(p)==[2,3])
        if (ok) ok=norm2(p(2,:)-[3,4,12])<10*tol
        call ut%test(ti)%check(name='Spatial length 13 with a 5 mm projection on tilted XY',group=group,res=ok,expected=.true.)
        ti=ti+1
        call design%sketch_edge('Edge','Brace',1)
        call design%get_curve('Edge',curve)
        ok=design%err%ok
        if (ok) ok=norm2(curve%get_Xc(2)-frame%point_to_world([3,4,12]*1.0_rk))<10*tol
        call ut%test(ti)%check(name='Spatial sketch edge retains local Z in world coordinates',group=group,res=ok,expected=.true.)
        ti=ti+1
        rev=design%revision()
        call design%set_value('Length',4.0_rk)
        ok=.not.design%err%ok.and.design%revision()==rev
        call design%err%reset()
        call design%get_curve('Edge',curve)
        if (design%err%ok) ok=ok.and.abs(norm2(curve%get_Xc(2)-curve%get_Xc(1))-13)<10*tol
        call ut%test(ti)%check(name='Reject length shorter than projection and preserve edge',group=group, &
            res=ok.and.design%err%ok,expected=.true.)
        ti=ti+1
        frame%origin=frame%origin+frame%vector_to_world([0,0,5]*1.0_rk)
        call design%set_frame('Datum',frame)
        call design%get_curve('Edge',curve)
        ok=design%err%ok
        if (ok) ok=norm2(frame%point_to_local(curve%get_Xc(2))-[3,4,12])<10*tol
        call ut%test(ti)%check(name='Spatial edge follows a 5 mm local Z shift',group=group,res=ok,expected=.true.)
        ti=ti+1
        call design%sketch('Flat',seed(:,:2),rules(:2),[3])
        open(newunit=unit,status='scratch',access='stream',form='unformatted')
        call design%write_design(unit)
        rewind(unit)
        call restored%read_design(unit,prefix='Copy')
        close(unit)
        call restored%set_value('CopyLength',sqrt(50.0_rk))
        call restored%get_curve('CopyEdge',curve)
        ok=design%err%ok.and.restored%err%ok
        if (ok) ok=norm2(frame%point_to_local(curve%get_Xc(2))-[3,4,5])<10*tol
        call restored%get_sketch('CopyFlat',p,free)
        if (restored%err%ok) ok=ok.and.size(p,2)==2.and.free==1
        call ut%test(ti)%check(name='Mixed XY and XYZ checkpoint preserves dimensions and links',group=group, &
            res=ok.and.restored%err%ok,expected=.true.)
        ti=ti+1
        call design%sketch('Flat',seed,rules(:2),[3])
        call design%get_sketch('Flat',p,free)
        ok=design%err%ok
        if (ok) ok=size(p,2)==3.and.free==2
        call ut%test(ti)%check(name='Third column releases the local depth coordinate',group=group,res=ok,expected=.true.)
        ti=ti+1
    end subroutine

    subroutine check_spatial_angles(ut,ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(parametric_model) :: design
        type(sketch_constraint), parameter :: fixed=sketch_constraint('fix',1)
        integer, parameter :: seed(2,3)=reshape([0,2,0,3,0,4],[2,3])
        real(rk), allocatable :: p(:,:)
        integer :: free,i
        real(rk) :: theta
        logical :: ok

        call design%sketch('Ray',seed,[fixed,sketch_constraint('distance',1,2,driver=1), &
            sketch_constraint('angle',1,2,driver=2),sketch_constraint('angle_yz',1,2,driver=3)], &
            [character(8) :: '10 mm','60 deg','30 deg'])
        call design%get_sketch('Ray',p,free)
        ok=design%err%ok
        if (ok) ok=free==0.and.norm2(p(2,:)-[5.0_rk,7.5_rk,sqrt(75.0_rk)/2])<10*tol
        call ut%test(ti)%check(name='True spatial angle and local YZ bearing',group=group,res=ok,expected=.true.)
        ti=ti+1
        call design%sketch('Slope',seed,[fixed,sketch_constraint('distance_xz',1,2,driver=1), &
            sketch_constraint('angle_xz',1,2,driver=2)],[character(8) :: '8 mm','-30 deg'])
        call design%get_sketch('Slope',p,free)
        ok=design%err%ok
        if (ok) ok=free==1.and.norm2(p(2,:)-[sqrt(48.0_rk),3.0_rk,-4.0_rk])<10*tol
        call ut%test(ti)%check(name='Signed XZ projection leaves Y free',group=group,res=ok,expected=.true.)
        ti=ti+1
        call design%sketch('Bearing',seed,[fixed,sketch_constraint('distance_yz',1,2,driver=1), &
            sketch_constraint('angle_xy',1,2,driver=2),sketch_constraint('z',2,driver=3)], &
            [character(8) :: '5 mm','45 deg','3 mm'])
        call design%get_sketch('Bearing',p,free)
        ok=design%err%ok
        if (ok) ok=free==0.and.norm2(p(2,:)-[4,4,3])<10*tol
        call ut%test(ti)%check(name='Multiple projections share the same local vertex',group=group,res=ok,expected=.true.)
        ti=ti+1
        call design%sketch('Axes',reshape([1,4,5,4,2,3,6,8,3,4,7,9],[4,3]),[fixed,sketch_constraint('horizontal',1,2), &
            sketch_constraint('vertical',2,3),sketch_constraint('along_z',3,4),sketch_constraint('dz',3,4,driver=1)],[5])
        call design%get_sketch('Axes',p,free)
        ok=design%err%ok
        if (ok) ok=free==2.and.all(abs(p(2:3,3)-3)<tol).and.abs(p(4,3)-8)<tol.and.norm2(p(4,:2)-p(3,:2))<tol
        call ut%test(ti)%check(name='Signed local Z offset and axis alignment',group=group,res=ok,expected=.true.)
        ti=ti+1

        call design%set_parameter('Turn','90 deg')
        call design%sketch('Sweep',reshape([0,0,0,3,0,4],[2,3]),[fixed,sketch_constraint('distance',1,2,driver=1), &
            sketch_constraint('angle',1,2,driver=2),sketch_constraint('dz',1,2,driver=3)], &
            [character(8) :: '10 mm','Turn','0 mm'])
        ok=design%err%ok
        do i=0,180
            if (.not.ok) exit
            theta=(i/180.0_rk)*acos(-1.0_rk)
            call design%set_value('Turn',theta)
            call design%get_sketch('Sweep',p,free)
            ok=design%err%ok
            if (ok) ok=free==0.and.norm2(p(2,:)-[10*cos(theta),10*sin(theta),0.0_rk])<10*tol
        end do
        call ut%test(ti)%check(name='Spatial angle sweep keeps the starting side through 0 and 180 degrees',group=group, &
            res=ok,expected=.true.)
        ti=ti+1
    end subroutine

    subroutine check_spatial_lines(ut,ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(parametric_model) :: design
        integer, parameter :: seed(4,3)=reshape([0,5,2,2,0,0,-1,2,0,0,3,3],[4,3])
        type(sketch_constraint), parameter :: anchors(*)=[sketch_constraint('fix',1),sketch_constraint('fix',2), &
            sketch_constraint('fix',3)]
        type(sketch_constraint), parameter :: right_angle=sketch_constraint('perpendicular',1,2,3,4), &
            shared_plane=sketch_constraint('coplanar',1,2,3,4),distance=sketch_constraint('line_distance',1,2,3,4,1), &
            parallel=sketch_constraint('parallel',1,2,3,4)
        real(rk), allocatable :: p(:,:)
        integer, allocatable :: redundant(:)
        integer :: free
        logical :: ok
        integer(int64) :: rev

        call design%sketch('Skew',seed,[anchors,sketch_constraint('fix',4),right_angle,distance],[3])
        call design%get_sketch('Skew',p,free,redundant)
        ok=design%err%ok
        if (ok) ok=free==0.and.size(redundant)==2.and.norm2(p-seed)<tol
        if (ok) ok=all(redundant==[5,6])
        call ut%test(ti)%check(name='Orthogonal skew lines are 3 mm apart',group=group,res=ok,expected=.true.)
        ti=ti+1
        rev=design%revision()
        call design%sketch('Skew',seed,[anchors,sketch_constraint('fix',4),shared_plane])
        ok=.not.design%err%ok.and.design%revision()==rev.and.index(design%message(),'Constraint 5')>0
        call ut%test(ti)%check(name='Fixed skew lines cannot share a plane',group=group,res=ok,expected=.true.)
        ti=ti+1
        call design%err%reset()
        call design%sketch('Level',seed,[anchors(:2),right_angle,shared_plane,sketch_constraint('vertical',3,4)])
        call design%get_sketch('Level',p,free)
        ok=design%err%ok
        if (ok) ok=free==3.and.maxval(abs(p(:,3)))<tol
        call ut%test(ti)%check(name='Coplanarity removes out-of-plane offset',group=group,res=ok,expected=.true.)
        ti=ti+1
        call design%sketch('Gap',seed,[anchors(:2),sketch_constraint('vertical',3,4),distance],[7])
        call design%get_sketch('Gap',p,free)
        ok=design%err%ok
        if (ok) ok=free==3.and.maxval(abs(p(3:4,3)-7))<10*tol
        call ut%test(ti)%check(name='Change skew distance along the common normal',group=group,res=ok,expected=.true.)
        ti=ti+1
        call design%sketch('Tilt',seed,[anchors,sketch_constraint('x',4,driver=2),sketch_constraint('y',4,driver=2),distance],[1,2])
        call design%get_sketch('Tilt',p,free)
        ok=design%err%ok
        if (ok) ok=free==0.and.abs(p(4,3)+1)<10*tol
        call ut%test(ti)%check(name='Skew distance changes with direction about a fixed point',group=group,res=ok,expected=.true.)
        ti=ti+1
        call design%sketch('Parallel',reshape([0,3,6,3,0,4,7,4,0,12,16,5],[4,3]),[anchors,parallel, &
            sketch_constraint('equal',1,2,3,4),parallel])
        call design%get_sketch('Parallel',p,free,redundant)
        ok=design%err%ok
        if (ok) ok=free==0.and.size(redundant)==1.and.norm2(p(4,:)-[3,3,4])<20*tol
        if (ok) ok=redundant(1)==6
        call ut%test(ti)%check(name='Antiparallel constraints consume two rotations only once',group=group,res=ok,expected=.true.)
        ti=ti+1
        call design%sketch('Turn',seed,[anchors,sketch_constraint('angle',1,2,3,4,1), &
            sketch_constraint('equal',1,2,3,4),sketch_constraint('dz',3,4,driver=2)],[character(6) :: '60 deg','0 mm'])
        call design%get_sketch('Turn',p,free)
        ok=design%err%ok
        if (ok) ok=free==0.and.norm2(p(4,:)-[4.5_rk,sqrt(75.0_rk)/2-1,3.0_rk])<10*tol
        call ut%test(ti)%check(name='Unsigned angle of two offset directions',group=group,res=ok,expected=.true.)
        ti=ti+1
        call design%sketch('Opposite',seed,[anchors,sketch_constraint('angle',1,2,3,4,1), &
            sketch_constraint('equal',1,2,3,4)],['180 deg'])
        call design%get_sketch('Opposite',p,free)
        ok=design%err%ok
        if (ok) ok=free==0.and.norm2(p(4,:)-[-3,-1,3])<10*tol
        call ut%test(ti)%check(name='A 180 degree angle selects the opposite direction',group=group,res=ok,expected=.true.)
        ti=ti+1
    end subroutine

    subroutine check_spatial_rank(ut,ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(parametric_model) :: design
        integer, parameter :: seed(4,3)=reshape([0,3,0,0,0,0,4,0,0,0,0,12],[4,3])
        type(sketch_constraint), parameter :: edges(*)=[sketch_constraint('distance',1,2,driver=1), &
            sketch_constraint('distance',1,3,driver=2),sketch_constraint('distance',1,4,driver=3), &
            sketch_constraint('distance',2,3,driver=4),sketch_constraint('distance',2,4,driver=5), &
            sketch_constraint('distance',3,4,driver=6)]
        real(rk), parameter :: dims(*)=sqrt([9,16,144,25,153,160]*1.0_rk)
        real(rk), allocatable :: p(:,:)
        integer, allocatable :: redundant(:)
        integer :: free
        logical :: ok

        call design%sketch('Free',seed,edges,dims,closed=.true.)
        call design%get_sketch('Free',p,free,redundant)
        ok=design%err%ok
        if (ok) ok=free==6.and.size(redundant)==0.and.size(p,1)==4.and.norm2(p-seed)<tol
        call ut%test(ti)%check(name='Rigid tetrahedron retains three translations and three rotations',group=group,res=ok,expected=.true.)
        ti=ti+1
        call design%sketch('Free',seed,[edges,sketch_constraint('fix',1)],dims)
        call design%get_sketch('Free',free_dof=free)
        call ut%test(ti)%check(name='Pinned tetrahedron retains three rotations',group=group, &
            res=design%err%ok.and.free==3,expected=.true.)
        ti=ti+1
        call design%sketch('Link',seed(:2,:),edges(:1),[5])
        call design%get_sketch('Link',p,free)
        ok=design%err%ok
        if (ok) ok=free==5.and.norm2(sum(p,dim=1)-[3,0,0])<tol.and.abs(norm2(p(1,:)-p(2,:))-5)<tol
        call ut%test(ti)%check(name='Free link preserves midpoint and five motions',group=group,res=ok,expected=.true.)
        ti=ti+1
        call design%sketch('Coincident',seed,[sketch_constraint('coincident',1,4)])
        call design%get_sketch('Coincident',p,free)
        ok=design%err%ok
        if (ok) ok=free==9.and.norm2(p(1,:)-p(4,:))<tol
        call ut%test(ti)%check(name='Spatial coincidence ties all coordinates',group=group,res=ok,expected=.true.)
        ti=ti+1

        call design%sketch('Pairs',reshape([10000,10001,0,1,0,0,0,0,1,1,1,1],[4,3]), &
            [sketch_constraint('dz',1,2,driver=1),sketch_constraint('dz',2,3,driver=1), &
             sketch_constraint('dz',3,4,driver=1),sketch_constraint('distance_xy',1,2,driver=2), &
             sketch_constraint('distance_xy',3,4,driver=2)],[0.0_rk,1.1_rk])
        ok=design%err%ok
        if (ok) call design%get_sketch('Pairs',p,free)
        if (ok) ok=free==7.and.abs(norm2(p(1,:)-p(2,:))-1.1_rk)<10*tol.and.abs(norm2(p(3,:)-p(4,:))-1.1_rk)<tol
        call ut%test(ti)%check(name='Projected lengths sharing depth solve independently far from the origin',group=group, &
            res=ok,expected=.true.)
        ti=ti+1
    end subroutine

    subroutine check_spatial_errors(ut,ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(parametric_model) :: design
        integer, parameter :: seed(4,3)=reshape([0,0,2,2,0,0,0,0,0,1,1,2],[4,3])
        type(sketch_constraint), parameter :: fixed=sketch_constraint('fix',1)
        integer(int64) :: rev
        real(rk), allocatable :: p(:,:)
        integer :: free
        logical :: ok

        call design%sketch('Path',seed,[fixed,sketch_constraint('along_z',1,2),sketch_constraint('distance',1,2,driver=1)],[2])
        rev=design%revision()
        call design%sketch('Path',seed,[fixed,sketch_constraint('angle_xy',1,2,driver=1)],['30 deg'])
        ok=.not.design%err%ok.and.index(design%message(),'Constraint 2')>0.and.design%revision()==rev
        call ut%test(ti)%check(name='Reject undefined bearing of a projected point',group=group,res=ok,expected=.true.)
        ti=ti+1
        call design%err%reset()
        call design%sketch('Path',seed,[sketch_constraint('line_distance',1,2,3,4,1)],[2])
        call ut%test(ti)%check(name='Reject ambiguous line normal at parallel endpoints',group=group, &
            res=.not.design%err%ok.and.index(design%message(),'nonparallel')>0,expected=.true.)
        ti=ti+1
        call design%err%reset()
        call design%sketch('Path',seed,[sketch_constraint('coincident',1,2),sketch_constraint('parallel',1,2,3,4)])
        call ut%test(ti)%check(name='Reject zero-length direction in space',group=group, &
            res=.not.design%err%ok.and.index(design%message(),'Constraint 2')>0,expected=.true.)
        ti=ti+1
        call design%err%reset()
        call design%sketch('Path',seed(:,:2),[sketch_constraint('dz',1,2,driver=1)],[1])
        call ut%test(ti)%check(name='Reject local Z constraint without XYZ vertices',group=group, &
            res=.not.design%err%ok.and.index(design%message(),'XYZ')>0,expected=.true.)
        ti=ti+1
        call design%err%reset()
        call design%sketch('Path',seed,[sketch_constraint('angle',1,2,driver=1)],['-5 deg'])
        call ut%test(ti)%check(name='Spatial angle requires an unsigned dimension',group=group, &
            res=.not.design%err%ok.and.index(design%message(),'180')>0,expected=.true.)
        ti=ti+1
        call design%err%reset()
        call design%sketch('Path',seed,[sketch_constraint('angle_yz',1,2,driver=1)],['5 mm'])
        call ut%test(ti)%check(name='Projected angle rejects a length driver',group=group,res=.not.design%err%ok,expected=.true.)
        ti=ti+1
        call design%err%reset()
        call design%get_sketch('Path',p,free)
        ok=design%err%ok.and.design%revision()==rev
        if (ok) ok=free==6.and.norm2(p(2,:)-[0,0,2])<tol
        call ut%test(ti)%check(name='Failed spatial edits leave the original path intact',group=group,res=ok,expected=.true.)
        ti=ti+1
    end subroutine

    subroutine check_study_spatial(ut,ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(parametric_model) :: design
        type(coordinate_frame) :: frame
        type(design_response) :: targets(3)
        real(rk), allocatable :: values(:),p(:,:),jac(:,:)
        real(rk) :: slope,original(3),current(3)
        integer(int64) :: rev
        logical :: ok

        call make_coordinate_frame([3,5,7]*1.0_rk,[1,1,0]*1.0_rk,[1,-1,2]*1.0_rk,frame,ok)
        call design%set_parameter('Length','13 mm')
        call design%sketch('Brace',reshape([0,3,0,4,0,10],[2,3]),[sketch_constraint('fix',1), &
            sketch_constraint('dx',1,2,driver=1),sketch_constraint('distance_xy',1,2,driver=2), &
            sketch_constraint('distance',1,2,driver=3)],[character(6) :: '3 mm','5 mm','Length'],frame=frame)
        call design%sketch_edge('Link','Brace',1)
        call design%boundary('Tip','Link','right')
        call design%get_point('Tip',original)
        rev=design%revision()
        call design%design_sweep('Length',[13,10,8]*1.0_rk,'Brace',values,axis=3,vertex=2)
        ok=ok.and.design%err%ok
        if (ok) ok=norm2(values-sqrt([144,75,39]*1.0_rk))<20*tol
        call ut%test(ti)%check(name='Local depth sweep respects fixed 5 mm projection',group=group,res=ok,expected=.true.)
        ti=ti+1
        call design%sensitivity('Length','Brace',slope,axis=3,vertex=2)
        call ut%test(ti)%check(name='Implicit derivative of constrained depth',group=group,res=slope, &
            expected=13.0_rk/12,tol=sqrt(epsilon(slope)))
        ti=ti+1
        targets(1)=design_response('Tip',axis=1)
        targets(2)=design_response('Tip',axis=2)
        targets(3)=design_response('Tip',axis=3)
        call design%sensitivity(['Length'],targets,jac)
        ok=design%err%ok
        if (ok) ok=norm2(jac(:,1)-frame%axes(:,3)*13/12)<sqrt(epsilon(slope))
        call ut%test(ti)%check(name='Point derivatives follow the rotated local Z axis',group=group,res=ok,expected=.true.)
        ti=ti+1
        call design%design_sweep('Length',[10,4,11]*1.0_rk,'Tip',values,axis=3)
        ok=.not.design%err%ok.and..not.allocated(values).and.index(design%message(),'Sample 2')>0
        ok=ok.and.index(design%message(),'Brace')>0.and.design%revision()==rev
        call design%err%reset()
        call design%get_point('Tip',current)
        call ut%test(ti)%check(name='Infeasible sample identifies the row and constraint without partial results',group=group, &
            res=ok.and.design%err%ok.and.all(original==current),expected=.true.)
        ti=ti+1
        call design%sensitivity('Length','Tip',slope,axis=3,step=10.0_rk)
        ok=.not.design%err%ok.and.design%revision()==rev.and.index(design%message(),'Length')>0
        call design%err%reset()
        call design%get_sketch('Brace',p)
        if (design%err%ok) ok=ok.and.norm2(p(2,:)-[3,4,12])<20*tol
        call ut%test(ti)%check(name='Failed perturbation restores the spatial constraint solution',group=group, &
            res=ok.and.design%err%ok,expected=.true.)
        ti=ti+1
        call design%set_value('Length',sqrt(50.0_rk))
        call design%get_point('Tip',current)
        ok=design%err%ok.and.design%revision('Tip')==rev+1
        if (ok) ok=norm2(frame%point_to_local(current)-[3,4,5])<10*tol
        call ut%test(ti)%check(name='Normal edits remain live after a failed study',group=group,res=ok,expected=.true.)
        ti=ti+1
    end subroutine

    subroutine check_study_inputs(ut,ti)
        use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(parametric_model) :: design
        type(design_response) :: targets(2)
        type(nurbs_volume) :: flat
        type(multipatch_connection) :: join(1)
        real(rk), allocatable :: values(:),table(:,:)
        integer(int64) :: rev
        character(:), allocatable :: formula
        logical :: ok
        real(rk) :: slope,x
        real(rk), parameter :: pi=acos(-1.0_rk),accuracy=sqrt(epsilon(1.0_rk))

        call design%set_parameter('Width','2 cm')
        call design%set_parameter('Depth','5 mm')
        call design%set_parameter('Ratio','Depth/Width')
        call design%set_parameter('Pitch','30 deg')
        call design%set_parameter('Shift','Width*sin(Pitch)')
        call design%set_parameter('CountU','2')
        call design%circle('Circle','Width')
        call design%rectangle('Base','Width','Depth')
        call design%extrude('Block','Base',1)
        call design%end_face('Top','Block')
        call design%extrude('Upper','Top',1)
        call join(1)%set(1,6,2,5,0)
        call design%assembly('Stack',['Block','Upper'],join)
        call design%mesh('Grid','Stack',[character(6) :: 'CountU','1','1'])
        call design%set_parameter('Scaled','CountU*Width')
        rev=design%revision()
        call design%sensitivity('Width','Circle',slope,ngauss=12)
        call ut%test(ti)%check(name='Rational circle derivative with custom quadrature',group=group, &
            res=slope,expected=2*pi,tol=accuracy)
        ti=ti+1
        call design%sensitivity('Pitch','Shift',slope)
        call ut%test(ti)%check(name='Angle steps are radians even for degree literals',group=group, &
            res=slope,expected=10*sqrt(3.0_rk),tol=accuracy)
        ti=ti+1
        call design%sensitivity('CountU','Scaled',slope)
        call ut%test(ti)%check(name='Independent integer mesh policy stays outside the response path',group=group, &
            res=slope,expected=20.0_rk,tol=accuracy)
        ti=ti+1
        call design%sensitivity('CountU','Block',slope)
        call ut%test(ti)%check(name='Unrelated driver gives zero sensitivity',group=group, &
            res=design%err%ok.and.slope==0.and.design%revision('Grid')==rev-1,expected=.true.)
        ti=ti+1
        targets(1)=design_response('Width')
        targets(2)=design_response('Ratio')
        call design%design_sweep(['Width','Depth'],reshape([2,4,0,2]*1.0_rk,[2,2]),targets,table)
        ok=design%err%ok
        if (ok) ok=norm2(table-reshape([2.0_rk,4.0_rk,0.0_rk,0.5_rk],[2,2]))<tol
        call ut%test(ti)%check(name='Drivers and formula responses use model units in the same row',group=group,res=ok,expected=.true.)
        ti=ti+1
        call design%design_sweep('Width',[1,0]*1.0_rk,'Ratio',values)
        ok=.not.design%err%ok.and..not.allocated(values).and.index(design%message(),'Sample 2')>0
        call design%err%reset()
        call design%get_parameter('Width',x,formula)
        call ut%test(ti)%check(name='Expression failure restores original unit text and value',group=group, &
            res=ok.and.x==20.and.formula=='2 cm'.and.design%revision()==rev,expected=.true.)
        ti=ti+1
        call design%design_sweep('Ratio',[1.0_rk],'Ratio',values)
        ok=.not.design%err%ok.and..not.allocated(values)
        call design%err%reset()
        call design%design_sweep('Width',[1.0_rk],'Unknown',values)
        ok=ok.and..not.design%err%ok.and..not.allocated(values)
        call design%err%reset()
        call design%design_sweep('Width',[real(rk) ::],'Width',values)
        ok=ok.and..not.design%err%ok.and..not.allocated(values)
        call design%err%reset()
        call design%design_sweep('Width',[1.0_rk,ieee_value(1.0_rk,ieee_quiet_nan)],'Width',values)
        call ut%test(ti)%check(name='Reject derived drivers, unknown targets, empty and nonfinite cases',group=group, &
            res=ok.and..not.design%err%ok.and..not.allocated(values),expected=.true.)
        ti=ti+1
        call design%err%reset()
        call design%design_sweep(['Width','width'],reshape([1,2]*1.0_rk,[1,2]),targets,table)
        ok=.not.design%err%ok.and..not.allocated(table)
        call design%err%reset()
        call design%design_sweep(['Width','Depth'],reshape([1,2]*1.0_rk,[2,1]),targets,table)
        call ut%test(ti)%check(name='Reject duplicate drivers and incomplete sample rows',group=group, &
            res=ok.and..not.design%err%ok.and..not.allocated(table),expected=.true.)
        ti=ti+1
        call design%err%reset()
        call design%sensitivity('Width','Block',slope,step=0.0_rk)
        ok=.not.design%err%ok
        call design%err%reset()
        call design%sensitivity('Width','Block',slope,step=tiny(x))
        ok=ok.and..not.design%err%ok
        call design%err%reset()
        call design%sensitivity(['Width','Depth'],targets,table,steps=[1.0_rk])
        call ut%test(ti)%check(name='Sensitivity rejects zero, unrepresentable and missing steps',group=group, &
            res=ok.and..not.design%err%ok.and..not.allocated(table),expected=.true.)
        ti=ti+1
        call design%err%reset()
        call design%design_sweep('Width',[1.0_rk],'Block',values,axis=1,vertex=1)
        ok=.not.design%err%ok.and..not.allocated(values)
        call design%err%reset()
        call design%design_sweep('Width',[2.0_rk],'Grid',values)
        call ut%test(ti)%check(name='Invalid response selectors leave the model untouched',group=group, &
            res=ok.and..not.design%err%ok.and..not.allocated(values).and.design%revision()==rev,expected=.true.)
        ti=ti+1
        call design%err%reset()
        call design%set_parameter('Offset','0 mm')
        call flat%set_hexahedron([1.0_rk,1.0_rk,0.0_rk],[2,2,2])
        call design%add_snapshot('Flat',flat)
        call design%design_sweep('Width',[20.0_rk],'Flat',values)
        call ut%test(ti)%check(name='A failed sweep preserves the integration cause and adds the sample name',group=group, &
            res=design%err%has_error().and.design%err%get_location()=='cmp_volume'.and.design%err%get_code()==108.and. &
                index(design%message(),'Sample 1 - Flat')>0.and.index(design%message(),trim(design%err%get_message()))>0.and. &
                .not.allocated(values),expected=.true.)
        ti=ti+1
        call design%err%reset()
        call design%set_parameter('Gap','abs(Offset)')
        call design%sensitivity('Offset','Gap',slope)
        call ut%test(ti)%check(name='One-sided disagreement detects a cusp at zero',group=group, &
            res=.not.design%err%ok.and.index(design%message(),'One-sided')>0,expected=.true.)
        ti=ti+1
    end subroutine

    subroutine check_parameter_removal(ut,ti)
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(parametric_model) :: design,reopened
        type(design_definition) :: info
        integer :: unit
        integer,allocatable :: ids(:)
        real(rk) :: x

        call design%set_parameter('Pitch','12 mm')
        call design%set_parameter('Half','Pitch / 2')
        call design%set_parameter('Full','2 * Pitch')
        call design%remove_parameter('Pitch')
        call ut%test(ti)%check(name='Reject removal of a referenced driver',group=group, &
            res=.not.design%err%ok.and.design%id('Pitch')==1,expected=.true.)
        ti=ti+1
        call design%err%reset()
        call design%remove_parameter('Half')
        call design%get_definition(2,info)
        call design%dependencies('Pitch',users=ids)
        call ut%test(ti)%check(name='Removal unlinks inputs and leaves other handles stable',group=group, &
            res=design%id('Half')==0.and.info%op==0.and.size(ids)==1.and.all(ids==3),expected=.true.)
        ti=ti+1
        open(newunit=unit,status='scratch',access='stream',form='unformatted')
        call design%write_design(unit)
        rewind(unit)
        call reopened%read_design(unit)
        close(unit)
        call reopened%get_parameter('Full',x)
        call ut%test(ti)%check(name='Serialized designs omit retired slots',group=group, &
            res=reopened%err%ok.and.reopened%definition_count()==2.and.abs(x-24)<tol,expected=.true.)
        ti=ti+1
        call design%restore_parameter(2,'Half','Unknown')
        call ut%test(ti)%check(name='Invalid restoration leaves the name available',group=group, &
            res=.not.design%err%ok.and.design%id('Half')==0,expected=.true.)
        ti=ti+1
        call design%err%reset()
        call design%restore_parameter(2,'Half','Pitch / 2')
        call design%set_parameter('Pitch','20 mm')
        call design%get_parameter('Half',x)
        call ut%test(ti)%check(name='Restored expression follows its original driver',group=group, &
            res=design%err%ok.and.design%id('Half')==2.and.abs(x-10)<tol,expected=.true.)
        ti=ti+1
    end subroutine

    subroutine check_parameters(ut,ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(parametric_model) :: design,unitless,limits
        real(rk) :: value
        integer :: powers(2)
        character(:), allocatable :: formula
        logical :: ok
        integer :: i
        character(20) :: order
        character(52) :: largest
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
        write(order,'(i0)') int(log10(huge(1.0_rk)))
        call limits%set_parameter('Magnitude','10e'//trim(order))
        ok=limits%err%get_code()==1613
        call limits%err%reset()
        call limits%set_parameter('Magnitude','9.99e'//trim(order))
        ok=ok.and.limits%err%get_code()==1613
        call limits%err%reset()
        call limits%set_parameter('Magnitude','1e9999999999999999999999999')
        ok=ok.and.limits%err%get_code()==1613
        call limits%err%reset()
        call limits%set_parameter('Magnitude','001.0e+'//trim(order))
        call limits%get_parameter('Magnitude',value)
        ok=ok.and.limits%err%ok.and.value>huge(value)/10
        write(largest,'(es50.39e4)') huge(value)
        call limits%set_parameter('Magnitude',trim(adjustl(largest)))
        call limits%get_parameter('Magnitude',value)
        call ut%test(ti)%check(name='Decimal range checks reject overflow and round-trip HUGE',group=group, &
            res=ok.and.limits%err%ok.and.value==huge(value),expected=.true.)
        ti=ti+1
        call design%set_parameter('Bad','1/0')
        ok=design%err%get_code()==1615.and.design%revision('Bad')==0
        call design%err%reset()
        call design%set_parameter(repeat('L',180),'unknown_name + 1')
        ok=ok.and.design%err%get_code()==1608.and.design%err%get_location()=='compile_expression'.and. &
            index(design%message(),repeat('L',180))>0
        call design%err%reset()
        call design%set_parameter('Retry','2+2')
        call ut%test(ti)%check(name='Expression errors preserve the cause and local context before retry',group=group, &
            res=ok.and.design%err%ok.and.design%revision('Retry')>0,expected=.true.)
        ti=ti+1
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
        ok=design%err%get_code()==1620.and.index(design%message(),'Circular')/=0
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
        before=design%revision()
        copies=geometry_pattern(mode=linear_pattern,copies=2,direction=[huge(1.0_rk),0.0_rk,0.0_rk])
        call design%pattern('Tiles','Tile',copies)
        call ut%test(ti)%check(name='Named patterns retain the placement error and roll back',group=group, &
            res=design%err%get_code()==1288.and.design%revision()==before.and.design%id('Tiles')==0,expected=.true.)
        ti=ti+1
        call design%err%reset()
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
            res=design%err%get_code()==1283.and.index(design%message(),'Last tile')>0.and.design%revision()==before,expected=.true.)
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

    subroutine check_profiles(ut,ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(parametric_model) :: design
        type(coordinate_frame) :: frame
        type(nurbs_curve) :: curve
        type(nurbs_surface) :: face
        type(nurbs_volume) :: solid
        real(rk) :: xyz(3),volume
        logical :: ok
        integer(int64) :: before
        real(rk), parameter :: zero(3)=0.0_rk

        call make_coordinate_frame([3,5,7]*1.0_rk,[1,0,0]*1.0_rk,[0,1,1]*1.0_rk,frame,ok)
        call design%set_frame('Base',frame)
        call design%set_parameter('Depth','5 mm')
        call design%location('Pin',[character(6) :: '1','2','Depth'],frame_name='Base')
        call design%get_point('Pin',xyz)
        call ut%test(ti)%check(name='Point in a named frame binds vector expressions',group=group, &
            res=ok.and.design%err%ok.and.norm2(xyz-frame%point_to_world([1,2,5]*1.0_rk))<tol,expected=.true.)
        ti=ti+1
        call design%arc('Quarter',2.0_rk,'90 deg','-90 deg',frame_name='Base')
        call design%boundary('End','Quarter','right')
        call design%get_point('End',xyz)
        call ut%test(ti)%check(name='Signed arc ends on the local X axis',group=group, &
            res=design%err%ok.and.norm2(xyz-frame%point_to_world([2,0,0]*1.0_rk))<tol,expected=.true.)
        ti=ti+1
        call design%cylinder('Wall',2,'Depth',frame_name='Base')
        call design%tube('Pipe',1,2,'Depth',frame_name='Base')
        call design%get_surface('Wall',face)
        call design%get_volume('Pipe',solid)
        call ut%test(ti)%check(name='Linked cylinder and hollow tube',group=group, &
            res=design%err%ok.and.face%is_valid().and.solid%is_valid(),expected=.true.)
        ti=ti+1
        call design%line('Rail',zero,[character(6) :: '0','0','Depth'],frame_name='Base')
        call design%rectangle('Base plate',2,3.0_rk,frame_name='Base')
        call design%sweep('Slide','Base plate','Rail')
        call design%sweep('Follow','Base plate','Rail',tolerance='0.01 mm')
        call design%line('Edge',[2,0,0],[2,0,3],frame_name='Base')
        call design%revolve('Turn','Edge',[0,0,1],'pi / 2')
        call design%get_surface('Turn',face)
        call ut%test(ti)%check(name='Revolve a profile in its working frame',group=group, &
            res=design%err%ok.and.face%is_valid(),expected=.true.)
        ti=ti+1
        before=design%revision('Turn')
        call design%set_value('Depth',8.0_rk)
        call design%get_volume('Slide',solid)
        call solid%cmp_volume(volume)
        call ut%test(ti)%check(name='A change to the path alone rebuilds the exact sweep',group=group, &
            res=design%err%ok.and.abs(volume-48)<48*tol.and.design%revision('Turn')==before,expected=.true.)
        ti=ti+1
        call design%get_volume('Follow',solid)
        call solid%cmp_volume(volume)
        call ut%test(ti)%check(name='Minimum-twist sweep follows the same tilted path',group=group, &
            res=volume,expected=48.0_rk,tol=48*tol)
        ti=ti+1
        call design%polyline('Corner',reshape([0,5,5,0,0,4,0,0,0],[3,3]),frame_name='Base')
        call design%fillet('Round','Corner',2,'Depth / 8')
        call design%chamfer('Bevel','Corner',2,1,2)
        call design%get_curve('Round',curve)
        call ut%test(ti)%check(name='A driven fillet and asymmetric chamfer share the original corner',group=group, &
            res=design%err%ok.and.curve%get_nc()>3.and.design%id('Bevel')>0,expected=.true.)
        ti=ti+1
        before=design%revision('Slide')
        call design%set_value('Depth',100.0_rk)
        call ut%test(ti)%check(name='Oversized fillet rolls back linked primitives and sweeps',group=group, &
            res=design%err%get_code()==1249.and.design%revision('Slide')==before,expected=.true.)
        ti=ti+1
        call design%err%reset()
        call design%chamfer('Invalid','Corner',2,1,0)
        call ut%test(ti)%check(name='Named chamfer preserves the core distance error',group=group, &
            res=design%err%get_code()==1243.and.design%id('Invalid')==0,expected=.true.)
        ti=ti+1
        call design%err%reset()
        call design%arc('Bad',1,0,'Depth')
        call ut%test(ti)%check(name='Reject a length in an angle slot',group=group, &
            res=.not.design%err%ok.and.design%id('Bad')==0,expected=.true.)
        ti=ti+1
    end subroutine

    subroutine check_sections(ut,ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(parametric_model) :: design,imported
        type(nurbs_surface) :: face
        type(nurbs_volume) :: solid
        character(5), parameter :: sides(*)=['u_min','u_max','v_min','v_max','w_min','w_max']
        real(rk) :: measure
        integer :: i,unit
        integer(int64) :: rev

        call design%set_parameter('Gap','5 mm')
        call design%rectangle('Lower',4,3)
        call design%set_frame('Axes')
        call design%move('Upper','Lower',[character(4) :: '0','0','Gap'],frame_name='Axes')
        rev=design%revision()
        call design%loft('Block',['Lower','Upper'],2)
        call ut%test(ti)%check(name='Rejected loft degree keeps its cause and revision',group=group, &
            res=design%err%get_code()==1231.and.design%revision()==rev.and.design%id('Block')==0,expected=.true.)
        ti=ti+1
        call design%err%reset()
        call design%loft('Block',['Lower','Upper'],1)
        call design%set_value('Gap',6.0_rk)
        call design%get_volume('Block',solid)
        call solid%cmp_volume(measure)
        call ut%test(ti)%check(name='Loft rebuilds when only the last section moves',group=group, &
            res=design%err%ok.and.abs(measure-72)<72*tol,expected=.true.)
        ti=ti+1
        do i=1,6
            call design%boundary(sides(i),'Block',sides(i))
        end do
        call design%fill('Closed',sides)
        call design%get_volume('Closed',solid)
        call solid%cmp_volume(measure)
        call ut%test(ti)%check(name='Six linked faces fill the lofted block',group=group, &
            res=design%err%ok.and.abs(measure-72)<72*tol,expected=.true.)
        ti=ti+1
        do i=1,4
            call design%boundary('edge'//sides(i),'Lower',sides(i))
        end do
        call design%fill('Sheet','edge'//sides(1:4))
        call design%loft('Ruled',['edgev_min','edgev_max'])
        call design%get_surface('Sheet',face)
        call face%cmp_area(measure)
        call ut%test(ti)%check(name='Four linked edges fill the original sheet',group=group, &
            res=design%err%ok.and.abs(measure-12)<12*tol,expected=.true.)
        ti=ti+1
        call design%get_surface('Ruled',face)
        call face%cmp_area(measure)
        call ut%test(ti)%check(name='Loft between two named edges',group=group,res=measure,expected=12.0_rk,tol=12*tol)
        ti=ti+1
        rev=design%revision('Closed')
        call design%move('Upper','w_max',[0,0,1])
        call ut%test(ti)%check(name='Detect dependency cycles through secondary sections',group=group, &
            res=.not.design%err%ok.and.design%revision('Closed')==rev,expected=.true.)
        ti=ti+1
        call design%err%reset()
        call design%rename('Upper','Lid')
        call design%rename('Gap','Height')
        open(newunit=unit,status='scratch',access='stream',form='unformatted')
        call design%write_design(unit)
        rewind(unit)
        call imported%box('Unrelated',1,1,1)
        call imported%read_design(unit,prefix='Part_')
        close(unit)
        call imported%set_value('Part_Height',8.0_rk)
        call imported%get_volume('Part_Closed',solid)
        call solid%cmp_volume(measure)
        call ut%test(ti)%check(name='Import preserves ordered sections, linked frames, literals and renamed drivers',group=group, &
            res=imported%err%ok.and.abs(measure-96)<96*tol.and.design%revision('Closed')==rev,expected=.true.)
        ti=ti+1
    end subroutine

    subroutine check_placements(ut,ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(parametric_model) :: design
        type(geometry_pattern) :: repeat
        type(coordinate_frame) :: base,frame
        type(nurbs_volume) :: solid
        real(rk) :: xyz(3),volume
        integer :: evaluated,rebuilt
        integer(int64) :: rev
        logical :: ok
        real(rk), parameter :: shear(3,3)=reshape([1,0,0,1,1,0,0,0,1],[3,3])

        call make_coordinate_frame([3,5,7]*1.0_rk,[1,0,0]*1.0_rk,[0,1,1]*1.0_rk,base,ok)
        call design%set_frame('Base',base)
        call design%set_parameter('Pitch','5 mm')
        call design%box('Block',2,3,4,frame_name='Base')
        call design%move('Lift','Block',[character(6) :: '0','0','Pitch'])
        call design%rotate('Spin','Lift',[0,0,1],'90 deg',pivot=[1,0,0])
        call design%get_frame('Spin',frame)
        xyz=base%point_to_world([1,-1,5]*1.0_rk)
        call ut%test(ti)%check(name='Local rotation about a custom pivot follows the translated frame',group=group, &
            res=ok.and.design%err%ok.and.norm2(frame%origin-xyz)<tol,expected=.true.)
        ti=ti+1
        call design%scale('Stretch','Spin',[2,1,3])
        call design%affine('Shear','Stretch',shear,offset=[0,0,2],frame_name='Base')
        call design%mirror('Reflected','Shear',[0,0,1],frame_name='Base')
        call design%get_volume('Reflected',solid)
        call solid%cmp_volume(volume)
        call design%get_frame('Reflected',frame)
        xyz=base%point_to_world([0,-1,-7]*1.0_rk)
        call ut%test(ti)%check(name='Anisotropic scale, shear and reflection preserve a valid volume',group=group, &
            res=design%err%ok.and.abs(volume-144)<144*tol.and.norm2(frame%origin-xyz)<tol,expected=.true.)
        ti=ti+1
        call design%rotate('Bad','Block',[0,0,1],'90 deg',pivot=[0,0])
        call ut%test(ti)%check(name='An incomplete pivot cannot silently move an object',group=group, &
            res=.not.design%err%ok.and.design%id('Bad')==0,expected=.true.)
        ti=ti+1
        call design%err%reset()
        call design%set_parameter('Count','3')
        repeat=geometry_pattern(mode=linear_pattern)
        call design%pattern('Tiles','Block',repeat,copies='Count',direction=[character(6) :: '0','0','Pitch'],frame_name='Base')
        call design%instance('Last','Tiles',3)
        call design%get_frame('Last',frame)
        call ut%test(ti)%check(name='Pattern spacing uses the linked local axis',group=group, &
            res=design%err%ok.and.norm2(frame%origin-base%origin-15*base%axes(:,3))<tol,expected=.true.)
        ti=ti+1
        rev=design%revision('Last')
        call design%set_value('Count',2.0_rk)
        call ut%test(ti)%check(name='Shrinking a pattern cannot silently lose a named instance',group=group, &
            res=.not.design%err%ok.and.design%revision('Last')==rev,expected=.true.)
        ti=ti+1
        call design%err%reset()
        call design%set_value('Count',3.5_rk)
        call ut%test(ti)%check(name='Fractional count fails before placement',group=group, &
            res=.not.design%err%ok.and.design%revision('Last')==rev,expected=.true.)
        ti=ti+1
        call design%err%reset()
        call design%set_value('Pitch',7.0_rk)
        call design%get_frame('Last',frame)
        call ut%test(ti)%check(name='Changing the fourth argument rebuilds only dependent placements',group=group, &
            res=design%err%ok.and.norm2(frame%origin-base%origin-21*base%axes(:,3))<tol,expected=.true.)
        ti=ti+1
        call design%move('Clamped','Block',[character(20) :: '0','0','min(Pitch,5 mm)'])
        call design%set_value('Pitch',8.0_rk)
        call design%statistics(evaluated,rebuilt)
        call ut%test(ti)%check(name='Skip identical derived geometry and avoid materializing a pattern',group=group, &
            res=design%err%ok.and.evaluated==9.and.rebuilt==6,expected=.true.)
        ti=ti+1
    end subroutine

    subroutine check_edits(ut,ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(parametric_model) :: design,restored
        type(nurbs_volume) :: solid
        type(nurbs_surface) :: face
        type(nurbs_curve) :: curve
        type(coordinate_frame) :: base
        integer(int64) :: before
        real(rk) :: measure,first(3)
        real(rk), allocatable :: original(:,:),moved(:,:)
        integer :: unit
        logical :: ok

        call make_coordinate_frame([1,2,3]*1.0_rk,[1,0,0]*1.0_rk,[0,1,1]*1.0_rk,base,ok)
        call design%set_parameter('Steps','2')
        call design%set_parameter('Dz','5 mm')
        call design%box('Raw',20,40,5,frame=base)
        call design%refine('Raised','Raw',1,'Steps',1)
        before=design%revision()
        call design%set_value('Steps',1073741824.0_rk)
        call ut%test(ti)%check(name='Overflow preserves both the refinement cause and the last design',group=group, &
            res=design%err%get_code()==1123.and.design%err%get_location()=='refine'.and.index(design%message(),'Raised')>0.and. &
            design%revision()==before,expected=.true.)
        ti=ti+1
        call design%err%reset()
        call design%insert_knot('Dense','Raised',2,0.5_rk)
        call design%get_volume('Dense',solid)
        call solid%cmp_volume(measure)
        call ut%test(ti)%check(name='Refinement elevates and subdivides without changing volume',group=group, &
            res=ok.and.design%err%ok.and.all(solid%get_nc()==[4,3,2]).and.abs(measure-4000)<4000*tol,expected=.true.)
        ti=ti+1
        call design%split('A','Dense',1,'1/4','left')
        call design%split('B','Dense',1,'1/4','right')
        call design%get_volume('A',solid)
        call solid%cmp_volume(measure)
        call ut%test(ti)%check(name='Named left split',group=group,res=measure,expected=1000.0_rk,tol=4000*tol)
        ti=ti+1
        call design%get_volume('B',solid)
        call solid%cmp_volume(measure)
        call ut%test(ti)%check(name='Named right split',group=group,res=measure,expected=3000.0_rk,tol=4000*tol)
        ti=ti+1
        call design%extract('Band','B',1,0.25_rk,'3/4')
        call design%section('Slice','Band',3,0.5_rk)
        call design%get_surface('Slice',face)
        call face%cmp_area(measure)
        call ut%test(ti)%check(name='Repeated normalized intervals use the current domain',group=group, &
            res=design%err%ok.and.abs(measure-300)<300*tol,expected=.true.)
        ti=ti+1
        call design%section('Edge','Slice',2,0.5_rk)
        call design%get_curve('Edge',curve)
        call curve%cmp_length(measure)
        call ut%test(ti)%check(name='A named surface section yields a curve',group=group,res=measure,expected=7.5_rk,tol=100*tol)
        ti=ti+1
        call design%get_volume('Dense',solid)
        first=solid%get_Xc(1)
        call design%move_control('Moved','Dense',1,[character(3) :: '0','0','Dz'])
        call design%weight('Weighted','Moved',1,'Steps/4')
        call design%get_volume('Weighted',solid)
        call ut%test(ti)%check(name='A 5 mm local Z control edit followed by a weight edit',group=group, &
            res=design%err%ok.and.norm2(solid%get_Xc(1)-first-5*base%axes(:,3))<tol.and. &
            abs(solid%get_Wc(1)-0.5_rk)<tol,expected=.true.)
        ti=ti+1
        before=design%revision('Weighted')
        call design%set_value('Steps',3.0_rk)
        call ut%test(ti)%check(name='Changing the net cannot retarget an ordered control edit',group=group, &
            res=.not.design%err%ok.and.design%revision('Weighted')==before,expected=.true.)
        ti=ti+1
        call design%err%reset()
        call design%move_control('Moved','Dense',999,[0,0,1])
        call ut%test(ti)%check(name='Out-of-range control retains the old chain',group=group, &
            res=.not.design%err%ok.and.design%revision('Weighted')==before,expected=.true.)
        ti=ti+1
        call design%err%reset()
        call design%get_volume('Raw',solid)
        original=solid%get_Xc()
        call design%deform('Invalid','Raw',10,[character(3) :: '0','0','Dz'],nc=[2,2,2],row=1)
        ok=design%err%get_code()==1046.and.design%err%get_location()=='edit_handle'
        call design%err%reset()
        call design%deform('Bent','Raw',1,[character(3) :: '0','0','Dz'],nc=[2,2,2],row=1)
        call design%get_volume('Bent',solid)
        moved=solid%get_Xc()
        ok=ok.and.design%err%ok
        if (ok) ok=norm2(moved-original)>1.and.maxval(abs(matmul(moved-original,base%axes(:,:2))))<100*tol
        call ut%test(ti)%check(name='A lattice row moves only along the local normal',group=group,res=ok,expected=.true.)
        ti=ti+1
        open(newunit=unit,status='scratch',access='stream',form='unformatted')
        call design%write_design(unit)
        rewind(unit)
        call restored%read_design(unit)
        close(unit)
        call restored%set_value('Dz',2.0_rk)
        call restored%get_volume('Weighted',solid)
        ok=restored%err%ok
        if (ok) ok=norm2(solid%get_Xc(1)-first-2*base%axes(:,3))<tol
        call ut%test(ti)%check(name='Ordered control edits stay live after reload',group=group,res=ok,expected=.true.)
        ti=ti+1
        call restored%get_volume('Bent',solid)
        ok=restored%err%ok
        if (ok) ok=maxval(abs(solid%get_Xc()-original-0.4_rk*(moved-original)))<100*tol
        call ut%test(ti)%check(name='Deformation regenerates from the undeformed original',group=group,res=ok,expected=.true.)
        ti=ti+1
    end subroutine

    subroutine check_assemblies(ut,ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(parametric_model) :: design,restored
        type(nurbs_multipatch_volume) :: pair
        type(nurbs_volume) :: lower,upper
        type(coordinate_frame) :: frame
        type(multipatch_connection) :: join(1),link
        integer, allocatable :: cells(:,:),counts(:,:),map(:)
        real(rk), allocatable :: points(:,:),volumes(:)
        real(rk) :: slope
        integer :: i,unit,evaluated,rebuilt
        integer(int64) :: before,solid,grid
        logical :: ok

        call make_coordinate_frame([1.0_rk,-3.0_rk,4.0_rk],[1.0_rk,1.0_rk,0.0_rk], &
            [1.0_rk,-1.0_rk,2.0_rk],frame,ok)
        call design%set_parameter('Width','20 mm')
        call design%set_parameter('CountU','1')
        call design%rectangle('Base','Width',40,frame)
        call design%extrude('Lower','Base',5)
        call design%end_face('Top','Lower')
        call design%extrude('Block','Top',5)
        call design%rotate('Upper','Block',[0,0,1],'180 deg',pivot=[character(9) :: 'Width / 2','20','0'])
        call join(1)%set(1,6,2,5,1,reverse=.true.,geometric=.true.,reparameterization=[1.0_rk])
        call design%assembly('Stack',['Lower','Upper'],join)
        call design%mesh('Grid','Stack',[character(6) :: 'CountU','1','1'])
        call design%get_mesh('Grid',points,cells)
        ok=design%err%ok
        if (ok) ok=all(shape(points)==[12,3]).and.all(shape(cells)==[2,8])
        if (ok) ok=count([(any(cells(1,:)==cells(2,i)),i=1,8)])==4
        call ut%test(ti)%check(name='Reversed tilted join shares one face of hex nodes',group=group,res=ok,expected=.true.)
        ti=ti+1
        call design%design_sweep('Width',[15,30]*1.0_rk,'Stack',volumes)
        ok=design%err%ok
        if (ok) ok=norm2(volumes-[6000,12000])<15000*tol
        call ut%test(ti)%check(name='Sweep measures both oriented blocks in a connected volume',group=group,res=ok,expected=.true.)
        ti=ti+1
        call design%sensitivity('Width','Stack',slope)
        call ut%test(ti)%check(name='Total derivative of connected volume',group=group, &
            res=slope,expected=400.0_rk,tol=400*sqrt(epsilon(slope)))
        ti=ti+1
        before=design%revision()
        call design%assembly('Stack',['Lower','Upper'],join)
        call design%statistics(evaluated,rebuilt)
        call ut%test(ti)%check(name='Identical oriented rules do no work',group=group, &
            res=design%revision()==before.and.evaluated==0,expected=.true.)
        ti=ti+1
        call design%set_value('Width',30.0_rk)
        call design%get_assembly('Stack',pair)
        call design%get_mesh('Grid',points,cells)
        ok=design%err%ok.and.pair%is_valid().and.design%revision('Grid')==before+1
        if (ok) then
            map=pair%cmp_dof_map()
            ok=all(map(5:8)==map(12:9:-1)).and.abs(maxval(matmul(points,frame%axes(:,1)))- &
                dot_product(frame%origin,frame%axes(:,1))-30)<tol
        end if
        call ut%test(ti)%check(name='Width rebuilds oriented G1 controls and the dependent grid',group=group,res=ok,expected=.true.)
        ti=ti+1
        solid=design%revision('Stack')
        call design%set_value('CountU',3.0_rk)
        call design%statistics(evaluated,rebuilt)
        call design%get_mesh('Grid',points,cells,counts)
        ok=design%err%ok.and.solid==design%revision('Stack').and.evaluated==2.and.rebuilt==0
        if (ok) ok=size(points,1)==24.and.size(cells,1)==6.and.all(counts(1,:)==3)
        call ut%test(ti)%check(name='Changing cell counts resamples only the mesh',group=group,res=ok,expected=.true.)
        ti=ti+1
        before=design%revision()
        grid=design%revision('Grid')
        call design%set_value('CountU',1.25_rk)
        call ut%test(ti)%check(name='Fractional cell counts roll back the transaction',group=group, &
            res=.not.design%err%ok.and.design%revision()==before.and.index(design%message(),'Grid')>0,expected=.true.)
        ti=ti+1
        call design%err%reset()
        call join(1)%set(1,6,2,5,0)
        call design%assembly('Stack',['Lower','Upper'],join)
        call ut%test(ti)%check(name='Wrong orientation cannot replace the last valid assembly',group=group, &
            res=.not.design%err%ok.and.design%revision()==before,expected=.true.)
        ti=ti+1
        call design%err%reset()
        call design%extrude('Block','Top',6)
        call ut%test(ti)%check(name='Unequal normal derivatives violate a fixed G1 transition',group=group, &
            res=.not.design%err%ok.and.index(design%message(),'Stack')>0.and.design%revision('Grid')==grid,expected=.true.)
        ti=ti+1
        call design%err%reset()
        call design%set_parameter('Lift','0.5 mm')
        call design%move_control('Raised','Stack',5,[character(4) :: '0','0','Lift'],member='Lower')
        call design%get_assembly('Raised',pair)
        lower=pair%get_patch(1)
        upper=pair%get_patch(2)
        ok=design%err%ok.and.pair%is_valid()
        if (ok) ok=norm2(lower%get_Xc(5)-upper%get_Xc(4))<tol.and. &
            norm2(frame%point_to_local(lower%get_Xc(5))-[0.0_rk,0.0_rk,5.5_rk])<tol
        call ut%test(ti)%check(name='One local edit moves both copies and preserves G1',group=group,res=ok,expected=.true.)
        ti=ti+1
        call design%weight('Weighted','Raised',4,1.2_rk,member='Upper')
        call design%member('Result','Weighted','Lower')
        call design%get_volume('Result',lower)
        call design%get_assembly('Weighted',pair)
        upper=pair%get_patch(2)
        ok=design%err%ok.and.pair%is_valid().and.abs(lower%get_Wc(5)-1.2_rk)<tol.and.abs(upper%get_Wc(4)-1.2_rk)<tol
        call ut%test(ti)%check(name='Shared weight and dependent controls update together',group=group,res=ok,expected=.true.)
        ti=ti+1
        call design%mesh('Edited','Weighted',target_size='10 mm')
        call design%rename('Lower','First')
        open(newunit=unit,status='scratch',access='stream',form='unformatted')
        call design%write_design(unit)
        rewind(unit)
        call restored%box('First',1,2,3)
        call restored%read_design(unit,prefix='Copy')
        close(unit)
        call restored%set_value('CopyLift',0.75_rk)
        call restored%get_assembly('CopyWeighted',pair)
        call restored%get_mesh('CopyEdited',points,cells)
        call restored%get_volume('CopyResult',lower)
        link=pair%get_connection(1)
        ok=design%err%ok.and.restored%err%ok.and.pair%is_valid().and.link%is_geometric().and.link%is_reversed()
        if (ok) ok=norm2(frame%point_to_local(lower%get_Xc(5))-[0.0_rk,0.0_rk,5.75_rk])<tol.and.size(cells,1)>0
        call ut%test(ti)%check(name='Import rebinds named members, controls, G1 and target sizing',group=group,res=ok,expected=.true.)
        ti=ti+1
    end subroutine

    subroutine check_mesh_rules(ut,ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(parametric_model) :: design,before,after,invalid
        type(coordinate_frame) :: placement
        type(multipatch_connection) :: join(1)
        type(nurbs_surface) :: face
        real(rk), allocatable :: points(:,:),saved(:,:)
        integer, allocatable :: cells(:,:),counts(:,:),old(:,:)
        integer(int64) :: rev
        integer :: first,last
        logical :: ok

        call design%line('A',[0,0,0],[4,0,0])
        call design%line('B',[4,0,0],[4,6,0])
        call join(1)%set(1,2,2,1)
        call design%assembly('Wire',['A','B'],join)
        call design%set_parameter('Spacing','2 mm')
        call design%mesh('Segments','Wire',target_size='Spacing')
        call design%get_mesh('Segments',points,cells,counts)
        ok=design%err%ok
        if (ok) ok=all(shape(cells)==[5,2]).and.size(points,1)==6.and.all(counts(1,:)==[2,3])
        if (ok) ok=cells(2,2)==cells(3,1)
        call ut%test(ti)%check(name='Physical sizing joins two line segments at one node',group=group,res=ok,expected=.true.)
        ti=ti+1
        call design%set_value('Spacing',1.0_rk)
        call design%get_mesh('Segments',cells=cells)
        call ut%test(ti)%check(name='Physical spacing updates the linked mesh',group=group, &
            res=design%err%ok.and.size(cells,1)==10,expected=.true.)
        ti=ti+1
        call make_coordinate_frame([2.0_rk,4.0_rk,0.0_rk],[0.0_rk,-1.0_rk,0.0_rk],[0.0_rk,0.0_rk,1.0_rk],placement,ok)
        call design%rectangle('C',2,4)
        call design%rectangle('D',4,2,placement)
        call join(1)%set(1,2,2,3,reverse=.true.)
        call design%assembly('Sheet',['C','D'],join)
        call design%mesh('Quads','Sheet',[2,4])
        call design%get_mesh('Quads',points,cells,counts)
        ok=design%err%ok
        if (ok) ok=all(shape(cells)==[24,4]).and.size(points,1)==35.and.all(counts(:,2)==[4,4])
        call ut%test(ti)%check(name='Reversed U to V edges synchronize directional quad counts',group=group,res=ok,expected=.true.)
        ti=ti+1
        call design%move_control('Bent','Sheet',2,[0,0,1],member='C')
        call design%member('Right','Bent','D')
        call design%get_surface('Right',face)
        ok=design%err%ok
        if (ok) ok=norm2(face%get_Xc(2)-[2.0_rk,0.0_rk,1.0_rk])<tol
        call ut%test(ti)%check(name='Edge control moves its reversed neighbor',group=group,res=ok,expected=.true.)
        ti=ti+1
        call join(1)%set(2,2,1,3,reverse=.true.)
        call design%assembly('Sheet',['D','C'],join)
        call design%get_surface('Right',face)
        ok=design%err%ok
        if (ok) ok=norm2(face%get_Xc(2)-[2.0_rk,0.0_rk,1.0_rk])<tol
        call ut%test(ti)%check(name='Reordering members preserves named control edits',group=group,res=ok,expected=.true.)
        ti=ti+1
        rev=design%revision()
        call design%mesh('Wrong','Sheet',[1,2,3])
        call ut%test(ti)%check(name='Reject incompatible mesh direction count',group=group, &
            res=.not.design%err%ok.and.design%revision()==rev.and.design%id('Wrong')==0,expected=.true.)
        ti=ti+1
        call design%err%reset()
        call design%mesh('Wrong','Sheet',[character(4) :: '1 mm','1'])
        call ut%test(ti)%check(name='Reject dimensioned cell counts',group=group, &
            res=.not.design%err%ok.and.design%revision()==rev,expected=.true.)
        ti=ti+1
        call design%err%reset()
        call design%mesh('Wrong','Sheet',target_size='30 deg')
        call ut%test(ti)%check(name='Reject nonlength target sizes',group=group, &
            res=.not.design%err%ok.and.design%revision()==rev,expected=.true.)
        ti=ti+1
        call design%err%reset()
        call design%mesh('Quads','Sheet',[100000,100000])
        call ut%test(ti)%check(name='Reject unrepresentable sample totals before allocating grids',group=group, &
            res=.not.design%err%ok.and.design%revision()==rev,expected=.true.)
        ti=ti+1
        call design%err%reset()
        call design%assembly('Bad',['D','C','C'],join)
        call ut%test(ti)%check(name='Reject duplicate assembly members',group=group, &
            res=design%err%get_code()==1467.and.design%revision()==rev,expected=.true.)
        ti=ti+1
        call design%err%reset()
        call design%assembly('Bad',['A','C'],join)
        call ut%test(ti)%check(name='Reject mixed assembly ranks',group=group, &
            res=design%err%get_code()==1469.and.design%revision()==rev,expected=.true.)
        ti=ti+1
        call design%err%reset()
        call design%get_mesh('Quads',saved,old)
        open(newunit=first,status='scratch',access='stream',form='unformatted')
        call design%write_design(first)
        call design%mesh('Quads','Sheet',target_size='Spacing')
        open(newunit=last,status='scratch',access='stream',form='unformatted')
        call design%write_design(last)
        rewind(first)
        rewind(last)
        call before%read_design(first)
        call after%read_design(last)
        call before%get_mesh('Quads',points,cells)
        ok=before%err%ok.and.after%err%ok
        if (ok) ok=all(shape(cells)==shape(old)).and.all(shape(points)==shape(saved))
        if (ok) ok=all(cells==old).and.maxval(abs(points-saved))<tol
        call after%get_mesh('Quads',points,cells)
        if (ok) ok=size(cells,1)==16.and.size(points,1)==25
        call ut%test(ti)%check(name='Before and after checkpoints regenerate the original mesh policies',group=group, &
            res=ok,expected=.true.)
        ti=ti+1
        rewind(last)
        call invalid%read_design(last)
        call invalid%detach('Right')
        call invalid%move_control('Bent','Sheet',2,[0,0,2],member='C')
        call invalid%get_surface('Right',face)
        ok=invalid%err%ok
        if (ok) ok=abs(face%get_Xc(2,3)-1)<tol
        call ut%test(ti)%check(name='Detached member preserves its exact control net',group=group,res=ok,expected=.true.)
        ti=ti+1
        close(first)
        close(last)
    end subroutine

    subroutine check_oriented_mesh(ut,ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(parametric_model) :: design
        type(nurbs_multipatch_volume) :: solid
        type(multipatch_connection) :: join(1)
        type(coordinate_frame) :: placement
        real(rk), allocatable :: points(:,:),reference(:,:)
        integer, allocatable :: cells(:,:),native(:,:),counts(:,:)
        character(:), allocatable :: error
        logical :: ok
        integer(int64) :: before

        call make_coordinate_frame([2.0_rk,0.0_rk,1.0_rk],[0.0_rk,1.0_rk,0.0_rk],[0.0_rk,0.0_rk,1.0_rk],placement,ok)
        call design%box('A',2,3,1)
        call design%box('B',3,2,1,placement)
        call join(1)%set(1,6,2,5,swap=.true.,flip=[.false.,.true.])
        call design%assembly('Solid',['A','B'],join)
        call design%mesh('Hex','Solid',[2,3,1])
        call design%get_mesh('Hex',points,cells,counts)
        ok=design%err%ok
        if (ok) ok=all(counts(:,1)==[3,3,1]).and.all(counts(:,2)==[3,3,1])
        if (ok) ok=size(cells,1)==18.and.size(points,1)==48
        call ut%test(ti)%check(name='Swap and flip propagate face counts onto the other axes',group=group,res=ok,expected=.true.)
        ti=ti+1
        call design%get_assembly('Solid',solid)
        call solid%create(res=[3,4,2])
        call solid%get_conforming_mesh(reference,native,error)
        ok=ok.and.len(error)==0
        if (ok) ok=all(cells==native).and.maxval(abs(points-reference))<tol
        call ut%test(ti)%check(name='Hex node order and coordinates agree with direct Core mesh',group=group,res=ok,expected=.true.)
        ti=ti+1
        before=design%revision()
        call design%box('A',2,3,2)
        call design%get_mesh('Hex',points,cells)
        ok=.not.design%err%ok.and.design%revision()==before.and.design%revision('Hex')==before
        if (ok) ok=all(cells==native).and.maxval(abs(points-reference))<tol
        call ut%test(ti)%check(name='Separated faces restore prior geometry and exact mesh',group=group,res=ok,expected=.true.)
        ti=ti+1
        call design%err%reset()
        call design%mesh('Hex','Solid',target_size='1e-20 mm')
        call ut%test(ti)%check(name='Reject oversized physical sampling before creating points',group=group, &
            res=.not.design%err%ok.and.design%revision()==before,expected=.true.)
        ti=ti+1
    end subroutine
end module forcad_test_model
