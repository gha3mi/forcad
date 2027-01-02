module test_studio_document_api
    use test_studio_checks, only: check_result, fail_case, source_text
    use, intrinsic :: iso_fortran_env, only: int64
    use forcad_studio, only: document_t => document, target_t => target, selection_t => selection
    use forunittest, only: unit_tests
    implicit none(type, external)
    private
    integer, parameter, public :: document_api_checks = 98
    character(*), parameter :: check_group = 'studio_document_api'
    public :: run_document_api_tests
    integer :: study_ticks

contains

    logical function cancel_second()
        study_ticks=study_ticks+1
        cancel_second=study_ticks==2
    end function cancel_second

    subroutine run_document_api_tests(ut,ti,directory)
        use forcad_core, only: rk, curve, surface, volume, transform, lattice, pattern, linear_pattern
        use forcad_render, only: material
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        character(*), intent(in) :: directory
        type(document_t), target :: project, other
        type(curve) :: line
        real(rk) :: ends(2,3)
        type(surface) :: face, wall
        type(volume) :: block
        type(lattice) :: cage
        type(pattern) :: rule
        type(material) :: paint
        type(selection_t) :: copies
        real(rk), allocatable :: net(:,:)
        real(rk) :: result, core_area, integrated_area
        type(target_t) :: patch, body, mesh, copy, invalid, section, piece, subfeature, cell, group
        type(selection_t) :: selected
        type(transform) :: move
        character(:), allocatable :: name, path, expression, value
        integer(int64) :: before, revision
        integer :: degree(3), controls(3), id
        integer, allocatable :: inputs(:), users(:)
        real(rk) :: bounds(2,3)
        logical :: driving, ok

        path=directory//'objects.fcad'
        call project%initialize(directory)
        call other%initialize(directory)
        call check_result(ut, ti, check_group, 'Empty documents own independent history', &
            project%count()==0.and..not.project%can_undo())
        call face%rectangle([20.0_rk,40.0_rk],[2,2])
        call project%add(face,patch,'Base')
        ok=project%err%ok.and.project%count(2)==1.and.project%modified()
        call check_result(ut, ti, check_group, &
            'An inserted Core surface belongs to its document only',ok.and..not.other%exists(patch))
        call project%inspect(patch,name,degree,controls,bounds)
        call check_result(ut, ti, check_group, 'Patch metadata without copying the control net', &
            name=='Base'.and.all(controls(:2)==2).and.all(degree(:2)==1))
        revision=project%revision(patch)
        before=project%revision()
        call project%rename(patch,'Base')
        call check_result(ut, ti, check_group, 'An unchanged name creates no history',project%err%ok.and.project%revision()==before)
        call project%extrude(patch,[0.0_rk,0.0_rk,5.0_rk],body,'Plate')
        call check_result(ut, ti, check_group, &
            'A Core extrusion publishes one volume',project%err%ok.and.project%count(3)==1.and.project%exists(body))
        call project%generate_mesh(body,[2,4,1],mesh)
        call check_result(ut, ti, check_group, 'A generated mesh has a live document source', &
            project%err%ok.and.project%mesh_count()==1.and.project%exists(mesh))
        copy=project%mesh_source(mesh)
        call check_result(ut, ti, check_group, &
            'A mesh resolves its original patch',copy%is_patch().and.copy%id==body%id.and.copy%rank==body%rank)
        before = project%revision()
        call project%generate_mesh(mesh, mesh=copy, target_size=6.0_rk)
        call check_result(ut, ti, check_group, 'Physical sizing gives 4 by 7 by 1 cells on the plate', &
            project%err%ok .and. copy%id == mesh%id .and. has_cells(project, copy, 1, 28))
        call project%undo()
        call check_result(ut, ti, check_group, 'One Undo restores the original uniform mesh', &
            project%err%ok .and. project%revision() == before .and. has_cells(project, mesh, 1, 8))
        call project%generate_mesh(body, mesh=copy)
        call check_result(ut, ti, check_group, 'Missing mesh sizing leaves history intact', &
            project%err%has_error() .and. project%can_redo() .and. project%revision() == before)
        call project%generate_mesh(body, [2,4,1], copy, target_size=6.0_rk)
        call check_result(ut, ti, check_group, 'Conflicting sizing inputs do not replace a mesh', &
            project%err%has_error() .and. project%can_redo() .and. project%revision() == before)
        call project%generate_mesh(body, mesh=copy, target_size=0.0_rk)
        call check_result(ut, ti, check_group, 'Invalid target length preserves the Core diagnostic and mesh', &
            project%err%get_code() == 1504 .and. project%can_redo() .and. has_cells(project, mesh, 1, 8))
        call subfeature%control(2,patch%id,4)
        ok=project%exists(subfeature,revision)
        call invalid%control(2,patch%id,5)
        call check_result(ut, ti, check_group, 'A control is bounded by the patch control net',ok.and..not.project%exists(invalid))
        call cell%cell(mesh%id,1,1,face=6)
        ok=project%exists(cell)
        call invalid%cell(mesh%id,1,9)
        ok=ok.and..not.project%exists(invalid)
        call invalid%cell(mesh%id,2,1)
        call check_result(ut, ti, check_group, &
            'A mesh cell requires a current part and cell index',ok.and..not.project%exists(invalid))
        before=project%revision()
        call project%set_visibility(cell,.false.)
        call check_result(ut, ti, check_group, &
            'A cell cannot change visibility of its mesh',project%err%has_error().and.project%revision()==before)
        call subfeature%face(3,body%id,6)
        ok=project%exists(subfeature)
        call project%rename(subfeature,'Unintended parent edit')
        call check_result(ut, ti, check_group, &
            'A face cannot rename its volume',ok.and.project%err%has_error().and.project%revision()==before)
        call subfeature%edge(3,body%id,12)
        ok=project%exists(subfeature)
        call subfeature%vertex(3,body%id,8)
        ok=ok.and.project%exists(subfeature)
        call invalid%edge(3,body%id,13)
        call check_result(ut, ti, check_group, 'Edges and vertices respect patch topology',ok.and..not.project%exists(invalid))
        call selected%replace([body,subfeature])
        move%offset=[0.0_rk,0.0_rk,5.0_rk]
        call project%transform(selected,move)
        call check_result(ut, ti, check_group, &
            'A mixed whole and vertex transform is atomic',project%err%has_error().and.project%revision()==before)
        call selected%replace([patch,body,patch])
        call selected%remove(body)
        call check_result(ut, ti, check_group, &
            'Batch selection retains unique targets',selected%count()==1.and.selected%contains(patch))
        move%offset=[0.0_rk,0.0_rk,5.0_rk]
        before=project%revision()
        call project%transform(selected,move)
        call check_result(ut, ti, check_group, &
            'An edit invalidates an old geometry reference',project%err%ok.and..not.project%exists(patch,revision))
        call project%undo()
        call check_result(ut, ti, check_group, &
            'One undo restores the prior history position',project%err%ok.and.project%revision()==before.and.project%can_redo())
        call invalid%patch(3,9999)
        call project%transform(invalid,move)
        call check_result(ut, ti, check_group, 'Rejected edits preserve redo',project%err%has_error().and.project%can_redo())
        call project%redo()
        call check_result(ut, ti, check_group, &
            'Redo replays the transform',project%err%ok.and.project%revision()/=before.and..not.project%can_redo())
        call project%save(path)
        call check_result(ut, ti, check_group, &
            'Save marks the exact document clean',project%err%ok.and..not.project%modified().and.project%path()==path)
        call other%open(path)
        call check_result(ut, ti, check_group, &
            'Open restores both geometry and mesh',other%err%ok.and.other%count()==2.and.other%mesh_count()==1)
        call other%open(directory//'missing-project.fcad')
        call check_result(ut, ti, check_group, &
            'Failed open preserves the active project',other%err%has_error().and.other%path()==path.and.other%count()==2)
        call other%duplicate(patch,copy,'Copy')
        call check_result(ut, ti, check_group, &
            'Duplicate publishes a distinct target',other%err%ok.and.other%exists(copy).and.copy%id/=patch%id)
        call other%remove(copy)
        call check_result(ut, ti, check_group, &
            'Deleted slots are excluded from live counts',other%err%ok.and..not.other%exists(copy).and.other%count()==2)
        call other%undo()
        call check_result(ut, ti, check_group, 'Deletion is one history operation',other%err%ok.and.other%exists(copy))
        call other%extract(body,3,0.5_rk,section)
        call check_result(ut, ti, check_group, &
            'A volume section is a surface',other%err%ok.and.section%rank==2.and.other%exists(section))
        call other%split(section,1,0.5_rk,piece)
        call check_result(ut, ti, check_group, 'Split returns a live child',other%err%ok.and.other%exists(piece))
        call other%reverse(piece,1)
        call check_result(ut, ti, check_group, 'Reversal uses the same patch history',other%err%ok)
        call other%refine(piece,[.true.,.false.,.false.],1)
        call check_result(ut, ti, check_group, 'Refinement publishes a valid patch',other%err%ok.and.other%exists(piece))
        call other%replace(piece,face)
        call check_result(ut, ti, check_group, 'Replacement keeps the patch identity',other%err%ok.and.other%exists(piece))
        call other%initialize(directory)
        call other%add_parameter('Width','20','number',id)
        call check_result(ut, ti, check_group, 'Parameter creation returns the Core definition ID',other%err%ok.and.id>0)
        call other%set_expression(id,'40')
        ok=other%err%ok
        call other%dimension(id,name,expression,value,driving)
        call check_result(ut, ti, check_group, &
            'Change and read the driving expression',ok.and.other%err%ok.and.driving.and.name=='Width')
        call other%dependencies('Width',inputs,users)
        call check_result(ut, ti, check_group, &
            'Independent parameter has no dependencies',other%err%ok.and.size(inputs)==0.and.size(users)==0)
        call other%initialize()
        ends(1,:)=[2.0_rk,0.0_rk,0.0_rk]
        ends(2,:)=[2.0_rk,0.0_rk,3.0_rk]
        call line%define(knots_u=[0.0_rk,0.0_rk,1.0_rk,1.0_rk], points=ends, degree=1)
        call wall%revolve(line,pivot=[0.0_rk,0.0_rk,0.0_rk],axis=[0.0_rk,0.0_rk,1.0_rk],angle=acos(-1.0_rk)/2)
        call wall%area(core_area)
        call wall%area(integrated_area,quadrature_order=[12,12])
        call other%add(line,patch,'Generator')
        call other%revolve(patch,pivot=[0.0_rk,0.0_rk,0.0_rk],axis=[0.0_rk,0.0_rk,1.0_rk], &
            angle=acos(-1.0_rk)/2,item=piece,name='Quarter cylinder')
        ok=other%err%ok
        call other%measure(piece,result)
        call check_result(ut, ti, check_group, 'Revolve accepts radians just like Core', ok .and. other%err%ok .and. &
            abs(result-core_area)<1.0e-12_rk .and. abs(integrated_area-3*acos(-1.0_rk))<1.0e-10_rk)
        call other%initialize()

        call project%initialize(directory)
        call block%box([20.0_rk, 40.0_rk, 5.0_rk], [2, 2, 2])
        call project%add(block, body, 'Box')
        call project%measure(body, result)
        call check_result(ut, ti, check_group, 'Measure a published volume in project units', project%err%ok .and. &
            abs(result-4000.0_rk)<1.0e-8_rk)

        before = project%revision()
        call project%fit_lattice(body, cage)
        if (.not. project%err%ok) then
            call fail_case(ut, ti, check_group, project%err%get_message())
            return
        end if
        net = cage%volume%control_points()
        net(:,3) = net(:,3) + 0.25_rk*net(:,1)
        call cage%volume%set_control_points(net)
        call project%deform(body, cage)
        ok = project%err%ok .and. project%revision() /= before
        call project%measure(body, result)
        call check_result(ut, ti, check_group, 'A lattice shear preserves the box volume', ok .and. project%err%ok .and. &
            abs(result-4000.0_rk)<1.0e-8_rk)

        call selected%clear()
        call selected%add(body)
        rule%mode = linear_pattern
        rule%copies = 2
        rule%direction = [0.0_rk, 0.0_rk, 10.0_rk]
        before = project%revision()
        call project%pattern(selected, rule, copies)
        call check_result(ut, ti, check_group, 'A Core pattern returns both copies', project%err%ok .and. copies%count()==2 .and. &
            project%count(3)==3)
        call project%undo()
        call check_result(ut, ti, check_group, 'One Undo removes the entire pattern', project%err%ok .and. &
            project%revision()==before .and. project%count(3)==1)
        call project%set_visibility(invalid, .false.)
        call check_result(ut, ti, check_group, 'A stale visibility target preserves Redo', project%err%has_error() .and. &
            project%can_redo())
        call project%initialize(directory)
        call project%add(face, patch, 'Left')
        call face%transform(offset=[20.0_rk,0.0_rk,0.0_rk])
        call project%add(face, copy, 'Right')
        call selected%replace([patch,copy])
        call project%join(selected, group, 'Panels')
        if (.not. project%err%ok) then
            call fail_case(ut, ti, check_group, project%err%get_message())
            return
        end if
        call project%generate_mesh(group, mesh=mesh, patch_cells=reshape([2,4,3,4], [2,2]))
        call check_result(ut, ti, check_group, 'Per-patch columns follow multipatch member order', &
            project%err%ok .and. has_cells(project, mesh, 1, 8) .and. has_cells(project, mesh, 2, 12))
        before = project%revision()
        call project%generate_mesh(group, mesh=copy, patch_cells=reshape([2,4], [2,1]))
        call check_result(ut, ti, check_group, 'Missing member counts leave the multipatch mesh intact', &
            project%err%get_code() == 1503 .and. project%revision() == before .and. has_cells(project, mesh, 2, 12))
        call selected%replace([group, patch, mesh])
        call project%set_visibility(selected, .false.)
        ok = project%err%ok .and. project%revision() /= before
        call project%set_visibility(selected, .false.)
        ok = ok .and. project%err%ok
        call project%undo()
        call check_result(ut, ti, check_group, 'Overlapping patches and a mesh share one visibility edit', &
            ok .and. project%err%ok .and. project%revision() == before)
        call invalid%patch(2,9999)
        call selected%replace([patch, invalid])
        call project%set_visibility(selected, .false.)
        call check_result(ut, ti, check_group, 'A stale member rejects the entire visibility change', &
            project%err%has_error() .and. project%revision() == before .and. project%can_redo())

        call selected%replace([group, patch])
        paint%rgb = [20,60,120]
        call project%set_material(selected, paint, 'Blue')
        ok = project%err%ok .and. project%revision() /= before
        call project%undo()
        call check_result(ut, ti, check_group, 'A shared finish on overlapping targets takes one Undo', &
            ok .and. project%err%ok .and. project%revision() == before)
        call project%redo()
        before = project%revision()
        call project%reset_material(selected)
        ok = project%err%ok .and. project%revision() /= before
        call project%assign_material(selected, 'Blue')
        ok = ok .and. project%err%ok
        call project%undo()
        call project%undo()
        call check_result(ut, ti, check_group, 'Reset and assign commit once each for a selection', &
            ok .and. project%err%ok .and. project%revision() == before)
        call selected%replace([patch, mesh])
        call project%set_material(selected, paint)
        call check_result(ut, ti, check_group, 'A mesh in the selection blocks the complete material edit', &
            project%err%has_error() .and. project%revision() == before .and. project%can_redo())
        call selected%clear()
        call project%reset_material(selected)
        call check_result(ut, ti, check_group, 'An empty selection cannot reset a material', &
            project%err%has_error() .and. project%revision() == before .and. project%can_redo())
        call project%initialize()
        call check_geometry_edits(ut,ti,directory)
        call check_data_geometry(ut,ti,directory)
        call check_design_sketch(ut,ti,directory)
        call check_linked_construction(ut,ti,directory)
        call check_project_context(ut,ti,directory)
    end subroutine run_document_api_tests

    pure function tilted_fixture() result(tilted)
        use forcad_core, only: rk, frame_t => frame
        type(frame_t) :: tilted

        tilted%origin = [4.0_rk, 5.0_rk, 7.0_rk]
        tilted%axes(:,2) = [0.0_rk, 0.8_rk, 0.6_rk]
        tilted%axes(:,3) = [0.0_rk, -0.6_rk, 0.8_rk]
    end function tilted_fixture

    subroutine check_project_context(ut,ti,directory)
        use forcad_core, only: rk, frame_t => frame, feature, response
        use forcad_render, only: material
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        character(*), intent(in) :: directory
        type(document_t), target :: project
        type(target_t) :: body, first, last, mesh, regenerated
        type(frame_t) :: tilted, actual
        type(material) :: paint
        type(feature) :: rule
        character(:), allocatable :: label, model, display, formulas(:)
        integer :: driver, divisions, id, copy
        integer, allocatable :: requested(:,:), resolved(:,:)
        integer(int64) :: stamp
        real(rk), allocatable :: values(:,:)
        real(rk) :: xyz(3), delta(3), distance, jac(3,3)
        logical :: ok, current
        real(rk), parameter :: middle(3)=[10.0_rk,20.0_rk,2.0_rk]

        call project%initialize(directory)
        call project%set_units(model='mm',display='cm')
        stamp=project%revision()
        call project%set_units(model='m',display='unknown')
        ok=project%err%has_error()
        call project%units(model,display)
        call check_result(ut,ti,check_group,'Unit changes are atomic', &
            ok.and.model=='mm'.and.display=='cm'.and.project%revision()==stamp)
        call project%set_units(display='same')
        tilted = tilted_fixture()
        call project%add_frame('Fixture',tilted)
        call project%frame(actual,label)
        ok=label=='Fixture'.and.all(actual%axes==tilted%axes)
        call project%add_frame('Fixture',tilted)
        ok=ok.and.project%err%has_error()
        call project%activate_frame('World')
        call project%activate_frame('Fixture')
        call check_result(ut,ti,check_group,'Named frames preserve their placement and reject duplicate names', &
            ok.and.project%err%ok.and.project%frame_count()==1)

        call project%add_parameter('Thickness','5 mm','length',driver)
        call project%duplicate_parameter(driver,'Spare',copy)
        call project%rename_parameter(copy,'Unused')
        ok=project%err%ok.and.copy/=driver
        call project%delete_parameter(copy)
        call check_result(ut,ti,check_group,'Parameter management preserves the driving parameter',ok.and.project%err%ok)
        call project%add_parameter('Divisions','4','number',divisions)
        call project%add_feature('box',[character(12)::'20 mm','40 mm','Thickness'],body,'Fixture body')
        if(.not.project%err%ok)then
            call fail_case(ut,ti,check_group,project%err%get_message())
            return
        end if
        call project%set_material(body,material(rgb=[180,92,55]),'Copper')
        ok=project%err%ok
        call project%material(body,paint)
        call check_result(ut,ti,check_group,'A new linked feature accepts a finish before any viewport redraw', &
            ok.and.project%err%ok.and.all(paint%rgb==[180,92,55]))
        call project%feature(body,rule,label,id)
        call project%measure(body,distance)
        call check_result(ut,ti,check_group,'A linked tilted box retains its feature and 4000 cubic millimetres', &
            id>0.and.rule%operation()=='box'.and.abs(distance-4000)<1.0e-8_rk)
        stamp=project%revision()
        call project%delete_parameter(driver)
        ok=project%err%has_error().and.project%revision()==stamp
        study_ticks=0
        call project%design_sweep(['Thickness'],reshape([6,7]*1.0_rk,[2,1]),[response(label)],values,cancel_second)
        ok=ok.and.project%err%has_error().and..not.allocated(values)
        call project%design_sweep(['Thickness'],reshape([7,-1,8]*1.0_rk,[3,1]),[response(label)],values)
        ok=ok.and.project%err%has_error().and..not.allocated(values)
        study_ticks=0
        call project%sensitivity(['Thickness'],[response(label)],values,cancelled=cancel_second)
        ok=ok.and.project%err%has_error().and..not.allocated(values)
        call project%measure(body,distance)
        call check_result(ut,ti,check_group,'Cancelled and failed studies discard all results and restore the active feature', &
            ok.and.project%revision()==stamp.and.abs(distance-4000)<1.0e-8_rk)
        call project%design_sweep(['Thickness'],reshape([5,5,7]*1.0_rk,[3,1]),[response(label)],values)
        ok=ok.and.project%err%ok.and.allocated(values)
        if(allocated(values))ok=ok.and.maxval(abs(values(:,1)-[4000,4000,5600]))<1.0e-8_rk
        call project%sensitivity(['Thickness'],[response(label)],values,steps=[0.125_rk])
        ok=ok.and.project%err%ok.and.allocated(values)
        if(allocated(values))ok=ok.and.abs(values(1,1)-800)<1.0e-8_rk
        call check_result(ut,ti,check_group,'Repeated rows and the 800 square millimetre derivative leave no edits', &
            ok.and.project%revision()==stamp)
        call first%vertex(3,body%id,1)
        call last%vertex(3,body%id,5)
        call project%measure_vertices(first,last,distance,delta)
        call check_result(ut,ti,check_group,'The working frame measures 5 mm along positive local Z', &
            project%err%ok.and.norm2(delta-[0,0,5])<1.0e-10_rk.and.abs(distance-5)<1.0e-10_rk)
        call project%probe(body,[0.5_rk,0.5_rk,0.4_rk],xyz,jac)
        ok=project%err%ok.and.norm2(xyz-middle)<1.0e-10_rk.and.abs(jac(3,3)-5)<1.0e-10_rk
        call project%closest_point(body,middle,xyz,delta,interior=.true.)
        ok=ok.and.project%err%ok.and.norm2(delta)<1.0e-9_rk
        call project%closest_point(body,middle,xyz,delta,interior=.false.)
        call check_result(ut,ti,check_group,'Inside and exterior searches agree with a probe on a tilted solid', &
            ok.and.project%err%ok.and.norm2(delta+[0,0,2])<1.0e-9_rk)
        call project%generate_mesh(body,mesh=mesh,cell_expressions=[character(16)::'Divisions','2*Divisions','1'])
        if(.not.project%err%ok)then
            call fail_case(ut,ti,check_group,project%err%get_message())
            return
        end if
        call project%mesh_sizing(mesh,requested,resolved,current=current,expressions=formulas)
        ok=current.and.all(requested(:,1)==[4,8,1]).and.all(requested==resolved).and.size(formulas)==3
        call project%generate_mesh(body,mesh=regenerated,reuse=.true.)
        call check_result(ut,ti,check_group,'Reusing a linked mesh preserves its 32 cells and expressions', &
            ok.and.project%err%ok.and.has_cells(project,regenerated,1,32))
        call project%export_fortran(directory//'mesh-rule.f90')
        ok = index(source_text(directory//'mesh-rule.f90'), '2*Divisions') > 0
        call check_result(ut,ti,check_group,'A mesh-only driver survives source export',project%err%ok.and.ok)
    end subroutine check_project_context

    subroutine check_linked_construction(ut,ti,directory)
        use forcad_core, only: rk, model, feature, frame_t => frame, world_frame
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        character(*),intent(in) :: directory
        character(4),parameter :: names(*)=['Rail','Cap ','Base','Face']
        type(document_t),target :: project,restored
        type(model) :: design
        type(frame_t) :: tilted
        type(selection_t) :: added,rejected,members
        type(target_t) :: rail,cap,base,loft,sweep,group
        type(feature) :: definition
        integer,allocatable :: inputs(:)
        integer(int64) :: before
        logical :: ok
        real(rk) :: swept,lofted,xyz(3)
        character(:), allocatable :: source

        call project%initialize(directory)
        call project%set_units(model='mm')
        call design%set_parameter('Rise','5 mm')
        tilted = tilted_fixture()
        call design%set_frame('Fixture',tilted)
        call design%rectangle('Base',20,40,frame_name='Fixture')
        call design%move('Cap','Base',[character(4)::'0','0','Rise'])
        call design%line('Rail',[0,0,0],[character(4)::'0','0','Rise'],frame=tilted)
        call design%refine('Face','Cap',1,2)
        call project%add(design,names,added)
        if(.not.project%err%ok)then
            call fail_case(ut,ti,check_group,project%err%get_message())
            return
        end if
        rail=added%at(1)
        cap=added%at(2)
        base=added%at(3)
        call project%feature(added%at(4),definition)
        call check_result(ut,ti,check_group,'Linked outputs keep the requested order across geometry ranks', &
            rail%rank==1.and.cap%rank==2.and.base%rank==2.and.definition%operation()=='refine')
        before=project%revision()
        call project%add(design,names,rejected)
        call check_result(ut,ti,check_group,'Colliding definitions publish no partial branch', &
            project%err%has_error().and.project%revision()==before.and.rejected%count()==0)
        call project%undo()
        ok=project%err%ok.and.project%count()==0
        call project%redo()
        call check_result(ut,ti,check_group,'One redo restores a mixed-rank branch', &
            ok.and.project%err%ok.and.project%count()==4)
        call project%loft([base,cap],loft,'Loft')
        ok=project%err%ok
        call project%feature(loft,definition)
        call check_result(ut,ti,check_group,'Loft retains the order of its linked sections', &
            ok.and.definition%operation()=='loft'.and.size(definition%sources())==2)
        call project%sweep(base,rail,sweep,'Sweep')
        ok=project%err%ok
        call project%undo()
        ok=ok.and.project%err%ok.and..not.project%exists(sweep)
        call project%redo()
        call project%feature(sweep,definition)
        call check_result(ut,ti,check_group,'Sweep restores the attachment and both operands on redo', &
            ok.and.definition%operation()=='sweep'.and.size(definition%sources())==2)
        call members%add(loft)
        call members%add(sweep)
        call project%join(members,group,'Driven solids')
        call check_result(ut,ti,check_group,'A multipatch can group linked outputs',project%err%ok.and.project%exists(group))
        call project%save(directory//'linked.fcad')
        call restored%initialize(directory)
        call restored%open(directory//'linked.fcad')
        call restored%dependencies('Rail',inputs=inputs)
        if(.not.restored%err%ok)then
            call fail_case(ut,ti,check_group,restored%err%get_message())
            return
        end if
        call restored%set_expression(inputs(1),'7 mm')
        ok=restored%err%ok
        call restored%probe(cap,[0.0_rk,0.0_rk],xyz,placement=world_frame)
        ok=ok.and.restored%err%ok.and.norm2(xyz-tilted%origin-7*tilted%axes(:,3))<1.0e-10_rk
        call restored%measure(sweep,swept)
        ok=ok.and.restored%err%ok
        call restored%measure(loft,lofted)
        call check_result(ut,ti,check_group,'The named frame survives and both reopened solids follow the edited rise', &
            ok.and.restored%err%ok.and.abs(abs(swept)-5600)<1.0e-8_rk.and.abs(abs(lofted)-5600)<1.0e-8_rk)
        call restored%export_fortran(directory//'linked.f90')
        source = source_text(directory//'linked.f90')
        ok = index(source, 'design%sweep(') > 0 .and. index(source, 'design%loft(') > 0
        call check_result(ut,ti,check_group,'Fortran export retains the linked construction recipes',restored%err%ok.and.ok)
    end subroutine check_linked_construction

    subroutine check_design_sketch(ut,ti,directory)
        use forcad_core, only: rk, frame_t => frame, feature, sketch_constraint, world_frame
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        character(*),intent(in) :: directory
        type(document_t),target :: project,restored
        type(target_t) :: profile,segment,free_profile,bad
        type(frame_t) :: tilted
        type(feature) :: rule
        type(sketch_constraint),parameter :: rules(*)=[sketch_constraint('fix',1), &
            sketch_constraint('vertical',1,2),sketch_constraint('dy',1,2,driver=1)]
        real(rk),parameter :: seed(2,2)=reshape([0,2,0,4]*1.0_rk,[2,2])
        real(rk),allocatable :: points(:,:)
        integer,allocatable :: redundant(:)
        real(rk) :: xyz(3)
        integer :: nfree,driver,id,saved_id
        integer(int64) :: before
        logical :: ok

        call project%initialize(directory)
        tilted = tilted_fixture()
        call project%add_frame('Table',tilted)
        call project%add_parameter('Height','5','length',driver)
        call project%sketch('Guide',seed,rules(:2),free_profile)
        if(.not.project%err%ok)then
            call fail_case(ut,ti,check_group,project%err%get_message())
            return
        end if
        call project%sketch_data(free_profile,points,nfree,redundant)
        call check_result(ut,ti,check_group,'Free sketch coordinates remain editable', &
            project%err%ok.and.nfree==1.and.size(redundant)==0)
        before=project%revision()
        call project%sketch('Conflict',seed,[rules,sketch_constraint('dy',1,2,driver=2)],bad,['5','6'])
        call check_result(ut,ti,check_group,'Conflicting constraints publish no parameter or geometry history', &
            project%err%has_error().and.project%revision()==before.and.project%count(1)==1)
        call project%sketch('Guide with driver',seed,rules,profile,['Height'])
        if(.not.project%err%ok)then
            call fail_case(ut,ti,check_group,project%err%get_message())
            return
        end if
        call project%sketch_data(profile,points,nfree,redundant)
        call check_result(ut,ti,check_group,'A successful retry reports solved coordinates in the working plane', &
            project%err%ok.and.nfree==0.and.norm2(points(2,:)-[0,5])<1.0e-10_rk)
        call project%sketch_edge('Vertical',profile,1,segment)
        if(.not.project%err%ok)then
            call fail_case(ut,ti,check_group,project%err%get_message())
            return
        end if
        call project%probe(segment,[1.0_rk],xyz,placement=world_frame)
        call check_result(ut,ti,check_group,'Sketch segment inherits the tilted frame once', &
            project%err%ok.and.norm2(xyz-[4,9,10])<1.0e-10_rk)
        call project%undo()
        ok=project%err%ok.and..not.project%exists(segment).and.project%exists(profile)
        call project%redo()
        call project%feature(segment,rule,id=saved_id)
        call check_result(ut,ti,check_group,'One redo restores the linked segment', &
            ok.and.project%err%ok.and.saved_id>0.and.rule%operation()=='sketch_edge')
        call project%save(directory//'sketch.fcad')
        ok=project%err%ok
        call restored%initialize(directory)
        call restored%open(directory//'sketch.fcad')
        if(.not.restored%err%ok)then
            call fail_case(ut,ti,check_group,restored%err%get_message())
            return
        end if
        call restored%export_fortran(directory//'sketch.f90')
        ok = index(source_text(directory//'sketch.f90'), 'design%sketch_edge(') > 0
        call check_result(ut,ti,check_group,'Export keeps sketch constraints and linked edges',restored%err%ok.and.ok)
        call restored%feature(segment,rule,id=id)
        ok=ok.and.id==saved_id.and.rule%operation()=='sketch_edge'
        call restored%set_expression(driver,'10')
        ok=ok.and.restored%err%ok
        call restored%probe(segment,[1.0_rk],xyz,placement=world_frame)
        call check_result(ut,ti,check_group,'Reopened segment follows the same parameter and feature identities', &
            ok.and.restored%err%ok.and.norm2(xyz-[4,13,13])<1.0e-10_rk)
        call restored%undo()
        ok=restored%err%ok
        call restored%probe(segment,[1.0_rk],xyz,placement=world_frame)
        call check_result(ut,ti,check_group,'One Undo restores the original sketch and its linked segment', &
            ok.and.restored%err%ok.and.norm2(xyz-[4,9,10])<1.0e-10_rk)
    end subroutine check_design_sketch

    subroutine check_data_geometry(ut,ti,directory)
        use forcad_core, only: rk,curve
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        character(*),intent(in) :: directory
        type(document_t),target :: project
        type(target_t) :: source,fit
        type(selection_t) :: pieces
        type(curve) :: line,part
        integer(int64) :: before
        logical :: ok
        real(rk),parameter :: u(3,1)=reshape([0.0_rk,0.5_rk,1.0_rk],[3,1])
        real(rk),parameter :: points(3,3)=reshape([0,5,10,0,0,0,0,2,4]*1.0_rk,[3,3])
        real(rk),allocatable :: samples(:,:)
        real(rk) :: residual

        call project%initialize(directory)
        call line%define(points=reshape([0,1,0,0,0,0]*1.0_rk,[2,3]))
        call project%add(line,source,'Basis')
        before=project%revision()
        call project%fit_bspline(source,u,points,[3],fit,residual)
        ok=project%err%ok.and.residual<1.0e-10_rk.and.fit%id/=source%id
        call project%geometry(fit,part)
        samples=part%evaluate(u(:,1))
        if(all(shape(samples)==shape(points)))then
            ok=ok.and.maxval(abs(samples-points))<1.0e-10_rk
        else
            ok=.false.
        end if
        call project%undo()
        call check_result(ut,ti,check_group,'A separate B-spline fit reports the maximum model-space residual', &
            ok.and.project%err%ok.and.project%revision()==before)
        call project%fit_nurbs(source,u,points,[3],fit,max_iterations=0)
        call check_result(ut,ti,check_group,'Rejected nonlinear settings cannot publish a fitted copy', &
            project%err%has_error().and.project%revision()==before)
        call project%fit_nurbs(source,u,points,[3],fit,residual)
        call check_result(ut,ti,check_group,'An exact NURBS fit keeps the original patch', &
            project%err%ok.and.residual<1.0e-10_rk.and.fit%id/=source%id.and.project%exists(source))
        call project%insert_knots(source,1,0.5_rk)
        before=project%revision()
        call project%bezier(source,pieces,3)
        call check_result(ut,ti,check_group,'A missing Bézier element cannot publish a subset', &
            project%err%has_error().and.pieces%count()==0.and.project%revision()==before)
        call project%bezier(source,pieces,2)
        ok=project%err%ok.and.pieces%count()==1
        call project%geometry(pieces%at(1),part)
        samples=part%evaluate([0.5_rk,1.0_rk])
        if(all(shape(samples)==[2,3]))then
            ok=ok.and.all(samples(:,1)==[0.5_rk,1.0_rk])
        else
            ok=.false.
        end if
        call project%undo()
        call check_result(ut,ti,check_group,'A selected Bézier element preserves its endpoints', &
            ok.and.project%err%ok.and.project%revision()==before)
        call project%bezier(source,pieces)
        ok=project%err%ok.and.pieces%count()==2
        call project%undo()
        call check_result(ut,ti,check_group,'One Undo removes a complete Bézier decomposition', &
            ok.and.project%err%ok.and.project%revision()==before.and.project%exists(source))
    end subroutine check_data_geometry

    subroutine check_geometry_edits(ut,ti,directory)
        use forcad_core, only: rk, curve, surface, volume, connection_t => connection, frame_t => frame
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        character(*), intent(in) :: directory
        type(document_t), target :: project
        type(target_t) :: body,edge,left,right,group,item
        type(selection_t) :: members
        type(curve) :: line
        type(surface) :: face
        type(volume) :: block
        type(connection_t) :: seam
        type(frame_t) :: tilted
        real(rk) :: xyz(3),other(3),weight,bounds(2,3),bound
        integer :: accepted,degree(3),counts(3),n
        integer(int64) :: before
        logical :: ok,checked,valid

        call project%initialize(directory)
        call block%box([20.0_rk,40.0_rk,5.0_rk],[2,2,2])
        call project%add(block,body,'Block')
        before=project%revision()
        call edge%edge(3,body%id,5)
        call project%geometry(edge,line)
        ok=project%err%ok.and.line%control_count()==2
        call project%geometry(body,face)
        call check_result(ut,ti,check_group,'Edge extraction by value and wrong-rank queries preserve history', &
            ok.and.project%err%has_error().and.project%revision()==before)
        call project%extract_edge(edge,item)
        ok=project%err%ok.and.item%rank==1
        call project%undo()
        call check_result(ut,ti,check_group,'Publish a volume edge as a separate curve in one Undo', &
            ok.and.project%err%ok.and.project%revision()==before)
        call project%geometry(body,block)
        call block%transform(offset=[9.0_rk,0.0_rk,0.0_rk])
        call project%control(body,1,xyz,weight)
        call check_result(ut,ti,check_group,'The returned Core volume is independent of the catalog', &
            project%err%ok.and.all(xyz==0.0_rk).and.weight==1.0_rk)
        call project%refine(body,[.true.,.false.,.true.],1,divisions=2,tolerance=0.0_rk)
        call check_result(ut,ti,check_group,'Conflicting refinement modes leave the patch untouched', &
            project%err%has_error().and.project%revision()==before)
        call project%refine(body,[.true.,.false.,.true.],1)
        ok=project%err%ok
        call project%inspect(body,degree=degree)
        call check_result(ut,ti,check_group,'U and W elevation preserves V',ok.and.all(degree==[2,1,2]))
        call project%undo()
        call project%reparameterize(body,2,2.0_rk,6.0_rk)
        ok=project%err%ok
        call project%insert_knots(body,2,3.0_rk,accepted=accepted)
        ok=ok.and.project%err%ok.and.accepted==1
        call project%inspect(body,controls=counts,bounds=bounds)
        call check_result(ut,ti,check_group,'Insert a native knot on a remapped interval', &
            ok.and.counts(2)==3.and.all(bounds(:,2)==[2.0_rk,6.0_rk]))
        before=project%revision()
        call project%set_knots(body,2,[2.0_rk,2.0_rk,6.0_rk])
        call check_result(ut,ti,check_group,'Incomplete knots do not publish', &
            project%err%has_error().and.project%revision()==before)
        call project%remove_knots(body,2,3.0_rk,accepted=accepted,tolerance=-1.0_rk,error_bound=bound)
        ok=project%err%has_error().and.accepted==0.and.bound==0.0_rk.and.project%revision()==before
        call project%remove_knots(body,2,3.0_rk,accepted=accepted,tolerance=1.0e-8_rk,error_bound=bound)
        call check_result(ut,ti,check_group,'Reject a negative budget then remove one knot within tolerance', &
            ok.and.project%err%ok.and.accepted==1.and.bound>=0.0_rk.and.bound<=1.0e-8_rk)
        call face%rectangle([20.0_rk,40.0_rk],[2,2])
        call project%add(face,left,'Left')
        call face%transform(offset=[20.0_rk,0.0_rk,0.0_rk])
        call project%add(face,right,'Right')
        call members%replace([left,right])
        call project%join(members,group,'Pair')
        call seam%define(1,2,2,1)
        call project%add_connection(group,seam)
        ok=project%err%ok
        n=project%connection_count(group)
        call project%connection(group,1,seam,checked,valid)
        call check_result(ut,ti,check_group,'Published connection metadata and validation agree', &
            ok.and.n==1.and.checked.and.valid.and.seam%side_id_a()==2)
        call members%replace([right,left])
        call project%set_members(group,members)
        ok=project%err%ok
        call project%member(group,1,item)
        call project%connection(group,1,seam)
        call check_result(ut,ti,check_group,'Member reordering preserves connection identities', &
            ok.and.item%id==right%id.and.seam%patch_id_a()==2.and.seam%patch_id_b()==1)
        before=project%revision()
        call project%set_connection(group,1,seam)
        ok=project%err%ok.and.project%revision()==before
        call project%reverse(left,2)
        call check_result(ut,ti,check_group,'Unchanged connection and rejected member reversal create no history', &
            ok.and.project%err%has_error().and.project%revision()==before)
        call project%insert_knots(left,2,0.3_rk,accepted=accepted)
        ok=project%err%ok.and.accepted==1
        call project%inspect(right,controls=counts)
        call project%undo()
        call check_result(ut,ti,check_group,'A propagated knot edit is one transaction', &
            ok.and.counts(2)==3.and.project%revision()==before)
        call project%control(left,2,xyz,weight,before)
        tilted%axes(:,2)=[0.0_rk,0.8_rk,0.6_rk]
        tilted%axes(:,3)=[0.0_rk,-0.6_rk,0.8_rk]
        call project%set_control(left,2,offset=[0.0_rk,0.0_rk,5.0_rk],frame=tilted,revision=before)
        ok=project%err%ok
        call project%control(right,1,other,weight)
        call check_result(ut,ti,check_group,'Shared controls follow a 5 mm local Z offset', &
            ok.and.maxval(abs(other-xyz-5.0_rk*tilted%axes(:,3)))<1.0e-10_rk)
        call project%set_control(left,2,weight=2.0_rk,revision=before)
        ok=project%err%has_error()
        call project%undo()
        call check_result(ut,ti,check_group,'A stale control edit preserves the preceding single Undo', &
            ok.and.project%revision()==before)
        call project%initialize()
    end subroutine check_geometry_edits

    logical function has_cells(project, mesh, part, expected) result(ok)
        type(document_t), intent(in) :: project
        type(target_t), intent(in) :: mesh
        integer, intent(in) :: part, expected
        type(target_t) :: cell

        call cell%cell(mesh%id, part, expected)
        ok = project%exists(cell)
        call cell%cell(mesh%id, part, expected+1)
        ok = ok .and. .not. project%exists(cell)
    end function has_cells
end module test_studio_document_api
