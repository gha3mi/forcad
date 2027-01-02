module test_studio_lattice_widgets
    use test_studio_checks, only: check_result, require_result, setup_failed, fail_case
    use forcad_studio_commands, only: undo_patch_command, deform_command, primitive_command, construction_command, &
        mesh_sizing_command, insert_assembly_knot_command, elevate_assembly_degree_command, mesh_edges_command
    use forcad_studio_state, only: studio_t, initialize_state
    use qt, only: QApplication_processEvents, QJsonObject, QJsonDocument, QJsonDocument_fromJson, QThread_msleep
    use forcad_studio_construction, only: construct_studio_primitive
    use forcad_studio_edit_history, only: document_undo_stamp, undo_document_edit, document_undo_result_t
    use forcad_studio_patch, only: single_patch_scene
    use forcad_studio_ui, only: build_ui, invoke_command, select_multipatch_group, apply_workspace_selection
    use forunittest, only: unit_tests
    use, intrinsic :: iso_fortran_env, only: int64
    use forcad_studio_viewport_camera, only: frame_workspace_scene, prepare_camera, look_normal_to_frame
    use, intrinsic :: iso_c_binding, only: c_double
    use forcad_studio_canvas_create, only: finish_canvas_construction, construction_click, construction_move, &
        cancel_canvas_construction
    use forcad_studio_labels, only: number_text
    use forcad_studio_units, only: unit_mm, unit_cm
    use forcad_render, only: camera_t => camera
    use forcad_core, only: rk, frame_t => frame, plane_yz
    use forcad_studio_multipatch, only: multipatch_join, multipatch_draft
    use forcad_studio_core_primitives, only: line_shape, rectangle_shape, box_shape, circle_shape, point_shape, &
        arc_shape, cylinder_shape, tube_shape
    use forcad_studio_core_create, only: extrude_operation, revolve_operation
    use forcad_studio_patch_groups, only: save_multipatch
    use forcad_studio_scene, only: refresh_studio_scene
    use forcad_studio_viewport_deform, only: press_lattice, drag_lattice, close_deformation_controls
    use forcad_studio_selection, only: selection_patch, selection_target_t, selection_replace
    use forcad_studio_multipatch_refine, only: edit_document_knots, move_document_knots
    use forcad_studio_mcp_construction, only: build_model
    use test_studio_transform_widgets, only: check_transform_coordinates, check_affine_alignment
    implicit none(type, external)
    private

    public :: check_lattice_coordinates

    character(*), parameter :: check_group = 'studio_lattice_widgets'

contains

    subroutine check_lattice_coordinates(ut,ti,directory)
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        character(*),intent(in) :: directory
        type(studio_t),target :: s
        type(frame_t) :: f
        type(multipatch_draft) :: group
        type(camera_t) :: camera
        character(:),allocatable :: error
        real(rk),parameter :: tol=1.0e-10_rk
        real(rk),allocatable :: handles(:,:),mapped(:,:)
        real(rk) :: xyz(3),shift(3),start(3),finish(3),screen(3),motion(2)
        integer(int64) :: stamp,revision
        integer :: kind,id,other,g,axis,i,seam
        logical :: ok

        call initialize_state(s)
        call build_ui(s,empty_document=.true.)
        call s%document%set_directory(directory)
        call check_canvas_primitives(ut,ti,s)
        s%document%model_unit=unit_cm
        s%document%display_unit=unit_mm
        call f%define([3,4,5]*1.0_rk,[1,0,1]*1.0_rk,[-1,0,1]*1.0_rk,ok)
        if (.not. require_result(ut, ti, check_group, 'Tilted lattice frame', &
            ok .and. s%document%frames%append('Flange',f))) return
        call construct_studio_primitive(box_shape,'Flange block',[1,-2,3]*1.0_rk,[4,2,2]*1.0_rk,kind,id,error,s%document%patches, &
            frame=f)
        if (setup_failed(ut, ti, check_group, error)) return
        call s%document%patches%split(kind,1,0.5_rk,other,error,patch_id=id)
        if (setup_failed(ut, ti, check_group, error)) return
        group%kind=kind
        group%name='Joined flange'
        group%members=[id,other]
        group%joins=[multipatch_join(patch_a=id,side_a=2,patch_b=other,side_b=1)]
        g=0
        call save_multipatch(s%document%multipatches,g,group,error,s%document%patches)
        if (setup_failed(ut, ti, check_group, error)) return
        call refresh_studio_scene(s%document%scene,s%document%patches)
        call select_multipatch_group(s,g,reveal=.false.)
        call check_joined_knot_changes(ut,ti,s,id,other)
        call check_linked_refinement(ut,ti,s,g,[id,other])
        call check_live_mesh(ut,ti,s,g)
        call check_transform_coordinates(ut,ti,s,g,f,[id,other])
        call check_affine_alignment(ut,ti,s,g,f,[id,other])
        stamp=document_undo_stamp(s%document)
        call invoke_command(s,deform_command)
        if (.not. require_result(ut, ti, check_group, 'Open lattice controls', &
            allocated(s%deformation%draft))) return
        call QApplication_processEvents()
        call s%surface%resize(960,720)
        call frame_workspace_scene(s)
        if (.not. require_result(ut, ti, check_group, 'Lattice camera is available', &
            prepare_camera(s,camera))) return

        associate(e=>s%deformation)
            ok=e%coordinates%currentText()=='Flange'.and.e%coordinates%count()==2.and.e%drag_constraint%currentIndex()==0
            ok=ok.and.norm2(e%displayed(:3)-[10,-20,30])<tol
            call ut%test(ti)%check(name='Handles open in the fitted frame and display millimeters',group=check_group,res=ok, &
                expected=.true.)
            ti=ti+1

            call e%pin%setChecked(.true.)
            screen=camera%project(e%draft%original(1,:))
            call press_lattice(s,screen(1),screen(2))
            call e%pin%setChecked(.false.)
            handles=e%handles
            call e%mode%setCurrentIndex(1)
            call e%field(3)%setText('35')
            shift=0.5_rk*f%axes(:,3)
            ok=e%draft%pinned(1).and.all(e%draft%mapped(1,:)==e%draft%original(1,:))
            do i=1,3
                ok=ok.and.norm2(e%handles(i,:)-handles(i,:)-shift)<tol
            end do
            seam=e%draft%members(2)%first
            ok=ok.and.all(e%handles(4:,:)==handles(4:,:)).and.norm2(e%draft%mapped(2,:)-e%draft%original(2,:)-shift)<tol
            ok=ok.and.norm2(e%draft%mapped(seam,:)-e%draft%mapped(2,:))<tol
            call ut%test(ti)%check(name='Local Z moves a joined U row 5 mm and keeps its pin', &
                group=check_group,res=ok,expected=.true.)
            ti=ti+1

            handles=e%handles
            mapped=e%draft%mapped
            revision=e%revision
            s%document%frames%active=0
            call e%coordinates%setCurrentIndex(1)
            ok=e%coordinates%currentText()=='World'.and.norm2(e%displayed(:3)-10*handles(1,:))<tol
            call e%coordinates%setCurrentIndex(0)
            ok=ok.and.norm2(e%displayed(:3)-[10,-20,35])<tol.and.all(e%handles==handles).and.all(e%draft%mapped==mapped)
            ok=ok.and.e%revision==revision.and.e%draft%pinned(1).and.document_undo_stamp(s%document)==stamp
            call e%coordinates%setCurrentIndex(1)
            call e%field(1)%setText(number_text(e%displayed(1)+2.5_rk))
            ok=ok.and.norm2(e%handles(1,:)-handles(1,:)-[0.25_rk,0.0_rk,0.0_rk])<tol
            call e%coordinates%setCurrentIndex(0)
            ok=ok.and.norm2(e%displayed(:3)-10*f%point_to_local(e%handles(1,:)))<tol
            call ut%test(ti)%check(name='World and captured edits stay equivalent after a frame change', &
                group=check_group,res=ok,expected=.true.)
            ti=ti+1

            call e%mode%setCurrentIndex(0)
            ok=.true.
            do axis=1,3
                call e%drag_constraint%setCurrentIndex(axis)
                start=camera%project(e%handles(1,:))
                call press_lattice(s,start(1),start(2))
                xyz=e%handles(e%active,:)
                finish=camera%project(xyz+0.125_rk*f%axes(:,axis))
                motion=finish(:2)-start(:2)
                ! A perpendicular pointer component must have no effect on constrained movement.
                motion=motion+0.25_rk*[-motion(2),motion(1)]
                call drag_lattice(s,start(1)+motion(1),start(2)+motion(2))
                ok=ok.and.norm2(e%handles(e%active,:)-xyz-0.125_rk*f%axes(:,axis))<tol
            end do
            call e%drag_constraint%setCurrentIndex(0)
            start=camera%project(e%handles(e%active,:))
            call press_lattice(s,start(1),start(2))
            call drag_lattice(s,start(1)+11,start(2)-7)
            finish=camera%project(e%handles(e%active,:))
            ok=ok.and.norm2(finish-start-[11,-7,0])<tol
            call ut%test(ti)%check(name='XYZ drag follows tilted axes and free drag follows the screen', &
                group=check_group,res=ok,expected=.true.)
            ti=ti+1

            s%document%frames%active=s%document%frames%index_of('Flange')
            call look_normal_to_frame(s)
            if (.not. require_result(ut, ti, check_group, 'End-on lattice camera is available', &
                prepare_camera(s,camera))) return
            call e%drag_constraint%setCurrentIndex(3)
            handles=e%handles
            start=camera%project(handles(1,:))
            call press_lattice(s,start(1),start(2))
            call drag_lattice(s,start(1)+12,start(2)+7)
            ok=all(e%handles==handles).and..not.e%drag.and.document_undo_stamp(s%document)==stamp
            call ut%test(ti)%check(name='An end-on drag leaves the preview and document intact',group=check_group,res=ok, &
                expected=.true.)
            ti=ti+1
        end associate
        call close_deformation_controls(s)
        block
            use test_studio_working_frames, only: check_control_drag_coordinates
            call check_control_drag_coordinates(ut,ti,s,g,f)
        end block
        call check_canvas_construction(ut,ti,s)
        call check_direct_assembly(ut, ti, s)
        call s%window%delete()
    end subroutine check_lattice_coordinates

    subroutine check_direct_assembly(ut, ti, s)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(studio_t),intent(inout),target :: s
        type(QJsonDocument) :: json
        type(QJsonObject) :: args,result
        type(document_undo_result_t) :: undone
        integer(int64) :: before
        character(:),allocatable :: error
        before=document_undo_stamp(s%document)
        json=QJsonDocument_fromJson('{"assembly":"Pair","outputs":[1,2],"steps":['// &
            '{"op":"box","name":"Left","origin":[0,0,0],"values":[1,1,1]},'// &
            '{"op":"box","name":"Right","origin":[1,0,0],"values":[1,1,1]}], '// &
            '"expected":[{"patch_a":1,"side_a":2,"patch_b":2,"side_b":1}]}')
        args=json%object()
        result=QJsonObject()
        call build_model(s,args,result,error)
        if (setup_failed(ut, ti, check_group, error)) return
        if (.not. require_result(ut, ti, check_group, 'Direct assembly completes in one step', &
            .not. allocated(s%construction) .and. result%contains('assembly'))) return
        call undo_document_edit(s%document,undone)
        if (.not. require_result(ut, ti, check_group, 'Direct assembly takes one Undo', &
            undone%changed .and. document_undo_stamp(s%document) == before)) return
        call result%delete()
        call args%delete()
        call json%delete()

    end subroutine check_direct_assembly

    subroutine check_joined_knot_changes(ut,ti,s,first,second)
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(studio_t),intent(inout) :: s
        integer,intent(in) :: first,second
        type(single_patch_scene) :: shape
        type(document_undo_result_t) :: undone
        integer(int64) :: before,after
        integer :: accepted,i
        integer :: ids(2)
        logical :: changed,ok
        character(:),allocatable :: error
        real(c_double),allocatable :: knots(:)

        ids=[first,second]
        before=document_undo_stamp(s%document)
        call edit_document_knots(s%document,3,first,2,0.5_c_double,1,.false.,accepted,error)
        ok=len(error)==0.and.accepted==1
        after=document_undo_stamp(s%document)
        do i=1,size(ids)
            call s%document%patches%read_scene(3,shape,ids(i))
            knots=shape%axes(2)%knots
            ok=ok.and.count(knots==0.5_c_double)==1
        end do
        where(knots==0.5_c_double)knots=0.6_c_double
        call move_document_knots(s%document,3,second,2,knots,changed,error)
        ok=ok.and..not.changed.and.len(error)>0.and.document_undo_stamp(s%document)==after
        call undo_document_edit(s%document,undone)
        ok=ok.and.undone%changed.and.document_undo_stamp(s%document)==before
        call ut%test(ti)%check(name='A joined knot reaches both faces and rejects incompatible moves',group=check_group,res=ok, &
            expected=.true.)
        ti=ti+1
    end subroutine check_joined_knot_changes

    subroutine check_linked_refinement(ut,ti,s,group,ids)
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        integer,intent(in) :: group,ids(2)
        type(studio_t),intent(inout),target :: s
        type(single_patch_scene) :: shape
        type(document_undo_result_t) :: undone
        integer(int64) :: before
        logical :: ok
        integer :: member,degree

        before=document_undo_stamp(s%document)
        call select_multipatch_group(s,group,reveal=.false.)
        call s%document%patches%read_scene(3,shape,ids(1))
        degree=shape%degree(2)
        call invoke_command(s,insert_assembly_knot_command)
        associate(r=>s%refinement)
            ok=r%active.and.r%assembly==group.and.r%member%count()==2
            call r%member%setCurrentIndex(1)
            call r%direction(2)%click()
            call r%value%setText('1.5')
            call settle()
            call check_result(ut, ti, check_group, &
                'Invalid joined knot leaves patches and affected list unchanged',ok.and.r%patch==ids(2).and. &
                .not.r%action%isEnabled().and.r%affected%count()==0.and.document_undo_stamp(s%document)==before)
            call r%value%setText('0.625')
            call settle()
            ok=r%affected%count()==3.and.allocated(s%refinement_preview_patches)
            if(ok)ok=all(s%refinement_preview_patches(ids)).and.index(r%affected%itemText(1),'V = 0.625')>0
            call check_result(ut, ti, check_group, &
                'The refinement bar lists both joined V directions before editing',ok.and.document_undo_stamp(s%document)==before)
            call r%action%click()
            ok=.not.r%active.and..not.allocated(s%refinement_preview_patches)
            do member=1,2
                call s%document%patches%read_scene(3,shape,ids(member))
                ok=ok.and.count(shape%axes(2)%knots==0.625_c_double)==1
            end do
            call undo_document_edit(s%document,undone)
            call check_result(ut, ti, check_group, &
                'A single Undo restores the connected knot edit',ok.and.undone%changed.and.document_undo_stamp(s%document)==before)
            call select_multipatch_group(s,group,reveal=.false.)
            call invoke_command(s,elevate_assembly_degree_command)
            call r%direction(2)%click()
            call r%action%click()
            ok=.not.r%active.and..not.r%update_timer%isActive()
            do member=1,2
                call s%document%patches%read_scene(3,shape,ids(member))
                ok=ok.and.shape%degree(2)==degree+1
            end do
            call undo_document_edit(s%document,undone)
            call check_result(ut, ti, check_group, &
                'Elevation before highlighting commits one edit',ok.and.undone%changed.and. &
                document_undo_stamp(s%document)==before)
            call select_multipatch_group(s,group,reveal=.false.)
            call invoke_command(s,insert_assembly_knot_command)
            call s%strip%dismiss_editor()
            call check_result(ut, ti, check_group, &
                'Leaving refinement cancels the queued highlight',.not.r%active.and..not.r%update_timer%isActive().and. &
                .not.allocated(s%refinement_preview_patches).and.document_undo_stamp(s%document)==before)
        end associate
    contains
        subroutine settle()
            integer :: i
            do i=1,200
                call QApplication_processEvents()
                if(.not.s%refinement%update_timer%isActive())return
                call QThread_msleep(5)
            end do
            call fail_case(ut, ti, check_group, 'Refinement timer did not finish')
            return
        end subroutine settle
    end subroutine check_linked_refinement

    subroutine check_live_mesh(ut,ti,s,group)
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        integer,intent(in) :: group
        type(studio_t),intent(inout),target :: s
        type(document_undo_result_t) :: undone
        integer(int64) :: initial,first,manual,shown
        logical :: ok
        integer :: i
        initial=document_undo_stamp(s%document)
        call select_multipatch_group(s,group,reveal=.false.)
        call invoke_command(s,mesh_sizing_command)
        if (.not. require_result(ut, ti, check_group, 'Mesh ribbon opens viewport controls', &
            s%mesh_tool%active)) return
        do i=1,3
            call s%mesh_tool%counts(i)%setValue(2)
        end do
        call s%mesh_tool%conforming%setChecked(.true.)
        call s%mesh_tool%member%setCurrentIndex(2)
        call s%mesh_tool%counts(1)%setValue(3)
        call s%mesh_tool%member%setCurrentIndex(0)
        if (.not. require_result(ut, ti, check_group, 'Returning to an assembly preserves per-patch counts', &
            s%mesh_tool%counts(1)%value() == 0)) return
        call s%mesh_tool%finer%click()
        ok=s%mesh_tool%counts_label%text()=='160 cells'.and.all(s%mesh_tool%count_range(:,1)==[4,6])
        ok=ok.and.document_undo_stamp(s%document)==initial
        call settle()
        if (.not. require_result(ut, ti, check_group, 'Refined mesh is published', &
            allocated(s%document%meshes))) return
        first=document_undo_stamp(s%document)
        ok=ok.and.s%document%meshes(1)%elements==160.and.allocated(s%document%meshes(1)%connected_cells)
        ok=ok.and.all(s%mesh_tool%cells(1,:)==[4,6]).and.all(s%mesh_tool%cells(2:,:)==4)
        call ut%test(ti)%check(name='Finer preserves patch counts and shared face connectivity',group=check_group,res=ok, &
            expected=.true.)
        ti=ti+1
        call s%mesh_tool%coarser%click()
        call s%mesh_tool%finer%click()
        call settle()
        ok=document_undo_stamp(s%document)==first
        call invoke_command(s,mesh_edges_command)
        ok=ok.and.s%mesh_tool%active.and..not.s%document%meshes(1)%visible
        call s%mesh_tool%coarser%click()
        call invoke_command(s,mesh_edges_command)
        shown=document_undo_stamp(s%document)
        ok=ok.and.s%mesh_tool%active.and.s%document%meshes(1)%visible.and.shown/=first
        call settle()
        ok=ok.and.s%mesh_tool%active.and.s%document%meshes(1)%elements==20
        call ut%test(ti)%check(name='Mesh visibility preserves live sizing and pending changes',group=check_group,res=ok, &
            expected=.true.)
        ti=ti+1
        ok=size(s%document%meshes)==1.and.s%document%meshes(1)%elements==20.and.all(s%mesh_tool%cells(1,:)==[2,3])
        call s%mesh_tool%coarser%click()
        call settle()
        ok=ok.and.s%document%meshes(1)%elements==3.and.all(s%mesh_tool%cells(1,:)==[1,2])
        call undo_document_edit(s%document,undone)
        ok=ok.and.undone%changed.and.s%document%meshes(1)%elements==20
        call undo_document_edit(s%document,undone)
        ok=ok.and.undone%changed.and.document_undo_stamp(s%document)==shown.and.s%document%meshes(1)%elements==160
        call undo_document_edit(s%document,undone)
        ok=ok.and.undone%changed.and..not.s%document%meshes(1)%visible
        call undo_document_edit(s%document,undone)
        ok=ok.and.undone%changed.and.document_undo_stamp(s%document)==first.and.s%document%meshes(1)%visible
        call undo_document_edit(s%document,undone)
        ok=ok.and.undone%changed.and.document_undo_stamp(s%document)==initial
        call ut%test(ti)%check(name='Coarser rounds up and separates remesh and visibility history',group=check_group,res=ok, &
            expected=.true.)
        ti=ti+1
        call select_multipatch_group(s,group,reveal=.false.)
        call invoke_command(s,mesh_sizing_command)
        do i=1,3
            call s%mesh_tool%counts(i)%setValue(2)
        end do
        call s%mesh_tool%conforming%setChecked(.true.)
        call s%mesh_tool%physical%click()
        call s%mesh_tool%size%setText('6')
        call s%mesh_tool%finer%click()
        ok=s%mesh_tool%size%text()=='3'
        call s%mesh_tool%coarser%click()
        call settle()
        ok=ok.and.s%mesh_tool%size%text()=='6'.and.document_undo_stamp(s%document)/=initial
        call ut%test(ti)%check(name='Density buttons halve and double the target in display units',group=check_group,res=ok, &
            expected=.true.)
        ti=ti+1
        ok=allocated(s%mesh_tool%target_cells).and.s%document%meshes(1)%target_size>0
        ok=ok.and.all(s%mesh_tool%cells==s%mesh_tool%target_cells)
        call undo_document_edit(s%document,undone)
        ok=ok.and.undone%changed.and.document_undo_stamp(s%document)==initial
        call select_multipatch_group(s,group,reveal=.false.)
        call invoke_command(s,mesh_sizing_command)
        do i=1,3
            call s%mesh_tool%counts(i)%setValue(2)
        end do
        call s%mesh_tool%conforming%setChecked(.true.)
        call s%mesh_tool%physical%click()
        ok=ok.and..not.s%mesh_tool%by_cells%isChecked()
        call s%mesh_tool%by_cells%click()
        call QApplication_processEvents()
        ok=ok.and.s%mesh_tool%by_cells%isChecked().and..not.s%mesh_tool%physical%isChecked()
        ok=ok.and.s%mesh_tool%counts_label%text()=='16 cells'
        call ut%test(ti)%check(name='Live sizing adds one Undo and mode switches retain cell counts',group=check_group,res=ok, &
            expected=.true.)
        ti=ti+1
        call settle()
        if (.not. require_result(ut, ti, check_group, 'Background job publishes its mesh', &
            allocated(s%document%meshes))) return
        ok=size(s%document%meshes)==1.and.s%document%meshes(1)%elements==16.and.allocated(s%document%meshes(1)%connected_cells)
        call ut%test(ti)%check(name='Viewport sizing builds one connected hex mesh',group=check_group,res=ok,expected=.true.)
        ti=ti+1
        first=document_undo_stamp(s%document)
        call s%mesh_tool%counts(1)%setValue(3)
        call s%mesh_tool%counts(1)%setValue(4)
        ok=s%document%meshes(1)%elements==16.and.document_undo_stamp(s%document)==first
        call settle()
        ok=ok.and.s%document%meshes(1)%elements==32.and.size(s%document%meshes)==1
        manual=document_undo_stamp(s%document)
        call s%mesh_tool%physical%setChecked(.true.)
        call s%mesh_tool%size%setText('6')
        call settle()
        ok=ok.and.s%document%meshes(1)%target_size>0.and.allocated(s%document%meshes(1)%connected_cells)
        ok=ok.and.all(s%document%meshes(1)%parts(1)%samples-1==s%mesh_tool%cells(:,1))
        call undo_document_edit(s%document,undone)
        ok=ok.and.undone%changed.and.document_undo_stamp(s%document)==manual.and.s%document%meshes(1)%elements==32
        call undo_document_edit(s%document,undone)
        ok=ok.and.undone%changed.and.s%document%meshes(1)%elements==16.and.document_undo_stamp(s%document)==first
        call undo_document_edit(s%document,undone)
        ok=ok.and.undone%changed.and.document_undo_stamp(s%document)==initial
        call ut%test(ti)%check(name='Two quick size changes replace the displayed mesh in one Undo',group=check_group,res=ok, &
            expected=.true.)
        ti=ti+1
        call select_multipatch_group(s,group,reveal=.false.)
    contains
        subroutine settle()
            integer(int64) :: start,now,rate
            call system_clock(start,rate)
            do
                call QApplication_processEvents()
                if(.not.associated(s%mesh_tool%job).and..not.s%mesh_tool%idle%isActive())exit
                call system_clock(now)
                if (now-start>15*rate) then
                    call fail_case(ut, ti, check_group, 'Mesh job did not finish in the Qt event loop')
                    return
                end if
                call QThread_msleep(5)
            end do
        end subroutine settle
    end subroutine check_live_mesh

    subroutine check_canvas_primitives(ut,ti,s)
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(studio_t),intent(inout),target :: s
        integer(int64) :: stamp,profile_stamp
        integer :: op,i,profile
        integer,parameter :: shapes(*)=[point_shape,line_shape,circle_shape,arc_shape,rectangle_shape,box_shape,cylinder_shape, &
            tube_shape]
        logical :: ok,transformed

        call s%surface%resize(960,720)
        call look_normal_to_frame(s)
        s%snap_enabled=.false.
        ok=.true.
        transformed=.false.
        stamp=document_undo_stamp(s%document)
        do i=1,size(shapes)
            op=shapes(i)
            call invoke_command(s,primitive_command+op)
            call construction_click(s,400.0_rk,330.0_rk)
            if(op/=point_shape)then
                call construction_move(s,432.0_rk,346.0_rk)
                call construction_click(s,432.0_rk,346.0_rk)
            end if
            if(op==tube_shape)call construction_click(s,464.0_rk,362.0_rk)
            if(any(op==[arc_shape,box_shape,cylinder_shape,tube_shape]))then
                call s%tool%value%setText('5')
                call finish_canvas_construction(s)
            end if
            if(s%tool%command/=0.or.document_undo_stamp(s%document)==stamp)then
                ok=.false.
                exit
            end if
            if(op==line_shape)then
                profile=s%live_scene%variant
                profile_stamp=document_undo_stamp(s%document)
                transformed=.true.
                call check_profile(extrude_operation)
                call check_profile(revolve_operation)
            end if
            call invoke_command(s,undo_patch_command)
            ok=ok.and.document_undo_stamp(s%document)==stamp
        end do
        call ut%test(ti)%check(name='All eight viewport primitives can start an empty project',group=check_group,res=ok, &
            expected=.true.)
        ti=ti+1
        call ut%test(ti)%check(name='Extrude and revolve each commit the picked profile once',group=check_group,res=transformed, &
            expected=.true.)
        ti=ti+1
    contains
        subroutine check_profile(operation)
            integer,intent(in) :: operation
            call apply_workspace_selection(s,selection_target_t(selection_patch,profile,1),selection_replace)
            call invoke_command(s,construction_command+operation-1)
            call s%tool%value%setText('35')
            transformed=transformed.and.allocated(s%tool%candidate%geometry).and.s%tool%kind==2
            transformed=transformed.and.document_undo_stamp(s%document)==profile_stamp
            call finish_canvas_construction(s)
            transformed=transformed.and.document_undo_stamp(s%document)/=profile_stamp
            call invoke_command(s,undo_patch_command)
            transformed=transformed.and.document_undo_stamp(s%document)==profile_stamp
        end subroutine check_profile
    end subroutine check_canvas_primitives

    subroutine check_canvas_construction(ut,ti,s)
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(studio_t),intent(inout),target :: s
        type(document_undo_result_t) :: undone
        integer(int64) :: stamp
        type(frame_t) :: work,plane
        integer :: saved_plane
        logical :: ok
        saved_plane=s%grid_plane
        s%grid_plane=plane_yz
        work=s%document%frames%current()
        plane=work%on_plane(plane_yz)
        call look_normal_to_frame(s)
        s%snap_enabled=.false.
        stamp=document_undo_stamp(s%document)
        call invoke_command(s,primitive_command+rectangle_shape)
        call construction_click(s,400.0_rk,330.0_rk)
        call construction_move(s,460.0_rk,375.0_rk)
        ok=allocated(s%tool%grid%points).and.document_undo_stamp(s%document)==stamp
        ok=ok.and.all(s%tool%frame%axes==plane%axes)
        call cancel_canvas_construction(s)
        ok=ok.and..not.allocated(s%tool%grid%points).and.document_undo_stamp(s%document)==stamp
        call ut%test(ti)%check(name='Live rectangle tracks the pointer and cancels without history',group=check_group,res=ok, &
            expected=.true.)
        ti=ti+1
        call invoke_command(s,primitive_command+box_shape)
        call construction_click(s,400.0_rk,330.0_rk)
        call construction_move(s,460.0_rk,375.0_rk)
        ok=allocated(s%tool%grid%points).and.s%tool%kind==2.and..not.allocated(s%tool%candidate%geometry)
        call construction_click(s,460.0_rk,375.0_rk)
        call s%tool%value%setText('5')
        ok=ok.and.s%tool%kind==3.and.document_undo_stamp(s%document)==stamp
        call finish_canvas_construction(s)
        ok=ok.and.s%tool%command==0.and.document_undo_stamp(s%document)/=stamp
        call undo_document_edit(s%document,undone)
        ok=ok.and.undone%changed.and.document_undo_stamp(s%document)==stamp
        call ut%test(ti)%check(name='The box footprint and exact height create one undoable volume',group=check_group,res=ok, &
            expected=.true.)
        ti=ti+1
        s%grid_plane=saved_plane
    end subroutine check_canvas_construction

end module test_studio_lattice_widgets
