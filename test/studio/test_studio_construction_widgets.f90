module test_studio_construction_widgets
    use test_studio_checks, only: check_result, require_result, setup_failed
    use forcad_studio_commands, only: undo_patch_command, primitive_command, mirror_command, linear_pattern_command, &
        circular_pattern_command, chamfer_command, loft_command, fill_surface_command, extrude_command, &
        revolve_command, sweep_command, frame_create_command
    use forcad_studio_state, only: studio_t
    use qt, only: QWidget, QTimer_singleShot, QApplication_activeModalWidget, QApplication_processEvents, &
        QPushButton, QTableWidget, QTableWidgetItem
    use forcad_studio_construction, only: construct_studio_primitive
    use forcad_studio_edit_history, only: document_undo_stamp, undo_document_edit, document_undo_result_t
    use forcad_studio_patch, only: single_patch_controls
    use forcad_studio_document, only: studio_document_t
    use forcad_studio_ui, only: invoke_command, rebuild_project_tree, apply_workspace_selection, &
        apply_workspace_selection_batch, workspace_command_context
    use forunittest, only: unit_tests
    use, intrinsic :: iso_fortran_env, only: int64
    use forcad_studio_viewport_camera, only: frame_workspace_scene, set_viewport_orientation, live_viewport_point
    use, intrinsic :: iso_c_binding, only: c_double
    use forcad_studio_canvas_create, only: finish_canvas_construction, construction_click, &
        cancel_canvas_construction
    use forcad_studio_labels, only: number_text
    use forcad_studio_units, only: unit_mm, unit_cm
    use forcad_studio_command_registry, only: command_enabled
    use forcad_core, only: rk, frame_t => frame
    use forcad_studio_multipatch, only: multipatch_join, multipatch_draft
    use forcad_studio_core_primitives, only: line_shape, rectangle_shape, box_shape
    use forcad_studio_core_evaluation, only: evaluate_patch
    use forcad_studio_patch_groups, only: save_multipatch
    use forcad_studio_scene, only: refresh_studio_scene
    use forcad_studio_selection, only: selection_patch, selection_control, selection_target_t, selection_replace, &
        pick_edge, pick_face
    use forcad_studio_create_draft, only: construction_draft
    use forcad_studio_boundary_controls, only: prepare_boundary_fill
    use forcad_studio_control_editor, only: edit_multipatch_controls
    use forcad_studio_multipatch_tools, only: multipatch_controls_t, read_document_multipatch_controls, &
        assembly_control_id
    use test_studio_widget_fixtures, only: open_test_window, add_corner_profile
    implicit none(type, external)
    private

    public :: check_fill_bars, check_construction_inputs, check_frame_bar, check_shared_control_table

    character(*), parameter :: check_group = 'studio_construction_widgets'

contains

    subroutine check_fill_bars(ut,ti,directory)
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        character(*),intent(in) :: directory
        type(studio_t),target :: s
        type(construction_draft),allocatable :: draft
        integer :: i,id,kind,mode,n,before
        integer,parameter :: order(6)=[1,4,2,3,6,5],sources(6)=[1,3,4,2,6,5]
        integer(int64) :: stamp
        character(:),allocatable :: error
        logical :: ready,committed,rejected

        call open_test_window(s, directory, 800, 620)
        ready=.true.
        committed=.true.
        rejected=.true.
        do mode=1,2
            call construct_studio_primitive(merge(rectangle_shape,box_shape,mode==1),merge('Face','Body',mode==1), &
                [0,0,0]*1.0_rk,[3,2,1]*1.0_rk,kind,id,error,s%document%patches)
            if (setup_failed(ut, ti, check_group, error)) return
            call rebuild_project_tree(s)
            call s%selection%clear()
            n=2*kind
            do i=1,n
                call s%selection%add(selection_target_t(selection_patch,id,kind,item=order(i), &
                    feature=merge(pick_edge,pick_face,mode==1)))
            end do
            stamp=document_undo_stamp(s%document)
            before=s%document%patches%patch_count(kind)
            ready=ready.and.command_enabled(fill_surface_command+mode-1,workspace_command_context(s))
            call invoke_command(s,fill_surface_command+mode-1)
            call QApplication_processEvents()
            associate(t=>s%fill_tool)
                ready=ready.and.t%active.and.t%bar%isVisible().and.t%automatic%isChecked().and.t%source%accessibleName()=='U min'
                call t%automatic%setChecked(.false.)
                call t%create%click()
                rejected=rejected.and.t%active.and.s%diagnostic%cause%get_code()==1280.and. &
                    s%status%currentMessage()==s%diagnostic%cause%get_message().and.document_undo_stamp(s%document)==stamp
                call t%side%setCurrentIndex(n-1)
                ready=ready.and.t%source%currentIndex()==n-1.and.t%source%accessibleName()==merge('V max','W max',n==4)
                call t%automatic%setChecked(.true.)
                call t%side%setCurrentIndex(1)
                call t%source%setCurrentIndex(0)
                call t%create%click()
                ready=ready.and.t%active.and..not.t%create%isEnabled()
                call t%source%setCurrentIndex(1)
                call t%side%setCurrentIndex(0)
                ready=ready.and.t%source%currentIndex()==0.and.t%create%isEnabled()
                call prepare_boundary_fill(s,draft,error)
                if (setup_failed(ut, ti, check_group, error)) return
                if (.not. require_result(ut, ti, check_group, 'Find fill result', &
                    allocated(draft))) return
                ready=ready.and.draft%ready.and.all(draft%outlines(1)%side_sources(:n)==sources(:n)).and. &
                    document_undo_stamp(s%document)==stamp
                call t%create%click()
                committed=committed.and..not.t%active.and.s%diagnostic%cause%ok.and.s%document%patches%patch_count(kind)==before+1
                call invoke_command(s,undo_patch_command)
                committed=committed.and.document_undo_stamp(s%document)==stamp.and.s%document%patches%patch_count(kind)==before
            end associate
        end do
        call ut%test(ti)%check(name='Surface and volume fills order the selected boundaries',group=check_group,res=ready, &
            expected=.true.)
        ti=ti+1
        call ut%test(ti)%check(name='Ordered fills retain the core mismatch and the source geometry',group=check_group, &
            res=rejected,expected=.true.)
        ti=ti+1
        call ut%test(ti)%check(name='Boundary fill bar creates one patch in one Undo',group=check_group,res=committed, &
            expected=.true.)
        ti=ti+1
        call s%window%delete()
    end subroutine check_fill_bars

    subroutine check_construction_inputs(ut,ti,directory)
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        character(*),intent(in) :: directory
        type(studio_t),target :: w
        type(frame_t) :: f
        integer :: kind,id,first,second,line,other,box,i,before
        integer(int64) :: stamp
        character(:),allocatable :: error
        real(rk),parameter :: zero(3)=0.0_rk
        real(rk),allocatable :: a(:),b(:)
        logical :: ready

        call open_test_window(w, directory, 1200, 800)
        w%document%model_unit=unit_mm
        w%document%display_unit=unit_mm
        w%snap_enabled=.false.

        call add_line('First section',[0,1,0],[1,1,0],first)
        call add_line('Second section',[1,2,0],[0,2,0],second)
        call add_line('Axis',[0,0,0],[1,0,0],id)
        call add_line('Direction',[0,-4,0],[0,-1,4],id)
        call add_line('First source',[2,0,0],[2,0,1],line)
        call add_line('Second source',[4,0,0],[4,0,1],other)
        call refresh_studio_scene(w%document%scene,w%document%patches)
        call set_viewport_orientation(w,6)
        call frame_workspace_scene(w)
        stamp=document_undo_stamp(w%document)
        call apply_workspace_selection(w,selection_target_t(selection_patch,first,1),selection_replace)
        call invoke_command(w,revolve_command)
        call w%tool%pick_points%click()
        call pick(zero)
        call pick([1,0,0]*1.0_rk)
        ready=w%tool%ready.and..not.w%tool%picking_reference
        if(ready)then
            a=evaluate_patch(w%tool%candidate%geometry,[0,1,0]*1.0_rk,[0,0,0])
            ready=norm2(a-[0,0,1])<1.0e-10_rk
        end if
        call check_live('Revolve resolves two picked vertices as its axis',ready)

        call select_pair(first,second)
        call invoke_command(w,loft_command)
        call w%tool%custom_spacing%setChecked(.true.)
        call w%tool%section_value%setText('3.5')
        call w%tool%orientation%setCurrentIndex(1)
        ready=w%tool%ready
        if(ready)then
            a=evaluate_patch(w%tool%candidate%geometry,[0.0_rk,3.5_rk,0.0_rk],[0,0,0])
            ready=norm2(a-[0,2,0])<1.0e-10_rk
        end if
        call check_live('Loft honors a reversed section and a custom parameter',ready)
        call invoke_command(w,sweep_command)
        associate(t=>w%tool)
            ready=.not.t%axis%isVisible().and.t%sweep_mode%currentIndex()==0
            call t%sweep_mode%setCurrentIndex(1)
            ready=ready.and..not.t%axis%isVisible().and.t%tolerance%isVisible()
            call t%sweep_mode%setCurrentIndex(2)
            ready=ready.and.t%axis%isVisible().and..not.t%vector_row%isVisible()
            call t%axis%setCurrentIndex(t%axis%count()-1)
            ready=ready.and.t%vector_row%isVisible()
        end associate
        call check_live('Sweep exposes the applicable settings for each orientation',ready)

        call apply_workspace_selection(w,selection_target_t(selection_patch,line,1),selection_replace)
        call invoke_command(w,linear_pattern_command)
        call w%tool%pick_points%click()
        call pick([0,-4,0]*1.0_rk)
        call pick([0,-1,4]*1.0_rk)
        call w%tool%spacing%setCurrentIndex(1)
        call w%tool%copies%setValue(2)
        call w%tool%value%setText('-2e-6')
        ready=w%tool%ready.and..not.w%tool%picking_reference
        if(ready)then
            a=evaluate_patch(w%tool%feature_draft%patches(2)%geometry,zero,[0,0,0])
            ready=norm2(a-[2.0_rk,-1.2e-6_rk,-1.6e-6_rk])<1.0e-14_rk
        end if
        call check_live('Linear pattern uses two points and a signed scientific extent',ready)

        call select_pair(line,other)
        call invoke_command(w,circular_pattern_command)
        call w%tool%spacing%setCurrentIndex(2)
        call w%tool%copies%setValue(3)
        ready=w%tool%ready
        if(ready)then
            ready=size(w%tool%feature_draft%patches)==6
            do i=1,size(w%tool%feature_draft%patches)
                a=evaluate_patch(w%tool%feature_draft%patches(i)%geometry,zero,[0,0,0])
                ready=ready.and.(a(1)<-1.0_rk.or.abs(a(2))>1.0_rk)
            end do
        end if
        call check_live('Full circle adds three stations per source without a seam copy',ready)

        call f%define([1,0,5]*1.0_rk,[0,0,1]*1.0_rk,[1,1,0]*1.0_rk,ready)
        if (.not. require_result(ut, ti, check_group, 'Tilted mirror fixture', &
            ready)) return
        call construct_studio_primitive(box_shape,'Tilted block',zero,[2,2,2]*1.0_rk,kind,box,error,w%document%patches,frame=f)
        if (setup_failed(ut, ti, check_group, error)) return
        call refresh_studio_scene(w%document%scene,w%document%patches)
        call set_viewport_orientation(w,7)
        w%camera_frame=f
        call frame_workspace_scene(w)
        stamp=document_undo_stamp(w%document)
        call apply_workspace_selection(w,selection_target_t(selection_patch,line,1),selection_replace)
        call invoke_command(w,mirror_command)
        call w%tool%reference%click()
        call pick(f%point_to_world([1,1,0]*1.0_rk))
        ready=w%tool%ready.and..not.w%tool%picking_reference
        if(ready)then
            a=evaluate_patch(w%tool%feature_draft%patches(1)%geometry,zero,[0,0,0])
            ready=norm2(a-[1,-1,0])<1.0e-12_rk
        end if
        call check_live('Mirror reflects a line about the picked tilted face',ready)

        call apply_workspace_selection(w,selection_target_t(selection_patch,box,3,item=6,feature=pick_face),selection_replace)
        before=w%document%patches%patch_count(3)
        call invoke_command(w,extrude_command)
        ready=w%tool%ready.and.w%tool%kind==3.and.document_undo_stamp(w%document)==stamp
        if(ready)ready=w%tool%sources(1)%item==6.and.w%document%patches%patch_count(3)==before
        call check_result(ut, ti, check_group, 'Editing extrusion of a selected face leaves the model intact',ready)
        call finish_canvas_construction(w)
        ready=w%document%patches%patch_count(3)==before+1
        call invoke_command(w,undo_patch_command)
        call check_result(ut, ti, check_group, &
            'Face extrusion creates one undoable volume',ready.and.document_undo_stamp(w%document)==stamp)

        call apply_workspace_selection(w,selection_target_t(selection_patch,box,3,item=2,feature=pick_face),selection_replace)
        call invoke_command(w,primitive_command+rectangle_shape)
        call w%tool%plane%setCurrentIndex(w%tool%plane%count()-1)
        call w%tool%dimension_input(1)%setText('2')
        call w%tool%dimension_input(2)%setText('3')
        ready=w%tool%ready.and.w%tool%plane%currentText()=='Selection'
        if(ready)then
            a=f%point_to_local(evaluate_patch(w%tool%candidate%geometry,zero,[0,0,0]))
            b=f%point_to_local(evaluate_patch(w%tool%candidate%geometry,[1,1,0]*1.0_rk,[0,0,0]))
            ready=norm2(a-[2,1,1])<1.0e-12_rk.and.abs(b(1)-2)<1.0e-12_rk
        end if
        call check_live('A rectangle follows the selected face of a tilted volume',ready)

        call add_corner_profile(ut, ti, w,id)
        stamp=document_undo_stamp(w%document)
        call apply_workspace_selection_batch(w,[selection_target_t(selection_control,id,1,item=2), &
            selection_target_t(selection_control,id,1,item=3)],selection_replace)
        call invoke_command(w,chamfer_command)
        call w%tool%asymmetric%setChecked(.true.)
        call w%tool%value%setText('0.5')
        call w%tool%outgoing%setText('4.75')
        call check_result(ut, ti, check_group, 'Overlapping chamfers report the shared span without a commit', &
            .not.w%tool%ready.and..not.allocated(w%tool%feature_draft).and.w%diagnostic%cause%get_code()==1252.and. &
            w%status%currentMessage()==w%diagnostic%cause%get_message().and.document_undo_stamp(w%document)==stamp)
        call w%tool%outgoing%setText('2.5e-9')
        ready=w%tool%ready.and.w%diagnostic%cause%ok
        if(ready)then
            associate(points=>w%tool%feature_draft%outlines(1)%trim_points)
                ready=size(points,3)==2.and.abs(points(1,1,1)-4.5_rk)<1.0e-14_rk.and.abs(points(2,2,1)-2.5e-9_rk)<1.0e-20_rk
            end associate
        end if
        call check_result(ut, ti, check_group, &
            'Chamfer uses both selected controls with independent setbacks',ready.and.document_undo_stamp(w%document)==stamp)
        before=w%document%patches%patch_count(1)
        call finish_canvas_construction(w)
        ready=w%document%patches%patch_count(1)==before+1
        call invoke_command(w,undo_patch_command)
        call check_result(ut, ti, check_group, &
            'One Undo restores the original profile after chamfer correction',ready.and. &
            w%document%patches%patch_count(1)==before.and.document_undo_stamp(w%document)==stamp)
        call w%window%delete()
    contains
        subroutine add_line(label,start,finish,patch)
            character(*),intent(in) :: label
            integer,intent(in) :: start(3),finish(3)
            integer,intent(out) :: patch
            call construct_studio_primitive(line_shape,label,start*1.0_rk,finish*1.0_rk,kind,patch,error,w%document%patches)
            if (setup_failed(ut, ti, check_group, error)) return
        end subroutine add_line
        subroutine select_pair(left,right)
            integer,intent(in) :: left,right
            call apply_workspace_selection_batch(w,[selection_target_t(selection_patch,left,1),selection_target_t(selection_patch, &
                right,1)],selection_replace)
        end subroutine select_pair
        subroutine pick(point)
            real(rk),intent(in) :: point(3)
            real(rk) :: x,y
            call live_viewport_point(w,point,x,y)
            call construction_click(w,x,y)
        end subroutine pick
        subroutine check_live(label,ok)
            character(*),intent(in) :: label
            logical,intent(in) :: ok
            call cancel_canvas_construction(w)
            call check_result(ut, ti, check_group, label,ok.and.document_undo_stamp(w%document)==stamp)
        end subroutine check_live
    end subroutine check_construction_inputs

    subroutine check_frame_bar(ut,ti,directory)
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        character(*),intent(in) :: directory
        type(studio_t),target :: w
        type(frame_t) :: f,after
        integer(int64) :: before
        logical :: ok
        call open_test_window(w, directory, 640, 600)
        call invoke_command(w,frame_create_command)
        associate(c=>w%coordinates)
            call ut%test(ti)%check(name='Frame bar starts with compact unit vectors',group=check_group, &
                res=c%active.and.c%field(1,2)%text()=='1'.and.c%field(3,3)%text()=='1',expected=.true.)
            ti=ti+1
            call c%title%setText('Flange')
            call c%field(1,1)%setText('3')
            call c%selector%setCurrentIndex(2)
            call c%field(1,3)%setText('-1')
            call c%selector%setCurrentIndex(0)
            ok=c%field(1,1)%text()=='3'
            call c%apply%click()
            f=w%document%frames%current()
            call ut%test(ti)%check(name='Switching rows preserves the tilted axes and origin',group=check_group, &
                res=ok.and..not.c%active.and.w%document%frames%index_of('Flange')==1.and.abs(f%origin(1)-3.0_rk)<epsilon(1.0_rk) &
                .and.abs(f%axes(1,3)+sqrt(0.5_rk))<64*epsilon(1.0_rk),expected=.true.)
            ti=ti+1
            before=document_undo_stamp(w%document)
            call w%widgets%edit_frame%click()
            ok=c%active.and.c%editing
            call c%apply%click()
            after=w%document%frames%current()
            call ut%test(ti)%check(name='Reopening keeps the exact tilted axes without another edit',group=check_group, &
                res=ok.and.document_undo_stamp(w%document)==before.and.all(after%axes==f%axes),expected=.true.)
            ti=ti+1
        end associate
        call w%window%delete()
    end subroutine check_frame_bar

    subroutine check_shared_control_table(ut,ti,directory)
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        character(*),intent(in) :: directory
        type(studio_document_t),target :: document
        type(frame_t) :: frame
        type(multipatch_draft) :: joined
        type(multipatch_controls_t) :: shared
        type(single_patch_controls) :: controls
        type(document_undo_result_t) :: undone
        type(QWidget) :: parent
        character(:),allocatable :: error
        real(rk) :: expected(3)
        integer :: kind,id,second,assembly,member
        integer,target :: handle
        integer(int64) :: before
        logical :: ok,changed

        call document%set_directory(directory)
        document%model_unit=unit_cm
        document%display_unit=unit_mm
        call frame%define([11,23,37]*1.0_rk,[1,0,0]*1.0_rk,[0,3,4]*1.0_rk,ok)
        if (.not. require_result(ut, ti, check_group, 'Control table frame', &
            ok .and. document%frames%append('Flange',frame))) return
        call construct_studio_primitive(box_shape,'Flange block',[0,0,0]*1.0_rk,[4,2,3]*1.0_rk,kind,id,error,document%patches, &
            frame=frame)
        if (setup_failed(ut, ti, check_group, error)) return
        call document%patches%split(kind,1,0.5_rk,second,error,patch_id=id)
        if (setup_failed(ut, ti, check_group, error)) return
        joined%name='Joined flange'
        joined%kind=kind
        joined%members=[id,second]
        joined%joins=[multipatch_join(patch_a=id,side_a=2,patch_b=second,side_b=1)]
        assembly=0
        call save_multipatch(document%multipatches,assembly,joined,error,document%patches)
        if (setup_failed(ut, ti, check_group, error)) return
        call read_document_multipatch_controls(document,assembly,shared)
        handle=assembly_control_id(shared,id,2)
        if (.not. require_result(ut, ti, check_group, 'Shared control is available', &
            handle >= 1 .and. handle == assembly_control_id(shared,second,1))) return
        before=document_undo_stamp(document)
        expected=shared%points(:,handle)+0.5_rk*frame%axes(:,3)
        parent=QWidget()
        call QTimer_singleShot(0,raise_table_control,handle)
        changed=edit_multipatch_controls(parent,document,assembly,handle,unit_mm)
        ok=changed
        do member=1,2
            call document%patches%read_controls(kind,controls,joined%members(member))
            ok=ok.and.norm2(controls%points(:,3-member)-expected)<1.0e-11_rk
        end do
        call ut%test(ti)%check(name='Shared table moves both controls 5 mm along tilted local Z', &
            group=check_group,res=ok,expected=.true.)
        ti=ti+1
        call undo_document_edit(document,undone)
        ok=undone%changed.and.document_undo_stamp(document)==before
        do member=1,2
            call document%patches%read_controls(kind,controls,joined%members(member))
            ok=ok.and.all(controls%points(:,3-member)==shared%points(:,handle))
        end do
        call ut%test(ti)%check(name='One Undo restores both control-table edits on the joined face', &
            group=check_group,res=ok,expected=.true.)
        ti=ti+1
        call parent%delete()
    end subroutine check_shared_control_table

    subroutine raise_table_control(data)
        class(*),optional,intent(inout) :: data
        type(QWidget) :: dialog
        type(QTableWidget) :: table
        type(QTableWidgetItem) :: cell
        type(QPushButton) :: apply
        character(:),allocatable :: text
        real(c_double) :: z
        dialog=QApplication_activeModalWidget()
        select type(data)
        type is(integer)
            call dialog%findChild('studioControlTable',table)
            call dialog%findChild('studioControlApply',apply)
            if(.not.table%isNull().and..not.apply%isNull())then
                cell=table%item(data-1,3)
                text=cell%text()
                read(text,*)z
                call cell%setText(number_text(z+5.0_c_double))
                call apply%click()
            end if
        end select
        if(dialog%isVisible())call dialog%close()
    end subroutine raise_table_control

end module test_studio_construction_widgets
