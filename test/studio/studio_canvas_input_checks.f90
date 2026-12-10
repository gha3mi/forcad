module forcad_test_studio_canvas_input
    use forunittest, only: unit_tests
    use, intrinsic :: iso_c_binding, only: c_double
    use qt, only: QWidget, QLabel, QtfWidget
    use studio_units, only: unit_mm
    use studio_state, only: studio_t
    implicit none
    private
    public :: check_canvas_action_states, check_keyboard_face_pull, check_keyboard_box
    public :: check_viewport_latency, check_real_orbit_settle, check_live_grab_release

contains

    subroutine check_canvas_action_states(ut,ti)
        use qt, only: QPushButton
        use studio_state, only: sync_canvas_actions,dp
        use studio_selection, only: selection_target_t,selection_patch,selection_replace
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(studio_t) :: s
        logical :: ready

        s%home_active=.false.
        s%canvas_action_strip=QWidget()
        s%canvas_action_hint=QLabel('',s%canvas_action_strip)
        s%canvas_sketch=QPushButton('Sketch',s%canvas_action_strip)
        s%canvas_box=QPushButton('Draw box',s%canvas_action_strip)
        s%canvas_move=QPushButton('Move',s%canvas_action_strip)
        s%canvas_shape=QPushButton('Shape',s%canvas_action_strip)
        s%canvas_pull=QPushButton('Pull',s%canvas_action_strip)
        s%canvas_review=QPushButton('Review',s%canvas_action_strip)
        s%canvas_cancel=QPushButton('Cancel',s%canvas_action_strip)
        call s%canvas_action_strip%show()
        call sync_canvas_actions(s)
        ready=s%canvas_sketch%isVisible().and.s%canvas_box%isVisible().and..not.s%canvas_move%isVisible()
        call s%selection%change(selection_target_t(selection_patch,1,1),selection_replace)
        call sync_canvas_actions(s)
        ready=ready.and.s%canvas_move%isVisible().and.s%canvas_shape%isVisible()
        s%curve_sketch%active=.true.
        allocate(s%curve_sketch%sites(3,1),source=0.0_dp)
        call sync_canvas_actions(s)
        ready=ready.and.s%canvas_cancel%isVisible().and..not.s%canvas_sketch%isVisible()
        ready=ready.and.s%canvas_review%isVisible().and..not.s%canvas_review%isEnabled()
        deallocate(s%curve_sketch%sites)
        allocate(s%curve_sketch%sites(3,2),source=0.0_dp)
        call sync_canvas_actions(s)
        ready=ready.and.s%canvas_review%isEnabled()
        allocate(s%construction)
        call sync_canvas_actions(s)
        ready=ready.and..not.s%canvas_action_strip%isVisible()
        deallocate(s%construction)
        call s%canvas_action_strip%delete()
        call ut%test(ti)%check(name='Canvas actions switch from creating to modifying to review without a menu', &
            res=ready,expected=.true.,group='studio_widgets')
        ti=ti+1
    end subroutine check_canvas_action_states

    subroutine check_keyboard_face_pull(ut,ti)
        use qt, only: QMainWindow, QKeyEvent, QEvent_KeyPress, QCoreApplication_sendEvent, QApplication_processEvents, &
            Qt_NoModifier, Qt_Key_2, Qt_Key_5, Qt_Key_0, Qt_Key_Up, Qt_Key_Down, Qt_Key_Escape, Qt_Key_Return
        use, intrinsic :: iso_fortran_env, only: int64
        use studio_state, only: dp
        use studio_forcad, only: rk, box_shape
        use studio_canvas_input, only: connect_canvas_input, register_face_pull_handler
        use studio_construction, only: construct_studio_primitive
        use studio_selection, only: selection_target_t, selection_patch, pick_face
        use studio_single_patch, only: commit_single_patch_split
        use studio_multipatch, only: multipatch_draft, multipatch_join
        use studio_multipatch_collection, only: save_multipatch
        use studio_units, only: unit_m
        use studio_scene, only: refresh_studio_scene
        use studio_edit_history, only: document_undo_stamp
        use studio_viewport_face_pull, only: arm_face_pull
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(studio_t),target :: s
        type(QWidget) :: root
        type(multipatch_draft) :: assembly
        type(selection_target_t) :: target
        integer :: kind,left,right,group
        integer(int64) :: before
        logical :: cancelled, staged
        character(:),allocatable :: problem

        call construct_studio_primitive(box_shape,'Pull test',[0.0_rk,0.0_rk,0.0_rk],[2.0_rk,1.0_rk,1.0_rk], &
            kind,left,problem,catalog=s%document%patches)
        if(len(problem)>0)error stop problem
        call commit_single_patch_split(kind,1,0.5_rk,right,problem,catalog=s%document%patches,patch_id=left)
        if(len(problem)>0)error stop problem
        assembly%name='Pull test assembly'
        assembly%kind=kind
        assembly%members=[left,right]
        assembly%joins=[multipatch_join(patch_a=left,side_a=2,patch_b=right,side_b=1)]
        group=0
        call save_multipatch(s%document%multipatches,group,assembly,problem,s%document%patches)
        if(len(problem)>0)error stop problem
        call refresh_studio_scene(s%document%scene,s%document%patches)
        s%document%scene%framed=.true.
        s%document%model_unit=unit_m
        s%document%display_unit=unit_mm
        before=document_undo_stamp(s%document)

        s%window=QMainWindow()
        root=QWidget(s%window)
        call s%window%setCentralWidget(root)
        call s%window%resize(640,480)
        s%surface%QtfWidget=QtfWidget(root)
        s%domain=QtfWidget(root)
        call s%domain%hide()
        call s%surface%resize(640,400)
        call s%status%build(s%window,root)
        call connect_canvas_input(s)
        call register_face_pull_handler(stage_test_pull)
        call s%window%show()
        call s%window%activateWindow()
        call s%surface%setFocus()
        call QApplication_processEvents()

        target=selection_target_t(selection_patch,right,3,item=2,feature=pick_face)
        call arm_face_pull(s,target,problem)
        if(len(problem)>0)error stop problem
        call press(Qt_Key_Up,'')
        call press(Qt_Key_Escape,'')
        cancelled=s%face_pull%group==0.and..not.allocated(s%construction)

        call arm_face_pull(s,target,problem)
        if(len(problem)>0)error stop problem
        call press(Qt_Key_2,'2')
        call press(Qt_Key_5,'5')
        call press(Qt_Key_0,'0')
        call press(Qt_Key_Up,'')
        call press(Qt_Key_Down,'')
        if(abs(s%face_pull%distance-0.25_dp)>epsilon(1.0_dp))error stop 'Canvas keys did not set the exact pull distance'
        call press(Qt_Key_Return,'')
        staged=.false.
        if(allocated(s%construction))staged=s%construction%ready.and.s%construction%extension_join%patch_a==right
        call ut%test(ti)%check(name='Canvas keys cancel and stage a joined pull without editing the model', &
            group='studio_widgets',res=cancelled.and.staged.and.document_undo_stamp(s%document)==before,expected=.true.)
        ti=ti+1
        call register_face_pull_handler()
        call s%window%delete()
    contains
        subroutine press(key,label)
            integer,intent(in) :: key
            character(*),intent(in) :: label
            type(QKeyEvent) :: event
            logical :: delivered
            event=QKeyEvent(QEvent_KeyPress,key,Qt_NoModifier,label)
            delivered=QCoreApplication_sendEvent(s%surface,event)
            if(.not.delivered.or..not.event%isAccepted())error stop 'Canvas did not accept a Pull key'
            call event%delete()
        end subroutine press
    end subroutine check_keyboard_face_pull

    subroutine check_keyboard_box(ut,ti)
        use qt, only: QMainWindow,QKeyEvent,QEvent_KeyPress,QCoreApplication_sendEvent,QApplication_processEvents, &
            Qt_NoModifier,Qt_Key_X,Qt_Key_Y,Qt_Key_Z,Qt_Key_0,Qt_Key_1,Qt_Key_2,Qt_Key_4,Qt_Key_5, &
            Qt_Key_Backspace,Qt_Key_Return,Qt_Key_Escape
        use, intrinsic :: iso_fortran_env, only: int64
        use studio_state, only: dp
        use studio_canvas_input, only: connect_canvas_input,register_box_draw_handler
        use studio_viewport_box_draw, only: arm_box_draw,box_height
        use studio_edit_history, only: document_undo_stamp
        use studio_units, only: unit_m
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(studio_t),target :: s
        type(QWidget) :: root
        integer(int64) :: before
        logical :: rejected,staged,cancelled
        character(:),allocatable :: problem

        s%document%model_unit=unit_m
        s%document%display_unit=unit_mm
        before=document_undo_stamp(s%document)
        s%window=QMainWindow()
        root=QWidget(s%window)
        call s%window%setCentralWidget(root)
        call s%window%resize(640,480)
        s%surface%QtfWidget=QtfWidget(root)
        s%domain=QtfWidget(root)
        call s%domain%hide()
        call s%surface%resize(640,400)
        call s%status%build(s%window,root)
        call connect_canvas_input(s)
        call register_box_draw_handler(stage_test_box)
        call s%window%show()
        call s%window%activateWindow()
        call s%surface%setFocus()
        call QApplication_processEvents()

        call arm_box_draw(s,problem)
        if(len(problem)>0)error stop problem
        call press(Qt_Key_Escape,'')
        cancelled=s%box_draw%phase==0
        call arm_box_draw(s,problem)
        if(len(problem)>0)error stop problem
        ! Start from the same footprint the pointer stage leaves behind.
        s%box_draw%phase=box_height
        s%box_draw%start=[1.0_dp,0.0_dp,0.0_dp]
        s%box_draw%corner=[0.6_dp,0.2_dp,0.0_dp]
        s%box_draw%height=0.1_dp
        call press(Qt_Key_X,'x')
        call press(Qt_Key_4,'4')
        call press(Qt_Key_0,'0')
        call press(Qt_Key_0,'0')
        call press(Qt_Key_Y,'y')
        call press(Qt_Key_2,'2')
        call press(Qt_Key_5,'5')
        call press(Qt_Key_0,'0')
        call press(Qt_Key_Z,'z')
        call press(Qt_Key_0,'0')
        call press(Qt_Key_Return,'')
        rejected=.not.allocated(s%construction)
        call press(Qt_Key_Backspace,'')
        call press(Qt_Key_1,'1')
        call press(Qt_Key_2,'2')
        call press(Qt_Key_5,'5')
        call press(Qt_Key_Return,'')
        staged=.false.
        if(allocated(s%construction))then
            staged=s%construction%ready.and.all(abs(s%construction%lower-[0.6_dp,0.0_dp,0.0_dp])<1.0e-12_dp).and. &
                all(abs(s%construction%upper-[1.0_dp,0.25_dp,0.125_dp])<1.0e-12_dp)
        end if
        call ut%test(ti)%check(name='Box keys set display-unit dimensions, reject zero and preserve model history', &
            group='studio_widgets',res=cancelled.and.rejected.and.staged.and.document_undo_stamp(s%document)==before, &
            expected=.true.)
        ti=ti+1
        call register_box_draw_handler()
        call s%window%delete()
    contains
        subroutine press(key,label)
            integer,intent(in) :: key
            character(*),intent(in) :: label
            type(QKeyEvent) :: event
            logical :: delivered

            event=QKeyEvent(QEvent_KeyPress,key,Qt_NoModifier,label)
            delivered=QCoreApplication_sendEvent(s%surface,event)
            if(.not.delivered.or..not.event%isAccepted())error stop 'Canvas did not accept a Box key'
            call event%delete()
        end subroutine press
    end subroutine check_keyboard_box

    subroutine check_viewport_latency(ut,ti)
        use, intrinsic :: iso_fortran_env, only: int64
        use studio_viewport_latency, only: viewport_latency_t,latency_statistics_t,latency_drag,latency_wheel, &
            record_latency_input,record_latency_release,record_latency_paint,latency_statistics,stop_latency
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(viewport_latency_t) :: timing
        type(latency_statistics_t) :: response,settle
        integer :: i
        logical :: never_counted_coarse_as_settled,ignored_stale_cache

        timing%enabled=.true.
        timing%rate=1000_int64
        call record_latency_input(timing,latency_wheel,100_int64)
        call record_latency_paint(timing,115_int64,.false.,.false.)
        call record_latency_paint(timing,120_int64,.true.,.false.)
        call record_latency_input(timing,latency_wheel,130_int64)
        call record_latency_release(timing,latency_wheel,130_int64)
        call record_latency_paint(timing,142_int64,.false.,.true.)
        settle=latency_statistics(timing,.true.)
        ignored_stale_cache=settle%count==0
        call record_latency_paint(timing,151_int64,.true.,.false.)
        settle=latency_statistics(timing,.true.)
        never_counted_coarse_as_settled=settle%count==0
        call record_latency_paint(timing,180_int64,.true.,.true.)
        response=latency_statistics(timing,.false.)
        settle=latency_statistics(timing,.true.)
        call ut%test(ti)%check(name='Viewport timing distinguishes first paint and normal detail',group='studio_widgets', &
            res=ignored_stale_cache.and.never_counted_coarse_as_settled.and.response%count==1.and.settle%count==1.and. &
            abs(response%p50-20.0_c_double)<epsilon(1.0_c_double).and.abs(settle%p95-50.0_c_double)<epsilon(1.0_c_double), &
            expected=.true.)
        ti=ti+1

        ! A current normal frame rendered during full-detail navigation can be reused on release.
        call record_latency_input(timing,latency_drag,190_int64)
        call record_latency_paint(timing,191_int64,.true.,.true.)
        call record_latency_release(timing,latency_drag,192_int64)
        call record_latency_paint(timing,193_int64,.false.,.true.)
        settle=latency_statistics(timing,.true.)
        call ut%test(ti)%check(name='Viewport settle may reuse the current normal frame',group='studio_widgets', &
            res=settle%count==2.and.abs(settle%p50-1.0_c_double)<epsilon(1.0_c_double),expected=.true.)
        ti=ti+1

        do i=1,70
            call record_latency_input(timing,latency_drag,200_int64+100_int64*i)
            call record_latency_release(timing,latency_drag,202_int64+100_int64*i)
            call record_latency_paint(timing,210_int64+100_int64*i,.true.,.true.)
        end do
        call stop_latency(timing)
        call record_latency_input(timing,latency_drag,10000_int64)
        call record_latency_paint(timing,10001_int64,.true.,.true.)
        response=latency_statistics(timing,.false.)
        settle=latency_statistics(timing,.true.)
        call ut%test(ti)%check(name='Viewport timing bounds samples and keeps results after Stop',group='studio_widgets', &
            res=response%count==64.and.settle%count==64.and. &
            abs(response%p95-10.0_c_double)<epsilon(1.0_c_double).and.abs(settle%p95-8.0_c_double)<epsilon(1.0_c_double), &
            expected=.true.)
        ti=ti+1
    end subroutine check_viewport_latency

    subroutine check_live_grab_release(ut,ti)
        use qt, only: QMouseEvent,QCoreApplication_sendEvent,QApplication_processEvents, &
            QEvent_MouseMove,QEvent_MouseButtonRelease,Qt_LeftButton,Qt_NoButton
        use, intrinsic :: iso_fortran_env, only: int64
        use forcad, only: nurbs_volume
        use studio_state, only: initialize_state,dp
        use studio_ui, only: build_ui,select_entity
        use studio_forcad, only: rk,box_shape
        use studio_construction, only: construct_studio_primitive
        use studio_deformation_edit, only: deformation_edit,begin_deformation_edit,prepare_surface_grab,apply_deformation_edit
        use studio_viewport_deformation, only: open_deformation_controls,close_deformation_controls
        use studio_single_patch, only: copy_single_patch_geometry
        use studio_edit_history, only: document_undo_stamp,document_undo_result_t,undo_document_edit
        use studio_display_refinement, only: finish_display_refinement
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(studio_t),target :: scene
        type(deformation_edit) :: newer
        type(document_undo_result_t) :: undo
        character(:),allocatable :: error
        real(rk),parameter :: site(3)=[0.35_rk,0.45_rk,1.0_rk]
        real(dp),parameter :: start(2)=[180.0_dp,160.0_dp]
        real(rk) :: exact(3),parameters(3),moved(3),published(3)
        real(rk),allocatable :: baseline(:,:),influence(:)
        integer :: kind,id
        integer(int64) :: before,sampled
        logical :: ready,changed

        call initialize_state(scene)
        call build_ui(scene,empty_document=.true.)
        call construct_studio_primitive(box_shape,'Live grab box',[0.0_rk,0.0_rk,0.0_rk],[1.0_rk,1.0_rk,1.0_rk], &
            kind,id,error,catalog=scene%document%patches)
        if(len(error)>0)error stop error
        call select_entity(scene,kind,id)
        scene%canvas_only=.true.
        call scene%window%show()
        call QApplication_processEvents()

        before=document_undo_stamp(scene%document)
        call seed_grab()
        call pointer_event([9.0_dp,0.0_dp],.false.)
        sampled=scene%deformation%revision
        call pointer_event([9.0_dp,8.0_dp],.false.)
        ready=scene%deformation%grab_sample_current.and.scene%deformation%revision==sampled
        ready=ready.and.document_undo_stamp(scene%document)==before
        call pointer_event([18.0_dp,8.0_dp],.true.)
        ready=ready.and..not.allocated(scene%deformation%draft).and.document_undo_stamp(scene%document)/=before
        moved=point_on_current_volume()
        ready=ready.and.norm2(moved-exact-[0.18_rk,0.0_rk,0.0_rk])<1.0e-8_rk
        call undo_document_edit(scene%document,undo)
        ready=ready.and.undo%changed.and.document_undo_stamp(scene%document)==before
        if(allocated(scene%deformation%draft))call close_deformation_controls(scene)

        call seed_grab()
        call pointer_event([7.0_dp,2.0_dp],.false.)
        call pointer_event([0.0_dp,9.0_dp],.true.)
        ready=ready.and.document_undo_stamp(scene%document)==before
        ready=ready.and.allocated(scene%deformation%draft)
        if(allocated(scene%deformation%draft))then
            ready=ready.and.all(scene%deformation%handles==baseline)
            call close_deformation_controls(scene)
        end if

        call seed_grab()
        call begin_deformation_edit(scene%document,kind,[id],0,newer,error)
        if(len(error)>0)error stop error
        call newer%lattice%move_grab(baseline,influence,[0.02_rk,0.0_rk,0.0_rk],error)
        if(len(error)>0)error stop error
        call apply_deformation_edit(scene%document,newer,changed,error)
        if(len(error)>0)error stop error
        ready=ready.and.changed
        before=document_undo_stamp(scene%document)
        published=point_on_current_volume()
        call pointer_event([12.0_dp,0.0_dp],.true.)
        moved=point_on_current_volume()
        ready=ready.and.document_undo_stamp(scene%document)==before.and.all(moved==published)
        ready=ready.and.allocated(scene%deformation%draft).and..not.allocated(scene%deformation%grab_weights)
        if(allocated(scene%deformation%draft))then
            ready=ready.and.all(scene%deformation%handles==baseline)
            call close_deformation_controls(scene)
        end if
        call finish_display_refinement(scene)
        call scene%window%delete()
        call ut%test(ti)%check(name='Live grab releases exact motion once and restores a rejected drag', &
            res=ready,expected=.true.,group='studio_widgets')
        ti=ti+1
    contains
        subroutine seed_grab()
            allocate(scene%deformation%draft)
            call begin_deformation_edit(scene%document,kind,[id],0,scene%deformation%draft,error)
            if(len(error)>0)error stop error
            scene%deformation%commit_on_release=.true.
            call open_deformation_controls(scene,'Live grab box',unit_mm)
            associate(e=>scene%deformation)
                call prepare_surface_grab(scene%document,e%draft,1,6,site,2.0_rk,exact,influence,error,site,parameters)
                if(len(error)>0)error stop error
                baseline=e%handles
                e%grab_baseline=baseline
                e%grab_weights=influence
                e%last=start
                e%grab_start=start
                e%grab_delta=0.0_rk
                e%grab_sample_current=.false.
                e%drag_basis=0.0_rk
                e%pull_member=1
                e%pull_side=6
                e%pull_mode=3
                e%pull_direction=[1.0_rk,0.0_rk,0.0_rk]
                e%pull_screen_axis=[1.0_dp,0.0_dp]
                e%pull_pixels_per_unit=100.0_dp
                e%drag=.true.
            end associate
        end subroutine seed_grab

        subroutine pointer_event(offset,release)
            real(dp),intent(in) :: offset(2)
            logical,intent(in) :: release
            type(QMouseEvent) :: event
            logical :: delivered

            if(release)then
                event=QMouseEvent(QEvent_MouseButtonRelease,start(1)+offset(1),start(2)+offset(2),Qt_LeftButton,Qt_NoButton)
            else
                event=QMouseEvent(QEvent_MouseMove,start(1)+offset(1),start(2)+offset(2),Qt_NoButton,Qt_LeftButton)
            end if
            delivered=QCoreApplication_sendEvent(scene%surface,event)
            call event%delete()
            if(release.and..not.delivered)error stop 'Canvas did not receive the live grab release'
        end subroutine pointer_event

        function point_on_current_volume() result(point)
            real(rk) :: point(3)
            class(*),allocatable :: native
            call copy_single_patch_geometry(kind,id,native,catalog=scene%document%patches)
            if(.not.allocated(native))error stop 'The live grab lost the native volume'
            select type(native)
            type is(nurbs_volume)
                point=native%cmp_Xg(parameters)
            class default
                error stop 'The live grab changed the model rank'
            end select
        end function point_on_current_volume
    end subroutine check_live_grab_release

    subroutine check_real_orbit_settle(ut,ti)
        use qt, only: QMouseEvent,QWheelEvent,QPixmap,QCoreApplication_sendEvent,QApplication_processEvents, &
            QEvent_MouseButtonPress,QEvent_MouseMove,QEvent_MouseButtonRelease,Qt_RightButton,Qt_NoButton
        use studio_state, only: initialize_state,dp
        use studio_ui, only: build_ui,select_entity
        use studio_forcad, only: rk,box_shape
        use studio_construction, only: construct_studio_primitive
        use studio_viewport_camera, only: workspace_view_hit
        use studio_edit_history, only: document_undo_stamp
        use studio_viewport_latency, only: start_latency,stop_latency,latency_statistics,latency_statistics_t
        use studio_display_refinement, only: finish_display_refinement
        use, intrinsic :: iso_fortran_env, only: int64
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(studio_t),target :: scene
        type(QMouseEvent) :: event
        type(QWheelEvent) :: wheel
        type(QPixmap) :: painted
        type(latency_statistics_t) :: response,settled
        character(:),allocatable :: error
        real(dp) :: x,y,original_yaw,original_zoom
        integer :: kind,id,i,j
        integer(int64) :: before
        logical :: ready,dispatched,during,after,wheel_preview,wheel_settled

        call initialize_state(scene)
        call build_ui(scene,empty_document=.true.)
        call construct_studio_primitive(box_shape,'Orbit cube',[0.0_rk,0.0_rk,0.0_rk],[1.0_rk,1.0_rk,1.0_rk], &
            kind,id,error,catalog=scene%document%patches)
        if(len(error)>0)error stop error
        call select_entity(scene,kind,id)
        scene%interactive_quality=.true.
        call scene%window%show()
        call QApplication_processEvents()
        painted=scene%surface%grab()
        call painted%delete()
        ready=.false.
        find_point: do j=2,8
            do i=2,8
                x=real(i*scene%surface%width(),dp)/10.0_dp
                y=real(j*scene%surface%height(),dp)/10.0_dp
                if(.not.workspace_view_hit(scene,x,y))cycle
                ready=.true.
                exit find_point
            end do
        end do find_point
        during=.false.
        after=.false.
        before=document_undo_stamp(scene%document)
        if(ready)then
            call start_latency(scene%viewport_latency)
            original_yaw=scene%yaw
            event=QMouseEvent(QEvent_MouseButtonPress,x,y,Qt_RightButton,Qt_RightButton)
            dispatched=QCoreApplication_sendEvent(scene%surface,event)
            call event%delete()
            event=QMouseEvent(QEvent_MouseMove,x+24.0_dp,y+8.0_dp,Qt_NoButton,Qt_RightButton)
            dispatched=QCoreApplication_sendEvent(scene%surface,event)
            call event%delete()
            painted=scene%surface%grab()
            call painted%delete()
            response=latency_statistics(scene%viewport_latency,.false.)
            settled=latency_statistics(scene%viewport_latency,.true.)
            during=scene%viewport_frame_is_preview.and.response%count==1.and.settled%count==0.and. &
                abs(scene%yaw-original_yaw)>epsilon(1.0_dp)
            event=QMouseEvent(QEvent_MouseButtonRelease,x+24.0_dp,y+8.0_dp,Qt_RightButton,Qt_NoButton)
            dispatched=QCoreApplication_sendEvent(scene%surface,event)
            call event%delete()
            painted=scene%surface%grab()
            call painted%delete()
            settled=latency_statistics(scene%viewport_latency,.true.)
            after=dispatched.and..not.scene%viewport_frame_is_preview.and.settled%count==1.and. &
                document_undo_stamp(scene%document)==before
            call stop_latency(scene%viewport_latency)
        end if
        call ut%test(ti)%check(name='Canvas mouse orbit paints a preview then settles without a model edit', &
            group='studio_widgets',res=ready.and.during.and.after,expected=.true.)
        ti=ti+1

        wheel_preview=.false.
        wheel_settled=.false.
        if(ready)then
            call start_latency(scene%viewport_latency)
            original_zoom=scene%zoom
            wheel=QWheelEvent(x,y,0,120)
            dispatched=QCoreApplication_sendEvent(scene%surface,wheel)
            call wheel%delete()
            painted=scene%surface%grab()
            call painted%delete()
            response=latency_statistics(scene%viewport_latency,.false.)
            settled=latency_statistics(scene%viewport_latency,.true.)
            wheel_preview=dispatched.and.scene%viewport_frame_is_preview.and.response%count==1.and.settled%count==0.and. &
                scene%zoom>original_zoom
            ! Fire the real idle signal on the next Qt event-loop iteration, not after a wall-clock sleep.
            call scene%zoom_quality_timer%start(0)
            call QApplication_processEvents()
            painted=scene%surface%grab()
            call painted%delete()
            settled=latency_statistics(scene%viewport_latency,.true.)
            wheel_settled=.not.scene%viewport_frame_is_preview.and.settled%count==1.and. &
                document_undo_stamp(scene%document)==before
            call stop_latency(scene%viewport_latency)
        end if
        call ut%test(ti)%check(name='Canvas wheel zoom settles on the idle signal without a model edit', &
            group='studio_widgets',res=wheel_preview.and.wheel_settled,expected=.true.)
        ti=ti+1
        call finish_display_refinement(scene)
        call scene%window%delete()
    end subroutine check_real_orbit_settle

    subroutine stage_test_box(s)
        use studio_viewport_box_draw, only: prepare_box_draw_draft
        use studio_construction_draft, only: construction_draft
        use studio_mcp_construction, only: display_construction_draft
        type(studio_t),intent(inout),target :: s
        type(construction_draft),allocatable :: draft
        character(:),allocatable :: problem

        call prepare_box_draw_draft(s,draft,problem)
        if(len(problem)==0)call display_construction_draft(s,draft)
    end subroutine stage_test_box

    subroutine stage_test_pull(s,pull)
        use studio_state, only: viewport_face_pull_t
        use studio_viewport_face_pull, only: prepare_face_pull_draft
        use studio_construction_draft, only: construction_draft
        use studio_mcp_construction, only: display_construction_draft
        type(studio_t),intent(inout),target :: s
        type(viewport_face_pull_t),intent(in) :: pull
        type(construction_draft),allocatable :: draft
        character(:),allocatable :: problem
        call prepare_face_pull_draft(s,pull,draft,problem)
        if(len(problem)>0)error stop problem
        call display_construction_draft(s,draft)
    end subroutine stage_test_pull

end module forcad_test_studio_canvas_input
