module test_studio_assistant_panel
    use test_studio_checks, only: check_result, require_result
    use forunittest, only: unit_tests
    use forcad_studio_ai_transcript, only: assistant_transcript_t
    use forcad_studio_ai_markup, only: assistant_html
    use qt, only: QScrollArea, QScrollBar, QTimer, QPushButton, QJsonObject, QJsonDocument, QJsonDocument_fromJson, QTextEdit
    implicit none(type, external)
    private

    integer, parameter, public :: assistant_panel_checks = 22
    character(*), parameter :: check_group = "studio_assistant_panel"
    integer :: finding_mesh=0, finding_cell=0
    integer :: result_link(2)=0
    character(:), allocatable :: edited_prompt
    public :: run_assistant_panel_tests

contains

    subroutine run_assistant_panel_tests(ut, ti)
        use qt, only: QApplication_processEvents, QWidget, QMainWindow, QToolButton, QRect, QPoint, Qt_RightDockWidgetArea
        use forcad_studio_ai_panel, only: assistant_panel_t, build_assistant_panel
        use forcad_studio_theme, only: apply_studio_theme
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(assistant_panel_t), target :: panel
        type(QWidget) :: parent, overlay, content
        type(QMainWindow) :: host
        type(QToolButton) :: files, selection, view
        type(QPoint) :: footer, approval
        character(*), parameter :: draft = repeat('Adjust the width and height. ', 8)

        parent = QWidget()
        call apply_studio_theme(parent)
        call parent%resize(318, 530)
        call build_assistant_panel(parent, overlay, panel, host, content)
        call overlay%setGeometry(QRect(0, 0, 318, 530))
        call panel%dock%setWidget(content)
        call host%addDockWidget(Qt_RightDockWidgetArea, panel%dock)
        call panel%sync(.true., .true.)
        call panel%prompt%setPlainText('Next request')
        call panel%show_request('ForCAD Studio approval', 'Move 5 mm', 'Tool arguments', .true.)
        call parent%show()
        call panel%dock%show()
        call QApplication_processEvents()
        call panel%dock%findChild('studioAssistantAttachButton', files)
        call panel%dock%findChild('studioAssistantAttachSelectionButton', selection)
        call panel%dock%findChild('studioAssistantAttachViewButton', view)
        call ut%test(ti)%check(name="Chat menu actions describe saving, copying and exporting", group=check_group, &
            res=index(panel%save_button%stringProperty('statusTip'),'folder')>0.and. &
            index(panel%copy_chat%stringProperty('statusTip'),'clipboard')>0.and. &
            index(panel%export_chat%stringProperty('statusTip'),'file')>0, expected=.true.)
        ti = ti + 1
        call ut%test(ti)%check(name="Attachment controls have separate hit areas at compact width", &
            group=check_group, &
            res=files%width()>0 .and. files%x()+files%width()<=selection%x() .and. &
            selection%x()+selection%width()<=view%x(), expected=.true.)
        ti = ti + 1
        call ut%test(ti)%check(name="A follow-up can be drafted while the approval is open", group=check_group, &
            res=panel%prompt%isEnabled() .and. panel%stop%isVisible() .and. panel%locate_request%isVisible() .and. &
            panel%permission_summary%toPlainText()=='Move 5 mm', expected=.true.)
        ti = ti + 1
        call panel%permission_details%click()
        call ut%test(ti)%check(name="Technical details are available on request", group=check_group, &
            res=panel%permission_summary%toPlainText()=='Tool arguments', expected=.true.)
        ti = ti + 1
        call panel%show_request('Agent permission', 'Read file', '', .false.)
        call ut%test(ti)%check(name="A new permission clears previous details and targets", group=check_group, &
            res=panel%permission_summary%toPlainText()=='Read file' .and. .not.panel%permission_details%isVisible() .and. &
            .not.panel%locate_request%isVisible(), expected=.true.)
        ti = ti + 1
        call panel%permission_box%hide()
        call panel%sync(.false., .false.)
        call ut%test(ti)%check(name="Idle state keeps the draft and hides unsupported effort", group=check_group, &
            res=panel%ask%isVisible() .and. .not.panel%effort_row%isVisible() .and. &
            panel%prompt%toPlainText()=='Next request', expected=.true.)
        ti = ti + 1
        call panel%model%addItem('Test agent')
        call panel%agent_model%addItem('Test model')
        call panel%team_mode%setChecked(.true.)
        call panel%team_settings%show()
        call panel%attachment_list%addItem('drawing.igs')
        call panel%attachment_list%addItem('reference.png')
        call panel%attachment_bar%show()
        call panel%context_bar%show()
        call panel%prompt%setPlainText(draft)
        call panel%sync(.true., .true.)
        call panel%show_request('ForCAD Studio approval', 'Move 5 mm', 'Tool arguments', .true.)
        call panel%permission_details%click()
        call overlay%resize(318, 357)
        call QApplication_processEvents()
        footer = panel%stop%mapTo(overlay, QPoint(0, panel%stop%height()))
        approval = panel%allow_once%mapTo(overlay, QPoint(panel%allow_once%width(), panel%allow_once%height()))
        if(footer%y>357.or.approval%x>overlay%width())write(*,*) 'Assistant bounds (width, height, approval, Stop):', &
            overlay%width(),overlay%height(),approval%x,approval%y,footer%y
        call ut%test(ti)%check(name="Short Assistant keeps approvals and Stop within reach", group=check_group, &
            res=panel%stop%isVisible() .and. panel%allow_once%isVisible() .and. panel%active_model%isVisible() .and. &
            approval%x<=overlay%width() .and. approval%y<footer%y .and. footer%y<=357 .and. panel%transcript%height()>0, &
            expected=.true.)
        ti = ti + 1
        call panel%permission_box%hide()
        call panel%sync(.false., .true.)
        call panel%continue_scene%show()
        call panel%jump_to_latest%show()
        call QApplication_processEvents()
        footer = panel%ask%mapTo(overlay, QPoint(panel%ask%width(), panel%ask%height()))
        call ut%test(ti)%check(name="Idle Assistant restores controls above the draft and Send", group=check_group, &
            res=panel%ask%isVisible() .and. panel%team_settings%isVisible() .and. panel%agent_model%isVisible() .and. &
            footer%y<=357 .and. footer%x<=overlay%width() .and. panel%prompt%toPlainText()==draft .and. &
            panel%attachment_list%count()==2, expected=.true.)
        ti = ti + 1
        call panel%continue_scene%hide()
        call panel%sync(.true., .true.)
        call overlay%resize(318, 530)
        call QApplication_processEvents()
        call ut%test(ti)%check(name="Growing Assistant restores model options without losing context", &
            group=check_group, &
            res=panel%agent_model%isVisible() .and. .not.panel%active_model%isVisible() .and. panel%context_bar%isVisible() .and. &
            panel%prompt%toPlainText()==draft .and. panel%team_mode%isChecked(), expected=.true.)
        ti = ti + 1
        call parent%delete()
        call check_quality_finding(ut, ti)
        call check_assistant_timeline(ut, ti)
    end subroutine run_assistant_panel_tests

    subroutine check_quality_finding(ut,ti)
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(assistant_transcript_t),target :: chat
        type(QScrollArea) :: view
        type(QScrollBar) :: bar
        type(QTimer) :: timer
        type(QPushButton) :: button
        type(QJsonDocument) :: json
        type(QJsonObject) :: result
        view=QScrollArea()
        bar=view%verticalScrollBar()
        timer=QTimer(view)
        call chat%attach(view,bar,timer)
        call chat%append_tool('Mesh quality','One finding')
        json=QJsonDocument_fromJson('{"mesh_id":7,"finding_revision":"test",'// &
            '"findings":[{"cell":17,"patch_id":2,"issue":"inverted"}]}')
        result=json%object()
        call chat%add_cell_findings(result,record_finding)
        call view%findChild('studioMeshFinding17',button)
        if(.not.button%isNull())call button%click()
        call ut%test(ti)%check(name="Click mesh finding in conversation",group=check_group,res=[finding_mesh,finding_cell], &
            expected=[7,17])
        ti=ti+1
        call chat%release()
        call view%delete()
        call result%delete()
        call json%delete()
    end subroutine check_quality_finding

    subroutine record_finding(mesh,cell,revision)
        integer,intent(in) :: mesh,cell
        character(*),intent(in) :: revision
        if(revision/='test')return
        finding_mesh=mesh
        finding_cell=cell
    end subroutine record_finding

    subroutine check_assistant_timeline(ut,ti)
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(assistant_transcript_t),target :: chat
        type(QScrollArea) :: view
        type(QTimer) :: timer
        type(QPushButton) :: button
        type(QTextEdit) :: detail
        character(:),allocatable :: saved,body
        character,parameter :: lf=new_line('a')
        logical :: disabled

        view=QScrollArea()
        call view%resize(310,500)
        timer=QTimer(view)
        call chat%attach(view,view%verticalScrollBar(),timer)
        call chat%set_edit_handler(record_edit)
        call chat%append_message('You','Refine this mesh'//lf//'Selection · Block',editable_text='Refine this mesh')
        call view%findChild('assistantEditMessage',button)
        if (.not. require_result(ut, ti, check_group, 'Find Assistant edit action', &
            .not. button%isNull())) return
        call button%click()
        call check_result(ut, ti, check_group, &
            'Editing a previous message copies only the question',edited_prompt=='Refine this mesh')

        call chat%append_activity('Running','Reviewer')
        call chat%append_plan('Check joins','Reviewer')
        call chat%append_activity('Check sizing','Planner')
        call chat%append_tool('Inspect mesh','No conflicts','Reviewer')
        call chat%set_elapsed('00:05')
        call view%findChild('assistantActivityDisclosure',button)
        if (.not. require_result(ut, ti, check_group, 'Find activity disclosure', &
            .not. button%isNull())) return
        call button%click()
        call view%findChild('assistantTimelineActivity',detail)
        if (.not. require_result(ut, ti, check_group, 'Find activity details', &
            .not. detail%isNull())) return
        body=detail%toPlainText()
        call check_result(ut, ti, check_group, 'Expanded activity contains plans and tools for one team member', &
            index(body,'Check joins')>0.and.index(body,'No conflicts')>0.and.index(body,'Check sizing')==0)
        call chat%append_tool('Remesh','Done')
        call chat%add_actions([character(6)::'Locate','Undo'],7,record_result,summary='8 patches')
        call view%findChild('assistantResultAction2',button)
        if (.not. require_result(ut, ti, check_group, 'Find Assistant result action', &
            .not. button%isNull())) return
        call chat%set_undo_token(0)
        disabled=.not.button%isEnabled()
        call chat%set_undo_token(7)
        call check_result(ut, ti, check_group, 'Undo is enabled only for the current edit',disabled.and.button%isEnabled())
        call button%click()
        call check_result(ut, ti, check_group, 'Result actions preserve their token and index',all(result_link==[7,2]))
        call chat%append_tool('Set material · Failed','Choose one volume')
        call chat%add_actions([character(7)::'Explain','Fix'],8,record_result,summary='Choose one volume')
        call chat%recover_result(8)
        body=chat%plain_text()
        call check_result(ut, ti, check_group, 'Recovery keeps the original diagnostic in the transcript', &
            index(body,'Set material · Recovered')>0.and.index(body,'Choose one volume')>0)
        call chat%append_reply_chunk('Mesh **updated**')
        call chat%append_reply_chunk(' with 8 patches.')
        call chat%finish_follow()
        saved=chat%serialized()
        call chat%restore(saved)
        body=chat%plain_text()
        call check_result(ut, ti, check_group, 'Timeline restores all grouped events and streamed replies', &
            chat%serialized()==saved.and.index(body,'Mesh **updated** with 8 patches.')>0.and.index(body,'Check sizing')>0)
        call view%findChild('assistantResultAction2',button)
        call check_result(ut, ti, check_group, 'Restoring a chat does not reactivate old edit buttons',button%isNull())
        body=assistant_html('| Key | Value |'//lf//'|---|---|'//lf//'| Area | $r^2$ |'//lf//'<img src="local">')
        call check_result(ut, ti, check_group, 'Assistant formatting renders tables and powers but escapes HTML', &
            index(body,'<table')>0.and.index(body,'<sup>2</sup>')>0.and.index(body,'<img')==0)
        call chat%release()
        call view%delete()
    end subroutine check_assistant_timeline

    subroutine record_edit(text)
        character(*),intent(in) :: text
        edited_prompt=text
    end subroutine record_edit

    subroutine record_result(token,action)
        integer,intent(in) :: token,action
        result_link=[token,action]
    end subroutine record_result

end module test_studio_assistant_panel
