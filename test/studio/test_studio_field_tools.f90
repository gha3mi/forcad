module test_studio_field_tools
    use, intrinsic :: iso_fortran_env, only: int64
    use forunittest, only: unit_tests
    use qt, only: QJsonObject, QJsonArray
    use forcad_core, only: rk, analysis_data, simulation, diagnostic
    use forcad_studio, only: document_t => document, target_t => target
    use forcad_studio_document, only: attach_project
    use forcad_studio_commands, only: mesh_sets_command, field_view_command, field_probe_command
    use forcad_studio_edit_history, only: document_undo_stamp
    use forcad_studio_state, only: studio_t
    use forcad_studio_ui, only: new_studio_project, close_project_tab
    use forcad_studio_simulation, only: connect_solver,disconnect_solver
    use forcad_studio_mesh_updates, only: mesh_manual,mesh_deferred
    use forcad_studio_operations, only: activate_command, execute_operation, requires_approval
    use test_studio_assistant_requests, only: object, issue, rectangle
    use test_studio_widget_fixtures, only: open_test_window
    use test_studio_checks, only: check_result, require_result
    implicit none(type,external)
    private
    public :: run_field_tool_tests
    integer,parameter,public :: field_tool_checks=31
    character(*),parameter :: group='studio_field_tools'
    character(*),parameter :: mesh='"target":{"kind":"mesh","id":1}'

contains

    subroutine run_field_tool_tests(ut,ti,folder)
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        character(*),intent(in) :: folder
        type(studio_t),allocatable,target :: w
        type(document_t), target :: project
        type(target_t) :: grid
        type(QJsonObject) :: args,result
        type(QJsonArray) :: page
        integer(int64) :: before
        integer :: tabs
        logical :: ready

        allocate(w)
        call open_test_window(w,folder,840,640)
        call new_studio_project(w,folder)
        call issue(w,result,rectangle)
        call result%delete()
        call issue(w,result,'{"command":"mesh.generate","arguments":{"cells":[2,1]}}')
        ready=result%boolValue('ok')
        call result%delete()
        call attach_project(project,w%document)
        call grid%mesh(1)
        call project%add_set(grid,'Supports','node',[4,5])
        ready=ready.and.project%err%ok
        call project%add_field(grid,'T','node',[10,20,30,40,50,60]*1.0_rk,'K')
        ready=ready.and.project%err%ok
        args=object('{"kind":"mesh","id":1}')
        call execute_operation(w,'select',args,result)
        ready=ready.and.result%boolValue('ok')
        call args%delete()
        call result%delete()
        if(.not.require_result(ut,ti,group,'Select a two-quad field source',ready))then
            call finish()
            return
        end if

        before=document_undo_stamp(w%document)
        tabs=w%project_tabs%count()
        call activate_command(w,mesh_sets_command)
        associate(f=>w%field_tool)
            call f%title%setText('Bottom')
            call f%location%setCurrentText('side')
            call f%ids%setText('1 2')
            call f%sides%setText('3 3')
            call f%store%click()
        end associate
        args=object('{'//mesh//',"name":"Bottom","limit":1}')
        call execute_operation(w,'inspect_sets',args,result)
        page=result%arrayValue('sides')
        call check_result(ut,ti,group,'Native side set is paged by member in the Assistant',result%boolValue('ok').and. &
            page%size()==1.and.page%intAt(0)==3.and.result%boolValue('has_more').and.document_undo_stamp(w%document)/=before)
        call page%delete()
        call check_result(ut,ti,group,'Only named set writes require review',requires_approval('edit_set',args).and. &
            .not.requires_approval('inspect_sets',args).and..not.requires_approval('set_field_view',args))
        call result%delete()
        call args%delete()
        call issue(w,result,'{"command":"model.undo"}')
        call check_result(ut,ti,group,'One Undo restores the field source',result%boolValue('ok').and. &
            document_undo_stamp(w%document)==before)
        call result%delete()
        call issue(w,result,'{"command":"mesh.sets","arguments":{'//mesh//',"name":"Invalid","action":"add","location":"node","ids":[7]}}')
        call check_result(ut,ti,group,'Out-of-range IDs do not edit the source',.not.result%boolValue('ok').and. &
            document_undo_stamp(w%document)==before)
        call result%delete()
        args=object('{'//mesh//',"name":"T"}')
        call execute_operation(w,'inspect_fields',args,result)
        call check_result(ut,ti,group,'Exact scalar range and unit without field data',result%boolValue('ok').and. &
            result%stringValue('unit')=='K'.and.result%doubleValue('minimum')==10.and.result%doubleValue('maximum')==60.and. &
            .not.result%contains('values'))
        call result%delete()
        call args%delete()
        call activate_command(w,field_view_command)
        call w%field_tool%names%setCurrentText('T')
        call check_result(ut,ti,group,'GUI displays a nodal field without remeshing',w%document%field_visible().and. &
            w%document%mesh_count()==1.and.w%display%meshes)
        call w%strip%dismiss_editor()
        call issue(w,result,'{"command":"mesh.fields","arguments":{'//mesh//',"name":"T","palette":"plasma","lower":5,"upper":80}}')
        call check_result(ut,ti,group,'Registered field view updates the same range and palette',result%boolValue('ok').and. &
            result%stringValue('palette')=='plasma'.and.result%doubleValue('upper')==80.and..not.result%boolValue('automatic'))
        call result%delete()
        call issue(w,result,'{"command":"mesh.probe","arguments":{'//mesh//',"name":"T","row":4,"include_sets":true}}')
        page=result%arrayValue('values')
        call check_result(ut,ti,group,'A single result row includes unit and memberships',result%boolValue('ok').and. &
            result%stringValue('unit')=='K'.and.page%size()==1.and.page%doubleAt(0)==40.and.result%intValue('set_count')==1)
        call page%delete()
        call result%delete()
        call activate_command(w,field_probe_command)
        call w%field_tool%row%setValue(4)
        call check_result(ut,ti,group,'Native exact probe agrees with the Assistant', &
            index(w%field_tool%values%text(),'40')>0.and.index(w%field_tool%values%text(),'K')>0.and. &
            index(w%field_tool%values%text(),'Supports')>0)
        call w%strip%dismiss_editor()
        call issue(w,result,'{"command":"mesh.fields","arguments":{'//mesh//',"name":""}}')
        call check_result(ut,ti,group,'Display and probes leave tabs and history untouched',result%boolValue('ok').and. &
            .not.w%document%field_visible().and.document_undo_stamp(w%document)==before.and.w%project_tabs%count()==tabs)
        call result%delete()
        call check_solver()
        call check_playback()
        call check_tab_scope()
        call finish()
    contains
        subroutine check_solver()
            type(simulation) :: solver
            type(diagnostic) :: err
            character(:),allocatable :: token,previous
            integer :: mesh_mode

            before=document_undo_stamp(w%document)
            mesh_mode=w%widgets%ribbon%mesh_updates%currentIndex()
            args=object('{}')
            call execute_operation(w,'inspect_simulation',args,result)
            call check_result(ut,ti,group,'Simulation state is readable without a solver or tool approval', &
                result%boolValue('ok').and..not.result%boolValue('connected').and..not.requires_approval('inspect_simulation',args))
            call result%delete()
            call solver%connect(start_solver,read_solver)
            call connect_solver(w,grid,solver,err)
            call execute_operation(w,'inspect_simulation',args,result)
            previous=result%stringValue('generation')
            call check_result(ut,ti,group,'Explicit local connection enables Run and keeps the Assistant read-only', &
                err%ok.and.result%boolValue('connected').and..not.result%boolValue('allow_assistant').and. &
                w%widgets%ribbon%simulation_run%isEnabled().and..not.w%widgets%ribbon%simulation_stop%isEnabled().and. &
                .not.w%widgets%ribbon%simulation_accept%isEnabled())
            call result%delete()
            call args%delete()
            args=object('{"action":"deferred","generation":"'//previous//'"}')
            call execute_operation(w,'set_simulation',args,result)
            call check_result(ut,ti,group,'The raw tool cannot bypass host permissions', &
                requires_approval('set_simulation',args).and..not.result%boolValue('ok').and.w%simulation%policy==mesh_manual)
            call result%delete()
            call args%delete()
            call disconnect_solver(w)
            call solver%connect(start_solver,read_solver)
            call connect_solver(w,grid,solver,err,allow_assistant=.true.)
            call issue(w,result,'{"command":"simulation.status"}')
            token=result%stringValue('generation')
            ready=err%ok.and.result%boolValue('allow_assistant').and.len(token)>0
            call result%delete()
            call issue(w,result,'{"command":"simulation.deferred","arguments":{"generation":"'//previous//'"}}')
            call check_result(ut,ti,group,'A prior connection cannot authorize a solver action',ready.and. &
                token/=previous.and..not.result%boolValue('ok').and.w%simulation%policy==mesh_manual)
            call result%delete()
            args=object('{"action":"run","generation":"'//token//'","executable":"external"}')
            call execute_operation(w,'set_simulation',args,result)
            call check_result(ut,ti,group,'No external command may be supplied by the Assistant', &
                .not.result%boolValue('ok').and..not.w%simulation%running)
            call result%delete()
            call args%delete()
            call issue(w,result,'{"command":"simulation.deferred","arguments":{"generation":"'//token//'"}}')
            call check_result(ut,ti,group,'Registered policy change updates the Simulation group independently', &
                result%boolValue('ok').and.result%stringValue('policy')=='deferred'.and. &
                w%widgets%ribbon%simulation_updates%currentIndex()==mesh_deferred.and. &
                w%widgets%ribbon%mesh_updates%currentIndex()==mesh_mode)
            call result%delete()
            call w%widgets%ribbon%simulation_updates%setCurrentIndex(mesh_manual)
            ready=w%simulation%policy==mesh_manual
            call issue(w,result,'{"command":"simulation.status"}')
            token=result%stringValue('generation')
            call result%delete()
            call issue(w,result,'{"command":"simulation.run","arguments":{"generation":"'//token//'"}}')
            ready=ready.and.result%boolValue('ok').and.w%widgets%ribbon%simulation_stop%isEnabled()
            token=result%stringValue('generation')
            call result%delete()
            call issue(w,result,'{"command":"simulation.stop","arguments":{"generation":"'//token//'"}}')
            call check_result(ut,ti,group,'Run and Stop through the registry control only the connected solver', &
                ready.and.result%boolValue('ok').and.result%stringValue('status')=='Cancelled')
            call result%delete()
            call disconnect_solver(w)
            call check_result(ut,ti,group,'Changing the policy and disconnecting leave history unchanged', &
                ready.and..not.w%widgets%ribbon%simulation_run%isEnabled().and.document_undo_stamp(w%document)==before)
        end subroutine

        subroutine check_tab_scope()
            type(simulation) :: solver
            type(diagnostic) :: err
            character(:),allocatable :: token
            integer :: first,opened

            first=w%project_tabs%active
            before=document_undo_stamp(w%document)
            call solver%connect(start_solver,read_solver)
            call connect_solver(w,grid,solver,err,allow_assistant=.true.)
            call issue(w,result,'{"command":"simulation.status"}')
            token=result%stringValue('generation')
            ready=err%ok.and.result%boolValue('allow_assistant').and.len(token)>0
            call result%delete()
            call issue(w,result,'{"command":"simulation.run","arguments":{"generation":"'//token//'"}}')
            token=result%stringValue('generation')
            ready=ready.and.result%boolValue('ok').and.result%boolValue('running').and.len(token)>0
            call result%delete()
            call issue(w,result,'{"command":"project.new","arguments":{"new_tab":true}}')
            opened=w%project_tabs%active
            ready=ready.and.result%boolValue('ok').and.opened/=first
            call result%delete()
            call issue(w,result,'{"command":"simulation.status"}')
            call check_result(ut,ti,group,'Another tab in the same folder inherits neither the worker nor its permission', &
                ready.and.result%boolValue('ok').and..not.result%boolValue('connected').and..not.result%boolValue('running').and. &
                .not.result%boolValue('allow_assistant').and..not.result%contains('generation'))
            call result%delete()
            call issue(w,result,'{"command":"simulation.stop","arguments":{"generation":"'//token//'"}}')
            call check_result(ut,ti,group,'A queued action from the original tab is rejected', &
                .not.result%boolValue('ok').and.w%project_tabs%active/=first)
            call result%delete()
            if(opened/=first)call close_project_tab(w,opened)
            call issue(w,result,'{"command":"simulation.status"}')
            call check_result(ut,ti,group,'Returning to the original tab restores its history without reauthorizing a solver', &
                result%boolValue('ok').and..not.result%boolValue('connected').and..not.result%boolValue('allow_assistant').and. &
                w%project_tabs%active==first.and.document_undo_stamp(w%document)==before.and.w%document%mesh_count()==1)
            call result%delete()
            call disconnect_solver(w)
        end subroutine check_tab_scope

        subroutine check_playback()
            character(*),parameter :: playback='{"command":"mesh.fields","arguments":{'//mesh//',"name":"T","action":"playback",'
            type(analysis_data) :: data
            type(QJsonArray) :: times
            integer(int64) :: revision

            call project%analysis(grid,data,revision)
            call data%append_step(0.0_rk,fields=['T'])
            call data%update_field('T',[20,30,40,50,60,70]*1.0_rk)
            call data%append_step(1.0_rk)
            call data%update_field('T',[40,50,60,70,80,90]*1.0_rk)
            call data%append_step(3.0_rk)
            call project%set_series(grid,data,revision)
            before=document_undo_stamp(w%document)
            args=object('{'//mesh//',"name":"T"}')
            call execute_operation(w,'inspect_fields',args,result)
            call check_result(ut,ti,group,'Recorded metadata includes time bounds without sending samples',project%err%ok.and. &
                result%boolValue('transient').and.result%intValue('steps')==3.and.result%doubleValue('last_time')==3.and. &
                result%stringValue('time_unit')=='s'.and..not.result%contains('values'))
            call result%delete()
            call args%delete()
            call activate_command(w,field_view_command)
            associate(f=>w%field_tool,t=>w%document%timeline)
                call f%names%setCurrentText('T')
                call f%range%setCurrentText('Global range')
                call f%timeline%click()
                call f%scrub%setValue(2)
                call check_result(ut,ti,group,'Native scrubber preserves an all-step range',t%step==2.and.t%time==1.and. &
                    f%step%value()==2.and.t%global_range.and.w%document%field_view%lower==10.and.w%document%field_view%upper==90)
                call f%play%click()
                ready=t%playing
                call f%play%click()
                call check_result(ut,ti,group,'Play and pause use the same timeline',ready.and..not.t%playing)
                call issue(w,result,playback//'"time":2,"interpolate":true,"speed":0.5,"loop":true}}')
                call check_result(ut,ti,group,'Assistant time and speed synchronize with native controls',result%boolValue('ok').and. &
                    t%time==2.and.t%speed==0.5_rk.and.f%interpolate%isChecked().and.f%loop%isChecked())
                call result%delete()
                call issue(w,result,playback//'"step":2,"time":1}}')
                call check_result(ut,ti,group,'Ambiguous seek leaves the active frame unchanged',.not.result%boolValue('ok').and.t%time==2)
                call result%delete()
                call w%strip%dismiss_editor()
                call activate_command(w,field_probe_command)
                call f%row%setValue(4)
                call f%history%click()
                call check_result(ut,ti,group,'Probe history uses actual times and the displayed interpolated value', &
                    f%chart_count==3.and.index(f%values%text(),'60')>0.and.index(f%chart_title,'K')>0.and. &
                    all(f%chart_limits==[0,3,40,70]))
                call issue(w,result,'{"command":"mesh.probe","arguments":{'//mesh//',"name":"T","row":4,"history":true,"offset":1,"limit":1}}')
                page=result%arrayValue('values')
                times=result%arrayValue('times')
                call check_result(ut,ti,group,'History pages return only the requested row and step',result%boolValue('ok').and. &
                    page%size()==1.and.page%doubleAt(0)==50.and.times%doubleAt(0)==1.and.result%boolValue('has_more'))
                call page%delete()
                call times%delete()
                call result%delete()
                call issue(w,result,playback//'"step":1}}')
                call check_result(ut,ti,group,'Seek refreshes an open probe and preserves set membership',result%boolValue('ok').and. &
                    index(f%values%text(),'40')>0.and.index(f%values%text(),'Supports')>0)
                call result%delete()
                call w%strip%dismiss_editor()
                call check_result(ut,ti,group,'Closing the chart releases points without recording view changes', &
                    .not.allocated(f%chart_x).and.document_undo_stamp(w%document)==before.and.w%document%mesh_count()==1)
            end associate
        end subroutine check_playback

        subroutine finish()
            ! Leave the single throwaway document clean before closing Qt.
            call w%document%mark_saved()
            call w%window%delete()
        end subroutine finish
    end subroutine

    subroutine start_solver(fields)
        type(analysis_data), intent(inout) :: fields
        integer :: i

        call fields%add_field('T','node',[(real(i,rk),i=1,fields%entity_count('node'))],'K')
    end subroutine

    subroutine read_solver(fields,time,available,finished,progress)
        type(analysis_data), intent(inout) :: fields
        real(rk), intent(out) :: time,progress
        logical, intent(out) :: available,finished

        time=0
        progress=1
        available=fields%field_count()>0
        finished=.true.
    end subroutine

end module test_studio_field_tools
