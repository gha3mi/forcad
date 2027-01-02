module test_studio_simulation_api
    use, intrinsic :: iso_fortran_env, only: int64
    use forcad_core, only: rk, analysis_data, simulation, surface
    use forcad_studio, only: application, document_t => document, target_t => target
    use forunittest, only: unit_tests
    use qt, only: QApplication_processEvents
    use test_studio_checks, only: check_result, require_result, poll_events
    implicit none(type, external)
    private
    public :: run_simulation_api_tests
    integer, parameter, public :: simulation_api_checks = 25
    character(*), parameter :: topic = 'studio_simulation_api'
    integer :: preparations, origin_node, releases

contains

    ! Preparation and release run on the document thread. Workers use
    ! their own result buffer and never touch project data or test counters.
    subroutine prepare(project,item,inputs)
        type(document_t), target, intent(inout) :: project
        type(target_t), intent(in) :: item
        type(analysis_data), intent(inout) :: inputs

        preparations=preparations+1
        if(inputs%set_id('Support')/=0)return
        origin_node=0
        call project%visit_mesh(item,locate_origin)
        if(origin_node>0)call inputs%add_set('Support','node',[origin_node])
    end subroutine

    subroutine locate_origin(points,cells,node_offset,cell_offset,revision)
        real(rk), intent(in) :: points(:,:)
        integer, intent(in) :: cells(:,:),node_offset,cell_offset
        integer(int64), intent(in) :: revision
        integer :: i

        if(revision<0.or.cell_offset<0.or.size(cells,1)==0)return
        do i=1,size(points,1)
            if(all(abs(points(i,:))<1e-12_rk))origin_node=node_offset+i
        end do
    end subroutine

    subroutine start(fields)
        type(analysis_data), intent(inout) :: fields
        integer :: i,n,support

        support=fields%set_member(fields%set_id('Support'),1)
        n=fields%entity_count('node')
        call fields%add_field('Temperature','node',[(100.0_rk*support+i-1,i=1,n)],'K')
    end subroutine

    subroutine read_result(fields,time,available,finished,progress)
        type(analysis_data), intent(inout) :: fields
        real(rk), intent(out) :: time,progress
        logical, intent(out) :: available,finished
        real(rk) :: next
        integer :: i

        next=fields%value(fields%field_id('Temperature'),1,1)+1
        call fields%update_field('Temperature',[(next+i-1,i=1,fields%entity_count('node'))])
        time=mod(next,100.0_rk)
        progress=time/3
        available=.true.
        finished=time>=3
    end subroutine

    ! Use the private input snapshot to select a repeatable worker outcome.
    ! Node 1 fails after one good sample, 2 succeeds and 3 stays in flight.
    subroutine read_controlled(fields,time,available,finished,progress)
        type(analysis_data), intent(inout) :: fields
        real(rk), intent(out) :: time,progress
        logical, intent(out) :: available,finished
        integer :: support

        support=fields%set_member(fields%set_id('Support'),1)
        if(support==3)then
            time=0
            progress=0
            available=.false.
            finished=.false.
            return
        end if
        call read_result(fields,time,available,finished,progress)
        if(support==1.and.time==2)progress=2
    end subroutine read_controlled

    subroutine release()
        releases=releases+1
    end subroutine release

    subroutine start_spline(fields)
        type(analysis_data), intent(inout) :: fields
        integer :: i

        call fields%add_field('Potential','coefficient',[(real(i,rk),i=1,fields%entity_count('coefficient'))])
    end subroutine

    subroutine read_spline(fields,time,available,finished,progress)
        type(analysis_data), intent(inout) :: fields
        real(rk), intent(out) :: time,progress
        logical, intent(out) :: available,finished

        time=0
        progress=1
        available=fields%field_id('Potential')>0
        finished=.true.
    end subroutine

    ! Wait for an observed state rather than relying on a specific machine's
    ! thread speed. Supplying a run count prevents accepting the previous run.
    logical function reached(app,state,minimum) result(ok)
        type(application), intent(inout) :: app
        character(*), intent(in) :: state
        integer, optional, intent(in) :: minimum
        integer(int64) :: started

        started=0
        ok=.false.
        do while(poll_events(started))
            ok=app%simulation_status()==state
            if(present(minimum))ok=ok.and.preparations>=minimum
            if(ok)return
        end do
    end function reached

    logical function accepted(project,item,expected) result(ok)
        type(document_t), target, intent(inout) :: project
        type(target_t), intent(in) :: item
        real(rk), intent(in) :: expected
        real(rk), allocatable :: probe(:)

        call project%probe_field(item,'Temperature',2,probe,step=3)
        ok=project%err%ok.and.allocated(probe)
        if(ok)ok=abs(probe(1)-expected)<1e-12_rk
    end function

    subroutine run_simulation_api_tests(ut,ti,folder)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        character(*), intent(in) :: folder
        type(application) :: app
        type(document_t), pointer :: project
        type(simulation) :: solver
        type(surface) :: panel
        type(target_t) :: patch,grid,rebuilt
        character(:), allocatable :: path
        logical :: ok

        preparations=0
        path=folder//'simulation.fcad'
        call app%initialize()
        call app%new_project(folder)
        project=>app%document()
        if(.not.require_result(ut,ti,topic,'Borrow a live Studio document',associated(project)))return
        call panel%rectangle([2.0_rk,1.0_rk],[2,2])
        call project%add(panel,patch,'Panel')
        call project%generate_mesh(patch,[2,2],grid)
        call project%add_set(grid,'Support','node',[1])
        call app%refresh()
        call check_registration()
        call check_live_fields()
        call check_cancellation()
        call check_update_policy()
        call check_remeshing()
        call project%save(path)
        nullify(project)
        call app%close_project()
        call app%open(path)
        ok=app%err%ok.and.app%simulation_status()=='Disconnected'
        project=>app%document()
        if(.not.require_result(ut,ti,topic,'Reopening a saved automatic policy never connects a solver', &
            ok.and.associated(project)))return
        call check_spline_dependencies()
        call check_worker_lifecycle()
        call app%close()
    contains

        subroutine check_registration()
            type(document_t), target :: loaded
            type(analysis_data) :: data
            integer(int64) :: before,after
            integer :: i

            call app%view%set_layers(geometry=.true.,meshes=.false.,render=.false.)
            before=project%revision()
            call solver%connect(start,read_result)
            call app%connect_simulation(grid,solver,prepare,policy='manual',capacity=8)
            call check_result(ut,ti,topic,'Manual registration transfers the solver without running it', &
                app%err%ok.and..not.solver%connected().and.preparations==0)
            call app%simulation('run')
            ok=reached(app,'Current',1)
            call project%analysis(grid,data)
            call check_result(ut,ti,topic,'A hidden source can finish without edits or an existing field', &
                ok.and.preparations==1.and.project%revision()==before.and.data%field_count()==0)
            call app%simulation('accept')
            ok=app%err%ok
            call check_result(ut,ti,topic,'Accept publishes all three samples',ok.and.accepted(project,grid,104.0_rk))
            after=project%revision()
            call app%simulation('accept')
            call check_result(ut,ti,topic,'A completed recording can be accepted only once', &
                app%err%has_error().and.project%revision()==after)
            call project%save(path)
            call loaded%open(path)
            ok=loaded%err%ok
            call check_result(ut,ti,topic,'Accepted samples reopen without a solver',ok.and.accepted(loaded,grid,104.0_rk))
            call project%undo()
            call project%analysis(grid,data)
            call check_result(ut,ti,topic,'One Undo removes the entire recording but keeps the inputs', &
                project%revision()==before.and.data%field_count()==0.and.data%set_id('Support')>0)
            call project%redo()
            call project%add_field(grid,'Other','node',[(real(i,rk),i=1,data%entity_count('node'))])
            call app%refresh()
        end subroutine check_registration

        subroutine check_live_fields()
            real(rk), allocatable :: probe(:)
            integer(int64) :: before
            integer :: runs

            call app%view%set_layers(geometry=.false.,meshes=.true.,render=.false.)
            call app%view%set_field_view(grid,'Temperature')
            before=project%revision()
            runs=preparations
            call app%simulation('run')
            ok=reached(app,'Current',runs+1)
            call project%probe_field(grid,'Temperature',1,probe)
            ok=ok.and.project%err%ok.and.allocated(probe)
            if(ok)ok=abs(probe(1)-103)<1e-12_rk
            call check_result(ut,ti,topic,'Live results update a visible field without creating a document edit', &
                ok.and.project%revision()==before)
            call project%probe_field(grid,'Other',2,probe)
            ok=project%err%ok.and.allocated(probe)
            if(ok)ok=abs(probe(1)-2)<1e-12_rk
            call check_result(ut,ti,topic,'A live subset preserves other data attached to the same mesh',ok)
        end subroutine check_live_fields

        subroutine check_cancellation()
            integer(int64) :: before,started

            call app%simulation('invalidate')
            call check_result(ut,ti,topic,'Explicit input changes invalidate manual results', &
                app%err%ok.and.app%simulation_status()=='Outdated')
            before=project%revision()
            call app%simulation('run')
            ok=app%err%ok
            call app%simulation('stop')
            ok=ok.and.app%err%ok
            call app%simulation('accept')
            call check_result(ut,ti,topic,'A cancelled run cannot publish a late result', &
                ok.and.app%err%has_error().and.app%simulation_status()=='Cancelled'.and.project%revision()==before)

            ! Stop is asynchronous. Do not edit the next input until its new
            ! computation has actually started on the same connection.
            started=0
            do while(poll_events(started))
                call app%simulation('run')
                if(app%err%ok)exit
            end do
            ok=app%err%ok.and.app%simulation_status()=='Running'
            call project%update_set(grid,'Support',[2])
            call app%refresh()
            before=project%revision()
            ok=ok.and.app%simulation_status()=='Outdated'
            call app%simulation('accept')
            call check_result(ut,ti,topic,'An input edit blocks acceptance of the in-flight calculation', &
                ok.and.app%err%has_error().and.project%revision()==before)
        end subroutine check_cancellation

        subroutine check_update_policy()
            real(rk), allocatable :: probe(:)
            integer :: runs,i

            runs=preparations
            call app%simulation('automatic')
            call project%update_set(grid,'Support',[3])
            call app%refresh()
            ok=reached(app,'Current',runs+1)
            call project%probe_field(grid,'Temperature',1,probe)
            ok=ok.and.project%err%ok.and.allocated(probe)
            if(ok)ok=abs(probe(1)-303)<1e-12_rk
            call check_result(ut,ti,topic,'Automatic mode publishes only the replacement run after cancellation',ok)
            runs=preparations
            call project%add_field(patch,'Unrelated','coefficient',[0,0,1,1]*1.0_rk)
            call app%refresh()
            call app%view%fit()
            call QApplication_processEvents()
            call check_result(ut,ti,topic,'Camera and unrelated field edits leave the computation current', &
                preparations==runs.and.app%simulation_status()=='Current')
            call app%simulation('deferred')
            do i=4,6
                call project%update_set(grid,'Support',[i])
                call app%refresh()
                call QApplication_processEvents()
            end do
            ok=reached(app,'Current',runs+1)
            call check_result(ut,ti,topic,'Deferred edits launch only the latest request',ok.and.preparations==runs+1)
            call app%simulation('accept')
            ok=app%err%ok
            call check_result(ut,ti,topic,'The published result uses the final support node', &
                ok.and.accepted(project,grid,604.0_rk))
        end subroutine check_update_policy

        subroutine check_remeshing()
            integer :: runs

            call app%simulation('automatic')
            runs=preparations
            call panel%rectangle([3.0_rk,1.0_rk],[2,2])
            ! Reverse U without changing cell counts. The origin moves from node 1 to 3.
            call project%replace(patch,panel%reverse(1))
            call app%refresh()
            ok=reached(app,'Waiting')
            call check_result(ut,ti,topic,'An automatic solver waits for a manual mesh rebuild',ok.and.preparations==runs)
            call project%update_meshes()
            call app%refresh()
            ok=reached(app,'Current',runs+1)
            call check_result(ut,ti,topic,'The host re-establishes the boundary after remeshing', &
                ok.and.preparations==runs+1.and.origin_node==3.and.project%mesh_count()==1)
            call app%disconnect_simulation()

            ! Repeat with no host preparation. Identical counts cannot make
            ! the previous region's explicit node IDs safe to reuse.
            call project%add_set(grid,'Support','node',[2])
            call solver%connect(start,read_result)
            call app%connect_simulation(grid,solver,policy='automatic')
            call project%generate_mesh(grid,[2,2],rebuilt)
            call app%refresh()
            ok=reached(app,'Needs input')
            call check_result(ut,ti,topic,'An unresolved boundary blocks automatic updates after equal-size remeshing', &
                ok.and.project%exists(rebuilt))
            call app%disconnect_simulation()
        end subroutine check_remeshing

        subroutine check_spline_dependencies()
            real(rk), allocatable :: probe(:)

            call solver%connect(start_spline,read_spline)
            call app%connect_simulation(patch,solver,policy='project',dependencies=[rebuilt])
            call project%add_set(rebuilt,'Edge','node',[1])
            call app%refresh()
            ok=reached(app,'Current')
            call app%simulation('accept')
            ok=ok.and.app%err%ok
            call project%probe_field(patch,'Potential',2,probe,step=1)
            ok=ok.and.project%err%ok.and.allocated(probe)
            if(ok)ok=abs(probe(1)-2)<1e-12_rk
            call check_result(ut,ti,topic,'A declared dependency triggers the saved policy on spline coefficients',ok)
            call app%disconnect_simulation()
            call solver%connect(start_spline,read_spline)
            call app%connect_simulation(patch,solver,policy='automatic')
            call project%generate_mesh(rebuilt,[4,4],grid)
            ok=project%err%ok
            call app%refresh()
            call QApplication_processEvents()
            call check_result(ut,ti,topic,'Changing only a display mesh leaves the spline solver idle', &
                ok.and.app%simulation_status()=='Ready')
        end subroutine check_spline_dependencies

        subroutine check_worker_lifecycle()
            integer(int64) :: before
            integer :: cycle_number
            logical :: failed_safely,recovered

            call app%disconnect_simulation()
            releases=0
            call project%add_set(grid,'Support','node',[1])
            call solver%connect(start,read_controlled,release=release)
            call app%connect_simulation(grid,solver,capacity=3)
            failed_safely=app%err%ok
            recovered=.true.
            do cycle_number=1,2
                if(cycle_number>1)call project%update_set(grid,'Support',[1])
                before=project%revision()
                call app%simulation('run')
                ok=reached(app,'Failed')
                failed_safely=failed_safely.and.ok.and.app%err%has_error()
                call app%simulation('accept')
                failed_safely=failed_safely.and.app%err%has_error().and.project%revision()==before
                call project%update_set(grid,'Support',[2])
                call app%simulation('run')
                ok=reached(app,'Current')
                call app%simulation('accept')
                recovered=recovered.and.ok.and.app%err%ok.and.accepted(project,grid,204.0_rk)
            end do
            call check_result(ut,ti,topic,'Repeated solver errors cannot publish partial recordings',failed_safely)
            call check_result(ut,ti,topic,'The same connection recovers after each corrected input',recovered.and.releases==0)
            call project%update_set(grid,'Support',[3])
            call project%save(path)
            call app%simulation('run')
            ok=reached(app,'Running')
            nullify(project)
            call app%close_project()
            call check_result(ut,ti,topic,'Closing during a run disconnects and releases the host once', &
                ok.and.app%err%ok.and.app%simulation_status()=='Disconnected'.and.releases==1)
        end subroutine check_worker_lifecycle
    end subroutine run_simulation_api_tests
end module test_studio_simulation_api
