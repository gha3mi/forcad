module test_studio_direct_view
    use test_studio_checks, only: check_result,require_result
    use forunittest, only: unit_tests
    implicit none(type,external)
    private
    integer,parameter,public :: direct_view_checks=20
    character(*),parameter :: check_group='studio_direct_view'
    public :: run_direct_view_tests

contains

    subroutine run_direct_view_tests(ut, ti)
        use, intrinsic :: iso_fortran_env, only: int64
        use qt, only: QApplication_processEvents, QThread_msleep, QJsonObject, QTemporaryDir
        use forcad_core, only: rk, surface, volume
        use forcad_render, only: camera_t => camera, ray_hit, render_settings, material
        use forcad_studio, only: application, document_t => document, target, selection_t => selection
        use forcad_studio_ui, only: invoke_command
        use forcad_studio_commands, only: physical_knots_command, world_grid_command, clear_selection_command, &
            control_net_layer_command
        use forcad_studio_application, only: application_workspace
        use forcad_studio_state, only: studio_t
        use forcad_studio_edit_history, only: document_undo_stamp
        use forcad_studio_mcp_view, only: inspect_view, set_workspace
        use forcad_studio_mcp_arguments, only: insert_numbers
        use forcad_studio_visibility, only: prepare_visibility
        use forcad_studio_display_cache, only: viewport_shadow_cache
        use test_studio_assistant_requests, only: object
        type(application) :: app
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(target) :: box
        type(selection_t) :: chosen
        integer(int64) :: frame,started,taken
        type(volume) :: block
        type(material) :: paint
        type(QTemporaryDir) :: temp
        type(studio_t), pointer :: state
        type(document_t), pointer :: doc
        type(viewport_shadow_cache) :: cache
        type(camera_t) :: lens
        type(ray_hit) :: info
        type(surface) :: arch
        type(target) :: hit, panel
        type(QJsonObject) :: args, response, item
        integer(int64) :: stamp, revision
        integer :: i
        character(:), allocatable :: error
        real(rk), parameter :: tol=1.0e-8_rk, u=1.0_rk/32
        real(rk) :: xyz(3), screen(3), points(6,3), angles(2), pan(2), zoom
        logical :: ready

        temp=QTemporaryDir()
        if(.not.require_result(ut,ti,check_group,'Create direct view test directory',temp%isValid()))return
        call app%initialize()
        call app%new_project(temp%path())
        call QApplication_processEvents()
        state=>application_workspace(app)
        doc=>app%document()
        if(.not.require_result(ut,ti,check_group,'Direct view has a current project',associated(doc)))return
        call block%box([20.0_rk,40.0_rk,5.0_rk],[2,2,2])
        call doc%add(block,box,'Solid')
        call app%refresh()
        call app%view%set_sampling(samples=1,render_samples=1,adaptive=.false.,auto_fps=.false.)
        stamp=document_undo_stamp(state%document)
        call app%view%set_layers(geometry=.true., meshes=.false., render=.false., controls=.false.)
        call app%view%set_camera(perspective=.false.)
        call app%view%set_orientation('top')
        call app%view%fit()
        args=object('{"pick_mode":"face","view_options":{"direct_nurbs":1}}')
        response=QJsonObject()
        call set_workspace(state,args,response,error)
        call args%delete()
        call response%delete()
        call settle()
        ready=len(error)==0.and.app%view%settled().and.allocated(state%display_cache%lights)
        if(ready)ready=allocated(state%display_cache%lights%shadows)
        if(ready)ready=state%display_cache%lights%shadows%index%direct_count()==6
        if(ready)ready=state%display_cache%lights%shadows%index%count()==6
        if(.not.require_result(ut,ti,check_group,'Direct visibility owns only six box spans without Render',ready))then
            call app%save_as(temp%path()//'/direct.fcad')
            call app%close()
            call temp%delete()
            return
        end if
        revision=state%display_cache%lights%shadows%index%revision()
        lens=app%view%camera()
        xyz=[15.0_rk,30.0_rk,5.0_rk]
        screen=lens%project(xyz)
        hit=app%view%pick(screen(1),screen(2),info)
        call check_result(ut,ti,check_group,'Orthographic CAD picks return world position, source face and UVW', &
            hit%rank==3.and.hit%id==box%id.and.hit%item==6.and.info%direct.and..not.info%unresolved.and. &
            norm2(info%point-xyz)<tol.and.norm2(info%uvw-[0.75_rk,0.75_rk,1.0_rk])<tol)
        args=QJsonObject()
        call insert_numbers(args,'pick',screen(:2))
        response=QJsonObject()
        call inspect_view(state,args,response,error)
        item=response%objectValue('pick')
        call check_result(ut,ti,check_group,'Assistant and Studio identify the same CAD face without an edit', &
            len(error)==0.and.item%boolValue('direct').and.item%intValue('id')==hit%id.and. &
            item%intValue('index')==hit%item.and.item%contains('parameters').and.document_undo_stamp(state%document)==stamp)
        call args%delete()
        call response%delete()
        call item%delete()

        allocate(state%display_cache%events)
        frame=state%last_frame
        call chosen%add(hit)
        call app%view%select(chosen)
        call settle()
        call app%view%set_layers(controls=.true.)
        call invoke_command(state,control_net_layer_command)
        call invoke_command(state,physical_knots_command)
        call invoke_command(state,world_grid_command)
        call settle()
        call check_result(ut,ti,check_group,'Selection and guides reuse opaque coverage and the direct index', &
            state%last_frame==frame.and.allocated(state%display_cache%visible%depth).and. &
            state%display_cache%lights%shadows%index%revision()==revision.and.state%display_cache%events%overlays>0)
        if(allocated(state%display_cache%visible%depth))deallocate(state%display_cache%visible%depth)
        call invoke_command(state,control_net_layer_command)
        call invoke_command(state,physical_knots_command)
        call invoke_command(state,world_grid_command)
        call app%view%set_layers(controls=.false.)
        call settle()
        call invoke_command(state,clear_selection_command)
        call settle()
        associate(e=>state%display_cache%events)
            call check_result(ut,ti,check_group,'Coverage fallback and clear preserve the scene without shading', &
                e%fallback>0.and.e%scenes==0.and.e%shading==0.and.e%resets==0.and.state%last_frame==frame)
        end associate
        call state%surface%update()
        call app%view%select(chosen)
        call settle()
        call check_result(ut,ti,check_group,'A selection cannot hide a pending scene change',state%last_frame/=frame)
        frame=state%last_frame
        call invoke_command(state,clear_selection_command)
        call state%surface%update()
        call settle()
        call check_result(ut,ti,check_group,'Scene changes supersede pending selection feedback',state%last_frame/=frame)
        deallocate(state%display_cache%events)
        paint%rgb=[20,60,120]
        paint%metallic=0.25_rk
        call doc%set_material(box,paint,'Coating')
        call app%refresh()
        call settle()
        lens=app%view%camera()
        screen=lens%project(xyz)
        hit=app%view%pick(screen(1),screen(2),info)
        ready=doc%err%ok.and.hit%id==box%id.and.info%direct
        if(ready)ready=state%display_cache%lights%shadows%index%revision()==revision
        call check_result(ut,ti,check_group,'A material edit keeps the direct geometry index',ready)
        stamp=document_undo_stamp(state%document)

        call app%view%set_camera(perspective=.true.)
        call settle()
        lens=app%view%camera()
        screen=lens%project(xyz)
        hit=app%view%pick(screen(1),screen(2),info)
        ready=hit%id==box%id.and.info%direct.and.norm2(info%point-xyz)<tol
        if(ready)ready=state%display_cache%lights%shadows%index%revision()==revision
        call check_result(ut,ti,check_group,'Perspective reuses the direct world index',ready)
        call app%view%set_camera(perspective=.false.)
        call app%view%set_orientation('bottom')
        call settle()
        lens=app%view%camera()
        xyz(3)=0
        screen=lens%project(xyz)
        hit=app%view%pick(screen(1),screen(2),info)
        call check_result(ut,ti,check_group,'The opposite view picks the other volume boundary', &
            info%direct.and.hit%item==5.and.norm2(info%point-xyz)<tol.and.abs(info%uvw(3))<tol)

        call prepare_visibility(state,cache,ready,error,max_bytes=1_int64)
        ready=.not.ready.and.allocated(error).and.cache%index%count()==0
        if(ready)call prepare_visibility(state,cache,ready,error)
        call check_result(ut,ti,check_group,'A rejected CAD snapshot can be retried without stale geometry', &
            ready.and..not.allocated(error).and.cache%index%direct_count()==6)

        call app%view%set_orientation('top')
        call app%view%set_layers(render=.true.)
        call app%view%navigation(angles,zoom,pan)
        call app%view%set_navigation(angles,zoom/8,pan)
        call settle()
        call app%view%start_render(render_settings(samples=1,bounces=0))
        do i=1,2000
            call QApplication_processEvents()
            if(.not.app%view%render_active().or.app%view%render_state()=='finished')exit
            call QThread_msleep(5)
        end do
        ready=app%view%render_state()=='finished'
        if(ready)ready=state%display_cache%lights%output%image%unresolved==0.and. &
            state%display_cache%lights%shadows%index%revision()==revision
        call check_result(ut,ti,check_group,'Trace reuses prepared CAD geometry and completes without unresolved rays',ready)
        call app%view%stop_render()
        call app%view%start_render(render_settings(samples=4096,bounces=0))
        do i=1,2000
            call QApplication_processEvents()
            if(app%view%render_state()/='preparing')exit
            call QThread_msleep(5)
        end do
        ready=app%view%render_state()=='sampling'
        if(ready)then
            started=state%display_cache%lights%output%origin
            taken=state%display_cache%lights%output%image%samples_taken
            call app%view%select(chosen)
            call app%view%set_layers(controls=.true.)
            call invoke_command(state,physical_knots_command)
            call QApplication_processEvents()
            call invoke_command(state,physical_knots_command)
            call app%view%set_layers(controls=.false.)
            call invoke_command(state,clear_selection_command)
            call QApplication_processEvents()
            ready=app%view%render_active()
            if(ready)ready=state%display_cache%lights%output%origin==started.and. &
                state%display_cache%lights%output%image%samples_taken>=taken
        end if
        call check_result(ut,ti,check_group,'Selection and guide toggles preserve an active Trace and its samples',ready)
        call app%view%set_nurbs(.false.)
        call check_result(ut,ti,check_group,'Changing the ray path joins the worker and keeps Undo intact', &
            ready.and..not.app%view%render_active().and.document_undo_stamp(state%document)==stamp)

        ! The top edge is y=40+16u(1-u). At u=1/32 the first sampled
        ! chord lies at 40+15u, just below this click on the real surface.
        points(:,1)=[0,10,20,0,10,20]
        points(:,2)=[0,8,0,40,48,40]
        points(:,3)=10
        call arch%define([2,2,2,6,6,6]*1.0_rk,[-3,-3,1,1]*1.0_rk,points,degree=[2,1])
        call doc%add(arch,panel,'Bowed panel')
        call app%refresh()
        call app%view%set_layers(geometry=.true.,meshes=.false.,render=.false.)
        call app%view%set_orientation('top')
        call app%view%fit()
        call settle()
        lens=app%view%camera()
        xyz=[20*u,40+15.25_rk*u,10.0_rk]
        screen=lens%project(xyz)
        hit=app%view%pick(screen(1),screen(2))
        ready=hit%id==0
        call app%view%set_nurbs(.true.)
        call settle()
        hit=app%view%pick(screen(1),screen(2),info)
        call check_result(ut,ti,check_group,'A direct face pick reaches beyond the sampled silhouette', &
            ready.and.info%direct.and.hit%rank==2.and.hit%id==panel%id.and.norm2(info%point-xyz)<tol.and. &
            abs(info%uv(1)-(2+4*u))<tol)

        xyz=[10.0_rk,20.0_rk,10.0_rk]
        screen=lens%project(xyz)
        hit=app%view%pick(screen(1),screen(2),info)
        ready=info%direct.and.hit%rank==2.and.hit%id==panel%id
        paint%opacity=0.5_rk
        call doc%set_material(panel,paint,'Tint')
        call app%refresh()
        call settle()
        lens=app%view%camera()
        screen=lens%project(xyz)
        hit=app%view%pick(screen(1),screen(2),info)
        ready=ready.and.doc%err%ok.and.info%direct.and.hit%rank==2.and.hit%id==panel%id
        paint%opacity=0
        call doc%set_material(panel,paint,'Invisible')
        call app%refresh()
        call settle()
        lens=app%view%camera()
        screen=lens%project(xyz)
        hit=app%view%pick(screen(1),screen(2),info)
        call check_result(ut,ti,check_group,'A transparent face remains pickable until completely invisible', &
            ready.and.doc%err%ok.and.info%direct.and.hit%rank==3.and.hit%id==box%id)
        call doc%undo()
        call doc%set_visibility(panel,.false.)
        call app%refresh()
        call settle()
        lens=app%view%camera()
        screen=lens%project(xyz)
        hit=app%view%pick(screen(1),screen(2),info)
        call check_result(ut,ti,check_group,'Only the nearest visible CAD object may win an overlapping pick', &
            ready.and.info%direct.and.hit%rank==3.and.hit%id==box%id)
        call doc%undo()
        call app%refresh()
        call settle()
        lens=app%view%camera()
        screen=lens%project(xyz)
        hit=app%view%pick(screen(1),screen(2),info)
        ready=info%direct.and.hit%rank==2.and.hit%id==panel%id
        call doc%redo()
        call app%refresh()
        call settle()
        lens=app%view%camera()
        screen=lens%project(xyz)
        hit=app%view%pick(screen(1),screen(2),info)
        call check_result(ut,ti,check_group,'Undo and redo restore the corresponding direct scene', &
            ready.and.info%direct.and.hit%rank==3.and.hit%id==box%id)
        call app%save_as(temp%path()//'/direct.fcad')
        call app%close()
        call temp%delete()

    contains
        subroutine settle()
            integer :: attempt
            do attempt=1,2000
                call QApplication_processEvents()
                if(app%view%settled())exit
                call QThread_msleep(5)
            end do
        end subroutine
    end subroutine run_direct_view_tests

end module test_studio_direct_view
