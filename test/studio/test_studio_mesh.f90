module test_studio_mesh
    use test_studio_checks, only: check_result, require_result, setup_failed, fail_case, source_text
    use forunittest, only: unit_tests
    use forcad_core, only: rk, volume_t => volume, multipatch_volume
    use forcad_studio_mesh, only: studio_mesh_t, build_studio_mesh, build_planned_volume_mesh, stitch_studio_mesh
    use forcad_studio_multipatch, only: multipatch_join
    use forcad_studio_patch, only: studio_patch_catalog
    implicit none(type, external)
    private
    integer, parameter, public :: mesh_update_checks = 74
    integer, parameter, public :: mesh_checks = 22
    character(*), parameter :: check_group = 'studio_mesh'
    public :: run_mesh_tests,run_mesh_update_tests

contains

    subroutine check_shared_meshes(ut,ti,directory)
        use, intrinsic :: iso_fortran_env, only: int64
        use forcad_core, only: curve, surface, connection_t => connection
        use forcad_studio, only: document_t => document, target_t => target, selection_t => selection
        use forcad_studio_document, only: studio_document_t
        use forcad_studio_project_file, only: open_project_document
        use forcad_studio_fortran_export, only: export_project_fortran
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        character(*),intent(in) :: directory
        type(document_t),target :: project,reopened
        type(studio_document_t) :: loaded
        type(curve) :: line
        type(surface) :: sheet
        type(connection_t) :: seam(1)
        type(target_t) :: first,second,group,wire,panels
        type(target_t),allocatable :: findings(:)
        type(selection_t) :: members
        integer,allocatable :: cells(:),patch_ids(:),requested(:,:),resolved(:,:)
        integer(int64) :: revision
        integer :: scanned,total,inverted,near,next
        character(:),allocatable :: original,after
        real(rk) :: ends(2,3)
        real(rk),allocatable :: metrics(:,:)
        logical :: ok
        character(:),allocatable :: path,error

        call project%initialize(directory)
        ends=0
        ends(2,1)=2
        call line%define(knots_u=[0.0_rk,0.0_rk,1.0_rk,1.0_rk], points=ends, degree=1)
        call project%add(line,first,'A')
        ends(:,1)=[2,5]
        call line%define(knots_u=[0.0_rk,0.0_rk,1.0_rk,1.0_rk], points=ends, degree=1)
        call project%add(line,second,'B')
        call members%add([first,second])
        call seam(1)%define(1,2,2,1,continuity=0)
        call project%join(members,group,'Wire',seam)
        call project%generate_mesh(group,mesh=wire,patch_cells=reshape([2,3],[1,2]),conforming=.true.,synchronize=.false.)
        call check_result(ut,ti,check_group,'Curve joins accept different segment counts',project%err%ok.and.project%mesh_count()==1)

        call sheet%rectangle([2.0_rk,4.0_rk],[2,2])
        call project%add(sheet,first,'C')
        call sheet%rectangle([4.0_rk,4.0_rk],[2,2])
        call sheet%transform(offset=[2.0_rk,0.0_rk,0.0_rk])
        call project%add(sheet,second,'D')
        call members%replace([first,second])
        call project%join(members,group,'Sheet',seam)
        call project%generate_mesh(group,mesh=panels,patch_cells=reshape([2,3,4,4],[2,2]),conforming=.true.)
        call check_result(ut,ti,check_group,'Exact counts reject a mismatched seam without an explicit match request', &
            project%err%has_error().and.project%mesh_count()==1)
        call project%generate_mesh(group,mesh=panels,patch_cells=reshape([2,4,4,4],[2,2]),conforming=.true.,synchronize=.false.)
        call check_result(ut,ti,check_group,'Quad joins publish one shared mesh',project%err%ok.and.project%mesh_count()==2)
        call project%undo()
        ok=project%err%ok.and.project%mesh_count()==1
        call project%redo()
        call check_result(ut,ti,check_group,'One undo and redo restores the quad mesh',ok.and.project%err%ok.and.project%mesh_count()==2)
        call project%mesh_quality(panels,scanned,total,inverted,near,findings,cells,metrics,next,threshold=1.0_rk)
        ok=project%err%ok.and.scanned==24.and.total==24.and.inverted==0.and.near==24.and.next==16
        if(ok)ok=size(findings)==16.and.cells(9)==9.and.findings(9)%part==2.and.findings(9)%item==1
        if(ok)ok=all(shape(metrics)==[2,16]).and.project%exists(findings(9))
        call check_result(ut,ti,check_group,'Quality totals include omitted details and map across members',ok)
        call project%mesh_quality(panels,scanned,total,inverted,near,findings,cells,metrics,offset=next,threshold=1.0_rk)
        ok=project%err%ok.and.scanned==8.and.near==8
        if(ok)ok=size(findings)==8.and.cells(1)==17.and.cells(8)==24
        call check_result(ut,ti,check_group,'Quality details resume at the first missing cell',ok)
        call project%mesh_quality(panels,scanned,total,inverted,near,revision=revision,next_offset=next, &
            patch_ids=patch_ids,threshold=1.0_rk,stop_on_full=.true.)
        ok=project%err%ok.and.scanned==16.and.near==16.and.next==16
        if(ok)ok=all(patch_ids(:8)==first%id).and.all(patch_ids(9:)==second%id)
        call check_result(ut,ti,check_group,'A bounded detail page maps actual patch IDs and stops before omitted cells',ok)
        call project%mesh_quality(panels,scanned,total,inverted,near,expected_revision=revision+1_int64,offset=next)
        call check_result(ut,ti,check_group,'An obsolete mesh revision cannot resume a scan',project%err%has_error().and.scanned==0)
        call project%mesh_quality(panels,scanned,total,inverted,near,expected_revision=revision,cancelled=cancel_scan)
        call check_result(ut,ti,check_group,'Cancelled pages publish no counts',project%err%has_error().and.scanned==0.and.total==0)
        call project%mesh_quality(panels,scanned,total,inverted,near,threshold=-1.0_rk)
        call check_result(ut,ti,check_group,'Invalid quality thresholds stop before scanning',project%err%has_error().and.scanned==0)
        path=directory//'shared-grids.fcad'
        call project%save(path)
        call reopened%open(path)
        call check_result(ut,ti,check_group,'Shared line and quad grids reopen',reopened%err%ok.and.reopened%mesh_count()==2)
        call reopened%export(wire,directory//'shared-wire.vtk')
        call check_result(ut,ti,check_group,'Line export retains shared nodes and VTK line type', &
            reopened%err%ok.and.vtk_shape(directory//'shared-wire.vtk',6,5,3))
        call reopened%export(panels,directory//'shared-panels.vtk')
        call check_result(ut,ti,check_group,'Sheet export retains shared nodes and VTK quad type', &
            reopened%err%ok.and.vtk_shape(directory//'shared-panels.vtk',35,24,9))
        call open_project_document(loaded,path,error)
        if(setup_failed(ut,ti,check_group,error))return
        ok=loaded%mesh_valid(1)
        if(ok)ok=loaded%meshes(1)%connected_cells(2,2)==loaded%meshes(1)%connected_cells(3,1)
        call check_result(ut,ti,check_group,'Saved segment endpoints keep a common ID',ok)
        ok=loaded%mesh_valid(2)
        if(ok)ok=all(loaded%meshes(2)%connected_cells(2:8:2,2)==loaded%meshes(2)%connected_cells(9:21:4,1))
        call check_result(ut,ti,check_group,'Saved quad edges keep ordered common IDs',ok)
        call reopened%export_fortran(path)
        call check_result(ut,ti,check_group,'Source export refuses a project suffix',reopened%err%has_error())
        call reopened%export_fortran(path//'/unwritable.f90')
        call check_result(ut,ti,check_group,'An unavailable parent reports the write failure',reopened%err%has_error())
        path=directory//'shared-grids.f90'
        call reopened%export_fortran(path)
        if(.not.require_result(ut,ti,check_group,'Shared grids export as replayable Fortran',reopened%err%ok))return
        original=source_text(path)
        loaded%multipatches%groups(2)%validation%valid=.false.
        call export_project_fortran(loaded,path,error)
        after=source_text(path)
        call check_result(ut,ti,check_group,'Invalid joins preserve the completed export', &
            index(error,'Multipatch 2')>0.and.len(original)>0.and.len(after)==len(original).and.after==original)
        call project%generate_mesh(group,mesh=panels,patch_cells=reshape([2,3,4,4],[2,2]),conforming=.true.,synchronize=.true.)
        ok=project%err%ok
        call project%mesh_sizing(panels,requested,resolved)
        ok=ok.and.project%err%ok
        if(ok)ok=all(requested(2,:)==[3,4]).and.all(resolved(2,:)==[4,4])
        call check_result(ut,ti,check_group,'Matching preserves requested counts independently of resolved counts',ok)
    end subroutine check_shared_meshes

    logical function cancel_scan()
        cancel_scan=.true.
    end function cancel_scan

    logical function vtk_shape(path,nodes,cells,kind) result(ok)
        character(*),intent(in) :: path
        integer,intent(in) :: nodes,cells,kind
        integer :: unit,status,points,elements,cell_type
        character(128) :: line
        character(24) :: name

        ok=.false.
        open(newunit=unit,file=path,status='old',action='read',iostat=status)
        if(status/=0)return
        points=0
        do
            read(unit,'(a)',iostat=status)line
            if(status/=0)exit
            if(index(line,'POINTS ')==1)then
                read(line,*,iostat=status)name,points
                if(status/=0)exit
            end if
            if(index(line,'CELL_TYPES ')/=1)cycle
            read(line,*,iostat=status)name,elements
            if(status==0)read(unit,*,iostat=status)cell_type
            if(status==0)ok=points==nodes.and.cells==elements.and.kind==cell_type
            exit
        end do
        close(unit)
    end function vtk_shape

    subroutine run_mesh_update_tests(ut,ti,directory)
        use, intrinsic :: iso_fortran_env, only: int64
        use fordebug, only: debug
        use qt, only: QApplication_processEvents,QThread_msleep
        use forcad_studio_state, only: studio_t,initialize_state
        use forcad_studio_ui, only: build_ui,refresh_inspector,rebuild_project_tree
        use forcad_studio_edit_history, only: document_undo_stamp,undo_document_edit,redo_document_edit,document_undo_result_t
        use forcad_studio_mesh_updates, only: mesh_update_batch,prepare_mesh_updates,run_mesh_updates,publish_mesh_updates, &
            mesh_manual,mesh_automatic,mesh_deferred
        use forcad_studio_mesh_ops, only: mesh_source_t,mesh_publication_t,read_document_mesh_source,generate_document_mesh
        use forcad_studio_parametric, only: create_design_patch,edit_dimension
        use forcad_studio_dimensions, only: dimension_edit,resolve_fields
        use forcad_studio_core_primitives, only: box_shape
        use forcad_studio_scene, only: refresh_studio_scene
        use forcad_studio_units, only: unit_mm
        use forcad_studio_viewport_camera, only: frame_workspace_scene,set_viewport_orientation,live_viewport_point
        use forcad_studio_viewport_mesh, only: pick_mesh_cell
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        character(*),intent(in) :: directory
        type(studio_t),target :: s
        type(dimension_edit) :: box(3)
        type(document_undo_result_t) :: undone
        type(mesh_source_t) :: source
        type(mesh_publication_t) :: publication
        type(mesh_update_batch) :: batch
        type(debug) :: diagnostic
        character(:),allocatable :: error
        character(16),parameter :: widths(*)=[character(16)::'Width=20','2*Width','17']
        real(rk) :: values(3)
        integer(int64) :: before,edited,independent,generation,identity(3)
        integer,allocatable :: ids(:)
        integer :: i,id,driver
        logical :: changed

        call check_shared_meshes(ut,ti,directory)
        call initialize_state(s)
        call build_ui(s,empty_document=.true.)
        call s%document%set_directory(directory)
        s%document%model_unit=unit_mm
        do i=1,3
            id=s%document%patches%patch_count(3)+1
            box(i)%shape=box_shape
            box(i)%kind=3
            box(i)%variant=id
            box(i)%placement%origin(2)=50*i
            call resolve_fields(s%document%patches%design,unit_mm,3,id,[character(6)::'Width','Depth','Height'], &
                [character(16)::widths(i),'10','5'],unit_mm,box(i)%fields,values,error)
            if (setup_failed(ut, ti, check_group, error)) return
            call create_design_patch(s%document%patches,box(i),'Box',error)
            if (setup_failed(ut, ti, check_group, error)) return
            source=read_document_mesh_source(s%document,3,id,0,0)
            call generate_document_mesh(s%document,source,[2,1,1],.false.,0,publication,error, &
                target_size=merge(10.0_rk,0.0_rk,i==1))
            if (setup_failed(ut, ti, check_group, error)) return
        end do
        s%document%meshes(2)%visible=.false.
        independent=s%document%meshes(3)%content_revision
        identity=s%document%meshes%identity
        driver=s%document%patches%design%model%id('Width')
        call refresh_studio_scene(s%document%scene,s%document%patches)
        call rebuild_project_tree(s)
        call s%surface%resize(960,720)
        call set_viewport_orientation(s,6)
        call frame_workspace_scene(s)
        call picking()
        call select_box()
        call check_result(ut, ti, check_group, 'The hidden mesh layer cannot be picked',pick_cell(2)==0)
        call s%widgets%viewport_switch(2)%click()
        call check_result(ut, ti, check_group, 'Original mesh picks its second cell',pick_cell(2)==2)
        s%lens%perspective=.true.
        call check_result(ut, ti, check_group, 'Perspective picking keeps the exact off-axis hex cell',pick_cell(2)==2)
        s%lens%perspective=.false.
        before=document_undo_stamp(s%document)
        call resize_boxes('30')
        edited=document_undo_stamp(s%document)
        call check_result(ut, ti, check_group, 'Manual leaves stale cells unavailable until requested', &
            s%widgets%ribbon%mesh_updates%currentIndex()==mesh_manual.and.s%widgets%ribbon%update_meshes%isEnabled().and. &
            .not.s%mesh_updates%idle%isActive().and..not.s%document%mesh_valid(1))
        call check_result(ut, ti, check_group, 'Stale cells cannot be picked at the same position',pick_cell(2)==0)
        call s%widgets%ribbon%update_meshes%click()
        call settle()
        call check_result(ut, ti, check_group, 'Both dependent meshes update and the unrelated mesh remains',current().and. &
            s%document%meshes(1)%elements==3.and.document_undo_stamp(s%document)/=edited)
        call check_result(ut, ti, check_group, 'Fresh target sizing picks the added cell',pick_cell(3)==3)
        call undo_document_edit(s%document,undone)
        call check_result(ut, ti, check_group, &
            'Manual batch has one independent Undo',undone%changed.and.document_undo_stamp(s%document)==edited.and. &
            .not.s%document%mesh_valid(1).and..not.s%document%mesh_valid(2))
        call undo_document_edit(s%document,undone)
        call check_result(ut, ti, check_group, &
            'Undo geometry restores valid cells',current().and.document_undo_stamp(s%document)==before)

        call s%widgets%ribbon%mesh_updates%setCurrentIndex(mesh_deferred)
        call resize_boxes('40')
        generation=s%document%mesh_generation
        call resize_boxes('50')
        edited=document_undo_stamp(s%document)
        call check_result(ut, ti, check_group, &
            'Deferred keeps only the last pending request',s%mesh_updates%idle%isActive().and..not.associated(s%mesh_updates%job))
        call settle()
        call check_result(ut, ti, check_group, 'Deferred recomputes physical sizes once and retains fixed counts',current().and. &
            s%document%mesh_generation==generation+1.and.s%document%meshes(1)%elements==5.and. &
            document_undo_stamp(s%document)==edited)
        call undo_document_edit(s%document,undone)
        call check_result(ut, ti, check_group, &
            'Undo returns to the intervening unsampled design',undone%changed.and..not.s%document%mesh_valid(1))
        changed=redo_document_edit(s%document)
        call check_result(ut, ti, check_group, &
            'Redo replays the derived meshes with their driving edit',changed.and.current().and.s%document%meshes(1)%elements==5)

        call check_result(ut,ti,check_group,'Rebuilds, Undo and Redo preserve session mesh identities', &
            all(identity>0).and.all(s%document%meshes%identity==identity).and.s%document%meshes(1)%content_revision/=identity(1))

        call s%widgets%ribbon%mesh_updates%setCurrentIndex(mesh_automatic)
        s%control_dragging=.true.
        call resize_boxes('60')
        call QApplication_processEvents()
        call check_result(ut, ti, check_group, 'Dragging defers the worker and keeps stale meshes out of picking', &
            .not.associated(s%mesh_updates%job).and..not.s%document%mesh_valid(2))
        s%control_dragging=.false.
        call settle()
        call check_result(ut, ti, check_group, &
            'Automatic updates the source and hidden dependent mesh',current().and.s%document%meshes(1)%elements==6)
        call undo_document_edit(s%document,undone)
        call check_result(ut, ti, check_group, 'A single Undo restores the previous current mesh and revision', &
            current().and.document_undo_stamp(s%document)==edited.and.s%document%meshes(1)%elements==5)

        call s%widgets%ribbon%mesh_updates%setCurrentIndex(mesh_manual)
        call resize_boxes('70')
        call prepare_mesh_updates(s%document,.false.,batch)
        call run_mesh_updates(batch)
        generation=s%document%mesh_generation
        s%document%document_revision=s%document%document_revision+1
        call publish_mesh_updates(s%document,batch,0,ids,error)
        call check_result(ut, ti, check_group, 'Another document rejects a completed mesh job',len(error)>0.and.size(ids)==0.and. &
            s%document%mesh_generation==generation)
        call prepare_mesh_updates(s%document,.false.,batch)
        call run_mesh_updates(batch)
        call resize_boxes('80')
        edited=document_undo_stamp(s%document)
        call publish_mesh_updates(s%document,batch,0,ids,error)
        call check_result(ut, ti, check_group, &
            'An intervening edit rejects stale results without history',len(error)>0.and.size(ids)==0.and. &
            document_undo_stamp(s%document)==edited.and.s%document%mesh_generation==generation)
        ! A failed source must neither replace cells nor create an edit.
        call prepare_mesh_updates(s%document,.false.,batch)
        do i=1,size(batch%jobs)
            batch%jobs(i)%error='Unavailable sizing'
        end do
        call run_mesh_updates(batch)
        call publish_mesh_updates(s%document,batch,0,ids,error)
        call check_result(ut, ti, check_group, &
            'Failed jobs leave stale sources and history intact',len(error)>0.and.size(ids)==0.and. &
            document_undo_stamp(s%document)==edited.and.s%document%mesh_generation==generation.and. &
            .not.s%document%mesh_valid(1))
        call prepare_mesh_updates(s%document,.false.,batch)
        batch%jobs(2)%estimate_target=.true.
        batch%jobs(2)%sample%mesh%target_size=tiny(1.0_rk)
        call run_mesh_updates(batch)
        call publish_mesh_updates(s%document,batch,0,ids,error,diagnostic)
        call check_result(ut, ti, check_group, 'Failed background sizing keeps name and original index limit', &
            diagnostic%get_code()==1501.and.diagnostic%get_location()=='resolve_mesh_cells'.and. &
            error==s%document%meshes(2)%name//' · '//trim(diagnostic%get_message()))
        call check_result(ut, ti, check_group, &
            'Only successful results become current',len(error)>0.and.size(ids)==1.and.all(ids==1).and. &
            s%document%mesh_valid(1).and..not.s%document%mesh_valid(2))
        call undo_document_edit(s%document,undone)
        call check_result(ut, ti, check_group, 'Undo of a partial batch restores only the successful slots',undone%changed.and. &
            document_undo_stamp(s%document)==edited.and..not.s%document%mesh_valid(1).and. &
            .not.s%document%mesh_valid(2).and.s%document%meshes(3)%content_revision==independent)
        call run_rules()
        call compare_quality_routes()
        call s%document%clear_history()
        call s%window%delete()
    contains
        subroutine compare_quality_routes()
            use, intrinsic :: iso_fortran_env, only: real64
            use qt, only: QJsonObject
            use forcad_studio_mcp_mesh, only: inspect_mesh_quality
            use forcad_studio_mcp_view, only: select_mesh_cell
            type(QJsonObject) :: request,result,pick,reply
            character(:),allocatable :: revision
            logical :: valid

            request=QJsonObject()
            result=QJsonObject()
            call request%insert('id',3)
            call request%insert('threshold',1.0_real64)
            call inspect_mesh_quality(s,request,result,error)
            revision=result%stringValue('mesh_revision')
            pick=QJsonObject()
            reply=QJsonObject()
            call pick%insert('id',3)
            call pick%insert('cell',2)
            call pick%insert('face',6)
            call pick%insert('mesh_revision',revision)
            call select_mesh_cell(s,pick,reply,error)
            valid=len(error)==0.and.reply%intValue('part_cell')==2.and.reply%intValue('face')==6
            if(valid)then
                associate(item=>s%selection%at(1))
                    valid=item%is_cell().and.item%id==3.and.item%part==1.and.item%item==2.and.item%feature==6
                end associate
            end if
            call check_result(ut,ti,check_group,'Assistant selection preserves the exact hex face',valid)

            call s%inspector%quality_threshold%setValue(1.0_real64)
            call s%inspector%quality_check%click()
            associate(page=>s%inspector%quality)
                valid=page%near==12.and.page%near==result%intValue('near_degenerate').and. &
                    page%scanned==result%intValue('inspected_cells').and.page%shown==result%intValue('displayed_findings')
            end associate
            call check_result(ut,ti,check_group,'Inspector and Assistant report the same quality page',valid)
            call s%inspector%quality_locate%click()
            associate(item=>s%selection%at(1))
                valid=item%is_cell().and.item%id==3.and.item%item==1.and.item%feature==0
            end associate
            call check_result(ut,ti,check_group,'Locate selects the first finding without guessing a face',valid)

            call request%insert('mesh_revision',revision//'0')
            call inspect_mesh_quality(s,request,result,error)
            valid=len(error)>0
            call pick%insert('mesh_revision',revision//'0')
            call select_mesh_cell(s,pick,reply,error)
            call check_result(ut,ti,check_group,'Mismatched mesh revisions reject inspection and picking',valid.and.len(error)>0)
            call request%delete()
            call result%delete()
            call pick%delete()
            call reply%delete()
        end subroutine compare_quality_routes

        subroutine run_rules()
            use qt,only: QJsonDocument,QJsonDocument_fromJson,QJsonObject
            use forcad_studio_mcp_mesh,only: mesh_plan,prepare_mesh
            use forcad_studio_parametric,only: manage_parameter
            use forcad_studio_project_file,only: save_project_document,open_project_document
            use forcad_studio_document,only: studio_document_t, remove_document_mesh
            type(studio_document_t) :: loaded
            integer(int64) :: rebound
            type(mesh_plan) :: plan
            type(QJsonDocument) :: json
            type(QJsonObject) :: args
            character(:),allocatable :: path
            integer :: divisions

            divisions=0
            call manage_parameter(s%document,'create',divisions,'Cuts','3','number',unit_mm,changed,error)
            if (setup_failed(ut, ti, check_group, error, changed)) return
            json=QJsonDocument_fromJson('{"target":{"kind":"mesh","id":3},"target_size":"Width/10"}')
            args=json%object()
            call prepare_mesh(s,args,plan,error,.true.)
            if (setup_failed(ut, ti, check_group, error)) return
            call check_result(ut, ti, check_group, &
                'Mesh target lengths resolve in model units',plan%sizing%target_size==8.and.allocated(plan%sizing%rule))
            call args%delete()
            call json%delete()

            json=QJsonDocument_fromJson('{"target":{"kind":"mesh","id":3},"cells":["2*Cuts",2,1]}')
            args=json%object()
            call prepare_mesh(s,args,plan,error,.false.)
            call args%delete()
            call json%delete()
            if (setup_failed(ut, ti, check_group, error)) return
            call check_result(ut, ti, check_group, &
                'Assistant combines parameter expressions with fixed divisions',plan%total==12.and.allocated(plan%sizing%rule))
            call generate_document_mesh(s%document,plan%source,plan%sizing%cells(:,1),.false.,3,publication,error, &
                rule=plan%sizing%rule)
            if (setup_failed(ut, ti, check_group, error)) return
            call check_result(ut, ti, check_group, 'The sampled mesh holds its source expressions',s%document%mesh_valid(3).and. &
                s%document%meshes(3)%elements==12.and.allocated(s%document%meshes(3)%rule))
            call check_result(ut,ti,check_group,'Explicit remeshing preserves only identity', &
                s%document%meshes(3)%identity==independent.and.s%document%meshes(3)%content_revision/=independent)
            before=document_undo_stamp(s%document)
            call manage_parameter(s%document,'set',divisions,'','2.25','number',unit_mm,changed,error)
            call check_result(ut, ti, check_group, &
                'Non-integral mesh divisions roll back the edit',.not.changed.and.len(error)>0.and. &
                document_undo_stamp(s%document)==before.and.s%document%mesh_valid(3))
            call manage_parameter(s%document,'delete',divisions,'','','',unit_mm,changed,error)
            call check_result(ut, ti, check_group, &
                'A linked mesh prevents deleting its parameter',.not.changed.and.len(error)>0.and. &
                document_undo_stamp(s%document)==before.and.s%document%mesh_valid(3))
            call manage_parameter(s%document,'rename',divisions,'Divisions','','',unit_mm,changed,error)
            call check_result(ut, ti, check_group, 'Renaming alone leaves the mesh current',changed.and.s%document%mesh_valid(3))
            call manage_parameter(s%document,'set',divisions,'','5','number',unit_mm,changed,error)
            call check_result(ut, ti, check_group, &
                'A sizing edit invalidates unchanged source geometry',changed.and..not.s%document%mesh_valid(3))
            path=directory//'/linked-mesh.fcad'
            call save_project_document(s%document,path,error)
            if (setup_failed(ut, ti, check_group, error)) return
            call open_project_document(loaded,path,error)
            if (setup_failed(ut, ti, check_group, error)) return
            call check_result(ut, ti, check_group, 'A stale mesh retains its link after reopening',.not.loaded%mesh_valid(3).and. &
                allocated(loaded%meshes(3)%rule))
            rebound=loaded%meshes(3)%identity
            call check_result(ut,ti,check_group,'Opening a project allocates fresh mesh identities', &
                rebound==loaded%meshes(3)%content_revision.and.all(loaded%meshes%identity/=identity))
            call prepare_mesh_updates(loaded,.false.,batch)
            call run_mesh_updates(batch)
            call publish_mesh_updates(loaded,batch,0,ids,error)
            if (setup_failed(ut, ti, check_group, error)) return
            call check_result(ut, ti, check_group, &
                'Update resolves the renamed parameter and preserves literal axes',loaded%mesh_valid(3).and. &
                loaded%meshes(3)%elements==20.and.loaded%meshes(3)%rule%text(1)=='2*Divisions')
            call undo_document_edit(s%document,undone)
            call check_result(ut, ti, check_group, &
                'Undo restores linked sizing without resampling',undone%changed.and.s%document%mesh_valid(3))
            call remove_document_mesh(loaded,1)
            call check_result(ut,ti,check_group,'A rebuilt mesh follows its original owner through compaction', &
                loaded%mesh_count()==2.and.loaded%meshes(2)%identity==rebound.and.loaded%meshes(2)%content_revision/=rebound)
            call loaded%clear_history()
        end subroutine run_rules

        subroutine picking()
            use forcad_studio_viewport_scene, only: pick_scene_patch, pick_face, opaque_patch_depth
            use forcad_studio_materials, only: material_library
            type(material_library) :: original
            real(rk) :: xyz(3),x,y,front,rear,clear_depth
            integer :: owner,kind,variant,side
            logical :: original_hdr

            ! The second box has its mesh hidden. Check top-face picking and occlusion independently.
            associate(p=>s%document%meshes(2)%parts(1))
                owner=p%variant
                xyz=sum(p%points,dim=1)/size(p%points,1)
            end associate
            call live_viewport_point(s,xyz,x,y)
            front=opaque_patch_depth(s,x,y)
            associate(scene=>s%document%scene,entry=>s%document%scene%catalog(3)%entries(owner))
                call move_alloc(scene%library%items,original%items)
                allocate(scene%library%items(2))
                scene%library%items(1)%name='Body'
                scene%library%items(2)%name='Top'
                scene%library%items(1)%value%opacity=128
                entry%material_id=1
                clear_depth=opaque_patch_depth(s,x,y)
                call check_result(ut, ti, check_group, 'A translucent linked material clears the opaque depth',clear_depth<front)
                entry%face_ids(6)=2
                call check_result(ut, ti, check_group, &
                    'An opaque face overrides its translucent volume',abs(opaque_patch_depth(s,x,y)-front)<1.0e-8_rk)
                scene%library%items(1)%value%opacity=255
                scene%library%items(2)%value%opacity=128
                rear=opaque_patch_depth(s,x,y)
                call pick_scene_patch(s,x,y,kind,variant,number=side,filter=pick_face)
                call check_result(ut, ti, check_group, 'A translucent face stays pickable without occluding its opposite', &
                    kind==3.and.variant==owner.and.side==6.and.rear<front.and.rear>clear_depth)
                original_hdr=scene%light%hdr
                scene%light%hdr=.true.
                call pick_scene_patch(s,x,y,kind,variant,number=side,filter=pick_face)
                call check_result(ut, ti, check_group, 'HDR preserves transparent face picking and occlusion depth', &
                    kind==3.and.variant==owner.and.side==6.and.opaque_patch_depth(s,x,y)==rear)
                scene%light%hdr=original_hdr
                scene%library%items(2)%value%opacity=0
                call pick_scene_patch(s,x,y,kind,variant,number=side,filter=pick_face)
                call check_result(ut, ti, check_group, &
                    'A zero-opacity face remains selectable for editing',kind==3.and.variant==owner.and.side==6)
                entry%material_id=0
                entry%face_ids(6)=0
                call move_alloc(original%items,scene%library%items)
                s%lens%perspective=.true.
                call live_viewport_point(s,xyz,x,y)
                call pick_scene_patch(s,x,y,kind,variant,number=side,filter=pick_face)
                call check_result(ut, ti, check_group, 'Perspective picking selects the nearest native volume face', &
                    kind==3.and.variant==owner.and.side==6.and.opaque_patch_depth(s,x,y)>rear)
                s%lens%perspective=.false.
            end associate
        end subroutine picking

        subroutine select_box()
            use forcad_studio_viewport_scene, only: pick_scene_patch, pick_edge
            use forcad_studio_viewport_selection, only: collect_viewport_region
            use forcad_studio_state, only: area_box, area_lasso
            use forcad_studio_selection, only: selection_target_t, selection_patch
            type(selection_target_t),allocatable :: targets(:)
            real(rk) :: xyz(3),edge(3),x,y,region(2,2),lasso(2,4)
            integer :: owner,kind,variant,side,mode,original_edge
            logical :: ok,area

            associate(p=>s%document%meshes(2)%parts(1))
                owner=p%variant
                xyz=sum(p%points,dim=1)/size(p%points,1)
                edge=[xyz(1),minval(p%points(:,2)),maxval(p%points(:,3))]
            end associate
            original_edge=0
            ok=.true.
            area=.true.
            do mode=0,1
                s%lens%perspective=mode==1
                call live_viewport_point(s,edge,x,y)
                call pick_scene_patch(s,x,y,kind,variant,number=side,filter=pick_edge)
                if(mode==0)original_edge=side
                ok=ok.and.kind==3.and.variant==owner.and.side>0.and.side==original_edge
                call live_viewport_point(s,xyz,x,y)
                region=reshape([x+3,y-3,x-3,y+3],[2,2])
                call collect_viewport_region(s,region,area_box,targets)
                area=area.and.size(targets)==1.and.all(targets%category==selection_patch.and.targets%id==owner)
                lasso=reshape([x-3,y-3,x+4,y-2,x+3,y+3,x-3,y+4],[2,4])
                call collect_viewport_region(s,lasso,area_lasso,targets)
                area=area.and.size(targets)==1.and.all(targets%category==selection_patch.and.targets%id==owner)
            end do
            s%lens%perspective=.false.
            call check_result(ut, ti, check_group, 'Both projections identify the same top edge',ok)
            call check_result(ut, ti, check_group, 'Box and lasso agree on the volume in both projections',area)
        end subroutine select_box

        integer function pick_cell(index) result(cell)
            integer,intent(in) :: index
            integer :: mesh,part,face
            real(rk) :: xyz(3),x,y
            cell=-1
            associate(p=>s%document%meshes(1)%parts(1))
                if(index>size(p%cells,1))return
                xyz=sum(p%points(p%cells(index,:),:),dim=1)/size(p%cells,2)
            end associate
            call live_viewport_point(s,xyz,x,y)
            call pick_mesh_cell(s,x,y,mesh,part,cell,face)
            if(mesh/=0.and.(mesh/=1.or.part/=1))cell=-1
        end function pick_cell

        subroutine resize_boxes(value)
            character(*),intent(in) :: value
            call edit_dimension(s%document,driver,value,unit_mm,changed,error)
            if (setup_failed(ut, ti, check_group, error)) return
            if (.not. require_result(ut, ti, check_group, 'Verify a changed dimension', &
                changed)) return
            call refresh_studio_scene(s%document%scene,s%document%patches)
            call refresh_inspector(s)
        end subroutine resize_boxes

        logical function current()
            current=.false.
            if(size(s%document%meshes)/=3)return
            current=s%document%mesh_valid(1).and.s%document%mesh_valid(2).and.s%document%mesh_valid(3) &
                .and.s%document%meshes(3)%content_revision==independent.and..not.s%document%meshes(2)%visible.and. &
                s%document%meshes(2)%elements==2
        end function current

        subroutine settle()
            integer(int64) :: start,now,rate
            call system_clock(start,rate)
            do
                call QApplication_processEvents()
                if(.not.associated(s%mesh_updates%job).and..not.s%mesh_updates%idle%isActive())exit
                call system_clock(now)
                if (now-start>15*rate) then
                    call fail_case(ut, ti, check_group, 'Mesh updates timed out')
                    return
                end if
                call QThread_msleep(5)
            end do
        end subroutine settle

    end subroutine run_mesh_update_tests

    subroutine run_mesh_tests(ut, ti)
        use fordebug, only: debug
        type(debug) :: issue
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        integer, parameter :: samples(3) = [5, 4, 3], nodes(3) = [5, 20, 60], cells(3) = [4, 12, 24]
        type(studio_patch_catalog) :: catalog
        type(studio_mesh_t) :: mesh
        type(volume_t) :: block
        type(multipatch_volume) :: group
        type(multipatch_join) :: joins(1)
        integer :: rank, saved_ids(6, 4)
        logical :: source_matches, shared
        character(:), allocatable :: error

        do rank = 1, 3
            call build_studio_mesh(rank, 2, 0, [2], samples, mesh, error, catalog=catalog)
            call ut%test(ti)%check(name="Mesh generation succeeds for each rank", group="studio_mesh", &
                res=len(error), expected=0)
            ti = ti + 1
            call ut%test(ti)%check(name="Structured node count", group="studio_mesh", &
                res=mesh%nodes, expected=nodes(rank))
            ti = ti + 1
            call ut%test(ti)%check(name="Structured cell count", group="studio_mesh", &
                res=mesh%elements, expected=cells(rank))
            ti = ti + 1
            call ut%test(ti)%check(name="Mesh records its source patch", group="studio_mesh", &
                res=mesh%variant, expected=2)
            ti = ti + 1
            source_matches = .false.
            if (allocated(mesh%parts)) then
                if (size(mesh%parts)==1) source_matches = mesh%parts(1)%revision == catalog%patch_revision(rank, 2)
            end if
            call ut%test(ti)%check(name="Mesh revision matches its source", group="studio_mesh", &
                res=source_matches, expected=.true.)
            ti = ti + 1
        end do
        call build_studio_mesh(3, 2, 0, [2], [huge(1), huge(1), huge(1)], mesh, error, catalog=catalog, diagnostic=issue)
        call ut%test(ti)%check(name="Excessive cell count is rejected before allocation", group="studio_mesh", &
            res=issue%get_code()==1501.and.error==issue%get_message().and..not.allocated(mesh%parts), expected=.true.)
        ti = ti + 1

        call block%box([1.0_rk, 1.0_rk, 1.0_rk], [2, 2, 2])
        call group%add_patch(block)
        call block%transform(offset=block%evaluate([1.0_rk, 0.0_rk, 0.0_rk])-block%evaluate([0.0_rk, 0.0_rk, 0.0_rk]))
        call group%add_patch(block)
        call group%connect(1,'u_max', 2,'u_min', 0)
        joins = [multipatch_join(patch_a=1, side_a=2, patch_b=2, side_b=1)]
        call build_planned_volume_mesh([2, 3, 4], joins, group, mesh, error, issue)
        call ut%test(ti)%check(name="Conforming volume mesh clears a previous failure", group="studio_mesh", &
            res=issue%ok.and.len(error)==0, expected=.true.)
        ti = ti + 1
        call ut%test(ti)%check(name="Interface nodes counted once", group="studio_mesh", &
            res=mesh%nodes, expected=36)
        ti = ti + 1
        call ut%test(ti)%check(name="Cell count across two blocks", group="studio_mesh", &
            res=mesh%elements, expected=12)
        ti = ti + 1
        shared = .false.
        saved_ids = 0
        if (allocated(mesh%connected_cells)) then
            if (all(shape(mesh%connected_cells)==[12, 8])) then
                saved_ids = mesh%connected_cells(:6, [2, 4, 6, 8])
                shared = all(saved_ids == mesh%connected_cells(7:, [1, 3, 5, 7])) .and. all(saved_ids > 0)
            end if
        end if
        call ut%test(ti)%check(name="Adjacent hexes share all four global face nodes", group="studio_mesh", &
            res=shared, expected=.true.)
        ti = ti + 1
        joins(1)%flip(1) = .true.
        call stitch_studio_mesh(mesh, joins, error, issue)
        call ut%test(ti)%check(name="An incompatible orientation retains the mesh diagnostic", group="studio_mesh", &
            res=issue%get_code()==1511.and.issue%get_category()=='mesh'.and.error==issue%get_message(), expected=.true.)
        ti = ti + 1
        shared = .false.
        if (allocated(mesh%connected_cells)) then
            if (all(shape(mesh%connected_cells)==[12, 8])) shared = all(mesh%connected_cells(:6, [2, 4, 6, 8])==saved_ids)
        end if
        call ut%test(ti)%check(name="A rejected restitch keeps the original connectivity", group="studio_mesh", &
            res=shared, expected=.true.)
        ti = ti + 1
    end subroutine run_mesh_tests

end module test_studio_mesh
