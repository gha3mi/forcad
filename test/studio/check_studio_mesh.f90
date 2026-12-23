module forcad_test_studio_mesh
    use forunittest, only: unit_tests
    use forcad, only: rk, nurbs_volume, nurbs_multipatch_volume
    use studio_mesh, only: studio_mesh_t, build_studio_mesh, build_planned_volume_mesh, stitch_studio_volume_mesh
    use studio_multipatch, only: multipatch_join
    use studio_single_patch, only: studio_patch_catalog, single_patch_revision
    implicit none
    private
    public :: run_studio_mesh_tests,run_mesh_update_tests

contains

    subroutine run_mesh_update_tests(ut,ti,directory)
        use, intrinsic :: iso_fortran_env, only: int64
        use fordebug, only: debug
        use qt, only: QApplication_processEvents,QThread_msleep
        use studio_state, only: studio_t,initialize_state
        use studio_ui, only: build_ui,refresh_inspector,rebuild_project_tree
        use studio_document, only: set_document_project_directory,document_mesh_valid,clear_document_history
        use studio_edit_history, only: document_undo_stamp,undo_document_edit,redo_document_edit,document_undo_result_t
        use studio_mesh_updates, only: mesh_update_batch,prepare_mesh_updates,run_mesh_updates,publish_mesh_updates, &
            mesh_manual,mesh_automatic,mesh_deferred
        use studio_mesh_operations, only: mesh_source_t,mesh_publication_t,read_document_mesh_source,generate_document_mesh
        use studio_parametric, only: create_design_patch,edit_dimension
        use studio_dimensions, only: dimension_edit,resolve_fields
        use studio_forcad, only: box_shape
        use studio_scene, only: refresh_studio_scene
        use studio_units, only: unit_mm
        use studio_viewport_camera, only: frame_workspace_scene,set_viewport_orientation,live_viewport_point
        use studio_viewport_mesh, only: pick_mesh_cell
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
        integer(int64) :: before,edited,independent,generation
        integer,allocatable :: ids(:)
        integer :: i,id,driver
        logical :: changed

        call initialize_state(s)
        call build_ui(s,empty_document=.true.)
        call set_document_project_directory(s%document,directory)
        s%document%model_unit=unit_mm
        do i=1,3
            id=s%document%patches%patch_count(3)+1
            box(i)%shape=box_shape
            box(i)%kind=3
            box(i)%variant=id
            box(i)%placement%origin(2)=50*i
            call resolve_fields(s%document%patches%design,unit_mm,3,id,[character(6)::'Width','Depth','Height'], &
                [character(16)::widths(i),'10','5'],unit_mm,box(i)%fields,values,error)
            if(len(error)>0)error stop error
            call create_design_patch(s%document%patches,box(i),'Box',error)
            if(len(error)>0)error stop error
            source=read_document_mesh_source(s%document,3,id,0,0)
            call generate_document_mesh(s%document,source,[2,1,1],.false.,0,publication,error, &
                target_size=merge(10.0_rk,0.0_rk,i==1))
            if(len(error)>0)error stop error
        end do
        s%document%meshes(2)%visible=.false.
        independent=s%document%meshes(3)%content_revision
        driver=s%document%patches%design%model%id('Width')
        call refresh_studio_scene(s%document%scene,s%document%patches)
        call rebuild_project_tree(s)
        call s%surface%resize(960,720)
        call set_viewport_orientation(s,6)
        call frame_workspace_scene(s)
        call picking()
        call select_box()
        call check('The hidden mesh layer cannot be picked',pick_cell(2)==0)
        call s%widgets%viewport_switch(2)%click()
        call check('Original mesh picks its second cell',pick_cell(2)==2)
        s%lens%perspective=.true.
        call check('Perspective picking keeps the exact off-axis hex cell',pick_cell(2)==2)
        s%lens%perspective=.false.
        before=document_undo_stamp(s%document)
        call resize_boxes('30')
        edited=document_undo_stamp(s%document)
        call check('Manual leaves stale cells unavailable until requested', &
            s%widgets%ribbon%mesh_updates%currentIndex()==mesh_manual.and.s%widgets%ribbon%update_meshes%isEnabled().and. &
            .not.s%mesh_updates%idle%isActive().and..not.document_mesh_valid(s%document,1))
        call check('Stale cells cannot be picked at the same position',pick_cell(2)==0)
        call s%widgets%ribbon%update_meshes%click()
        call settle()
        call check('One request updates both dependent meshes and retains the unrelated mesh',current().and. &
            s%document%meshes(1)%elements==3.and.document_undo_stamp(s%document)/=edited)
        call check('Fresh target sizing picks the added cell',pick_cell(3)==3)
        call undo_document_edit(s%document,undone)
        call check('Manual batch has one independent Undo',undone%changed.and.document_undo_stamp(s%document)==edited.and. &
            .not.document_mesh_valid(s%document,1).and..not.document_mesh_valid(s%document,2))
        call undo_document_edit(s%document,undone)
        call check('Undo geometry restores valid cells',current().and.document_undo_stamp(s%document)==before)

        call s%widgets%ribbon%mesh_updates%setCurrentIndex(mesh_deferred)
        call resize_boxes('40')
        generation=s%document%mesh_generation
        call resize_boxes('50')
        edited=document_undo_stamp(s%document)
        call check('Deferred keeps only the last pending request',s%mesh_updates%idle%isActive().and..not.associated(s%mesh_updates%job))
        call settle()
        call check('Deferred recomputes physical sizes once and retains fixed counts',current().and. &
            s%document%mesh_generation==generation+1.and.s%document%meshes(1)%elements==5.and. &
            document_undo_stamp(s%document)==edited)
        call undo_document_edit(s%document,undone)
        call check('Undo returns to the intervening unsampled design',undone%changed.and..not.document_mesh_valid(s%document,1))
        changed=redo_document_edit(s%document)
        call check('Redo replays the derived meshes with their driving edit',changed.and.current().and.s%document%meshes(1)%elements==5)

        call s%widgets%ribbon%mesh_updates%setCurrentIndex(mesh_automatic)
        s%control_dragging=.true.
        call resize_boxes('60')
        call QApplication_processEvents()
        call check('Dragging defers the worker and keeps stale meshes out of picking', &
            .not.associated(s%mesh_updates%job).and..not.document_mesh_valid(s%document,2))
        s%control_dragging=.false.
        call settle()
        call check('Automatic updates the source and hidden dependent mesh',current().and.s%document%meshes(1)%elements==6)
        call undo_document_edit(s%document,undone)
        call check('A single Undo restores the previous current mesh and revision', &
            current().and.document_undo_stamp(s%document)==edited.and.s%document%meshes(1)%elements==5)

        call s%widgets%ribbon%mesh_updates%setCurrentIndex(mesh_manual)
        call resize_boxes('70')
        call prepare_mesh_updates(s%document,.false.,batch)
        call run_mesh_updates(batch)
        generation=s%document%mesh_generation
        s%document%document_revision=s%document%document_revision+1
        call publish_mesh_updates(s%document,batch,0,ids,error)
        call check('Another document rejects a completed mesh job',len(error)>0.and.size(ids)==0.and. &
            s%document%mesh_generation==generation)
        call prepare_mesh_updates(s%document,.false.,batch)
        call run_mesh_updates(batch)
        call resize_boxes('80')
        edited=document_undo_stamp(s%document)
        call publish_mesh_updates(s%document,batch,0,ids,error)
        call check('An intervening edit rejects stale results without history',len(error)>0.and.size(ids)==0.and. &
            document_undo_stamp(s%document)==edited.and.s%document%mesh_generation==generation)
        ! A failed source must neither replace cells nor create an edit.
        call prepare_mesh_updates(s%document,.false.,batch)
        do i=1,size(batch%jobs)
            batch%jobs(i)%error='Unavailable sizing'
        end do
        call run_mesh_updates(batch)
        call publish_mesh_updates(s%document,batch,0,ids,error)
        call check('Failed jobs leave stale sources and history intact',len(error)>0.and.size(ids)==0.and. &
            document_undo_stamp(s%document)==edited.and.s%document%mesh_generation==generation.and. &
            .not.document_mesh_valid(s%document,1))
        call prepare_mesh_updates(s%document,.false.,batch)
        batch%jobs(2)%estimate_target=.true.
        batch%jobs(2)%sample%mesh%target_size=tiny(1.0_rk)
        call run_mesh_updates(batch)
        call publish_mesh_updates(s%document,batch,0,ids,error,diagnostic)
        call check('A background sizing failure retains the name and original index limit', &
            diagnostic%get_code()==1501.and.diagnostic%get_location()=='resolve_mesh_cells'.and. &
            error==s%document%meshes(2)%name//' · '//trim(diagnostic%get_message()))
        call check('Only successful results become current',len(error)>0.and.size(ids)==1.and.all(ids==1).and. &
            document_mesh_valid(s%document,1).and..not.document_mesh_valid(s%document,2))
        call undo_document_edit(s%document,undone)
        call check('Undo of a partial batch restores only the successful slots',undone%changed.and. &
            document_undo_stamp(s%document)==edited.and..not.document_mesh_valid(s%document,1).and. &
            .not.document_mesh_valid(s%document,2).and.s%document%meshes(3)%content_revision==independent)
        call check_mesh_parameters()
        call clear_document_history(s%document)
        call s%window%delete()
    contains
        subroutine check_mesh_parameters()
            use qt,only: QJsonDocument,QJsonDocument_fromJson,QJsonObject
            use studio_mcp_mesh,only: mesh_plan,prepare_mesh
            use studio_parametric,only: manage_parameter
            use studio_project_file,only: save_project_document,open_project_document
            use studio_document,only: studio_document_t
            type(studio_document_t) :: loaded
            type(mesh_plan) :: plan
            type(QJsonDocument) :: json
            type(QJsonObject) :: args
            character(:),allocatable :: path
            integer :: divisions

            divisions=0
            call manage_parameter(s%document,'create',divisions,'Cuts','3','number',unit_mm,changed,error)
            if(.not.changed)error stop error
            json=QJsonDocument_fromJson('{"target":{"kind":"mesh","id":3},"target_size":"Width/10"}')
            args=json%object()
            call prepare_mesh(s,args,plan,error,.true.)
            if(len(error)>0)error stop error
            call check('Mesh target lengths resolve in model units',plan%sizing%target_size==8.and.allocated(plan%sizing%rule))
            call args%delete()
            call json%delete()

            json=QJsonDocument_fromJson('{"target":{"kind":"mesh","id":3},"cells":["2*Cuts",2,1]}')
            args=json%object()
            call prepare_mesh(s,args,plan,error,.false.)
            call args%delete()
            call json%delete()
            if(len(error)>0)error stop error
            call check('Assistant combines parameter expressions with fixed divisions',plan%total==12.and.allocated(plan%sizing%rule))
            call generate_document_mesh(s%document,plan%source,plan%sizing%cells(:,1),.false.,3,publication,error,rule=plan%sizing%rule)
            if(len(error)>0)error stop error
            call check('The sampled mesh holds its source expressions',document_mesh_valid(s%document,3).and. &
                s%document%meshes(3)%elements==12.and.allocated(s%document%meshes(3)%rule))
            before=document_undo_stamp(s%document)
            call manage_parameter(s%document,'set',divisions,'','2.25','number',unit_mm,changed,error)
            call check('Non-integral mesh divisions roll back the edit',.not.changed.and.len(error)>0.and. &
                document_undo_stamp(s%document)==before.and.document_mesh_valid(s%document,3))
            call manage_parameter(s%document,'delete',divisions,'','','',unit_mm,changed,error)
            call check('A linked mesh prevents deleting its parameter',.not.changed.and.len(error)>0.and. &
                document_undo_stamp(s%document)==before.and.document_mesh_valid(s%document,3))
            call manage_parameter(s%document,'rename',divisions,'Divisions','','',unit_mm,changed,error)
            call check('Renaming alone leaves the mesh current',changed.and.document_mesh_valid(s%document,3))
            call manage_parameter(s%document,'set',divisions,'','5','number',unit_mm,changed,error)
            call check('A sizing edit invalidates unchanged source geometry',changed.and..not.document_mesh_valid(s%document,3))
            path=directory//'/linked-mesh.fcad'
            call save_project_document(s%document,path,error)
            if(len(error)>0)error stop error
            call open_project_document(loaded,path,error)
            if(len(error)>0)error stop error
            call check('A stale mesh retains its link after reopening',.not.document_mesh_valid(loaded,3).and. &
                allocated(loaded%meshes(3)%rule))
            call prepare_mesh_updates(loaded,.false.,batch)
            call run_mesh_updates(batch)
            call publish_mesh_updates(loaded,batch,0,ids,error)
            if(len(error)>0)error stop error
            call check('Update resolves the renamed parameter and preserves literal axes',document_mesh_valid(loaded,3).and. &
                loaded%meshes(3)%elements==20.and.loaded%meshes(3)%rule%text(1)=='2*Divisions')
            call undo_document_edit(s%document,undone)
            call check('Undo restores linked sizing without resampling',undone%changed.and.document_mesh_valid(s%document,3))
            call clear_document_history(loaded)
        end subroutine

        subroutine picking()
            use studio_viewport_scene, only: pick_scene_patch, pick_face, opaque_patch_depth
            use studio_materials, only: material_library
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
                call check('A translucent linked material clears the opaque depth',clear_depth<front)
                entry%face_ids(6)=2
                call check('An opaque face overrides its translucent volume',abs(opaque_patch_depth(s,x,y)-front)<1.0e-8_rk)
                scene%library%items(1)%value%opacity=255
                scene%library%items(2)%value%opacity=128
                rear=opaque_patch_depth(s,x,y)
                call pick_scene_patch(s,x,y,kind,variant,number=side,filter=pick_face)
                call check('A translucent face stays pickable without occluding its opposite', &
                    kind==3.and.variant==owner.and.side==6.and.rear<front.and.rear>clear_depth)
                original_hdr=scene%light%hdr
                scene%light%hdr=.true.
                call pick_scene_patch(s,x,y,kind,variant,number=side,filter=pick_face)
                call check('HDR preserves transparent face picking and occlusion depth', &
                    kind==3.and.variant==owner.and.side==6.and.opaque_patch_depth(s,x,y)==rear)
                scene%light%hdr=original_hdr
                scene%library%items(2)%value%opacity=0
                call pick_scene_patch(s,x,y,kind,variant,number=side,filter=pick_face)
                call check('A zero-opacity face remains selectable for editing',kind==3.and.variant==owner.and.side==6)
                entry%material_id=0
                entry%face_ids(6)=0
                call move_alloc(original%items,scene%library%items)
                s%lens%perspective=.true.
                call live_viewport_point(s,xyz,x,y)
                call pick_scene_patch(s,x,y,kind,variant,number=side,filter=pick_face)
                call check('Perspective picking selects the nearest native volume face', &
                    kind==3.and.variant==owner.and.side==6.and.opaque_patch_depth(s,x,y)>rear)
                s%lens%perspective=.false.
            end associate
        end subroutine picking

        subroutine select_box()
            use studio_viewport_scene, only: pick_scene_patch, pick_edge
            use studio_viewport_selection, only: collect_viewport_region
            use studio_state, only: area_box, area_lasso
            use studio_selection, only: selection_target_t, selection_patch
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
            call check('Both projections identify the same top edge',ok)
            call check('Box and lasso selection identify the same volume in both projections',area)
        end subroutine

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
        end function

        subroutine resize_boxes(value)
            character(*),intent(in) :: value
            call edit_dimension(s%document,driver,value,unit_mm,changed,error)
            if(len(error)>0)error stop error
            if(.not.changed)error stop 'Expected a changed dimension'
            call refresh_studio_scene(s%document%scene,s%document%patches)
            call refresh_inspector(s)
        end subroutine

        logical function current()
            current=.false.
            if(size(s%document%meshes)/=3)return
            current=document_mesh_valid(s%document,1).and.document_mesh_valid(s%document,2).and.document_mesh_valid(s%document,3) &
                .and.s%document%meshes(3)%content_revision==independent.and..not.s%document%meshes(2)%visible.and. &
                s%document%meshes(2)%elements==2
        end function

        subroutine settle()
            integer(int64) :: start,now,rate
            call system_clock(start,rate)
            do
                call QApplication_processEvents()
                if(.not.associated(s%mesh_updates%job).and..not.s%mesh_updates%idle%isActive())exit
                call system_clock(now)
                if(now-start>15*rate)error stop 'Mesh updates timed out'
                call QThread_msleep(5)
            end do
        end subroutine

        subroutine check(name,ok)
            character(*),intent(in) :: name
            logical,intent(in) :: ok
            call ut%test(ti)%check(name=name,group='studio_mesh',res=ok,expected=.true.)
            ti=ti+1
        end subroutine
    end subroutine

    subroutine run_studio_mesh_tests(ut, ti)
        use fordebug, only: debug
        type(debug) :: issue
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        integer, parameter :: samples(3) = [5, 4, 3], nodes(3) = [5, 20, 60], cells(3) = [4, 12, 24]
        type(studio_patch_catalog) :: catalog
        type(studio_mesh_t) :: mesh
        type(nurbs_volume) :: block
        type(nurbs_multipatch_volume) :: group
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
                if (size(mesh%parts)==1) source_matches = mesh%parts(1)%revision == single_patch_revision(rank, 2, &
                    catalog=catalog)
            end if
            call ut%test(ti)%check(name="Mesh revision matches its source", group="studio_mesh", &
                res=source_matches, expected=.true.)
            ti = ti + 1
        end do
        call build_studio_mesh(3, 2, 0, [2], [huge(1), huge(1), huge(1)], mesh, error, catalog=catalog, diagnostic=issue)
        call ut%test(ti)%check(name="Excessive cell count is rejected before allocation", group="studio_mesh", &
            res=issue%get_code()==1501.and.error==issue%get_message().and..not.allocated(mesh%parts), expected=.true.)
        ti = ti + 1

        call block%set_hexahedron([1.0_rk, 1.0_rk, 1.0_rk], [2, 2, 2])
        call group%add_patch(block)
        call block%translate_Xc(block%cmp_Xg([1.0_rk, 0.0_rk, 0.0_rk])-block%cmp_Xg([0.0_rk, 0.0_rk, 0.0_rk]))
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
        call stitch_studio_volume_mesh(mesh, joins, error, issue)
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
    end subroutine run_studio_mesh_tests

end module forcad_test_studio_mesh
