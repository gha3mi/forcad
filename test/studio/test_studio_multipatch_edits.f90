module test_studio_multipatch_edits
    use test_studio_checks, only: check_result, require_result, setup_failed
    use forcad_studio_state, only: studio_t, initialize_state
    use forcad_studio_operations, only: execute_operation
    use forcad_studio_diagnostics, only: show_studio_diagnostic, studio_diagnostic_summary, clear_studio_diagnostic
    use fordebug, only: debug
    use forcad_core, only: multipatch_volume, connection, frame_t => frame, volume_t => volume, rk
    use qt, only: QMainWindow, QWidget, QJsonArray, QJsonDocument, QJsonDocument_fromJson, QJsonObject
    use forcad_studio_patch, only: studio_native_patch
    use forcad_studio_edit_history, only: document_undo_result_t, undo_document_edit, redo_document_edit, &
        document_undo_stamp
    use forunittest, only: unit_tests
    use forcad_studio_core_primitives, only: box_shape
    use forcad_studio_construction, only: construct_studio_primitive
    use forcad_studio_document, only: studio_document_t
    use forcad_studio_project_file, only: reset_project_document, open_project_document
    use forcad_studio_mesh_ops, only: mesh_source_t, mesh_publication_t, read_document_mesh_source, &
        generate_document_mesh
    use forcad_studio_scene, only: texture_anchor_frame
    use forcad_studio_multipatch, only: multipatch_draft, multipatch_join
    use forcad_studio_patch_groups, only: save_multipatch, extend_assembly_face
    use forcad_studio_geometry_ops, only: commit_patch_range
    use, intrinsic :: iso_fortran_env, only: int64
    use forcad_studio_labels, only: integer_text
    use forcad_studio_mcp_mesh, only: inspect_mesh_quality, mesh_finding_revision
    use forcad_studio_mesh_updates, only: mesh_update_batch, prepare_mesh_updates, run_mesh_updates, &
        publish_mesh_updates
    use forcad_studio_mcp_interfaces, only: preview_interfaces
    use forcad_studio_ui, only: build_ui, new_studio_project
    use test_studio_edit_fixtures, only: attach_shared_texture
    implicit none(type, external)
    private

    public :: check_quality_report, check_face_inheritance, check_mesh_split, check_wrapped_volume, &
        check_rejected_extension, check_independent_joins

    character(*), parameter :: check_group = 'studio_multipatch_edits'

contains

    subroutine check_quality_report(ut, ti, path, kind, first)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        character(*), intent(in) :: path
        integer, intent(in) :: kind, first
        character(:), allocatable :: error
        type(studio_t) :: state
        type(QJsonObject) :: args,result
        type(mesh_source_t) :: target
        type(mesh_publication_t) :: generated
        character(:),allocatable :: ticket
        integer :: prior_mesh
        call initialize_state(state)
        call open_project_document(state%document,path,error)
        if (setup_failed(ut, ti, check_group, error)) return
        target=read_document_mesh_source(state%document,kind,0,first,0)
        call generate_document_mesh(state%document,target,[3,3,3],.true.,0,generated,error)
        if (setup_failed(ut, ti, check_group, error)) return
        args=QJsonObject()
        result=QJsonObject()
        call args%insert('id',generated%id)
        call args%insert('offset',7)
        call args%insert('limit',3)
        call inspect_mesh_quality(state,args,result,error)
        if (setup_failed(ut, ti, check_group, error)) return
        call check_result(ut, ti, check_group, 'Cell quality page', &
            result%intValue('inspected_cells')==3 .and. result%intValue('next_offset')==10)
        call check_result(ut, ti, check_group, 'Regular cells pass the quality checks', &
            result%intValue('inverted')==0 .and. result%intValue('near_degenerate')==0)
        ticket=result%stringValue('finding_revision')
        call check_result(ut, ti, check_group, &
            'Quality report revision', len(ticket)>0 .and. ticket==mesh_finding_revision(state,generated%id))
        prior_mesh=generated%id
        call generate_document_mesh(state%document,target,[4,4,4],.true.,prior_mesh,generated,error)
        if (setup_failed(ut, ti, check_group, error)) return
        call check_result(ut, ti, check_group, &
            'Remeshing clears the previous quality finding', ticket/=mesh_finding_revision(state,generated%id))
        call args%delete()
        call result%delete()
    end subroutine check_quality_report

    subroutine check_face_inheritance(ut, ti, output_dir)
        use forcad_studio_scene, only: refresh_studio_scene,commit_studio_material
        use forcad_studio_geometry_ops, only: commit_patch_reverse,commit_patch_section
        use forcad_studio_geometry_fit, only: publish_bezier
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        character(*), intent(in) :: output_dir
        character(:), allocatable :: error
        type(document_undo_result_t) :: undone
        type(studio_document_t) :: project
        type(multipatch_draft) :: pair
        type(studio_native_patch) :: members(2)
        type(volume_t) :: solid
        integer :: a,b,i,id,child,side,first,last
        type(debug) :: issue
        integer,allocatable :: children(:,:)
        integer(int64) :: before
        real(rk) :: xyz(8,3)
        logical :: changed

        call reset_project_document(project,.false.)
        call project%set_directory(output_dir)
        do i=0,7
            xyz(i+1,:)=real([ibits(i,0,1),ibits(i,1,1),ibits(i,2,1)],rk)
        end do
        call solid%define(counts=[2,2,2],points=xyz)
        allocate(members(1)%geometry,source=solid)
        xyz(:,1)=xyz(:,1)+1
        xyz(:,2:3)=xyz(:,[3,2])
        call solid%define(counts=[2,2,2],points=xyz)
        allocate(members(2)%geometry,source=solid)
        call project%patches%publish(members,['Left ','Right'],pair%kind,b,error)
        if (setup_failed(ut, ti, check_group, error)) return
        a=b-1
        call refresh_studio_scene(project%scene,project%patches)
        changed=commit_studio_material(project%scene,3,[a,b],catalog=project%patches,action='create',name='Body',error=error)
        if (setup_failed(ut, ti, check_group, error)) return
        do side=1,6
            changed=commit_studio_material(project%scene,3,[a],rgb=[side,20,30],catalog=project%patches,action='create', &
                name='Side '//integer_text(side),face=side,error=error)
            if (setup_failed(ut, ti, check_group, error)) return
            changed=commit_studio_material(project%scene,3,[b],catalog=project%patches,action='assign', &
                name='Side '//integer_text(side),face=7-side,error=error)
            if (setup_failed(ut, ti, check_group, error)) return
        end do
        before=document_undo_stamp(project)
        call commit_patch_reverse(project,3,a,3,changed,error)
        if (setup_failed(ut, ti, check_group, error)) return
        call check_result(ut, ti, check_group, &
            'Reversing W exchanges only the W face links',changed.and.all(project%scene%catalog(3)%entries(a)%face_ids==[2,3,4,5, &
            7,6]))
        call undo_document_edit(project,undone)
        call check_result(ut, ti, check_group, &
            'Undo reversal restores the original links with the volume',undone%changed.and. &
            document_undo_stamp(project)==before.and. &
            all(project%scene%catalog(3)%entries(a)%face_ids==[2,3,4,5,6,7]))
        changed=redo_document_edit(project)
        call check_result(ut, ti, check_group, &
            'Redo reversal exchanges the face links again',changed.and.all(project%scene%catalog(3)%entries(a)%face_ids==[2,3,4,5, &
            7,6]))
        call undo_document_edit(project,undone)

        call commit_patch_range(project,3,a,1,0.3_rk,0.3_rk,.true.,child,error)
        if (setup_failed(ut, ti, check_group, error)) return
        associate(volumes=>project%scene%catalog(3)%entries)
            call check_result(ut, ti, check_group, &
                'Both new cut faces use the shared volume material',all(volumes(a)%face_ids==[2,0,4,5,6,7]).and. &
                all(volumes(child)%face_ids==[0,3,4,5,6,7]).and.volumes(a)%material_id==1.and.volumes(child)%material_id==1)
        end associate
        call undo_document_edit(project,undone)
        call check_result(ut, ti, check_group, &
            'One Undo reunites the exterior faces',undone%changed.and.document_undo_stamp(project)==before.and. &
            all(project%scene%catalog(3)%entries(a)%face_ids==[2,3,4,5,6,7]))
        call commit_patch_range(project,3,a,2,0.25_rk,1.0_rk,.false.,child,error)
        if (setup_failed(ut, ti, check_group, error)) return
        call check_result(ut, ti, check_group, &
            'Restriction keeps only original boundaries',all(project%scene%catalog(3)%entries(child)%face_ids==[2,3,0,5,6,7]))
        call commit_patch_section(project,3,a,2,1.0_rk,child,error)
        if (setup_failed(ut, ti, check_group, error)) return
        call check_result(ut, ti, check_group, &
            'Extracted V max surface shares the face definition',project%scene%catalog(2)%entries(child)%material_id==5)
        call commit_patch_section(project,3,a,2,0.4_rk,child,error)
        if (setup_failed(ut, ti, check_group, error)) return
        call check_result(ut, ti, check_group, &
            'Interior section shares the volume definition',project%scene%catalog(2)%entries(child)%material_id==1)

        pair%name='Swapped boundaries'
        pair%members=[a,b]
        pair%joins=[multipatch_join(patch_a=a,side_a=2,patch_b=b,side_b=1,swap=.true.)]
        id=0
        call save_multipatch(project%multipatches,id,pair,error,catalog=project%patches)
        if (setup_failed(ut, ti, check_group, error)) return
        before=document_undo_stamp(project)
        call commit_patch_range(project,3,a,2,0.3_rk,0.3_rk,.true.,child,error,children)
        if (setup_failed(ut, ti, check_group, error)) return
        associate(volumes=>project%scene%catalog(3)%entries)
            call check_result(ut, ti, check_group, &
                'A propagated split follows the local V and W axes',all(volumes(a)%face_ids==[2,3,4,0,6,7]).and. &
                all(volumes(b)%face_ids==[7,6,5,4,3,0]).and.all(volumes(child)%face_ids==[2,3,0,5,6,7]).and. &
                all(volumes(children(2,2))%face_ids==[7,6,5,4,0,2]))
        end associate
        call undo_document_edit(project,undone)
        call check_result(ut, ti, check_group, &
            'One Undo restores both sets of exterior links',undone%changed.and.document_undo_stamp(project)==before.and. &
            all(project%scene%catalog(3)%entries(a)%face_ids==[2,3,4,5,6,7]).and. &
            all(project%scene%catalog(3)%entries(b)%face_ids==[7,6,5,4,3,2]))
        call refresh_studio_scene(project%scene,project%patches)
        changed=redo_document_edit(project)
        associate(volumes=>project%scene%catalog(3)%entries)
            call check_result(ut, ti, check_group, &
                'One Redo restores all four split volumes and links',changed.and.all(volumes(a)%face_ids==[2,3,4,0,6,7]).and. &
                all(volumes(b)%face_ids==[7,6,5,4,3,0]).and.all(volumes(child)%face_ids==[2,3,0,5,6,7]).and. &
                all(volumes(children(2,2))%face_ids==[7,6,5,4,0,2]))
        end associate

        call solid%insert_knots(direction=1,knots=[0.35_rk],multiplicity=[1])
        call solid%insert_knots(direction=3,knots=[0.6_rk],multiplicity=[1])
        if(allocated(members(1)%geometry))deallocate(members(1)%geometry)
        allocate(members(1)%geometry,source=solid)
        call project%patches%publish(members(:1),['Coated'],pair%kind,id,error)
        if(setup_failed(ut,ti,check_group,error))return
        call refresh_studio_scene(project%scene,project%patches)
        project%scene%catalog(3)%entries(id)%material_id=1
        project%scene%catalog(3)%entries(id)%face_ids=[2,3,4,5,6,7]
        call publish_bezier(project,3,id,0,first,last,error,issue)
        if(setup_failed(ut,ti,check_group,error))return
        associate(volumes=>project%scene%catalog(3)%entries)
            call check_result(ut,ti,check_group,'Only exterior Bézier spans keep U and W face finishes', &
                last-first==3.and.all(volumes(first)%face_ids==[2,0,4,5,6,0]).and. &
                all(volumes(last)%face_ids==[0,3,4,5,0,7]).and.all(volumes(first:last)%material_id==1))
        end associate
        call publish_bezier(project,3,id,2,first,last,error,issue)
        if(setup_failed(ut,ti,check_group,error))return
        call check_result(ut,ti,check_group,'A single element uses its source span ordinal', &
            first==last.and.all(project%scene%catalog(3)%entries(first)%face_ids==[0,3,4,5,6,0]))
    end subroutine check_face_inheritance

    subroutine check_mesh_split(ut, ti, output_dir)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        character(*), intent(in) :: output_dir
        character(:), allocatable :: error
        type(document_undo_result_t) :: undone
        type(studio_document_t),target :: project
        type(multipatch_draft) :: group
        type(mesh_source_t) :: source_
        type(mesh_publication_t) :: mesh
        logical :: redone,valid
        type(frame_t) :: placement
        integer(int64) :: before
        integer :: geometry_kind,a,b,group_id,child,mesh_id
        integer,allocatable :: split_members(:,:),updated(:)
        type(mesh_update_batch) :: batch
        integer(int64) :: edited

        call reset_project_document(project,.false.)
        call project%set_directory(output_dir)
        call construct_studio_primitive(box_shape,'A',[0.0_rk,0.0_rk,0.0_rk],[1.0_rk,1.0_rk,1.0_rk],geometry_kind,a,error, &
            catalog=project%patches)
        if (setup_failed(ut, ti, check_group, error)) return
        call construct_studio_primitive(box_shape,'B',[1.0_rk,0.0_rk,0.0_rk],[1.0_rk,1.0_rk,1.0_rk],geometry_kind,b,error, &
            catalog=project%patches)
        if (setup_failed(ut, ti, check_group, error)) return
        group_id=0
        group%kind=geometry_kind
        group%name='Conforming pair'
        group%members=[a,b]
        group%joins=[multipatch_join(patch_a=a,side_a=2,patch_b=b,side_b=1)]
        call save_multipatch(project%multipatches,group_id,group,error,catalog=project%patches)
        if (setup_failed(ut, ti, check_group, error)) return
        call attach_shared_texture(ut, ti, project,a,b)
        source_=read_document_mesh_source(project,3,0,group_id,0)
        call generate_document_mesh(project,source_,[2,2,2],.true.,0,mesh,error)
        if (setup_failed(ut, ti, check_group, error)) return
        mesh_id=mesh%id
        call check_result(ut, ti, check_group, &
            'Expected a conforming two-volume mesh', project%mesh_valid(mesh_id) .and. mesh%cells==16)
        before=document_undo_stamp(project)
        call commit_patch_range(project,3,a,2,0.5_rk,0.5_rk,.true.,child,error,split_members)
        if (setup_failed(ut, ti, check_group, error)) return
        if (.not. require_result(ut, ti, check_group, 'Find split members', &
            allocated(split_members))) return
        call check_result(ut, ti, check_group, &
            'A split across the join must report both patches', .not.any(shape(split_members)/=[2,2]))
        call check_result(ut, ti, check_group, 'Split reports the new member IDs', &
            .not.any(split_members(1,:)/=[a,b]) .and. .not.any(split_members(2,:)/=[child,child+1]))
        associate(entries=>project%scene%catalog(3)%entries,item=>project%scene%library%items(1))
            call check_result(ut, ti, check_group, 'All split children inherit one anchor on the lower member', &
                all(entries([a,b,child,child+1])%material_id==1).and.all(item%anchor==[3,b]))
        end associate
        call check_result(ut, ti, check_group, 'Split invalidates the previous mesh', .not.project%mesh_valid(mesh_id))
        call check_result(ut, ti, check_group, 'The requested upper child must be selected', &
            child==b+1 .and. project%patches%active_id(3)==child)
        call undo_document_edit(project,undone)
        call check_result(ut, ti, check_group, 'Undo split must restore the mesh source revisions and joins', &
            undone%changed .and. document_undo_stamp(project)==before .and. project%mesh_valid(mesh_id))
        redone=redo_document_edit(project)
        call check_result(ut, ti, check_group, &
            'Redo split must invalidate the previous mesh', redone .and. .not.project%mesh_valid(mesh_id))
        source_=read_document_mesh_source(project,3,0,0,mesh_id)
        call check_result(ut, ti, check_group, 'Remeshing should resolve all propagated children', size(source_%members)==4)
        call generate_document_mesh(project,source_,[2,2,2],.true.,0,mesh,error)
        if (setup_failed(ut, ti, check_group, error)) return
        call check_result(ut, ti, check_group, 'A four-volume split must replace its linked mesh in place', &
            mesh%id==mesh_id .and. project%mesh_count()==1 .and. mesh%cells==32 .and. &
            project%mesh_valid(mesh_id))
        call check_result(ut, ti, check_group, &
            'Split remesh preserves conforming connectivity', allocated(project%meshes(mesh_id)%connected_cells))
        associate(item=>project%scene%library%items(1))
            call texture_anchor_frame(project%scene,project%patches,item%anchor,placement,valid)
            call check_result(ut, ti, check_group, 'Remeshing keeps the common origin and physical tile lengths',valid.and. &
                all(abs(placement%origin-[1,0,0])<1.0e-12_rk).and.all(item%mapping%scale==[0.125_rk,0.5_rk]))
        end associate
        call undo_document_edit(project,undone)
        call undo_document_edit(project,undone)
        call commit_patch_range(project,3,a,2,0.5_rk,0.5_rk,.true.,child,error,split_members)
        if (setup_failed(ut, ti, check_group, error)) return
        edited=document_undo_stamp(project)
        call prepare_mesh_updates(project,.true.,batch)
        call run_mesh_updates(batch)
        call publish_mesh_updates(project,batch,0,updated,error)
        if (setup_failed(ut, ti, check_group, error)) return
        call check_result(ut, ti, check_group, 'Split rebuilds the four-member welded mesh in one edit', &
            size(updated)==1.and.project%mesh_valid(mesh_id).and.document_undo_stamp(project)==edited.and. &
            project%meshes(mesh_id)%elements==32.and.allocated(project%meshes(mesh_id)%connected_cells))
        call undo_document_edit(project,undone)
        call check_result(ut, ti, check_group, &
            'Undo restores both joined volumes and their conforming mesh', &
            undone%changed.and.document_undo_stamp(project)==before.and.project%mesh_valid(mesh_id).and. &
            project%meshes(mesh_id)%elements==16)
        redone=redo_document_edit(project)
        call check_result(ut, ti, check_group, &
            'One Redo restores the four-volume conforming mesh',redone.and.project%mesh_valid(mesh_id).and. &
            project%meshes(mesh_id)%elements==32.and.document_undo_stamp(project)==edited)
        group_id=0
        group%name='Lower pair'
        group%members=[b,a]
        call save_multipatch(project%multipatches,group_id,group,error,catalog=project%patches)
        if (setup_failed(ut, ti, check_group, error)) return
        associate(item=>project%scene%library%items(1))
            call texture_anchor_frame(project%scene,project%patches,item%anchor,placement,valid)
            call check_result(ut, ti, check_group, 'Reversed overlapping groups keep the same anchor', &
                group_id==2.and.valid.and.all(item%anchor==[3,b]).and.all(abs(placement%origin-[1,0,0])<1.0e-12_rk))
        end associate
    end subroutine check_mesh_split

    subroutine check_wrapped_volume(ut, ti, output_dir)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        character(*), intent(in) :: output_dir
        character(:), allocatable :: error
        type(studio_t),target :: state
        type(studio_native_patch) :: patches(2)
        type(multipatch_draft) :: pair
        type(volume_t) :: ring
        type(debug) :: diagnostic
        type(QJsonObject) :: args,result,reported
        real(rk),parameter :: knots(7)=[0,0,1,2,3,4,4],linear(4)=[0,0,1,1]
        real(rk) :: xyz(20,3)
        integer :: group,id,rank,i

        ! Two square annuli. Increasing radius along V reverses the orientation.
        call initialize_state(state)
        call reset_project_document(state%document,.false.)
        call state%document%set_directory(output_dir)
        xyz(:5,1)=[1,0,-1,0,1]
        xyz(:5,2)=[0,1,0,-1,0]
        xyz(6:10,:2)=2*xyz(:5,:2)
        xyz(11:,:2)=xyz(:10,:2)
        do i=1,2
            xyz(:10,3)=i-1
            xyz(11:,3)=i
            call ring%define(knots,linear,linear,xyz,degree=[1,1,1],wrap_parameters=[.true.,.false.,.false.])
            allocate(patches(i)%geometry,source=ring)
        end do
        call state%document%patches%publish(patches,['Lower','Upper'],rank,id,error)
        if (setup_failed(ut, ti, check_group, error)) return
        pair%name='Wrapped assembly'
        pair%kind=rank
        pair%members=[id-1,id]
        pair%joins=[multipatch_join(patch_a=id-1,side_a=6,patch_b=id,side_b=5)]
        group=0
        call save_multipatch(state%document%multipatches,group,pair,error,catalog=state%document%patches)
        if (setup_failed(ut, ti, check_group, error)) return
        call check_rejected_extension(ut, ti, state,group,id-1,1401,'Periodic seam',diagnostic)
        args=QJsonObject()
        call args%insert('kind','assembly')
        call args%insert('id',group)
        call execute_operation(state,'measure',args,result)
        reported=result%objectValue('diagnostic')
        call check_result(ut, ti, check_group, &
            'Assistant keeps unsigned volume with an orientation warning', &
            result%boolValue('ok').and.abs(result%doubleValue('value')-12.0_rk)<1.0e-10_rk.and. &
            reported%intValue('code')==1301.and.reported%stringValue('severity')=='warning'.and. &
            reported%stringValue('location')=='volume')
        call reported%delete()
        call result%delete()
        call args%delete()
    end subroutine check_wrapped_volume

    subroutine check_rejected_extension(ut, ti, state,group,id,expected_code,label,diagnostic)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(studio_t),intent(inout),target :: state
        integer,intent(in) :: group,id,expected_code
        character(*),intent(in) :: label
        type(debug),intent(out) :: diagnostic
        type(debug) :: original
        type(QJsonDocument) :: json
        type(QJsonObject) :: args,result,reported
        type(volume_t) :: solid
        type(connection) :: join
        type(QWidget) :: workspace
        integer(int64) :: before
        integer :: added
        real(rk),parameter :: normal(3)=[1,0,0]

        before=document_undo_stamp(state%document)
        call extend_assembly_face(state%document%multipatches,group,id,2,normal,'Extension',added,diagnostic,state%document%patches)
        select type(native=>state%document%multipatches%groups(group)%native)
        type is(multipatch_volume)
            call native%prepare_face_extension(1,2,normal,solid,join,original)
        end select
        call check_result(ut, ti, check_group, label//' · A protected face rejects extension without changing history', &
            diagnostic%has_error().and.added==0.and.document_undo_stamp(state%document)==before)
        call check_result(ut, ti, check_group, &
            label//' · Studio forwards the original face diagnostic',original%get_code()==expected_code.and. &
            diagnostic%get_code()==original%get_code().and.diagnostic%get_category()==original%get_category().and. &
            diagnostic%get_location()==original%get_location().and.diagnostic%get_message()==original%get_message().and. &
            diagnostic%get_suggestion()==original%get_suggestion().and.diagnostic%get_severity()==original%get_severity())
        state%window=QMainWindow()
        workspace=QWidget(state%window)
        call state%status%build(state%window,workspace)
        call show_studio_diagnostic(state,diagnostic,2500)
        call check_result(ut, ti, check_group, &
            label//' · The Qt status bar and Assistant context share the cause and suggestion', &
            state%status%currentMessage()==original%get_message().and. &
            studio_diagnostic_summary(state)==trim(original%get_message())//new_line('a')//trim(original%get_suggestion()))
        call clear_studio_diagnostic(state,'extend_face')
        json=QJsonDocument_fromJson('{"op":"extrude","name":"Extension","assembly":'//integer_text(group)// &
            ',"targets":[{"kind":"volume","id":'//integer_text(id)//',"feature":"face","index":2}],"vector":[1,0,0]}')
        args=json%object()
        call execute_operation(state,'construct',args,result)
        reported=result%objectValue('diagnostic')
        call check_result(ut, ti, check_group, &
            label//' · The Assistant receives the unchanged six fields on a rejected edit', &
            .not.result%boolValue('ok').and.result%stringValue('error')==original%get_message().and. &
            reported%intValue('code')==original%get_code().and.reported%stringValue('category')==original%get_category().and. &
            reported%stringValue('location')==original%get_location().and.reported%stringValue('severity')=='error'.and. &
            reported%stringValue('message')==original%get_message().and. &
            reported%stringValue('suggestion')==original%get_suggestion().and. &
            document_undo_stamp(state%document)==before)
        call reported%delete()
        call result%delete()
        call args%delete()
        call json%delete()
        call state%window%delete()
    end subroutine check_rejected_extension

    subroutine check_independent_joins(ut, ti, output_dir)
        use forcad_studio_mcp_interfaces, only: assembly_approval_summary
        use forcad_studio_patch_groups, only: commit_multipatch_patch_edits,refresh_multipatch,validate_multipatch_patch_edits
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        character(*), intent(in) :: output_dir
        character(:), allocatable :: error
        type(document_undo_result_t) :: undone
        type(studio_t),target :: state
        type(studio_native_patch) :: candidate(1)
        type(multipatch_draft) :: draft
        type(debug) :: issue
        type(QJsonDocument) :: json
        type(QJsonObject) :: args,result,row,reported
        type(QJsonArray) :: page
        character(:),allocatable :: fields,summary,ticket,joins
        integer :: ids(3),i,rank,id
        integer(int64) :: before
        real(rk) :: start(3),width(3)
        logical :: changed,ok

        call initialize_state(state)
        call build_ui(state,empty_document=.true.)
        call new_studio_project(state,output_dir)
        start=[0.0_rk,1.0_rk,3.0_rk]
        width=[1.0_rk,2.0_rk,1.0_rk]
        do i=1,3
            call construct_studio_primitive(box_shape,'Member '//integer_text(i),[start(i),0.0_rk,0.0_rk], &
                [width(i),1.0_rk,1.0_rk],rank,ids(i),error,catalog=state%document%patches)
            if (setup_failed(ut, ti, check_group, error)) return
        end do
        before=document_undo_stamp(state%document)
        fields='"kind":"volume","members":['//integer_text(ids(1))//','//integer_text(ids(2))//']'
        joins='"joins":[{"patch_a":'//integer_text(ids(1))//',"side_a":2,"patch_b":'//integer_text(ids(2))// &
            ',"side_b":1,"continuity":1}]'
        json=QJsonDocument_fromJson('{'//fields//','//joins//'}')
        args=json%object()
        result=QJsonObject()
        call preview_interfaces(state,args,result,error)
        if (setup_failed(ut, ti, check_group, error)) return
        page=result%arrayValue('items')
        row=page%objectAt(0)
        reported=row%objectValue('diagnostic')
        ticket=result%stringValue('preview_revision')
        call check_result(ut, ti, check_group, 'A C1 mismatch reports the core cause during interface inspection', &
            .not.result%boolValue('can_apply').and.row%stringValue('status')=='continuity_mismatch'.and. &
            reported%intValue('code')==1429.and.reported%stringValue('location')=='check_connection')
        call reported%delete()
        call page%delete()
        call row%delete()
        call result%delete()
        call args%delete()
        call json%delete()

        do i=1,2
            if(i==1)then
                json=QJsonDocument_fromJson('{"name":"Chain",'//fields//','//joins//'}')
            else
                json=QJsonDocument_fromJson('{"name":"Chain","preview_revision":"'//ticket//'"}')
            end if
            args=json%object()
            call assembly_approval_summary(state,args,summary,error,issue)
            ok=issue%get_code()==1429.and.len(error)>0.and.len(summary)==0
            call execute_operation(state,'assemble',args,result)
            reported=result%objectValue('diagnostic')
            call check_result(ut, ti, check_group, 'Approval and execution preserve the same seam failure '//integer_text(i), &
                ok.and..not.result%boolValue('ok').and.reported%intValue('code')==issue%get_code().and. &
                reported%stringValue('category')==issue%get_category().and.reported%stringValue('severity')=='error'.and. &
                reported%stringValue('message')==issue%get_message().and. &
                reported%stringValue('location')==issue%get_location().and. &
                reported%stringValue('suggestion')==issue%get_suggestion().and.document_undo_stamp(state%document)==before)
            call reported%delete()
            call result%delete()
            call args%delete()
            call json%delete()
        end do

        draft%name='Chain'
        draft%kind=rank
        draft%members=ids
        draft%joins=[multipatch_join(ids(1),2,ids(2),1),multipatch_join(ids(2),2,ids(3),1)]
        id=0
        call save_multipatch(state%document%multipatches,id,draft,error,catalog=state%document%patches,diagnostic=issue)
        if (setup_failed(ut, ti, check_group, error)) return
        call check_result(ut, ti, check_group, &
            'A C0 retry validates both connections',issue%ok.and.state%document%multipatches%groups(id)%validation%checked_joins==2)
        json=QJsonDocument_fromJson('{"name":"Chain","preview_revision":"'//ticket//'"}')
        args=json%object()
        call assembly_approval_summary(state,args,summary,error,issue)
        call check_result(ut, ti, check_group, &
            'A changed revision takes priority over an old diagnostic',issue%ok.and.index(error,'changed')>0)
        call args%delete()
        call json%delete()

        before=document_undo_stamp(state%document)
        call state%document%patches%copy_geometry(rank,ids(3),candidate(1)%geometry)
        select type(g=>candidate(1)%geometry)
        type is(volume_t)
            call g%set_control_points(3.1_rk,1,1)
        end select
        call commit_multipatch_patch_edits(state%document%multipatches,id,rank,ids(3:),candidate, &
            'control edit',state%document%patches,changed,error,diagnostic=issue)
        call check_result(ut, ti, check_group, 'Rejected member edit keeps the native assembly and history', &
            .not.changed.and.issue%get_code()==1429.and.index(error,'Join 2')>0.and. &
            state%document%multipatches%groups(id)%validation%valid.and.document_undo_stamp(state%document)==before)
        call state%document%patches%copy_geometry(rank,ids(3),candidate(1)%geometry)
        select type(g=>candidate(1)%geometry)
        type is(volume_t)
            call g%set_control_points(4.1_rk,2,1)
        end select
        state%document%multipatches%groups(id)%definition%joins(1)%continuity=1
        call validate_multipatch_patch_edits(state%document%multipatches,id,rank,ids(3:),candidate, &
            state%document%patches,error,diagnostic=issue)
        call check_result(ut, ti, check_group, 'Continuity change invalidates unrelated seam reuse', &
            issue%get_code()==1429.and.index(error,'Join 1')>0)
        call refresh_multipatch(state%document%multipatches,id,.false.,state%document%patches)
        call check_result(ut, ti, check_group, 'A new join order is checked even when the member revisions match', &
            .not.state%document%multipatches%groups(id)%validation%valid.and. &
            state%document%multipatches%groups(id)%validation%diagnostic%get_code()==1429)
        state%document%multipatches%groups(id)%definition%joins(1)%continuity=0
        call refresh_multipatch(state%document%multipatches,id,.false.,state%document%patches)
        call check_result(ut, ti, check_group, &
            'Restoring the join clears the cached failure',state%document%multipatches%groups(id)%validation%valid)
        call commit_multipatch_patch_edits(state%document%multipatches,id,rank,ids(3:),candidate, &
            'control edit',state%document%patches,changed,error,diagnostic=issue)
        call check_result(ut, ti, check_group, 'An exterior edit rechecks only the incident seam',changed.and.issue%ok.and. &
            state%document%multipatches%groups(id)%validation%checked_joins==1)
        call refresh_multipatch(state%document%multipatches,id,.true.,state%document%patches)
        call check_result(ut, ti, check_group, &
            'Forced revalidation checks both seams',state%document%multipatches%groups(id)%validation%valid.and. &
            state%document%multipatches%groups(id)%validation%checked_joins==2)
        call undo_document_edit(state%document,undone)
        call check_result(ut, ti, check_group, &
            'One Undo restores the previous validated chain',undone%changed.and.document_undo_stamp(state%document)==before)
        call state%window%delete()
    end subroutine check_independent_joins

end module test_studio_multipatch_edits
