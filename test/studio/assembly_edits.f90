program assembly_edits
    use qt_core_classes, only: QTemporaryDir, QDir_currentPath, QDir_exists
    use studio_forcad, only: rk, box_shape
    use studio_construction, only: construct_studio_primitive
    use studio_single_patch, only: commit_single_patch_split, rename_single_patch, single_patch_name
    use studio_document, only: studio_document_t, document_has_changes, document_mesh_valid, set_document_project_directory
    use studio_project_file, only: reset_project_document, save_project_document, open_project_document
    use studio_selection, only: selection_target_t, selection_assembly
    use studio_document_deletion, only: delete_document_selection
    use studio_edit_history, only: document_undo_result_t, undo_document_edit, redo_document_edit
    use studio_mesh_operations, only: mesh_source_t, mesh_publication_t, read_document_mesh_source, generate_document_mesh
    use studio_multipatch, only: multipatch_draft, multipatch_join
    use studio_multipatch_collection, only: save_multipatch, count_multipatches
    use studio_history_storage, only: finish_history_storage
    implicit none

    type(QTemporaryDir) :: folder
    type(studio_document_t) :: document, reopened
    type(multipatch_draft) :: assembly
    type(document_undo_result_t) :: undone
    type(mesh_source_t) :: source
    type(mesh_publication_t) :: publication
    type(selection_target_t) :: selected(2)
    integer :: kind, left, right, first, second, removed
    character(:), allocatable :: path, error

    if (QDir_exists('test/output')) then
        folder = QTemporaryDir(QDir_currentPath()//'/test/output/run-studio-XXXXXX')
    else
        folder = QTemporaryDir()
    end if
    if (.not.folder%isValid()) error stop 'Missing test folder'
    path = folder%path()//'/assemblies.fcad'
    call reset_project_document(document,.false.)
    call set_document_project_directory(document,folder%path())
    call construct_studio_primitive(box_shape,'Block',[0.0_rk,0.0_rk,0.0_rk],[2.0_rk,1.0_rk,1.0_rk], &
        kind,left,error,catalog=document%patches)
    call check_error()
    call rename_single_patch(kind,left,'Renamed block',error,document%patches)
    call check_error()
    call undo_document_edit(document,undone)
    if (.not.undone%changed) error stop 'Undo patch rename'
    if (single_patch_name(kind,left,document%patches)/='Block') error stop 'Undo must restore the original patch name'
    if (.not.redo_document_edit(document)) error stop 'Redo patch rename'
    if (single_patch_name(kind,left,document%patches)/='Renamed block') error stop 'Redo must restore the edited patch name'
    call commit_single_patch_split(kind,1,0.5_rk,right,error,catalog=document%patches,patch_id=left)
    call check_error()
    assembly%kind = kind
    assembly%members = [left,right]
    assembly%joins = [multipatch_join(patch_a=left,side_a=2,patch_b=right,side_b=1)]
    first = 0
    second = 0
    call save_group(first,'First')
    call save_group(second,'Second')
    call save_project_document(document,path,error,remember_path=.true.)
    call check_error()
    if (document_has_changes(document)) error stop 'Clean project after save'
    call check_geometry_patterns()
    if(document_has_changes(document))error stop 'Undo pattern must preserve saved visibility before the first display refresh'
    call check_assistant_assembly_inspection()
    call check_assistant_mesh_preview()
    call check_connected_extension()
    call check_mesh_split()

    selected = [selection_target_t(category=selection_assembly,id=first),selection_target_t(category=selection_assembly,id=second)]
    call delete_document_selection(document,selected,.false.,removed,error)
    call check_error()
    if (removed/=2.or.count_multipatches(document%multipatches)/=0) error stop 'Both unmeshed assemblies must be deleted'
    if (.not.document_has_changes(document)) error stop 'Bulk assembly deletion must mark the project as changed'
    call undo_document_edit(document,undone)
    if (.not.undone%changed.or.document_has_changes(document)) error stop 'Undo must return to the saved assemblies'
    if (.not.redo_document_edit(document)) error stop 'Redo bulk deletion'
    if (.not.document_has_changes(document)) error stop 'Redone deletion must mark the project as changed'
    call save_project_document(document,path,error,remember_path=.true.)
    call check_error()
    call undo_document_edit(document,undone)
    if (.not.undone%changed.or..not.document_has_changes(document)) error stop 'Undo after save must report unsaved changes'
    if (.not.redo_document_edit(document)) error stop 'Redo saved deletion'
    if (document_has_changes(document)) error stop 'Redo must return to the saved deletion'
    call undo_document_edit(document,undone)

    call mesh_group(first)
    call mesh_group(second)
    call check_assistant_lattice_schema()
    call check_preview_arguments()
    call check_profile_construction_previews()
    call check_deformation_edit()
    if (.not.allocated(document%meshes(1)%connected_cells)) error stop 'Expected a conforming mesh'
    deallocate(assembly%joins)
    call save_group(first,'First')
    if (document_mesh_valid(document,1)) error stop 'Removed join must invalidate the welded mesh'
    if (.not.document_mesh_valid(document,2)) error stop 'Unedited assembly mesh must remain current'
    call save_project_document(document,path,error)
    call check_error()
    call open_project_document(reopened,path,error)
    call check_error()
    if (document_mesh_valid(reopened,1)) error stop 'Reopening must preserve stale connectivity'
    call undo_document_edit(document,undone)
    if (.not.undone%changed.or..not.document_mesh_valid(document,1)) error stop 'Undo must restore the welded interface'
    if (.not.redo_document_edit(document)) error stop 'Redo join removal'
    if (document_mesh_valid(document,1)) error stop 'Redo must invalidate the conforming mesh'
    call undo_document_edit(document,undone)
    assembly%joins = document%multipatches%groups(first)%definition%joins
    call save_group(first,'Renamed')
    call check_source(document,1,first,'Renamed')
    call check_source(document,2,second,'Second')
    call undo_document_edit(document,undone)
    if (.not.undone%changed) error stop 'Undo assembly rename'
    call check_source(document,1,first,'First')
    if (.not.redo_document_edit(document)) error stop 'Redo assembly rename'
    call check_source(document,1,first,'Renamed')
    call save_project_document(document,path,error,remember_path=.true.)
    call check_error()
    call open_project_document(reopened,path,error)
    call check_error()
    call check_source(reopened,1,first,'Renamed')
    call check_source(reopened,2,second,'Second')
    source = read_document_mesh_source(reopened,kind,0,0,1)
    call generate_document_mesh(reopened,source,[3,3,3],.true.,1,.false.,publication,error)
    call check_error()
    if (.not.publication%remeshed.or.size(reopened%meshes)/=2) error stop 'Remesh must replace only the renamed assembly mesh'
    call check_working_frames()
    call check_quality_report()
    call check_picked_fill()
    call check_construction_preview()
    call check_partial_join_edit()
    call check_deformation_ranks()
    call check_planar_deformation_source()
    call finish_history_storage()
    call folder%delete()

contains

    subroutine check_working_frames()
        use forcad,only: coordinate_frame,make_coordinate_frame,nurbs_volume
        use studio_document,only: record_document_properties,mark_document_saved,move_studio_document
        use studio_geometry_operations,only: commit_document_transform
        use studio_forcad,only: affine_transform_t
        use studio_state,only: studio_t
        use studio_single_patch,only: copy_single_patch_geometry
        use studio_mcp_construction,only: preview_model
        use studio_mcp_inspection,only: query_closest_point
        use studio_single_patch,only: scene_transform_step,scene_rotate,scene_translate,commit_scene_transforms
        use studio_edit_history,only: document_undo_stamp
        use forcad,only: nurbs_control_lattice
        use, intrinsic :: iso_fortran_env,only:int64
        use studio_presentation_text,only: integer_text
        use qt,only: QJsonArray
        use qt,only: QJsonDocument,QJsonDocument_fromJson,QJsonObject
        type(studio_t) :: state
        type(studio_document_t) :: project,restored
        type(coordinate_frame) :: frame,identity
        type(affine_transform_t) :: transform
        class(*),allocatable :: geom
        type(nurbs_control_lattice) :: lattice
        real(rk),allocatable :: controls(:,:),evaluated(:,:),handles(:,:)
        type(scene_transform_step) :: steps(2)
        integer(int64) :: before
        type(QJsonArray) :: positions
        type(QJsonDocument) :: json
        type(QJsonObject) :: args,result
        integer :: rank,id
        real(rk),parameter :: origin(3)=[5,3,-2],zero(3)=0,xyz(3)=[2,4,8]
        real(rk) :: actual(3)
        logical :: ok
        character(:),allocatable :: file
        file=folder%path()//'/working-frames.fcad'
        call reset_project_document(project,.false.)
        call set_document_project_directory(project,folder%path())
        call mark_document_saved(project)
        call make_coordinate_frame(origin,[1.0_rk,0.0_rk,1.0_rk],[-1.0_rk,0.0_rk,1.0_rk],frame,ok)
        if(.not.ok)error stop 'Tilted frame rejected'
        if(.not.record_document_properties(project,'Create frame',frames=.true.))error stop 'Frame history'
        if(.not.project%frames%append('Flange',frame))error stop 'Named frame rejected'
        if(.not.document_has_changes(project))error stop 'Frame edit did not dirty the project'
        call undo_document_edit(project,undone)
        if(.not.undone%changed.or.project%frames%count()/=0.or.document_has_changes(project))error stop 'Undo frame'
        if(.not.redo_document_edit(project))error stop 'Redo frame'
        call construct_studio_primitive(box_shape,'Flange block',zero,xyz,rank,id,error,project%patches,frame=frame)
        call check_error()
        call copy_single_patch_geometry(rank,id,geom,project%patches)
        select type(geom)
        type is(nurbs_volume)
            actual=geom%cmp_Xg([1.0_rk,1.0_rk,1.0_rk])
            if(maxval(abs(frame%point_to_local(actual)-xyz))>1.0e-10_rk)error stop 'Tilted box dimensions'
        class default
            error stop 'Missing box'
        end select
        transform%offset=frame%vector_to_world([0.0_rk,0.0_rk,3.0_rk])
        call commit_document_transform(project,rank,[id],0,transform,ok,error)
        call check_error()
        if(.not.ok)error stop 'Move on local Z'
        call copy_single_patch_geometry(rank,id,geom,project%patches)
        select type(geom)
        type is(nurbs_volume)
            actual=geom%cmp_Xg(zero)
            if(maxval(abs(frame%point_to_local(actual)-[0,0,3]))>1.0e-10_rk)error stop 'Incorrect local move'
        end select
        call undo_document_edit(project,undone)
        if(.not.undone%changed.or.project%frames%active/=1)error stop 'Transform Undo changed working frame'
        call save_project_document(project,file,error)
        call check_error()
        call open_project_document(restored,file,error)
        call check_error()
        call move_studio_document(restored,state%document)
        if(.not.project%frames%equivalent(state%document%frames))error stop 'Working frame lost on reopen or tab switch'
        json=QJsonDocument_fromJson('{"steps":[{"op":"box","name":"Flange","frame":"Flange","origin":[0,0,0],"values":[2,4,8]}]}')
        args=json%object()
        result=QJsonObject()
        call preview_model(state,args,result,error)
        call check_error()
        if(.not.allocated(state%construction))error stop 'Missing frame preview'
        select type(g=>state%construction%patches(1)%geometry)
        type is(nurbs_volume)
            actual=g%cmp_Xg([1.0_rk,1.0_rk,1.0_rk])
            if(maxval(abs(frame%point_to_local(actual)-xyz))>1.0e-10_rk)error stop 'Assistant ignored named frame'
        class default
            error stop 'Wrong preview geometry'
        end select
        call args%delete()
        call result%delete()
        call json%delete()
        state%home_active=.false.
        json=QJsonDocument_fromJson('{"kind":"volume","id":'//integer_text(id)//',"frame":"Flange","face":6,"point":[1,2,12]}')
        args=json%object()
        result=QJsonObject()
        call query_closest_point(state,args,result,error)
        call check_error()
        positions=result%arrayValue('position')
        actual=[positions%doubleAt(0),positions%doubleAt(1),positions%doubleAt(2)]
        if(result%stringValue('frame')/='Flange'.or.norm2(actual-[1,2,8])>1.0e-8_rk)error stop 'Closest point returned in wrong frame'
        call positions%delete()
        call args%delete()
        call result%delete()
        call json%delete()

        before=document_undo_stamp(state%document)
        steps=[scene_transform_step(op=scene_rotate,axis=3,value=90.0_rk),scene_transform_step(op=scene_translate,axis=3,value=3.0_rk)]
        call commit_scene_transforms(reshape([rank,id],[2,1]),steps,state%document%model_unit,ok,error,state%document%patches,frame)
        call check_error()
        call copy_single_patch_geometry(rank,id,geom,state%document%patches)
        select type(geom)
        type is(nurbs_volume)
            actual=frame%point_to_local(geom%cmp_Xg([1.0_rk,1.0_rk,1.0_rk]))
            if(norm2(actual-[-4,2,11])>1.0e-9_rk)error stop 'Rotation pivot or move axis used World'
        end select
        call undo_document_edit(state%document,undone)
        if(.not.undone%changed.or.document_undo_stamp(state%document)/=before)error stop 'Batch transform needs one Undo'
        call copy_single_patch_geometry(rank,id,geom,state%document%patches)
        select type(geom)
        type is(nurbs_volume)
            controls=geom%get_Xc()
            actual=frame%point_to_local(geom%cmp_Xg([1.0_rk,1.0_rk,1.0_rk]))
            if(norm2(actual-xyz)>1.0e-9_rk)error stop 'Batch transform did not restore original shape'
        end select
        call lattice%fit(controls,error,frame=frame)
        call check_error()
        handles=lattice%volume%get_Xc()
        if(norm2(frame%point_to_local(handles(1,:)))>1.0e-9_rk)error stop 'Lattice lower corner in wrong frame'
        if(norm2(frame%point_to_local(handles(size(handles,1),:))-xyz)>1.0e-9_rk)error stop 'Lattice upper corner in wrong frame'
        call lattice%evaluate(evaluated,error)
        call check_error()
        if(any(evaluated/=controls))error stop 'Binding moved source geometry'
        call lattice%volume%transform(identity%axes,frame%axes(:,3))
        call lattice%evaluate(evaluated,error)
        call check_error()
        if(maxval(abs(evaluated-controls-spread(frame%axes(:,3),1,size(controls,1))))>1.0e-9_rk)error stop 'Lattice displacement used local XYZ twice'
    end subroutine check_working_frames

    subroutine check_quality_report()
        use studio_mcp_mesh, only: inspect_mesh_quality,mesh_finding_revision
        use studio_state, only: studio_t
        use qt, only: QJsonObject
        type(studio_t) :: state
        type(QJsonObject) :: args,result
        type(mesh_source_t) :: target
        type(mesh_publication_t) :: generated
        character(:),allocatable :: ticket
        integer :: prior_mesh
        call open_project_document(state%document,path,error)
        call check_error()
        target=read_document_mesh_source(state%document,kind,0,first,0)
        call generate_document_mesh(state%document,target,[3,3,3],.true.,0,.false.,generated,error)
        call check_error()
        args=QJsonObject()
        result=QJsonObject()
        call args%insert('id',generated%id)
        call args%insert('offset',7)
        call args%insert('limit',3)
        call inspect_mesh_quality(state,args,result,error)
        call check_error()
        if(result%intValue('inspected_cells')/=3.or.result%intValue('next_offset')/=10)error stop 'Cell quality page'
        if(result%intValue('inverted')/=0.or.result%intValue('near_degenerate')/=0)error stop 'Regular cells flagged'
        ticket=result%stringValue('finding_revision')
        if(len(ticket)==0.or.ticket/=mesh_finding_revision(state,generated%id))error stop 'Quality report revision'
        prior_mesh=generated%id
        call generate_document_mesh(state%document,target,[4,4,4],.true.,prior_mesh,.false.,generated,error)
        call check_error()
        if(ticket==mesh_finding_revision(state,generated%id))error stop 'Old quality finding retained after remesh'
        call args%delete()
        call result%delete()
    end subroutine

    subroutine check_mesh_split()
        use studio_document,only: document_mesh_count
        use studio_edit_history,only: document_undo_stamp
        use studio_geometry_operations,only: commit_patch_range
        use studio_single_patch,only: active_patch_id
        use, intrinsic :: iso_fortran_env,only: int64
        type(studio_document_t),target :: project
        type(multipatch_draft) :: group
        type(mesh_source_t) :: source_
        type(mesh_publication_t) :: mesh
        logical :: redone
        integer(int64) :: before
        integer :: geometry_kind,a,b,group_id,child,mesh_id
        integer,allocatable :: split_members(:,:)

        call reset_project_document(project,.false.)
        call set_document_project_directory(project,folder%path())
        call construct_studio_primitive(box_shape,'A',[0.0_rk,0.0_rk,0.0_rk],[1.0_rk,1.0_rk,1.0_rk],geometry_kind,a,error,catalog=project%patches)
        call check_error()
        call construct_studio_primitive(box_shape,'B',[1.0_rk,0.0_rk,0.0_rk],[1.0_rk,1.0_rk,1.0_rk],geometry_kind,b,error,catalog=project%patches)
        call check_error()
        group_id=0
        group%kind=geometry_kind
        group%name='Conforming pair'
        group%members=[a,b]
        group%joins=[multipatch_join(patch_a=a,side_a=2,patch_b=b,side_b=1)]
        call save_multipatch(project%multipatches,group_id,group,error,catalog=project%patches)
        call check_error()
        source_=read_document_mesh_source(project,3,0,group_id,0)
        call generate_document_mesh(project,source_,[2,2,2],.true.,0,.false.,mesh,error)
        call check_error()
        mesh_id=mesh%id
        if(.not.document_mesh_valid(project,mesh_id).or.mesh%cells/=16)error stop 'Expected a conforming two-volume mesh'
        before=document_undo_stamp(project)
        call commit_patch_range(project,3,a,2,0.5_rk,0.5_rk,.true.,child,error,split_members)
        call check_error()
        if(.not.allocated(split_members))error stop 'Missing split members'
        if(any(shape(split_members)/=[2,2]))error stop 'A split across the join must report both patches'
        if(any(split_members(1,:)/=[a,b]).or.any(split_members(2,:)/=[child,child+1]))error stop 'Incorrect split member IDs'
        if(document_mesh_valid(project,mesh_id))error stop 'Split left superseded mesh current'
        if(child/=b+1.or.active_patch_id(3,project%patches)/=child)error stop 'The requested upper child must be selected'
        call undo_document_edit(project,undone)
        if(.not.undone%changed.or.document_undo_stamp(project)/=before.or..not.document_mesh_valid(project,mesh_id))then
            error stop 'Undo split must restore the mesh source revisions and joins'
        end if
        redone=redo_document_edit(project)
        if(.not.redone.or.document_mesh_valid(project,mesh_id))error stop 'Redo split must invalidate the previous mesh'
        source_=read_document_mesh_source(project,3,0,0,mesh_id)
        if(size(source_%members)/=4)error stop 'Remeshing should resolve all propagated children'
        call generate_document_mesh(project,source_,[2,2,2],.true.,0,.false.,mesh,error)
        call check_error()
        if(mesh%id/=mesh_id.or.document_mesh_count(project)/=1.or.mesh%cells/=32.or..not.document_mesh_valid(project,mesh_id))then
            error stop 'A four-volume split must replace its linked mesh in place'
        end if
        if(.not.allocated(project%meshes(mesh_id)%connected_cells))error stop 'Split remesh lost conforming connectivity'
    end subroutine check_mesh_split

    subroutine check_connected_extension()
        use studio_state,only: studio_t
        use studio_edit_history,only: document_undo_stamp
        use studio_multipatch_collection,only: extend_assembly_face
        use studio_mcp_construction,only: preview_model
        use studio_construction,only: construction_normal,construction_axis,resolve_construction_profile,selected_placement
        use studio_selection,only: selection_patch,pick_face,pick_vertex,pick_edge
        use studio_single_patch,only: single_patch_count,studio_native_patch
        use forcad,only: nurbs_curve,nurbs_surface
        use qt,only: QJsonDocument,QJsonDocument_fromJson,QJsonObject
        use studio_presentation_text,only: integer_text
        use, intrinsic :: iso_fortran_env,only: int64
        type(studio_t),target :: state
        type(QJsonDocument) :: json
        type(QJsonObject) :: args,result
        type(selection_target_t) :: face,edge,vertices(2)
        type(studio_native_patch) :: boundary
        type(mesh_source_t) :: target
        type(mesh_publication_t) :: generated
        integer :: added,count
        integer(int64) :: before
        real(rk) :: normal(3),point(3),direction(3)
        real(rk),allocatable :: xyz(:)

        call open_project_document(state%document,path,error)
        call check_error()
        count=single_patch_count(3,catalog=state%document%patches)
        before=document_undo_stamp(state%document)
        face=selection_target_t(selection_patch,right,3,item=2,feature=pick_face)
        call construction_normal(face,normal,error,state%document%patches)
        call check_error()
        if(maxval(abs(normal-[1.0_rk,0.0_rk,0.0_rk]))>1.0e-12_rk)error stop 'Outward planar face normal'
        call selected_placement([face],point,direction,error,state%document%patches)
        call check_error()
        if(maxval(abs(direction-normal))>1.0e-12_rk)error stop 'Selected plane direction'
        call resolve_construction_profile(face,boundary,error,state%document%patches)
        call check_error()
        select type(surface=>boundary%geometry)
        type is(nurbs_surface)
            xyz=surface%cmp_Xg([0.5_rk,0.5_rk])
            if(maxval(abs(point-xyz))>1.0e-12_rk)error stop 'Selected plane center'
        class default
            error stop 'Selected plane resolution'
        end select
        edge=selection_target_t(selection_patch,right,3,item=9,feature=pick_edge)
        call construction_axis([edge],point,direction,error,state%document%patches)
        call check_error()
        if(maxval(abs(direction-[0.0_rk,0.0_rk,1.0_rk]))>1.0e-12_rk)error stop 'Volume edge axis'
        vertices=[selection_target_t(selection_patch,right,3,item=1,feature=pick_vertex), &
            selection_target_t(selection_patch,right,3,item=5,feature=pick_vertex)]
        call construction_axis(vertices,point,direction,error,state%document%patches)
        call check_error()
        call resolve_construction_profile(edge,boundary,error,state%document%patches)
        call check_error()
        select type(curve=>boundary%geometry)
        type is(nurbs_curve)
            xyz=curve%cmp_Xg(curve%get_knot(curve%get_degree()+1))
            if(maxval(abs(point-xyz))>1.0e-12_rk)error stop 'Selected axis endpoints'
        class default
            error stop 'Volume edge resolution'
        end select
        json=QJsonDocument_fromJson('{"steps":[{"op":"existing","name":"Side","target":{"kind":"volume","id":'// &
             integer_text(right)//',"feature":"face","index":2}},{"op":"extrude","name":"Extension","source":1,"values":[1,0,0]}]}')
        args=json%object()
        result=QJsonObject()
        call preview_model(state,args,result,error)
        call check_error()
        if(result%intValue('output_count')/=1.or.document_undo_stamp(state%document)/=before)error stop 'Read-only existing reference'
        call result%delete()
        call args%delete()
        call json%delete()
        call extend_assembly_face(state%document%multipatches,first,left,2,normal,'Occupied',added,error,state%document%patches)
        if(len(error)==0.or.added/=0.or.document_undo_stamp(state%document)/=before)error stop 'Occupied face changed history'
        call extend_assembly_face(state%document%multipatches,first,right,2,normal,'Extension',added,error,state%document%patches)
        call check_error()
        if(added/=count+1.or.size(state%document%multipatches%groups(first)%definition%members)/=3)error stop 'Extension not connected'
        target=read_document_mesh_source(state%document,3,0,first,0)
        call generate_document_mesh(state%document,target,[2,2,2],.true.,0,.false.,generated,error)
        call check_error()
        associate(mesh=>state%document%meshes(generated%id))
            if(.not.allocated(mesh%connected_points).or.size(mesh%parts)/=3)error stop 'Conforming extension mesh'
            if(mesh%nodes>=sum([(size(mesh%parts(added)%points,1),added=1,3)]))error stop 'Unmerged interface nodes'
        end associate
        call undo_document_edit(state%document,undone)
        if(.not.undone%changed)error stop 'Undo extension mesh'
        call undo_document_edit(state%document,undone)
        if(.not.undone%changed.or.document_undo_stamp(state%document)/=before)error stop 'Extension was not one Undo'
        if(single_patch_count(3,state%document%patches)/=count)error stop 'Undo left a new patch'
        if(size(state%document%multipatches%groups(first)%definition%members)/=2)error stop 'Undo left a new join'
        if(.not.redo_document_edit(state%document))error stop 'Redo extension'
        if(size(state%document%multipatches%groups(first)%definition%members)/=3)error stop 'Redo left disconnected patch'
    end subroutine

    subroutine check_picked_fill()
        use studio_boundary_operations,only: publish_boundary_feature
        use studio_selection,only: selection_patch,pick_face,pick_edge
        use studio_forcad,only: rectangle_shape
        use studio_single_patch,only: single_patch_count
        type(studio_document_t),target :: project
        type(selection_target_t) :: faces(6),edges(4)
        integer :: i,rank,box,rectangle,new_id,ncurve,nsurface,nvolume
        call reset_project_document(project,.false.)
        call set_document_project_directory(project,folder%path())
        call construct_studio_primitive(box_shape,'Box',[0.0_rk,0.0_rk,0.0_rk],[2.0_rk,3.0_rk,4.0_rk], &
            rank,box,error,project%patches)
        call check_error()
        call construct_studio_primitive(rectangle_shape,'Face',[0.0_rk,0.0_rk,0.0_rk],[2.0_rk,3.0_rk,0.0_rk], &
            rank,rectangle,error,project%patches)
        call check_error()
        ncurve=single_patch_count(1,project%patches)
        nsurface=single_patch_count(2,project%patches)
        nvolume=single_patch_count(3,project%patches)
        faces=[(selection_target_t(selection_patch,box,3,item=i,feature=pick_face),i=1,6)]
        call publish_boundary_feature(project%patches,2,faces,0,0.0_rk,'Filled box',rank,new_id,error)
        call check_error()
        if(rank/=3.or.new_id/=nvolume+1.or.single_patch_count(2,project%patches)/=nsurface)error stop 'Fill published intermediate faces'
        call undo_document_edit(project,undone)
        if(.not.undone%changed.or.project%patches%patch_available(3,new_id))error stop 'Picked face fill Undo'
        edges=[(selection_target_t(selection_patch,rectangle,2,item=i,feature=pick_edge),i=1,4)]
        call publish_boundary_feature(project%patches,1,edges,0,0.0_rk,'Filled face',rank,new_id,error)
        call check_error()
        if(rank/=2.or.new_id/=nsurface+1.or.single_patch_count(1,project%patches)/=ncurve)error stop 'Fill published intermediate edges'
        call undo_document_edit(project,undone)
        if(.not.undone%changed.or.project%patches%patch_available(2,new_id))error stop 'Picked edge fill Undo'
    end subroutine

    subroutine check_construction_preview()
        use studio_presentation_text,only: integer_text
        use studio_multipatch_collection,only: extend_assembly_face
        use qt, only: QJsonDocument,QJsonDocument_fromJson,QJsonObject
        use studio_state, only: studio_t
        use studio_mcp_construction, only: preview_model,build_model,construct_existing
        use studio_edit_history, only: document_undo_stamp
        use, intrinsic :: iso_fortran_env, only: int64
        type(studio_t),target :: state
        type(QJsonDocument) :: json
        type(QJsonObject) :: args,result
        integer :: extra
        integer(int64) :: before
        character(:),allocatable :: revision
        call reset_project_document(state%document,.false.)
        before=document_undo_stamp(state%document)
        json=QJsonDocument_fromJson('{"steps":[{"op":"box","name":"First","origin":[0,0,0],"values":[1,1,1]},'// &
            '{"op":"box","name":"Second","origin":[1,0,0],"values":[1,1,1]}],"assembly":"Joined pair"}')
        args=json%object()
        result=QJsonObject()
        call preview_model(state,args,result,error)
        call check_error()
        if(.not.result%boolValue('can_apply'))error stop 'Expected connected draft'
        if(document_undo_stamp(state%document)/=before)error stop 'Preview changed history'
        revision=result%stringValue('preview_revision')
        call build_model(state,args,result,error)
        if(index(error,'on screen')==0)error stop 'Direct mutation bypassed staged construction'
        call args%delete()
        call result%delete()
        call json%delete()
        args=QJsonObject()
        result=QJsonObject()
        call args%insert('cancel',.true.)
        call args%insert('preview_revision',revision)
        call preview_model(state,args,result,error)
        call check_error()
        if(allocated(state%construction).or.document_undo_stamp(state%document)/=before)error stop 'Discard changed project'
        call result%delete()
        call args%delete()

        call open_project_document(state%document,path,error)
        call check_error()
        before=document_undo_stamp(state%document)
        json=QJsonDocument_fromJson('{"op":"extrude","name":"Extension","preview":true,"assembly":'//integer_text(first)// &
            ',"targets":[{"kind":"volume","id":'//integer_text(right)//',"feature":"face","index":2}],"distance":1}')
        args=json%object()
        result=QJsonObject()
        call construct_existing(state,args,result,error)
        call check_error()
        if(.not.result%boolValue('can_apply'))error stop 'Assembly extension preview unavailable'
        if(document_undo_stamp(state%document)/=before)error stop 'Connected preview published an edit'
        if(state%construction%extension_join%patch_a/=right.or.state%construction%extension_group/=first)error stop 'Incorrect preview join'
        revision=result%stringValue('preview_revision')
        if(size(state%document%multipatches%groups(first)%definition%members)/=2)error stop 'Preview added assembly member'
        call args%delete()
        call result%delete()
        call json%delete()
        args=QJsonObject()
        result=QJsonObject()
        call args%insert('preview_revision',revision)
        call extend_assembly_face(state%document%multipatches,first,right,2,[1.0_rk,0.0_rk,0.0_rk],'Another edit', &
            extra,error,state%document%patches,state%document%meshes)
        call check_error()
        call build_model(state,args,result,error)
        if(index(error,'preview changed')==0)error stop 'Stale assembly extension was applied'
        if(size(state%document%multipatches%groups(first)%definition%members)/=3)error stop 'Stale preview changed assembly'
        call args%delete()
        call result%delete()
    end subroutine

    subroutine check_geometry_patterns()
        use studio_patterns, only: pattern_geometry,geometry_pattern,mirror_copy,linear_pattern,circular_pattern
        use studio_single_patch, only: copy_single_patch_geometry
        use studio_selection, only: selection_patch
        use studio_edit_history, only: document_undo_stamp
        use forcad, only: nurbs_volume
        use, intrinsic :: iso_fortran_env, only: int64
        type(geometry_pattern) :: request
        type(selection_target_t),allocatable :: added(:)
        type(selection_target_t) :: target
        class(*),allocatable :: shape,original
        real(rk) :: xyz(3),expected(3),uv(3),lo(3),hi(3),a(3),b(3),c(3),det
        integer(int64) :: before
        integer :: i,d,mode,id,ngroups,npatch
        call check_shared_pattern_sources()
        before=document_undo_stamp(document)
        ngroups=count_multipatches(document%multipatches)
        npatch=document%patches%patch_count(kind)
        do mode=mirror_copy,circular_pattern
            request=geometry_pattern(mode=mode)
            request%direction=[1.0_rk,0.0_rk,0.0_rk]
            request%origin=[0.25_rk,0.0_rk,0.0_rk]
            if(mode/=mirror_copy)request%copies=2
            if(mode==circular_pattern)then
                request%direction=[0.0_rk,0.0_rk,1.0_rk]
                request%angle=90.0_rk
            end if
            target=selection_target_t(selection_assembly,first)
            call pattern_geometry(document,target,request,added,error)
            call check_error()
            if(size(added)/=request%copies)error stop 'Pattern copy count'
            do i=1,size(added)
                associate(entry=>document%multipatches%groups(added(i)%id))
                    if(.not.entry%validation%valid.or.entry%validation%connections/=1)error stop 'Pattern lost native join'
                    id=entry%definition%members(1)
                end associate
                call copy_single_patch_geometry(kind,left,original,catalog=document%patches)
                call copy_single_patch_geometry(kind,id,shape,catalog=document%patches)
                select type(volume=>shape)
                type is(nurbs_volume)
                    do d=1,3
                        lo(d)=volume%get_knot(d,volume%get_degree(d)+1)
                        hi(d)=volume%get_knot(d,volume%get_nc(d)+1)
                    end do
                    uv=lo+(hi-lo)*[0.25_rk,0.35_rk,0.15_rk]
                    xyz=volume%cmp_Xg(uv)
                    select type(source_volume=>original)
                    type is(nurbs_volume)
                        if(mode==mirror_copy)then
                            expected=source_volume%cmp_Xg(hi+lo-uv)
                        else
                            expected=source_volume%cmp_Xg(uv)
                        end if
                    end select
                    select case(mode)
                    case(mirror_copy)
                        expected(1)=0.5_rk-expected(1)
                        a=volume%cmp_Xg(uv,order=[1,0,0])
                        b=volume%cmp_Xg(uv,order=[0,1,0])
                        c=volume%cmp_Xg(uv,order=[0,0,1])
                        det=a(1)*(b(2)*c(3)-b(3)*c(2))-a(2)*(b(1)*c(3)-b(3)*c(1))+a(3)*(b(1)*c(2)-b(2)*c(1))
                        if(det<=0)error stop 'Reflection inverted volume'
                    case(linear_pattern)
                        expected(1)=expected(1)+i
                    case(circular_pattern)
                        if(i==1)then
                            expected(1:2)=[0.25_rk-expected(2),expected(1)-0.25_rk]
                        else
                            expected(1:2)=[0.5_rk-expected(1),-expected(2)]
                        end if
                    case default
                        error stop 'Unexpected pattern mode'
                    end select
                    if(norm2(xyz-expected)>1.0e-9_rk)error stop 'Pattern placed a copy incorrectly'
                class default
                    error stop 'Pattern lost volume geometry'
                end select
            end do
            call undo_document_edit(document,undone)
            if(.not.undone%changed.or.document%patches%patch_count(kind)/=npatch.or. &
                count_multipatches(document%multipatches)/=ngroups.or.document_undo_stamp(document)/=before)error stop 'Pattern must undo once'
            if(.not.redo_document_edit(document))error stop 'Pattern redo'
            if(count_multipatches(document%multipatches)/=ngroups+request%copies)error stop 'Pattern redo lost joins'
            call undo_document_edit(document,undone)
        end do
        request=geometry_pattern(mode=mirror_copy,direction=[0.0_rk,0.0_rk,0.0_rk])
        call pattern_geometry(document,selection_target_t(selection_patch,left,kind),request,added,error)
        if(len(error)==0.or.document_undo_stamp(document)/=before)error stop 'Invalid mirror edited the document'
    end subroutine

    subroutine check_shared_pattern_sources()
        use studio_patterns, only: prepare_pattern_draft,publish_pattern_draft,pattern_geometry,geometry_pattern,circular_pattern,pattern_full
        use studio_construction_draft, only: construction_draft
        use studio_selection, only: selection_patch
        use studio_edit_history, only: document_undo_stamp
        use studio_forcad, only: line_shape
        use, intrinsic :: iso_fortran_env, only: int64
        type(construction_draft),allocatable :: draft,stale
        type(geometry_pattern) :: request
        type(selection_target_t) :: targets(5)
        type(selection_target_t),allocatable :: added(:)
        integer :: line_rank,line_id,volumes,assemblies,i
        integer(int64) :: before
        request=geometry_pattern(mode=circular_pattern,copies=7,direction=[1.0_rk,-1.0_rk,2.0_rk],spacing=pattern_full)
        call construct_studio_primitive(line_shape,'Pattern line',[1.0_rk,2.0_rk,3.0_rk],[2.0_rk,3.0_rk,3.0_rk], &
            line_rank,line_id,error,catalog=document%patches)
        call check_error()
        before=document_undo_stamp(document)
        volumes=document%patches%patch_count(kind)
        assemblies=count_multipatches(document%multipatches)
        targets=[selection_target_t(selection_patch,line_id,line_rank),selection_target_t(selection_assembly,first), &
            selection_target_t(selection_assembly,second),selection_target_t(selection_patch,left,kind),selection_target_t(selection_assembly,first)]
        call prepare_pattern_draft(document,targets,request,draft,error)
        call check_error()
        if(document_undo_stamp(document)/=before.or.size(draft%patches)/=21.or.draft%pattern%source_count/=3)then
            error stop 'Pattern preview must deduplicate repeated selections and shared assembly members'
        end if
        call prepare_pattern_draft(document,targets,request,stale,error)
        call check_error()
        call publish_pattern_draft(document,draft,added,error)
        call check_error()
        if(size(added)/=21.or.document%patches%patch_count(kind)/=volumes+14.or.count_multipatches(document%multipatches)/=assemblies+14)then
            error stop 'Whole-circle mixed-source publication'
        end if
        do i=assemblies+1,assemblies+14,2
            if(any(document%multipatches%groups(i)%definition%members/=document%multipatches%groups(i+1)%definition%members))then
                error stop 'Pattern duplicated shared member geometry'
            end if
        end do
        call publish_pattern_draft(document,stale,added,error)
        if(len(error)==0)error stop 'A stale pattern preview was published'
        call undo_document_edit(document,undone)
        if(document_undo_stamp(document)/=before.or.count_multipatches(document%multipatches)/=assemblies.or. &
            document%patches%patch_count(line_rank)/=line_id.or.document%patches%patch_count(kind)/=volumes)error stop 'Mixed pattern Undo'
        if(.not.redo_document_edit(document))error stop 'Mixed pattern Redo'
        if(document%patches%patch_count(line_rank)/=line_id+7.or.count_multipatches(document%multipatches)/=assemblies+14)then
            error stop 'Mixed pattern Redo lost source objects'
        end if
        call undo_document_edit(document,undone)
        targets(5)=selection_target_t(selection_patch,volumes+1,kind)
        call pattern_geometry(document,targets,request,added,error)
        if(len(error)==0.or.document_undo_stamp(document)/=before)error stop 'Partial publication for missing source'
        call undo_document_edit(document,undone)
    end subroutine

    subroutine check_assistant_assembly_inspection()
        use studio_mcp_interfaces, only: preview_interfaces,interface_preview_revision,reviewed_assembly
        use studio_mcp_geometry_edits, only: assemble_patches
        use qt, only: QJsonObject,QJsonArray
        use studio_state, only: studio_t
        use studio_mcp_inspection, only: inspect_scene,inspect_assembly
        type(studio_t),target :: studio
        type(QJsonObject) :: args,result,row
        type(QJsonArray) :: page
        character(:),allocatable :: revision,ticket
        type(multipatch_draft) :: reviewed
        integer :: reviewed_id

        studio%home_active=.false.
        call open_project_document(studio%document,path,error)
        call check_error()
        result=QJsonObject()
        call inspect_scene(studio,result,1,1,'assemblies')
        page=result%arrayValue('assemblies')
        row=page%objectAt(0)
        if(result%contains('objects').or.result%contains('meshes').or.result%boolValue('has_more'))error stop 'Assembly-only page'
        if(result%intValue('assembly_count')/=2.or.page%size()/=1.or.row%intValue('id')/=second)error stop 'Assembly page offset'
        call row%delete()
        call page%delete()
        call result%delete()
        args=QJsonObject()
        call args%insert('id',first)
        result=QJsonObject()
        call inspect_assembly(studio,args,result,error)
        call check_error()
        if(result%intValue('join_count')/=1.or.result%contains('joins').or.result%contains('controls'))error stop 'Assembly summary'
        call result%delete()
        result=QJsonObject()
        call args%insert('detail','joins')
        call inspect_assembly(studio,args,result,error)
        call check_error()
        page=result%arrayValue('joins')
        row=page%objectAt(0)
        if(page%size()/=1.or.row%intValue('patch_a')/=left.or.row%intValue('patch_b')/=right)error stop 'Exact assembly join'
        call row%delete()
        call page%delete()
        call result%delete()
        call args%delete()
        revision=interface_preview_revision(studio)
        args=QJsonObject()
        call args%insert('id',first)
        result=QJsonObject()
        call preview_interfaces(studio,args,result,error)
        call check_error()
        ticket=result%stringValue('preview_revision')
        if(len(ticket)==0.or.ticket==revision.or.interface_preview_revision(studio)/=revision)error stop 'Interface plan revision'
        if(.not.result%boolValue('can_apply').or.result%intValue('proposed_join_count')/=1)error stop 'Reviewed join count'
        page=result%arrayValue('items')
        row=page%objectAt(0)
        if(page%size()/=1.or.row%stringValue('status')/='matched'.or.row%intValue('saved_join_index')/=1)error stop 'Saved join preview'
        call row%delete()
        call page%delete()
        call result%delete()
        result=QJsonObject()
        call args%insert('filter','issues')
        call preview_interfaces(studio,args,result,error)
        call check_error()
        if(result%intValue('total')/=0.or.result%stringValue('preview_revision')/=ticket)error stop 'Filtered cached interface report'
        call result%delete()
        result=QJsonObject()
        call args%delete()
        args=QJsonObject()
        call args%insert('preview_revision',ticket)
        call args%insert('name','Reviewed')
        call reviewed_assembly(studio,args,reviewed_id,reviewed,error)
        call check_error()
        if(reviewed_id/=first.or.size(reviewed%joins)/=1)error stop 'Complete reviewed definition'
        page=QJsonArray()
        call args%insert('joins',page)
        call page%delete()
        call assemble_patches(studio,args,result,error)
        if(index(error,'differ from the reviewed plan')==0.or.interface_preview_revision(studio)/=revision)error stop 'Partial plan accepted'
        call args%insert('preview_revision','stale')
        call assemble_patches(studio,args,result,error)
        if(index(error,'changed after the interface preview')==0.or.interface_preview_revision(studio)/=revision)error stop 'Stale assembly preview'
        call result%delete()
        call args%delete()
    end subroutine check_assistant_assembly_inspection

    subroutine check_assistant_mesh_preview()
        use qt, only: QJsonDocument,QJsonDocument_fromJson,QJsonObject,QJsonArray
        use studio_state, only: studio_t
        use studio_mcp_mesh, only: preview_mesh,mesh_approval_summary
        use studio_mcp_interfaces, only: interface_preview_revision
        use studio_presentation_text, only: integer_text
        type(studio_t) :: studio
        type(QJsonDocument) :: json
        type(QJsonObject) :: args,result,row
        type(QJsonArray) :: page
        character(:),allocatable :: revision,ticket,summary
        call open_project_document(studio%document,path,error)
        call check_error()
        revision=interface_preview_revision(studio)
        json=QJsonDocument_fromJson('{"target":{"kind":"assembly","id":'//integer_text(first)//'},"conforming":true,'// &
            '"patch_cells":[{"patch_id":'//integer_text(right)//',"cells":[2,5,3]},{"patch_id":'//integer_text(left)//',"cells":[2,2,3]}]}')
        args=json%object()
        result=QJsonObject()
        call preview_mesh(studio,args,result,error)
        call check_error()
        if(result%boolValue('can_apply').or.result%intValue('total_cells')/=42)error stop 'Conflicting exact mesh preview'
        page=result%arrayValue('conflicts')
        row=page%objectAt(0)
        if(page%size()/=1.or.row%intValue('patch_a')/=left.or.row%stringValue('axis_b')/='V'.or. &
            row%intValue('synchronized')/=5)error stop 'Preview maps the interface counts'
        call row%delete()
        call page%delete()
        ticket=result%stringValue('preview_revision')
        call result%delete()
        call args%insert('synchronize',.true.)
        call args%insert('preview_revision',ticket)
        call mesh_approval_summary(studio,args,summary,error)
        if(index(error,'changed after the mesh preview')==0)error stop 'Changed sizing needs a fresh preview'
        call args%delete()
        args=json%object()
        call args%insert('synchronize',.true.)
        result=QJsonObject()
        call preview_mesh(studio,args,result,error)
        call check_error()
        if(.not.result%boolValue('can_apply').or.result%intValue('total_cells')/=60.or. &
            result%intValue('patches_to_synchronize')/=1)error stop 'Synchronized mesh preview'
        call args%insert('preview_revision',result%stringValue('preview_revision'))
        call mesh_approval_summary(studio,args,summary,error)
        call check_error()
        if(index(summary,'60 hexes')==0.or.interface_preview_revision(studio)/=revision)error stop 'Read-only mesh approval'
        call result%delete()
        call args%delete()
        call json%delete()
    end subroutine

    subroutine check_profile_construction_previews()
        use qt,only: QApplication
        use studio_assistant_system,only: set_process_environment
        use studio_ui,only: build_ui,new_studio_project
        use studio_state,only: studio_t,initialize_state
        type(studio_t),target :: state
        type(QApplication) :: app
        character(*),parameter :: profile='{"op":"nurbs","name":"Section","degrees":[1],"knots":[[0,0,1,1]],"points":[[1,0,0],[2,0,0]]}'
        character(*),parameter :: rail='{"op":"nurbs","name":"Rail","degrees":[2],"knots":[[0,0,0,1,1,1]],'// &
            '"points":[[1,0,0],[1,0,1],[0,0,1]],"weights":[1,0.7071067811865475,1]}'
        character(*),parameter :: middle='{"op":"nurbs","name":"Middle","degrees":[1],"knots":[[0,0,1,1]],"points":[[1,0,3],[2,0,3]]}'
        character(*),parameter :: last='{"op":"nurbs","name":"Last","degrees":[1],"knots":[[0,0,1,1]],"points":[[1,0,6],[2,0,6]]}'
        if(set_process_environment('QT_QPA_PLATFORM','offscreen')/=0)error stop 'Cannot initialize offscreen Qt'
        app=QApplication()
        call initialize_state(state)
        call build_ui(state,empty_document=.true.)
        call new_studio_project(state,folder%path())
        call verify_profile_preview(state,'{"steps":['//profile//',{"op":"extrude","name":"Wall","source":1,"values":[2,0,0],'// &
            '"profile_frame":{"origin":[4,5,6],"x_direction":[0,1,0],"z_direction":[1,0,0]}}],"outputs":[2]}', &
            1.0_rk,[6.0_rk,7.0_rk,6.0_rk],0)
        call verify_profile_preview(state,'{"steps":['//profile//',{"op":"revolve","name":"Turn","source":1,'// &
            '"origin":[0,0,0],"values":[0,1,0],"angle":-90}],"outputs":[2]}',1.0_rk,[0.0_rk,0.0_rk,2.0_rk],0)
        call verify_profile_preview(state,'{"steps":['//profile//','//rail//',{"op":"sweep","name":"Follow","source":1,'// &
            '"spine":2,"follow_tolerance":0.001}],"outputs":[3]}',1.0_rk,[0.0_rk,0.0_rk,2.0_rk],3)
        call verify_profile_preview(state,'{"steps":['//profile//','//middle//','//last//',{"op":"loft","name":"Through",'// &
            '"sections":[1,2,3],"parameters":[-1,0.25,2],"match_sections":true}],"outputs":[4]}',0.25_rk,[2.0_rk,0.0_rk,3.0_rk],3)
        call verify_profile_preview(state,'{"steps":['//profile//','//rail//',{"op":"sweep","name":"Follow","source":1,'// &
            '"spine":2,"follow_tolerance":0.001,"reference":[0,0,1]}],"outputs":[3]}',1.0_rk,[0.0_rk,0.0_rk,0.0_rk],0,'parallel')
        call verify_profile_preview(state,'{"steps":['//profile//','//middle//','//last//',{"op":"loft","name":"Through",'// &
            '"sections":[1,2,3],"parameters":[0,0,1]}],"outputs":[4]}',0.0_rk,[0.0_rk,0.0_rk,0.0_rk],0,'increasing')
        call verify_boundary_previews(state)
        call verify_pattern_previews(state)
        call verify_assistant_lattice_frames(state)
        call state%window%delete()
        call app%delete()
    end subroutine

    subroutine verify_pattern_previews(state)
        use qt,only: QJsonDocument,QJsonDocument_fromJson,QJsonObject,QJsonArray
        use studio_state,only: studio_t
        use studio_mcp_construction,only: build_model
        use studio_edit_history,only: document_undo_stamp
        use studio_single_patch,only: active_patch_id,single_patch_count
        use studio_presentation_text,only: integer_text
        use studio_selection,only: selection_patch,selection_add
        use studio_document,only: commit_working_frames
        use studio_coordinate_frames,only: frame_collection
        use forcad,only: coordinate_frame,make_coordinate_frame
        use studio_units,only: unit_mm
        use, intrinsic :: iso_fortran_env,only: int64
        type(studio_t),intent(inout),target :: state
        type(QJsonDocument) :: json
        type(QJsonObject) :: args,result
        type(QJsonArray) :: values
        real(rk),allocatable :: vector(:)
        character(:),allocatable :: line,box,targets,ticket,stale
        integer(int64) :: before
        integer :: prior(2)
        type(frame_collection) :: frames
        type(coordinate_frame) :: placement
        logical :: valid

        state%document%model_unit=unit_mm
        json=QJsonDocument_fromJson('{"steps":[{"op":"nurbs","name":"Axis","degrees":[1],"knots":[[0,0,1,1]],'// &
            '"points":[[2,3,4],[3,4,4]]},{"op":"box","name":"Source","origin":[0,0,0],"values":[2,3,4]}]}')
        args=json%object()
        result=QJsonObject()
        call build_model(state,args,result,error)
        call check_error()
        call args%delete()
        call json%delete()
        call result%delete()
        line='{"kind":"curve","id":'//integer_text(active_patch_id(1,state%document%patches))//'}'
        box='{"kind":"volume","id":'//integer_text(active_patch_id(3,state%document%patches))//'}'
        targets='"targets":['//box//','//line//']'
        prior=[single_patch_count(1,state%document%patches),single_patch_count(3,state%document%patches)]
        before=document_undo_stamp(state%document)

        call state%selection%clear()
        call state%selection%change(selection_target_t(selection_patch,active_patch_id(1,state%document%patches),1),selection_add)
        call check_pattern_request(state,'{"op":"circular","copies":2,"spacing":"full","preview":true,"references":['//line//']}',result)
        if(len(error)==0.or.document_undo_stamp(state%document)/=before)error stop 'A selected axis was implicitly copied'
        call result%delete()
        call state%selection%change(selection_target_t(selection_patch,active_patch_id(3,state%document%patches),3),selection_add)
        call check_pattern_request(state,'{"op":"circular","copies":2,"spacing":"full","preview":true,"references":['//line//']}',result)
        call check_error()
        if(result%intValue('source_count')/=1.or.result%intValue('created_object_count')/=2)error stop 'A selected reference became a source'
        call result%delete()
        call check_pattern_request(state,'{"op":"mirror","preview":true,"targets":['//box//'],"references":['// &
            box(:len(box)-1)//',"feature":"face","index":1}]}',result)
        call check_error()
        if(result%intValue('source_count')/=1.or.result%intValue('created_object_count')/=1)error stop 'Explicit source and face datum'
        call result%delete()
        call check_pattern_request(state,'{"op":"linear","copies":2,"spacing":"extent","distance":2,"unit":"cm","preview":true,'// &
            '"references":['//line//'],'//targets//'}',result)
        call check_error()
        values=result%arrayValue('step')
        vector=values%toDoubles()
        call values%delete()
        if(size(vector)/=3)error stop 'Linear pattern did not return its step'
        if(maxval(abs(vector-[sqrt(50.0_rk),sqrt(50.0_rk),0.0_rk]))>1.0e-10_rk)error stop 'Linear reference, units or extent'
        stale=result%stringValue('preview_revision')
        call result%delete()

        call check_pattern_request(state,'{"op":"mirror","plane":"YZ","preview":true,"frame":{"origin":[2,3,4],'// &
            '"x_direction":[1,1,0],"z_direction":[0,0,1]},'//targets//'}',result)
        call check_error()
        values=result%arrayValue('direction')
        vector=values%toDoubles()
        call values%delete()
        if(size(vector)/=3)error stop 'Mirror preview did not return its normal'
        if(maxval(abs(vector-[1,1,0]/sqrt(2.0_rk)))>1.0e-10_rk)error stop 'Tilted frame mirror normal'
        call result%delete()
        call check_pattern_request(state,'{"op":"circular","copies":3,"spacing":"full","reverse":true,"preview":true,'// &
            '"references":['//line//'],'//targets//'}',result)
        call check_error()
        if(result%intValue('instance_count')/=4.or.result%intValue('created_object_count')/=6)error stop 'Circular preview counts'
        if(abs(result%doubleValue('angle')+90.0_rk)>1.0e-12_rk)error stop 'Full ring repeated its endpoint or changed winding'
        if(document_undo_stamp(state%document)/=before)error stop 'Pattern preview changed Undo'
        ticket=result%stringValue('preview_revision')
        args=QJsonObject()
        call args%insert('preview_revision',stale)
        call build_model(state,args,result,error)
        if(len(error)==0.or.document_undo_stamp(state%document)/=before)error stop 'Superseded pattern ticket accepted'
        call args%insert('preview_revision',ticket)
        call build_model(state,args,result,error)
        call check_error()
        values=result%arrayValue('created_objects')
        if(values%size()/=6)error stop 'Pattern Apply omitted typed created objects'
        call values%delete()
        if(any([single_patch_count(1,state%document%patches),single_patch_count(3,state%document%patches)]/=prior+3))then
            error stop 'Pattern Apply lost a source'
        end if
        call undo_document_edit(state%document,undone)
        if(.not.undone%changed.or.document_undo_stamp(state%document)/=before)error stop 'Pattern must undo in one step'
        if(any([single_patch_count(1,state%document%patches),single_patch_count(3,state%document%patches)]/=prior))then
            error stop 'Pattern Undo left copies'
        end if
        call args%delete()
        call result%delete()

        call check_pattern_request(state,'{"op":"linear","axis":"Z","distance":1,"copies":1,"preview":true,'//targets//'}',result)
        call check_error()
        ticket=result%stringValue('preview_revision')
        call result%delete()
        call check_pattern_request(state,'{"op":"linear","axis":"Z","distance":2,"copies":1,'//targets//'}',result)
        if(len(error)==0.or.document_undo_stamp(state%document)/=before)error stop 'Direct Apply overwrote a pending pattern'
        call result%delete()
        frames=state%document%frames
        call make_coordinate_frame([4.0_rk,5.0_rk,6.0_rk],[0.0_rk,1.0_rk,0.0_rk],[1.0_rk,0.0_rk,0.0_rk],placement,valid)
        if(.not.valid)error stop 'Test working frame'
        if(.not.frames%append('Pattern frame',placement))error stop 'Append pattern frame'
        if(.not.commit_working_frames(state%document,frames,'Set pattern frame'))error stop 'Change pattern working frame'
        before=document_undo_stamp(state%document)
        args=QJsonObject()
        result=QJsonObject()
        call args%insert('preview_revision',ticket)
        call build_model(state,args,result,error)
        if(len(error)==0.or.document_undo_stamp(state%document)/=before)error stop 'Pattern ticket survived a document edit'
        call args%delete()
        call result%delete()

        call check_pattern_request(state,'{"op":"linear","axis":"Z","distance":2,"copies":1,"preview":true,'//targets//'}',result)
        call check_error()
        values=result%arrayValue('step')
        vector=values%toDoubles()
        call values%delete()
        if(size(vector)/=3)error stop 'Missing World step'
        if(any(vector/=[0,0,2]))error stop 'Implicit placement must use World'
        call result%delete()
        call check_pattern_request(state,'{"op":"linear","axis":"Z","working_frame":true,"distance":2,"copies":1,"preview":true,'// &
            targets//'}',result)
        call check_error()
        values=result%arrayValue('step')
        vector=values%toDoubles()
        call values%delete()
        if(size(vector)/=3)error stop 'Missing local step'
        if(any(vector/=[2,0,0]))error stop 'Working-frame axis was ignored'
        call result%delete()
    end subroutine verify_pattern_previews

    subroutine verify_assistant_lattice_frames(state)
        use, intrinsic :: iso_fortran_env,only: int64
        use forcad,only: coordinate_frame,make_coordinate_frame
        use qt,only: QJsonObject,QJsonArray
        use studio_state,only: studio_t
        use studio_units,only: unit_mm,unit_cm,unitless
        use studio_ui,only: invoke_command,select_multipatch_group
        use studio_commands,only: deform_command
        use studio_deformation_edit,only: pin_geometry_control
        use studio_edit_history,only: document_undo_stamp
        use studio_single_patch,only: single_patch_controls,read_single_patch_controls
        use studio_viewport_deformation,only: close_deformation_controls
        use studio_presentation_text,only: integer_text,number_text
        type(studio_t),intent(inout),target :: state
        type(coordinate_frame) :: fitted
        type(multipatch_draft) :: group
        type(single_patch_controls) :: controls
        type(QJsonObject) :: result,item
        type(QJsonArray) :: page
        integer :: i,id,other,g,rank,seam,lo,hi
        integer(int64) :: before
        real(rk),allocatable :: original(:,:),native_controls(:,:),native_handles(:,:)
        logical,allocatable :: native_pins(:)
        real(rk) :: expected_world(3)
        logical :: valid

        state%document%model_unit=unit_cm
        state%document%display_unit=unit_mm
        call make_coordinate_frame([11.0_rk,23.0_rk,37.0_rk],[1.0_rk,0.0_rk,0.0_rk], &
            [0.0_rk,3.0_rk,4.0_rk],fitted,valid)
        if(.not.valid)error stop 'Tilted FFD test frame'
        if(.not.state%document%frames%append('Tilted FFD',fitted))error stop 'Register tilted FFD frame'
        call construct_studio_primitive(box_shape,'Tilted block',[0.0_rk,0.0_rk,0.0_rk],[4.0_rk,2.0_rk,3.0_rk], &
            rank,id,error,catalog=state%document%patches,frame=fitted)
        call check_error()
        call commit_single_patch_split(rank,1,0.5_rk,other,error,catalog=state%document%patches,patch_id=id)
        call check_error()
        group%kind=rank
        group%members=[id,other]
        group%joins=[multipatch_join(patch_a=id,side_a=2,patch_b=other,side_b=1)]
        group%name='Tilted FFD assembly'
        g=0
        call save_multipatch(state%document%multipatches,g,group,error,catalog=state%document%patches)
        call check_error()
        call select_multipatch_group(state,g,reveal=.false.)
        before=document_undo_stamp(state%document)

        ! Enter the exact coordinate in the native viewport, then discard that preview.
        call invoke_command(state,deform_command)
        if(.not.allocated(state%deformation%draft))error stop 'Open native FFD editor'
        original=state%deformation%draft%original
        call pin_geometry_control(state%deformation%draft,1,.true.)
        call state%deformation%mode%setCurrentIndex(1)
        call state%deformation%field(3)%setText(number_text(state%deformation%displayed(3)+5.0_rk))
        native_controls=state%deformation%draft%mapped
        native_pins=state%deformation%draft%pinned
        native_handles=state%deformation%draft%lattice%volume%get_Xc()
        expected_world=fitted%origin+0.5_rk*fitted%axes(:,3)
        if(norm2(native_handles(1,:)-expected_world)>1.0e-10_rk)error stop 'Native +5 mm local Z handle'
        seam=state%deformation%draft%members(2)%first
        if(norm2(native_controls(2,:)-original(2,:)-0.5_rk*fitted%axes(:,3))>1.0e-10_rk)error stop 'Joined corner did not move along local Z'
        if(norm2(native_controls(2,:)-native_controls(seam,:))>1.0e-10_rk)error stop 'Native row opened seam'
        if(any(native_controls(1,:)/=original(1,:)))error stop 'Native pinned corner moved'
        call close_deformation_controls(state)

        call check_studio_tool(state,'deform_selection','{"mode":"preview"}',result)
        call result%delete()
        state%document%frames%active=0
        call check_studio_tool(state,'deform_selection','{"mode":"preview","frame":"lattice","unit":"mm","edits":['// &
            '{"op":"pin","patch_id":'//integer_text(id)//',"control":1},{"handle":1,"row":"u","offset":[0,0,5]}]}',result)
        if(result%stringValue('frame')/='lattice'.or.result%stringValue('lattice_frame')/='Tilted FFD'.or. &
            result%stringValue('unit')/='mm'.or.result%stringValue('model_unit')/='cm')error stop 'Wrong Assistant frame or units'
        call check_result_xyz(result,'handle_position',expected_world)
        call check_result_xyz(result,'handle_position_in_frame',[0.0_rk,0.0_rk,5.0_rk])
        call result%delete()
        if(maxval(abs(state%deformation%draft%mapped-native_controls))>1.0e-10_rk)error stop 'Assistant/native geometry mismatch'
        if(maxval(abs(state%deformation%draft%lattice%volume%get_Xc()-native_handles))>1.0e-10_rk)error stop 'Assistant/native row mismatch'
        if(any(state%deformation%draft%pinned.neqv.native_pins))error stop 'Assistant/native pin mismatch'
        call check_studio_tool(state,'inspect_lattice','{"frame":"lattice","unit":"mm","control_limit":2}',result)
        page=result%arrayValue('geometry_controls')
        item=page%objectAt(0)
        if(.not.item%boolValue('pinned').or.item%intValue('patch_id')/=id)error stop 'Missing pinned control'
        call check_result_xyz(item,'world_position',original(1,:))
        call item%delete()
        item=page%objectAt(1)
        call check_result_xyz(item,'position',10.0_rk*fitted%point_to_local(native_controls(2,:)))
        call check_result_xyz(item,'world_position',native_controls(2,:))
        call item%delete()
        call page%delete()
        call result%delete()

        call check_studio_tool(state,'inspect_lattice','{"frame":"Tilted FFD","unit":"mm","handle_limit":1,'// &
            '"edits":[{"handle":1,"position":[0,0,15]}]}',result)
        call check_first_handle(result,[0.0_rk,0.0_rk,15.0_rk],fitted%origin+1.5_rk*fitted%axes(:,3))
        call result%delete()
        call check_studio_tool(state,'inspect_lattice','{"frame":{"origin":[1,2,3],"x_direction":[0,1,0],"z_direction":[1,0,0]},'// &
            '"unit":"mm","handle_limit":1,"edits":[{"handle":1,"position":[0,0,15]}]}',result)
        item=result%objectValue('frame')
        call check_result_xyz(item,'origin',[1.0_rk,2.0_rk,3.0_rk])
        call item%delete()
        call check_first_handle(result,[0.0_rk,0.0_rk,15.0_rk],[2.5_rk,2.0_rk,3.0_rk])
        call result%delete()
        state%document%frames%active=state%document%frames%index_of('Tilted FFD')
        call check_studio_tool(state,'inspect_lattice','{"working_frame":true,"handle_limit":1,"edits":[{"handle":1,"offset":[0,0,1]}]}',result)
        if(result%stringValue('frame')/='Tilted FFD')error stop 'Missing active FFD coordinates'
        call check_first_handle(result,[0.0_rk,0.0_rk,1.5_rk],expected_world+fitted%axes(:,3))
        call result%delete()
        call check_studio_tool(state,'inspect_lattice','{"handle_limit":1,"edits":[{"handle":1,"offset":[0,0,1]}]}',result)
        if(result%stringValue('frame')/='World'.or.result%stringValue('unit')/='cm')error stop 'Legacy FFD defaults'
        call check_first_handle(result,expected_world+[0.0_rk,0.0_rk,1.0_rk],expected_world+[0.0_rk,0.0_rk,1.0_rk])
        call result%delete()
        call check_studio_tool(state,'inspect_lattice','{"working_frame":true,"frame":"World"}',result,'arguments.working_frame')
        call result%delete()
        call check_studio_tool(state,'deform_selection','{"mode":"preview","frame":"Missing frame","edits":[{"handle":1,"offset":[0,0,2]}]}', &
            result,'arguments.frame')
        call result%delete()
        if(document_undo_stamp(state%document)/=before)error stop 'FFD preview recorded a document edit'
        call check_studio_tool(state,'deform_selection','{"mode":"apply"}',result)
        if(.not.result%boolValue('changed').or..not.state%document%multipatches%groups(g)%validation%valid)error stop 'Apply FFD to assembly'
        call result%delete()
        do i=1,2
            call read_single_patch_controls(rank,controls,group%members(i),state%document%patches)
            lo=merge(1,seam,i==1)
            hi=lo+size(controls%weights)-1
            if(maxval(abs(transpose(controls%points)-native_controls(lo:hi,:)))>1.0e-10_rk)error stop 'Committed Assistant geometry mismatch'
        end do
        call undo_document_edit(state%document,undone)
        if(.not.undone%changed.or.document_undo_stamp(state%document)/=before)error stop 'Assistant FFD did not undo both members together'
        do i=1,2
            call read_single_patch_controls(rank,controls,group%members(i),state%document%patches)
            lo=merge(1,seam,i==1)
            hi=lo+size(controls%weights)-1
            if(any(transpose(controls%points)/=original(lo:hi,:)))error stop 'FFD Undo failed to restore original controls'
        end do
        call verify_control_coordinates(state,fitted,g,group,original)
        call verify_frame_measurements(state,fitted)
        call verify_grid_views(state,fitted)
        state%document%model_unit=unitless
        call check_studio_tool(state,'inspect_lattice','{"unit":"mm"}',result,'set the project model unit')
        call result%delete()
    end subroutine

    subroutine verify_grid_views(state,frame)
        use, intrinsic :: iso_fortran_env, only: int64
        use forcad,only: coordinate_frame
        use qt,only: QJsonObject
        use studio_state,only: studio_t
        use studio_viewport_camera,only: camera_projection,camera_keys,grid_plane_names,viewport_orientation
        use studio_ui,only: open_project_tab,activate_project_tab
        use studio_edit_history,only: document_undo_stamp
        type(studio_t),intent(inout),target :: state
        type(coordinate_frame),intent(in) :: frame
        type(coordinate_frame) :: plane,twisted,world
        type(QJsonObject) :: result,camera
        integer(int64) :: before
        real(rk) :: basis(3,3),center(3),domain(5)
        integer :: i,tab

        before=document_undo_stamp(state%document)
        center=state%document%scene%center
        domain=[state%domain_yaw,state%domain_pitch,state%domain_zoom,state%domain_pan_x,state%domain_pan_y]
        call check_studio_tool(state,'set_camera','{"zoom":2,"pan_x":12,"pan_y":-9}',result)
        call result%delete()
        call state%widgets%ribbon%camera_reference%setCurrentIndex(1)
        if(.not.state%working_views)error stop 'Working camera reference selector'
        do i=1,3
            basis=camera_projection(state)
            call check_studio_tool(state,'set_workspace','{"grid_plane":"'//grid_plane_names(i)//'"}',result)
            call result%delete()
            if(state%widgets%ribbon%grid_plane%currentIndex()/=i-1)error stop 'Grid selector out of sync'
            if(any(basis/=camera_projection(state)))error stop 'Grid change moved the camera'
            plane=frame%on_plane(i)
            call check_studio_tool(state,'set_camera','{"preset":"normal_to_grid"}',result)
            camera=result%objectValue('camera')
            call check_result_xyz(camera,'screen_right',plane%axes(:,1))
            call check_result_xyz(camera,'screen_up',plane%axes(:,2))
            call check_result_xyz(camera,'toward_camera',plane%axes(:,3))
            call camera%delete()
            call result%delete()
        end do
        do i=1,size(camera_keys)
            call check_studio_tool(state,'set_camera','{"reference":"world","preset":"'//trim(camera_keys(i))//'"}',result)
            call result%delete()
            basis=matmul(camera_projection(state),transpose(frame%axes))
            call check_studio_tool(state,'set_camera','{"reference":"working","preset":"'//trim(camera_keys(i))//'"}',result)
            call result%delete()
            if(viewport_orientation(state)/=i.or.maxval(abs(camera_projection(state)-basis))>1.0e-10_rk)error stop 'Working preset axes'
        end do
        if(any(domain/=[state%domain_yaw,state%domain_pitch,state%domain_zoom,state%domain_pan_x,state%domain_pan_y]))error stop 'Camera modified parameter view'
        if(any(center/=state%document%scene%center).or.state%zoom/=2.or.state%pan_x/=12.or.state%pan_y/=-9)error stop 'Grid view lost framing'
        call state%widgets%ribbon%grid_plane%setCurrentIndex(1)
        if(state%grid_plane/=2)error stop 'Native grid plane selector'
        call check_studio_tool(state,'set_camera','{"reference":"working","preset":"top"}',result)
        call result%delete()
        basis=camera_projection(state)
        call check_studio_tool(state,'set_camera','{"reference":"world","pitch_degrees":10,"preset":"top"}',result,'Numeric angles')
        call result%delete()
        call check_studio_tool(state,'set_workspace','{"grid_plane":"invalid"}',result,'grid_plane')
        call result%delete()
        if(any(basis/=camera_projection(state)).or..not.state%working_views.or.state%grid_plane/=2)error stop 'Invalid camera arguments changed the view'
        if(document_undo_stamp(state%document)/=before)error stop 'View controls changed Undo history'

        twisted=frame
        twisted%axes(:,1)=frame%axes(:,2)
        twisted%axes(:,2)=-frame%axes(:,1)
        if(.not.state%document%frames%append('Twisted view',twisted))error stop 'Twisted camera fixture'
        if(any(camera_projection(state)/=basis).or.viewport_orientation(state)/=0)error stop 'Frame change moved the camera or lost roll'
        call check_studio_tool(state,'set_camera','{"preset":"top"}',result)
        camera=result%objectValue('camera')
        call check_result_xyz(camera,'screen_right',twisted%axes(:,1))
        call check_result_xyz(camera,'screen_up',twisted%axes(:,2))
        call check_result_xyz(camera,'toward_camera',frame%axes(:,3))
        call camera%delete()
        call result%delete()
        tab=state%project_tabs%active
        basis=camera_projection(state)
        if(tab<1)error stop 'Expected an open Studio project tab'
        call open_project_tab(state,path,error)
        call check_error()
        if(state%working_views.or.state%grid_plane/=1)error stop 'New project inherited working views'
        call activate_project_tab(state,tab)
        if(any(basis/=camera_projection(state)).or.state%grid_plane/=2.or..not.state%working_views)error stop 'Tab lost view orientation'
        if(state%zoom/=2.or.state%pan_x/=12.or.state%pan_y/=-9)error stop 'Tab lost viewport zoom or pan'
        call check_studio_tool(state,'set_camera','{"preset":"top","reference":"world"}',result)
        camera=result%objectValue('camera')
        call check_result_xyz(camera,'screen_right',world%axes(:,1))
        call check_result_xyz(camera,'screen_up',world%axes(:,2))
        call camera%delete()
        call result%delete()
        state%document%frames%active=state%document%frames%index_of('Tilted FFD')
    end subroutine

    subroutine verify_frame_measurements(state,frame)
        use, intrinsic :: iso_fortran_env, only: int64
        use forcad,only: coordinate_frame
        use qt,only: QJsonObject,QTimer_singleShot,qt_string
        use studio_state,only: studio_t
        use studio_ui,only: invoke_command
        use studio_commands,only: measure_geometry_command,toggle_panel_command_base
        use studio_assistant_draft_context,only: capture_assistant_selection
        use studio_presentation_text,only: integer_text
        use studio_single_patch,only: commit_single_patch_interval
        use studio_edit_history,only: document_undo_stamp
        type(studio_t),intent(inout),target :: state
        type(coordinate_frame),intent(in) :: frame
        type(QJsonObject) :: result,probe,derivatives
        type(qt_string),target :: readout
        character(:),allocatable :: target,vertices,request,label,details
        character(*),parameter :: local='"working_frame":true,"unit":"mm"'
        integer :: kind,id
        integer(int64) :: before
        logical :: changed

        call construct_studio_primitive(box_shape,'Measurement fixture',[0,0,0]*1.0_rk,[4.0_rk,2.0_rk,0.5_rk],kind,id,error, &
            catalog=state%document%patches,frame=frame)
        call check_error()
        call commit_single_patch_interval(kind,1,2.0_rk,6.0_rk,changed,error,catalog=state%document%patches,patch_id=id)
        call check_error()
        target='"kind":"volume","id":'//integer_text(id)
        vertices='"vertices":[{'//target//',"vertex":1},{'//target//',"vertex":5}]'
        before=document_undo_stamp(state%document)
        call check_studio_tool(state,'measure','{'//local//','//vertices//'}',result)
        if(abs(result%doubleValue('value')-5)>1.0e-9_rk)error stop 'Tilted vertex distance'
        call check_result_xyz(result,'displacement',[0,0,5]*1.0_rk)
        call result%delete()
        call check_studio_tool(state,'measure','{"unit":"mm",'//vertices//'}',result)
        call check_result_xyz(result,'displacement',5*frame%axes(:,3))
        call result%delete()
        call check_studio_tool(state,'measure','{'//local//','//target//'}',result)
        if(abs(result%doubleValue('value')-4000)>1.0e-7_rk.or.result%stringValue('unit')/='mm³')error stop 'Tilted volume measure'
        call result%delete()
        request='{'//local//','//target//',"point":[10,10,2]'
        call check_studio_tool(state,'closest_point',request//'}',result)
        if(result%intValue('face')/=5.or.abs(result%doubleValue('distance')-2)>1.0e-8_rk)error stop 'Tilted exterior distance'
        call check_result_xyz(result,'displacement',[0,0,-2]*1.0_rk)
        call check_result_xyz(result,'parameters',[3.0_rk,0.5_rk,0.0_rk])
        call result%delete()
        call check_studio_tool(state,'closest_point',request//',"search":"include_interior"}',result)
        if(result%contains('face').or.result%doubleValue('distance')>1.0e-8_rk)error stop 'Tilted interior residual'
        call check_result_xyz(result,'position',[10,10,2]*1.0_rk)
        call check_result_xyz(result,'parameters',[3.0_rk,0.5_rk,0.4_rk])
        call result%delete()
        call check_studio_tool(state,'closest_point',request//',"face":6}',result)
        call check_result_xyz(result,'displacement',[0,0,3]*1.0_rk)
        call result%delete()
        call check_studio_tool(state,'closest_point',request//',"face":6,"search":"include_interior"}',result,'exterior')
        call result%delete()
        call check_studio_tool(state,'set_selection','{"items":[{'//target//',"feature":"vertex","index":5},{'// &
            target//',"feature":"vertex","index":1}]}',result)
        call result%delete()
        call check_studio_tool(state,'measure','{'//local//'}',result)
        call check_result_xyz(result,'displacement',[0,0,-5]*1.0_rk)
        call result%delete()
        if(.not.state%widgets%ribbon%measure_action%isEnabled())error stop 'Two picked vertices cannot open Measure'
        readout%s='vertices'
        call QTimer_singleShot(0,inspect_measure_query,readout)
        call invoke_command(state,measure_geometry_command)
        if(index(readout%s,'Distance   5')==0)error stop 'Native vertex distance'
        call check_studio_tool(state,'set_selection','{"items":[{'//target//'}]}',result)
        call result%delete()
        readout%s='projection'
        call QTimer_singleShot(0,inspect_measure_query,readout)
        call invoke_command(state,measure_geometry_command)
        if(readout%s/='passed')error stop 'Native closest point query'
        call check_studio_tool(state,'set_probe','{'//local//',"parameters":[3,0.5,0.4]}',result)
        probe=result%objectValue('probe')
        call check_result_xyz(probe,'position',[10,10,2]*1.0_rk)
        call check_result_xyz(probe,'parameters',[3.0_rk,0.5_rk,0.4_rk])
        derivatives=probe%objectValue('derivatives')
        call check_result_xyz(derivatives,'U',[10,0,0]*1.0_rk)
        call check_result_xyz(derivatives,'W',[0,0,5]*1.0_rk)
        call derivatives%delete()
        call probe%delete()
        call result%delete()
        call check_studio_tool(state,'inspect','{"scope":"probe"}',result)
        probe=result%objectValue('probe')
        call check_result_xyz(probe,'position',frame%point_to_world([1.0_rk,1.0_rk,0.2_rk]))
        derivatives=probe%objectValue('derivatives')
        call check_result_xyz(derivatives,'W',0.5_rk*frame%axes(:,3))
        call derivatives%delete()
        call probe%delete()
        call result%delete()
        call state%window%show()
        if(.not.state%panels(5)%isVisible())call invoke_command(state,toggle_panel_command_base+5)
        call capture_assistant_selection(state,label,details)
        if(index(details,'Probe U=')==0.or.index(details,'World XYZ')==0.or.index(details,'Tilted FFD (')==0)then
            error stop 'Attached probe must identify world and working coordinates'
        end if
        if(document_undo_stamp(state%document)/=before)error stop 'Measurements or probe reads entered Undo history'
        call check_studio_tool(state,'set_working_frame','{"name":"World"}',result)
        call result%delete()
        if(index(state%inspector%probe_frame%text(),'World')==0)error stop 'Inspector did not switch to World'
        if(norm2(state%live_probe%point-frame%point_to_world([1.0_rk,1.0_rk,0.2_rk]))>1.0e-9_rk)error stop 'Frame switch moved the probe'
        call check_studio_tool(state,'set_working_frame','{"name":"Tilted FFD"}',result)
        call result%delete()
        if(index(state%inspector%probe_frame%text(),'Tilted FFD')==0)error stop 'Inspector working frame caption'

    end subroutine

    subroutine inspect_measure_query(data)
        use qt,only: QApplication_activeModalWidget,QWidget,QLabel,QLineEdit,QComboBox,QPushButton,qt_string
        class(*),intent(inout),optional :: data
        type(QWidget) :: dialog
        type(QLabel) :: result
        type(QLineEdit) :: field
        type(QPushButton) :: search
        type(QComboBox) :: mode
        character(*),parameter :: axes='XYZ'
        character(2),parameter :: xyz(3)=['10','10','2 ']
        integer :: i
        logical :: exterior
        dialog=QApplication_activeModalWidget()
        select type(request=>data)
        type is(qt_string)
            if(request%s=='vertices')then
                call dialog%findChild('studioVertexDistance',result)
                if(.not.result%isNull())request%s=result%text()
            else
                call dialog%findChild('studioProjectionMode',mode)
                call dialog%findChild('studioFindClosest',search)
                call dialog%findChild('studioClosestResult',result)
                do i=1,3
                    call dialog%findChild('studioQuery'//axes(i:i),field)
                    call field%setText(trim(xyz(i)))
                end do
                call search%click()
                exterior=index(result%text(),'Face 5')>0.and.index(result%text(),'Distance   2')>0
                call mode%setCurrentIndex(1)
                if(len(result%text())/=0)error stop 'Changed mode retained old projection'
                call search%click()
                if(exterior.and.index(result%text(),'Closest XYZ')>0.and.index(result%text(),'Face')==0)request%s='passed'
            end if
        end select
        call dialog%close()
    end subroutine

    subroutine verify_control_coordinates(state,frame,assembly_id,group,original)
        use forcad,only: coordinate_frame
        use qt,only: QJsonArray,QJsonObject,QJsonDocument,QJsonDocument_fromJson
        use studio_document,only: activate_working_frame
        use studio_state,only: studio_t
        use studio_forcad,only: line_shape
        use studio_edit_history,only: document_undo_stamp
        use studio_single_patch,only: single_patch_controls,read_single_patch_controls
        use studio_multipatch_controls,only: multipatch_controls_t,read_document_multipatch_controls,assembly_control_id
        use studio_mcp_controls,only: control_approval_summary
        use studio_presentation_text,only: integer_text
        use, intrinsic :: iso_fortran_env,only:int64
        type(studio_t),intent(inout),target :: state
        type(coordinate_frame),intent(in) :: frame
        integer,intent(in) :: assembly_id
        type(multipatch_draft),intent(in) :: group
        real(rk),intent(in) :: original(:,:)
        integer :: point,rank,line,i
        integer(int64) :: before
        real(rk) :: expected(3)
        type(multipatch_controls_t) :: shared
        type(single_patch_controls) :: controls
        type(QJsonDocument) :: json
        type(QJsonObject) :: result,item,args
        character(:),allocatable :: request,target,curve,volume,summary

        call construct_studio_primitive(line_shape,'Snap source',[-1.0_rk,0.0_rk,0.0_rk],[-1.0_rk,2.0_rk,0.0_rk], &
            rank,line,error,catalog=state%document%patches,frame=frame)
        call check_error()
        curve='"target":{"kind":"curve","id":'//integer_text(line)//'}'
        volume='"kind":"volume","id":'//integer_text(group%members(1))
        target='"target":{"kind":"assembly","id":'//integer_text(assembly_id)//'}'
        call read_document_multipatch_controls(state%document,assembly_id,shared)
        point=assembly_control_id(shared,group%members(1),2)
        if(point<1)error stop 'Missing shared seam control'
        before=document_undo_stamp(state%document)
        request='{"op":"control","working_frame":true,"unit":"mm",'//target//',"controls":[{"point":'//integer_text(point)//',"offset":[0,0,5]}]}'
        expected=original(2,:)+0.5_rk*frame%axes(:,3)
        call check_studio_tool(state,'preview_controls',request,result)
        if(result%stringValue('frame')/='Tilted FFD'.or.result%stringValue('unit')/='mm')error stop 'Control preview frame or unit'
        call check_control_row(result,'updates',10.0_rk*frame%point_to_local(expected),expected)
        call result%delete()
        json=QJsonDocument_fromJson(request)
        args=json%object()
        call control_approval_summary(state,args,summary,error)
        call check_error()
        if(index(summary,'Tilted FFD')==0.or.index(summary,'mm')==0.or.index(summary,'XYZ')==0)error stop 'Approval lost control coordinates'
        call args%delete()
        call json%delete()
        if(document_undo_stamp(state%document)/=before)error stop 'Control preview or approval edited the model'
        if(.not.activate_working_frame(state%document,0))error stop 'Activate World before approval'
        if(document_undo_stamp(state%document)==before)error stop 'Pending control approval survived a working frame change'
        call undo_document_edit(state%document,undone)
        if(.not.undone%changed.or.document_undo_stamp(state%document)/=before)error stop 'Restore original working frame'
        call check_studio_tool(state,'edit_patch',request,result)
        if(.not.result%boolValue('changed'))error stop 'No shared control edit'
        call result%delete()
        do i=1,2
            call read_single_patch_controls(group%kind,controls,group%members(i),state%document%patches)
            if(norm2(controls%points(:,merge(2,1,i==1))-expected)>1.0e-9_rk)error stop 'Copies of the seam control did not agree'
        end do
        call check_studio_tool(state,'inspect_assembly','{"detail":"controls","id":'//integer_text(assembly_id)//',"control_offset":'// &
            integer_text(point-1)//',"control_limit":1,"frame":"Tilted FFD","unit":"mm"}',result)
        call check_control_row(result,'controls',10.0_rk*frame%point_to_local(expected),expected)
        call result%delete()
        call undo_document_edit(state%document,undone)
        if(.not.undone%changed.or.document_undo_stamp(state%document)/=before)error stop 'Shared control edit needs one Undo'
        call read_single_patch_controls(group%kind,controls,group%members(2),state%document%patches)
        if(any(controls%points(:,1)/=original(2,:)))error stop 'Shared side did not undo'

        call check_studio_tool(state,'inspect_patch','{"kind":"curve","id":'//integer_text(line)//',"detail":"controls",'// &
            '"frame":"Tilted FFD","unit":"mm","limit":1}',result)
        call check_control_row(result,'controls',[-10.0_rk,0.0_rk,0.0_rk],frame%point_to_world([-1.0_rk,0.0_rk,0.0_rk]))
        call result%delete()
        call check_studio_tool(state,'closest_point','{'//volume//',"working_frame":true,"unit":"mm","point":[-5,6,7],"face":1}',result)
        expected=frame%point_to_world([0.0_rk,0.6_rk,0.7_rk])
        call check_result_xyz(result,'position',[0.0_rk,6.0_rk,7.0_rk])
        call check_result_xyz(result,'world_position',expected)
        if(abs(result%doubleValue('distance')-5.0_rk)>1.0e-8_rk)error stop 'Closest distance did not convert to millimeters'
        call result%delete()
        request='{"op":"control",'//curve//',"point":1,"frame":"Tilted FFD","unit":"mm","position":[-5,6,7],"snap":{'//volume//',"face":1}}'
        call check_studio_tool(state,'preview_controls',request,result)
        call check_control_row(result,'updates',[0.0_rk,6.0_rk,7.0_rk],expected)
        call result%delete()
        call check_studio_tool(state,'edit_patch',request,result)
        call read_single_patch_controls(rank,controls,line,state%document%patches)
        if(norm2(controls%points(:,1)-expected)>1.0e-9_rk)error stop 'Committed face snap differs from preview'
        call result%delete()
        call undo_document_edit(state%document,undone)
        if(.not.undone%changed.or.document_undo_stamp(state%document)/=before)error stop 'Single control snap Undo'

        call check_studio_tool(state,'preview_controls','{'//curve//',"point":1,"working_frame":true,"unit":"mm","snap":{'//volume//',"vertex":2}}',result)
        call check_control_row(result,'updates',[20.0_rk,0.0_rk,0.0_rk],original(2,:))
        call result%delete()
        call check_studio_tool(state,'edit_patch','{"op":"control",'//curve//',"frame":"Tilted FFD","constraint":"xy","controls":['// &
            '{"point":1,"offset":[1,0,0]},{"point":2,"snap":{'//volume//',"vertex":8}}]}',result,'outside the requested')
        call result%delete()
        call read_single_patch_controls(rank,controls,line,state%document%patches)
        if(any(controls%points(:,1)/=frame%point_to_world([-1.0_rk,0.0_rk,0.0_rk])))error stop 'Rejected snap partly modified its batch'
        call check_studio_tool(state,'preview_controls','{'//curve//',"working_frame":true,"unit":"mm","point":1,"position":[12,-7,4],"snap":{"grid_step":5}}',result)
        call check_control_row(result,'updates',[10.0_rk,-5.0_rk,4.0_rk],frame%point_to_world([1.0_rk,-0.5_rk,0.4_rk]))
        call result%delete()
        call check_studio_tool(state,'set_workspace','{"grid_plane":"XZ"}',result)
        call result%delete()
        call check_studio_tool(state,'preview_controls','{'//curve//',"working_frame":true,"unit":"mm","point":1,"position":[12,-7,4],"snap":{"grid_step":5}}',result)
        call check_control_row(result,'updates',[10.0_rk,-7.0_rk,5.0_rk],frame%point_to_world([1.0_rk,-0.7_rk,0.5_rk]))
        call result%delete()
        call check_studio_tool(state,'set_workspace','{"grid_plane":"XY"}',result)
        call result%delete()
        call check_studio_tool(state,'preview_controls','{'//curve//',"working_frame":true,"constraint":"z","unit":"mm",'// &
            '"point":1,"offset":[0,0,4],"snap":{"grid_step":5}}',result)
        call check_control_row(result,'updates',[-10.0_rk,0.0_rk,5.0_rk],frame%point_to_world([-1.0_rk,0.0_rk,0.5_rk]))
        call result%delete()
        call check_studio_tool(state,'preview_controls','{'//curve//',"point":1,"position":[1,2,3],"offset":0,"limit":1}',result)
        call result%delete()
        call check_studio_tool(state,'set_workspace','{"snap":"grid","constraint":"xy","grid_step":0.5}',result)
        call result%delete()
        call check_studio_tool(state,'inspect_view','{}',result)
        item=result%objectValue('workspace')
        if(item%stringValue('snap')/='grid'.or.item%stringValue('constraint')/='xy'.or.item%doubleValue('grid_step')/=0.5_rk)error stop 'Workspace control settings'
        call item%delete()
        call result%delete()
        if(document_undo_stamp(state%document)/=before)error stop 'Control inspection, rejected edit or view settings changed geometry'
    end subroutine

    subroutine check_control_row(result,collection,local,world)
        use qt,only: QJsonObject,QJsonArray
        type(QJsonObject),intent(in) :: result
        character(*),intent(in) :: collection
        real(rk),intent(in) :: local(3),world(3)
        type(QJsonArray) :: rows
        type(QJsonObject) :: item
        rows=result%arrayValue(collection)
        item=rows%objectAt(0)
        if(collection=='updates')then
            call check_result_xyz(item,'after_position',local)
            call check_result_xyz(item,'after_world_position',world)
        else
            call check_result_xyz(item,'position',local)
            call check_result_xyz(item,'world_position',world)
        end if
        call item%delete()
        call rows%delete()
    end subroutine

    subroutine check_studio_tool(state,tool,request,result,expected_error)
        use qt,only: QJsonDocument,QJsonDocument_fromJson,QJsonObject
        use studio_mcp_actions,only: execute_studio_mcp
        use studio_state,only: studio_t
        type(studio_t),intent(inout),target :: state
        character(*),intent(in) :: tool,request
        type(QJsonObject),intent(out) :: result
        character(*),optional,intent(in) :: expected_error
        type(QJsonDocument) :: json
        type(QJsonObject) :: args
        json=QJsonDocument_fromJson(request)
        args=json%object()
        call execute_studio_mcp(state,tool,args,result)
        if(present(expected_error))then
            if(result%boolValue('ok').or.index(result%stringValue('error'),expected_error)==0)error stop 'Missing diagnostic '//expected_error
        else
            if(.not.result%boolValue('ok'))error stop tool//' failed: '//result%stringValue('error')
        end if
        call args%delete()
        call json%delete()
    end subroutine

    subroutine check_result_xyz(item,key,expected)
        use qt,only: QJsonObject
        use studio_mcp_arguments,only: vector_arg
        type(QJsonObject),intent(in) :: item
        character(*),intent(in) :: key
        real(rk),intent(in) :: expected(3)
        real(rk) :: values(3)
        if(.not.vector_arg(item,key,values))error stop 'Missing coordinate '//key
        if(norm2(values-expected)>1.0e-9_rk)error stop 'Incorrect coordinate '//key
    end subroutine

    subroutine check_first_handle(result,position,world)
        use qt,only: QJsonArray,QJsonObject
        type(QJsonObject),intent(in) :: result
        real(rk),intent(in) :: position(3),world(3)
        type(QJsonArray) :: page
        type(QJsonObject) :: item
        page=result%arrayValue('handles')
        item=page%objectAt(0)
        call check_result_xyz(item,'position',position)
        call check_result_xyz(item,'world_position',world)
        call item%delete()
        call page%delete()
    end subroutine

    subroutine check_pattern_request(state,request,result)
        use qt,only: QJsonDocument,QJsonDocument_fromJson,QJsonObject
        use studio_state,only: studio_t
        use studio_mcp_transforms,only: pattern_selected
        type(studio_t),intent(inout),target :: state
        character(*),intent(in) :: request
        type(QJsonObject),intent(out) :: result
        type(QJsonDocument) :: json
        type(QJsonObject) :: args

        json=QJsonDocument_fromJson(request)
        args=json%object()
        result=QJsonObject()
        call pattern_selected(state,args,result,error)
        call args%delete()
        call json%delete()
    end subroutine check_pattern_request

    subroutine verify_boundary_previews(state)
        use qt,only: QJsonDocument,QJsonDocument_fromJson,QJsonObject,QJsonArray
        use studio_state,only: studio_t
        use studio_mcp_construction,only: construct_existing,preview_model,build_model
        use studio_mcp_inspection,only: inspect_patch
        use studio_edit_history,only: document_undo_stamp
        use studio_single_patch,only: active_patch_id,single_patch_count
        use studio_presentation_text,only: integer_text
        use, intrinsic :: iso_fortran_env,only: int64
        type(studio_t),intent(inout),target :: state
        type(QJsonDocument) :: json
        type(QJsonObject) :: args,result,row
        type(QJsonArray) :: array,position
        real(rk),allocatable :: coords(:)
        character(:),allocatable :: request,ticket
        integer(int64) :: before
        integer :: source,prior
        character(*),parameter :: polyline='{"op":"nurbs","name":"Spatial profile","degrees":[1],"knots":[[0,0,1,2,3,3]],'// &
            '"points":[[0,0,0],[4,0,0],[4,4,0],[4,4,4]]}'
        character(*),parameter :: batch_fill='{"steps":[{"op":"box","name":"Block","origin":[3,4,5],"values":[2,3,4],"normal":[0,1,1]},'// &
            '{"op":"boundary","name":"A","source":1,"side":4},{"op":"boundary","name":"B","source":1,"side":1},'// &
            '{"op":"boundary","name":"C","source":1,"side":6},{"op":"boundary","name":"D","source":1,"side":3},'// &
            '{"op":"boundary","name":"E","source":1,"side":5},{"op":"boundary","name":"F","source":1,"side":2},'// &
            '{"op":"fill_volume","name":"Filled","sections":[2,3,4,5,6,7],"anchor":2}],"outputs":[8]}'

        json=QJsonDocument_fromJson('{"steps":['//polyline//']}')
        args=json%object()
        result=QJsonObject()
        call build_model(state,args,result,error)
        call check_error()
        call args%delete()
        call json%delete()
        call result%delete()
        source=active_patch_id(1,state%document%patches)
        prior=single_patch_count(1,state%document%patches)
        before=document_undo_stamp(state%document)
        json=QJsonDocument_fromJson('{"kind":"curve","id":'//integer_text(source)//',"detail":"corners","offset":1,"limit":1}')
        args=json%object()
        result=QJsonObject()
        call inspect_patch(state,args,result,error)
        call check_error()
        array=result%arrayValue('corners')
        if(array%size()/=1.or.result%intValue('corner_count')/=2)error stop 'Paged corner inspection omitted a spatial turn'
        if(array%intAt(0)/=3.or.result%boolValue('has_more'))error stop 'Paged corner inspection returned the wrong index'
        call array%delete()
        call args%delete()
        call result%delete()
        call json%delete()
        request='{"op":"chamfer","name":"Bevels","kind":"curve","profiles":['//integer_text(source)// &
            '],"corners":[2,3],"size":0.5,"second_distance":1,"preview":true}'
        json=QJsonDocument_fromJson(request)
        args=json%object()
        result=QJsonObject()
        call construct_existing(state,args,result,error)
        call check_error()
        if(document_undo_stamp(state%document)/=before)error stop 'Direct corner preview modified the source'
        array=result%arrayValue('corner_trims')
        if(array%size()/=2)error stop 'Preview must report both corner trims'
        row=array%objectAt(0)
        position=row%arrayValue('outgoing')
        coords=position%toDoubles()
        if(size(coords)/=3)error stop 'Preview needs the outgoing trim point in XYZ'
        if(maxval(abs(coords-[4.0_rk,1.0_rk,0.0_rk]))>1.0e-10_rk)error stop 'Wrong outgoing setback in preview'
        call position%delete()
        call row%delete()
        call array%delete()
        ticket=result%stringValue('preview_revision')
        call args%delete()
        call json%delete()
        args=QJsonObject()
        call args%insert('preview_revision',ticket)
        call rename_single_patch(1,source,'Renamed spatial profile',error,state%document%patches)
        call check_error()
        call build_model(state,args,result,error)
        if(index(error,'changed')==0.or.single_patch_count(1,state%document%patches)/=prior)error stop 'Stale corner preview was applied'
        call args%delete()
        call result%delete()
        json=QJsonDocument_fromJson(request)
        args=json%object()
        result=QJsonObject()
        before=document_undo_stamp(state%document)
        call construct_existing(state,args,result,error)
        call check_error()
        ticket=result%stringValue('preview_revision')
        call args%delete()
        call json%delete()
        args=QJsonObject()
        call args%insert('preview_revision',ticket)
        call build_model(state,args,result,error)
        call check_error()
        if(single_patch_count(1,state%document%patches)/=prior+1)error stop 'Multiple corners must create one curve'
        call undo_document_edit(state%document,undone)
        if(.not.undone%changed.or.document_undo_stamp(state%document)/=before)error stop 'Multiple corners must undo together'
        call args%delete()
        call result%delete()

        json=QJsonDocument_fromJson(batch_fill)
        args=json%object()
        result=QJsonObject()
        prior=single_patch_count(3,state%document%patches)
        call preview_model(state,args,result,error)
        call check_error()
        array=result%arrayValue('boundary_sides')
        if(array%size()/=6)error stop 'Volume fill preview must identify all six sides'
        row=array%objectAt(0)
        if(row%stringValue('side')/='u_min'.or.row%intValue('input')/=2)error stop 'Volume fill preview lost its anchor'
        position=row%arrayValue('axes')
        if(position%size()/=2)error stop 'Volume fill preview must report both oriented axes'
        call position%delete()
        call row%delete()
        call array%delete()
        ticket=result%stringValue('preview_revision')
        call args%delete()
        call json%delete()
        args=QJsonObject()
        call args%insert('preview_revision',ticket)
        call build_model(state,args,result,error)
        call check_error()
        if(single_patch_count(3,state%document%patches)/=prior+1)error stop 'Batch fill must publish only its requested volume'
        call undo_document_edit(state%document,undone)
        if(.not.undone%changed.or.document_undo_stamp(state%document)/=before)error stop 'Batch fill must undo in one step'
        call args%delete()
        call result%delete()
    end subroutine

    subroutine verify_profile_preview(state,request,station,expected,guides,rejection)
        use qt,only: QJsonDocument,QJsonDocument_fromJson,QJsonObject
        use studio_live_viewport,only: save_viewport_image
        use studio_state,only: studio_t
        use studio_mcp_construction,only: preview_model,build_model
        use studio_edit_history,only: document_undo_stamp
        use studio_single_patch,only: single_patch_count
        use studio_forcad,only: evaluate_patch
        use, intrinsic :: iso_fortran_env,only: int64
        character(*),intent(in) :: request
        real(rk),intent(in) :: station,expected(3)
        integer,intent(in) :: guides
        character(*),optional,intent(in) :: rejection
        type(studio_t),intent(inout),target :: state
        type(QJsonDocument) :: json
        type(QJsonObject) :: args,result
        integer(int64) :: before
        integer :: prior,i
        real(rk),allocatable :: xyz(:)
        character(:),allocatable :: revision
        before=document_undo_stamp(state%document)
        prior=single_patch_count(2,state%document%patches)
        json=QJsonDocument_fromJson(request)
        args=json%object()
        result=QJsonObject()
        call preview_model(state,args,result,error)
        if(document_undo_stamp(state%document)/=before)error stop 'Profile preview changed the Undo history'
        if(present(rejection))then
            if(index(error,rejection)==0)error stop 'Missing actionable construction diagnostic: '//error
        else
            call check_error()
            if(.not.result%boolValue('can_apply'))error stop 'Valid profile construction must be applicable'
            associate(d=>state%construction)
                xyz=evaluate_patch(d%patches(1)%geometry,[1.0_rk,station,0.0_rk],[0,0,0])
                if(maxval(abs(xyz-expected))>1.0e-9_rk)error stop 'Incorrect profile construction coordinates'
                if(guides>0)then
                    if(.not.allocated(d%outlines(1)%sections))error stop 'Missing section guides'
                    if(size(d%outlines(1)%sections,3)/=guides)error stop 'Incorrect number of section guides'
                    i=merge(guides,2,d%outlines(1)%sweep)
                    if(maxval(abs(d%outlines(1)%sections(:,9,i)-expected))>1.0e-9_rk)error stop 'Preview section at wrong station'
                end if
            end associate
            if(guides>0)then
                if(.not.save_viewport_image(state,folder%path()//'/section-preview.png',640))error stop 'Could not render section preview'
            end if
            revision=result%stringValue('preview_revision')
            call args%delete()
            args=QJsonObject()
            call args%insert('preview_revision',revision)
            call build_model(state,args,result,error)
            call check_error()
            if(single_patch_count(2,state%document%patches)/=prior+1)error stop 'Apply must publish one constructed surface'
            call undo_document_edit(state%document,undone)
            if(.not.undone%changed.or.document_undo_stamp(state%document)/=before)error stop 'Construction was not one Undo step'
            if(single_patch_count(2,state%document%patches)/=prior)error stop 'Undo left a constructed surface'
        end if
        call result%delete()
        call args%delete()
        call json%delete()
    end subroutine

    subroutine check_preview_arguments()
        use qt, only: QJsonArray,QJsonObject,QJsonValue,QJsonDocument,QJsonDocument_fromJson
        use studio_mcp_schema, only: studio_mcp_catalog,studio_mcp_tool_schema,studio_mcp_valid_arguments
        type(QJsonArray) :: catalog
        type(QJsonObject) :: schema,object
        type(QJsonDocument) :: json
        type(QJsonValue) :: arguments
        character(:),allocatable :: problem
        integer :: i
        character(*),parameter :: point='{"op":"point","name":"Start","origin":[0,0,0]}'
        character(*),parameter :: requests(*)=[character(240) :: &
            '{"steps":[{"op":"line","name":"Line","origin":[0,0,0],"values":[4,0]}]}', &
            '{"steps":['//point//',{"op":"sweep","name":"Sweep","source":1}]}', &
            '{"steps":[{"op":"loft","name":"Loft","sections":[1,2],"values":[0,1,0]}]}', &
            '{"steps":[{"op":"nurbs","name":"Spline","degrees":[1],"knots":[[0,0,1,1]],"points":[[0,0,0],[1,null,0]]}]}', &
            '{"steps":['//point//'],"preview_revision":"old"}', &
            '{"steps":[{"op":"point","origin":[0,0,0]}]}', &
            '{"steps":[{"op":"unsupported","name":"Shape"}]}', &
            '{"steps":['//point//',{"op":"extrude","name":"Edge","source":"Start","values":[0,3,0]}]}', &
            '{"steps":[{"op":"line","name":"Profile","origin":[0,0,0],"values":[4,0,0]},'// &
            '{"op":"extrude","name":"Surface","source":1,"values":[0,3,0]}],"outputs":[2]}', &
            '{"steps":[{"op":"nurbs","name":"Spline","degrees":[1],"knots":[[0,0,1,1]],"points":[[0,0,0],[1,1,0]],"weights":[1,2]}]}']
        character(*),parameter :: expected(*)=[character(100) :: &
            'arguments.steps[0].values: expected exactly 3 items, got 2', 'arguments.steps[1].spine: required', &
            'arguments.steps[0].values: unrecognized', 'arguments.steps[0].points[1][1]: expected JSON type number', &
            'arguments: supply exactly one', 'arguments.steps[0].name: required', 'arguments.steps[0].op: choose one of', &
            'arguments.steps[1].source: expected JSON type integer', '', '']
        logical :: valid

        catalog=studio_mcp_catalog()
        schema=studio_mcp_tool_schema(catalog,'preview_model')
        do i=1,size(requests)
            json=QJsonDocument_fromJson(trim(requests(i)))
            object=json%object()
            arguments=QJsonValue(object)
            valid=studio_mcp_valid_arguments(arguments,schema,problem)
            if(valid.neqv.(len_trim(expected(i))==0))error stop 'Unexpected preview argument validation result'
            if(.not.valid.and.index(problem,trim(expected(i)))/=1)error stop 'Missing preview argument diagnostic'
            if(index(requests(i),'"source":"Start"')>0.and.index(problem,'{"source":1}')==0)error stop 'Missing exact step reference correction'
            if(valid.and.len(problem)/=0)error stop 'Valid preview has an error'
            call arguments%delete()
            call object%delete()
            call json%delete()
        end do
        call check_tool_arguments(catalog,'set_working_frame','{"name":"Flange","definition":{"origin":[1,2,3],"x_direction":[1,1,0],"z_direction":[0,0,1]}}')
        call check_tool_arguments(catalog,'set_working_frame','{"name":"Flange","definition":{"origin":[1,2,3]}}','arguments.definition.x_direction')
        call check_tool_arguments(catalog,'preview_model','{"steps":[{"op":"box","name":"Placed","origin":[0,0,0],"values":[1,2,3],"frame":"Flange"}]}')
        call check_tool_arguments(catalog,'transform_selection','{"op":"rotate","angles":[0,0,90],"working_frame":true,"pivot":"selection_center"}')
        call check_tool_arguments(catalog,'transform_scene','{"steps":[{"op":"scale","axis":"X","value":2}],"pivot":"scene_center","working_frame":true}')
        call check_tool_arguments(catalog,'transform_selection','{"op":"align","source":"World","destination":"Flange"}')
        call check_tool_arguments(catalog,'transform_selection','{"op":"align","destination":"World"}')
        call check_tool_arguments(catalog,'transform_selection','{"op":"align","source":"World"}','destination')
        call check_tool_arguments(catalog,'transform_selection','{"op":"move","offset":[0,0,2],"frame":"Flange"}')
        call check_tool_arguments(catalog,'pattern_selection','{"op":"linear","direction":[1,0,0],"copies":2,"frame":"World"}')
        call check_tool_arguments(catalog,'pattern_selection','{"op":"circular","axis":"Z","copies":5,"spacing":"full","preview":true}')
        call check_tool_arguments(catalog,'pattern_selection','{"op":"mirror","plane":"XY","working_frame":true,"targets":[{"kind":"assembly","id":3}]}')
        call check_tool_arguments(catalog,'pattern_selection','{"op":"linear","axis":"Y","copies":2}','arguments.distance')
        call check_tool_arguments(catalog,'pattern_selection','{"op":"mirror","plane":"XY","copies":3}','arguments.copies')

        call check_tool_arguments(catalog,'construct','{"op":"extrude","name":"Rib","kind":"surface","profiles":[1],"vector":[0,0,1],"frame":"Flange"}')
        call check_tool_arguments(catalog,'edit_patch','{"op":"move_knot","axis":"U","value":0.5}','arguments.to')
        call check_tool_arguments(catalog,'edit_patch','{"op":"move_knot","axis":"U","value":0.5,"to":0.7}')
        call check_tool_arguments(catalog,'edit_patch','{"op":"reverse","axis":"all"}','arguments.axis')
        call check_tool_arguments(catalog,'edit_patch','{"op":"refine","axis":"all","divisions":2}')
        call check_tool_arguments(catalog,'edit_patch','{"op":"refine","degree_steps":1}')
        call check_tool_arguments(catalog,'edit_patch','{"op":"elevate_degree","axis":"V","member":2}')
        call check_tool_arguments(catalog,'edit_patch','{"op":"reduce_degree","axis":"V","member":2}','arguments.member')
        call check_tool_arguments(catalog,'edit_patch','{"op":"control","point":1,"position":[0,0,1],"weight":2}')
        call check_tool_arguments(catalog,'edit_patch','{"op":"control","controls":[{"point":3}]}','arguments.controls[0]')
        call check_tool_arguments(catalog,'preview_controls','{"point":1,"controls":[{"point":2,"weight":3}]}','exactly one')
        call check_tool_arguments(catalog,'preview_controls','{"controls":[{"point":1,"position":[1,1,1],"weight":2}]}')
        call check_tool_arguments(catalog,'preview_controls','{"point":2,"offset":[0,0,5],"working_frame":true,"unit":"mm"}')
        call check_tool_arguments(catalog,'preview_controls','{"controls":[{"point":2,"offset":[0,0,1]}],"offset":2}')
        call check_tool_arguments(catalog,'preview_controls','{"controls":[{"point":2,"offset":[0,0,1],"position":[0,0,1]}]}','cannot be combined')
        call check_tool_arguments(catalog,'preview_controls','{"point":1,"position":[1,2,3],"offset":0,"limit":1}')
        call check_tool_arguments(catalog,'preview_controls','{"point":1,"position":[1,2,3],"offset":[0,0,0]}','arguments.offset')
        call check_tool_arguments(catalog,'edit_patch','{"op":"control","point":1,"position":[1,2,3],"offset":[0,0,0]}','cannot be combined')
        call check_tool_arguments(catalog,'edit_patch','{"op":"control","point":1,"frame":"World","working_frame":true,"weight":1}','cannot be combined')
        call check_tool_arguments(catalog,'edit_patch','{"op":"control","point":1,"snap":{"kind":"volume","id":1,"vertex":5},"constraint":"xy"}')
        call check_tool_arguments(catalog,'edit_patch','{"op":"control","point":1,"snap":{"kind":"volume","id":1,"vertex":5,"face":1}}','arguments.snap')
        call check_tool_arguments(catalog,'edit_patch','{"op":"control","point":1,"snap":{"grid_step":5},"unit":"mm"}')
        call check_tool_arguments(catalog,'set_workspace','{"grid_step":2,"constraint":"z","snap":"grid"}')
        call check_tool_arguments(catalog,'preview_refinement','{"op":"insert_knot","member":3,"axis":"V"}','arguments.value')
        call check_tool_arguments(catalog,'preview_refinement','{"op":"elevate_degree","member":3,"axis":"V","offset":10}')
        call check_tool_arguments(catalog,'transform_selection','{"op":"scale","offset":[2,1,1]}','Remove the unsupported field .offset')
        call check_tool_arguments(catalog,'transform_selection','{"op":"rotate"}','arguments.angles')
        call check_tool_arguments(catalog,'transform_selection','{"op":"rotate","angles":[90,0,0],"pivot":[1,2,3],"unit":"mm"}')
        call check_tool_arguments(catalog,'transform_selection','{"op":"move","offset":[1,0,0],"pivot":[0,0,0]}','arguments.pivot')
        call check_tool_arguments(catalog,'transform_selection','{"op":"affine","matrix":[[1,0,0],[1,1],[0,0,1]]}','arguments.matrix[1]')
        call check_tool_arguments(catalog,'transform_scene','{"frame":"Flange","steps":[{"op":"move","axis":"Z","value":2}]}')
        call check_tool_arguments(catalog,'closest_point','{"frame":"Flange","kind":"volume","id":1,"point":[0,0,1]}')
        call check_tool_arguments(catalog,'build_curved_volume','{"frame":"Flange","name":"Flange","levels":[{"z":0,"radius":1},{"z":2,"radius":2}]}')
        call check_tool_arguments(catalog,'set_mesh_view','{"section_axis":"Z","section_offset":-1.25}')
        call check_tool_arguments(catalog,'set_mesh_view','{"section_plane":{"point":[0,0,5],"normal":[0,0,1],"working_frame":true,"unit":"mm"},"keep_side":"positive"}')
        call check_tool_arguments(catalog,'set_mesh_view','{"section_axis":"grid","section_percent":75}')
        call check_tool_arguments(catalog,'set_mesh_view','{"section_axis":"face"}')
        call check_tool_arguments(catalog,'transform_scene','{"steps":[{"op":"rotate","axis":"X","value":90,"unit":"m"}]}','arguments.steps[0].unit')
        call check_tool_arguments(catalog,'transform_scene', &
            '{"steps":[{"op":"rotate","axis":"X","value":90},{"op":"move","axis":"Z","value":10,"unit":"cm"}]}')
        call check_tool_arguments(catalog,'pattern_selection','{"op":"circular","direction":[0,0,1],"copies":2}','arguments.angle')
        call check_tool_arguments(catalog,'construct', &
            '{"name":"Result","kind":"curve","profiles":[1],"op":"extrude","vector":[0,0,1],"distance":2}','exactly one')
        call check_tool_arguments(catalog,'construct', &
            '{"name":"Result","kind":"curve","profiles":[1],"op":"extrude","axis_targets":[{"kind":"curve","id":1,"feature":"edge","index":1}]}','arguments.distance')
        call check_tool_arguments(catalog,'construct', &
            '{"name":"Result","kind":"curve","profiles":[1],"op":"extrude","distance":2}')
        call check_tool_arguments(catalog,'construct', &
            '{"name":"Result","kind":"curve","profiles":[1],"op":"revolve","axis_point":[0,0,0],"angle_degrees":90}','arguments.vector')
        call check_tool_arguments(catalog,'construct', &
            '{"name":"Result","kind":"curve","profiles":[1],"op":"revolve","axis_point":[0,0,0],"angle_degrees":90,"vector":[1,0,0]}')
        call check_tool_arguments(catalog,'construct','{"name":"Result","kind":"curve","profiles":[1],"op":"sweep"}','spine')
        call check_tool_arguments(catalog,'construct', &
            '{"name":"Result","kind":"curve","profiles":[1],"op":"sweep","spine":2,"reference":[0,0,1]}','arguments.follow_tolerance')
        call check_tool_arguments(catalog,'construct', &
            '{"name":"Result","kind":"curve","profiles":[1],"op":"sweep","spine":2,"reference":[0,0,1],"follow_tolerance":0.1}')
        call check_tool_arguments(catalog,'construct','{"name":"Result","kind":"curve","profiles":[1],"op":"loft"}','arguments.profiles')
        call check_tool_arguments(catalog,'construct','{"name":"Result","kind":"curve","profiles":[1,2],"op":"loft"}')
        call check_tool_arguments(catalog,'construct', &
            '{"name":"Result","kind":"curve","profiles":[1,2,3,4],"op":"fill_surface"}')
        call check_tool_arguments(catalog,'construct', &
            '{"name":"Result","kind":"surface","profiles":[1,2,3],"op":"fill_volume"}','arguments.profiles')
        call check_tool_arguments(catalog,'construct', &
            '{"name":"Result","kind":"curve","profiles":[1],"op":"fillet","corner":2,"size":0.25,"preview":true}')
        call check_tool_arguments(catalog,'construct', &
            '{"name":"Result","kind":"curve","profiles":[1],"op":"chamfer","corner":3,"size":0.5}')
        call check_tool_arguments(catalog,'construct', &
            '{"name":"Side","op":"extrude","targets":[{"kind":"volume","id":1,"feature":"face","index":4}],"assembly":1,"distance":2,"preview":true}')
        call check_tool_arguments(catalog,'construct', &
            '{"name":"Rounded","kind":"curve","profiles":[1],"op":"fillet","corners":[2,4],"size":0.5}')
        call check_tool_arguments(catalog,'construct', &
            '{"name":"Rounded","kind":"curve","profiles":[1],"op":"fillet","corner":2,"corners":[4],"size":0.5}','exactly one')
        call check_tool_arguments(catalog,'construct', &
            '{"name":"Rounded","kind":"curve","profiles":[1],"op":"fillet","corner":2,"size":0.5,"second_distance":1}','arguments.second_distance')
        call check_tool_arguments(catalog,'preview_model', &
            '{"steps":[{"op":"chamfer","source":1,"name":"Bevel","corners":[2,3],"size":0.5,"second_distance":0.75}]}')
        call check_tool_arguments(catalog,'preview_model', &
            '{"steps":[{"op":"fill_surface","name":"Fill","sections":[2,4,3,1],"anchor":5}]}','arguments.steps[0].anchor')
        call schema%delete()
        call catalog%delete()
    end subroutine check_preview_arguments

    subroutine check_tool_arguments(catalog,tool,request,expected)
        use qt, only: QJsonArray,QJsonObject,QJsonValue,QJsonDocument,QJsonDocument_fromJson
        use studio_mcp_schema, only: studio_mcp_tool_schema,studio_mcp_valid_arguments
        type(QJsonArray),intent(in) :: catalog
        character(*),intent(in) :: tool,request
        character(*),intent(in),optional :: expected
        type(QJsonDocument) :: json
        type(QJsonObject) :: schema,object
        type(QJsonValue) :: arguments
        character(:),allocatable :: problem
        logical :: valid

        json=QJsonDocument_fromJson(request)
        object=json%object()
        arguments=QJsonValue(object)
        schema=studio_mcp_tool_schema(catalog,tool)
        valid=studio_mcp_valid_arguments(arguments,schema,problem)
        if(present(expected))then
            if(valid.or.index(problem,expected)==0)error stop tool//' needs a specific diagnostic for '//request//' Received: '//problem
        else
            if(.not.valid)error stop tool//' rejected valid arguments: '//problem
        end if
        call schema%delete()
        call arguments%delete()
        call object%delete()
        call json%delete()
    end subroutine check_tool_arguments

    subroutine check_assistant_lattice_schema()
        use qt, only: QJsonArray,QJsonObject,QJsonValue,QJsonDocument,QJsonDocument_fromJson
        use studio_mcp_schema, only: studio_mcp_catalog,studio_mcp_tool_schema,studio_mcp_valid_arguments
        type(QJsonArray) :: catalog
        type(QJsonObject) :: schema,object
        type(QJsonDocument) :: json
        type(QJsonValue) :: arguments
        integer :: i
        character(*),parameter :: requests(*)=[character(150) :: &
            '{"mode":"preview","edits":[{"op":"insert","axis":"w","value":0.5},{"op":"elevate","axis":"u"}]}', &
            '{"edits":[{"handle":2,"row":"v","position":[1,1,1],"weight":2},{"op":"pin","patch_id":1,"control":1}]}', &
            '{"mode":"apply"}','{"mode":"cancel"}','{"control_offset":0,"edits":[{"op":"reduce","axis":"w"}]}', &
            '{"edits":[{"op":"insert","axis":"x","value":0.3}]}']
        catalog=studio_mcp_catalog()
        do i=1,size(requests)
            if(i==5)then
                schema=studio_mcp_tool_schema(catalog,'inspect_lattice')
            else
                schema=studio_mcp_tool_schema(catalog,'deform_selection')
            end if
            json=QJsonDocument_fromJson(trim(requests(i)))
            object=json%object()
            arguments=QJsonValue(object)
            if(studio_mcp_valid_arguments(arguments,schema).neqv.(i<size(requests)))error stop 'Assistant lattice tool schema'
            call arguments%delete()
            call object%delete()
            call json%delete()
            call schema%delete()
        end do
        call check_tool_arguments(catalog,'deform_selection','{"mode":"cancel","edits":[{"handle":1,"weight":1}]}','arguments.edits')
        call check_tool_arguments(catalog,'inspect_lattice','{"edits":[{"op":3,"axis":"u"}]}','arguments.edits[0].op')
        call check_tool_arguments(catalog,'inspect_lattice','{"edits":[{"op":"move","axis":"v","value":0.5}]}','arguments.edits[0].to')
        call check_tool_arguments(catalog,'deform_selection','{"edits":[{"op":"elevate","axis":"u","value":2}]}','arguments.edits[0].value')
        call check_tool_arguments(catalog,'inspect_lattice','{"edits":[{"op":"pin","patch_id":2}]}','arguments.edits[0].control')
        call check_tool_arguments(catalog,'deform_selection','{"edits":[{"handle":2,"offset":[0,1,0],"position":[1,1,1]}]}','cannot be combined')
        call check_tool_arguments(catalog,'inspect_lattice','{"edits":[{"handle":2}]}','arguments.edits[0]')
        call check_tool_arguments(catalog,'deform_selection','{"edits":[{"handle":2,"weight":1.5},{"op":"domain","axis":"w","value":0}]}','arguments.edits[1].to')
        call check_tool_arguments(catalog,'inspect_lattice','{"edits":[{"op":"domain","axis":"w","value":0,"to":2}]}')
        call check_tool_arguments(catalog,'inspect_lattice','{"frame":"Tilted frame","unit":"cm","control_limit":1}')
        call check_tool_arguments(catalog,'inspect_lattice','{"working_frame":true,"control_limit":1}')
        call check_tool_arguments(catalog,'inspect_lattice','{"frame":{"origin":[1,2,3],"x_direction":[0,1,0],"z_direction":[1,0,0]}}')
        call check_tool_arguments(catalog,'inspect_lattice','{"working_frame":true,"frame":"lattice"}','cannot be combined')
        call check_tool_arguments(catalog,'deform_selection','{"working_frame":false,"frame":"World"}','cannot be combined')
        call check_tool_arguments(catalog,'deform_selection','{"frame":"lattice","unit":"mm","mode":"preview","edits":[{"handle":1,"row":"u","offset":[0,0,5]}]}')
        call check_tool_arguments(catalog,'deform_selection','{"mode":"preview","unit":"yard"}','arguments.unit')
        call check_tool_arguments(catalog,'deform_selection','{"mode":"cancel","frame":"World"}','arguments.frame')
        call catalog%delete()
    end subroutine

    subroutine check_deformation_edit()
        use studio_deformation_edit, only: deformation_edit,begin_deformation_edit,preview_deformation_edit,apply_deformation_edit
        use studio_edit_history, only: document_undo_stamp
        use studio_single_patch, only: single_patch_controls,read_single_patch_controls
        use, intrinsic :: iso_fortran_env, only: int64
        type(deformation_edit) :: edit
        type(single_patch_controls) :: controls
        integer(int64) :: stamp
        real(rk),allocatable :: net(:,:)
        integer :: i,last
        logical :: changed

        stamp=document_undo_stamp(document)
        call begin_deformation_edit(document,kind,[left,right],first,edit,error)
        call check_error()
        call apply_deformation_edit(document,edit,changed,error)
        call check_error()
        if(changed.or.stamp/=document_undo_stamp(document))error stop 'Unchanged lattice made an Undo entry'
        call check_lattice_pages(edit)
        net=edit%lattice%volume%get_Xc()
        net(:,3)=net(:,3)+0.25_rk*net(:,1)
        call edit%lattice%volume%modify_Xc(net)
        call preview_deformation_edit(edit,error)
        call check_error()
        if(stamp/=document_undo_stamp(document).or..not.document_mesh_valid(document,1))error stop 'Preview changed document'
        call apply_deformation_edit(document,edit,changed,error)
        call check_error()
        if(.not.changed.or.document_mesh_valid(document,1))error stop 'Lattice must invalidate the old mesh'
        do i=1,2
            call read_single_patch_controls(kind,controls,edit%ids(i),document%patches)
            last=edit%members(i)%last
            if(any(controls%points/=transpose(edit%mapped(edit%members(i)%first:last,:))))error stop 'Wrong deformed controls'
        end do
        call undo_document_edit(document,undone)
        if(.not.undone%changed.or.stamp/=document_undo_stamp(document))error stop 'All lattice members need one Undo'
        if(.not.document_mesh_valid(document,1))error stop 'Undo must restore the previous mesh'
        if(.not.redo_document_edit(document))error stop 'Redo lattice'
        if(document_mesh_valid(document,1))error stop 'Redo must invalidate the previous mesh'
        call undo_document_edit(document,undone)
        call begin_deformation_edit(document,kind,[left],0,edit,error)
        call check_error()
        net=edit%lattice%volume%get_Xc()
        net(:,1)=net(:,1)+0.5_rk
        call edit%lattice%volume%modify_Xc(net)
        call apply_deformation_edit(document,edit,changed,error)
        if(changed.or.len(error)==0.or.stamp/=document_undo_stamp(document))error stop 'Lattice opened a connected seam'
    end subroutine

    subroutine check_lattice_pages(edit)
        use qt, only: QJsonObject,QJsonArray
        use studio_state, only: studio_t
        use studio_deformation_edit, only: deformation_edit
        use studio_mcp_transforms, only: handle_deformation_request
        type(deformation_edit),intent(in) :: edit
        type(studio_t), target :: studio
        type(QJsonObject) :: args,result,item
        type(QJsonArray) :: page,xyz
        integer :: axis

        allocate(studio%deformation%draft,source=edit)
        studio%deformation%target='Test assembly'
        args=QJsonObject()
        call args%insert('control_limit',1)
        result=QJsonObject()
        call handle_deformation_request(studio,args,result,error,.true.)
        call check_error()
        if(result%contains('handles').or.result%intValue('next_control_offset')/=1)error stop 'Independent control page'
        call result%delete()
        result=QJsonObject()
        call args%insert('handle_offset',2)
        call args%insert('handle_limit',1)
        call handle_deformation_request(studio,args,result,error,.true.)
        call check_error()
        page=result%arrayValue('handles')
        item=page%objectAt(0)
        xyz=item%arrayValue('position')
        if(page%size()/=1.or.item%intValue('id')/=3.or.result%intValue('next_handle_offset')/=3)error stop 'Independent handle page'
        do axis=1,3
            if(xyz%doubleAt(axis-1)/=edit%lattice%volume%get_Xc(3,axis))error stop 'Paged handle coordinates'
        end do
        if(item%doubleValue('weight')/=1.0_rk)error stop 'Paged handle weight'
        call xyz%delete()
        call item%delete()
        call page%delete()
        call result%delete()
        call args%delete()
    end subroutine

    subroutine check_planar_deformation_source()
        use, intrinsic :: iso_fortran_env, only: int64
        use forcad, only: nurbs_curve
        use studio_single_patch, only: studio_native_patch,publish_native_patches,copy_single_patch_geometry
        use studio_deformation_edit, only: deformation_edit,begin_deformation_edit,apply_deformation_edit
        use studio_edit_history, only: document_undo_stamp
        type(studio_document_t) :: model
        type(studio_native_patch) :: source_patches(1)
        type(nurbs_curve) :: curve
        type(deformation_edit) :: edit
        class(*),allocatable :: stored
        real(rk),parameter :: xy(3,2)=reshape([0,2,4,0,1,0],[3,2]),weights(3)=[1,2,1]
        integer :: rank,id
        integer(int64) :: before
        logical :: changed

        call reset_project_document(model,.false.)
        call set_document_project_directory(model,folder%path())
        call curve%set(Xc=xy,Wc=weights,degree=2,nc=3)
        allocate(source_patches(1)%geometry,source=curve)
        call publish_native_patches(source_patches,['Planar curve'],rank,id,error,catalog=model%patches)
        call check_error()
        call begin_deformation_edit(model,rank,[id],0,edit,error)
        call check_error()
        if(any(edit%original(:,1:2)/=xy).or.any(edit%original(:,3)/=0))error stop 'Planar embedding changed the physical coordinates'
        before=document_undo_stamp(model)
        call apply_deformation_edit(model,edit,changed,error)
        call check_error()
        if(changed.or.document_undo_stamp(model)/=before)error stop 'Fitting the planar source created history'
        call edit%lattice%edit_handle(1,error,row=1,offset=[0.0_rk,0.0_rk,5.0_rk])
        call check_error()
        call apply_deformation_edit(model,edit,changed,error)
        call check_error()
        if(.not.changed.or.maxval(edit%mapped(:,3))<=0.0_rk)error stop 'The planar control net stayed in XY'
        call copy_single_patch_geometry(rank,id,stored,model%patches)
        select type(stored)
        type is(nurbs_curve)
            if(any(stored%get_Xc()/=edit%mapped).or.any(stored%get_Wc()/=weights))error stop 'Spatial edit lost control data'
            if(any(stored%get_knot()/=curve%get_knot()).or.stored%get_degree()/=curve%get_degree())error stop 'Spatial edit lost the basis'
        class default
            error stop 'Planar source lost its curve type'
        end select
        if(any(curve%get_Xc()/=xy))error stop 'Publishing modified the original two-coordinate curve'
        call undo_document_edit(model,undone)
        if(.not.undone%changed.or.document_undo_stamp(model)/=before)error stop 'The planar deformation needs one Undo'
    end subroutine

    subroutine check_deformation_ranks()
        use studio_deformation_edit, only: deformation_edit,begin_deformation_edit,apply_deformation_edit,edit_lattice_structure,preview_deformation_edit
        use studio_forcad, only: line_shape,rectangle_shape
        use studio_single_patch, only: read_single_patch_controls,single_patch_controls
        type(studio_document_t) :: model
        type(deformation_edit) :: edit
        type(multipatch_draft) :: group
        type(single_patch_controls) :: controls
        integer,parameter :: primitive(3)=[line_shape,rectangle_shape,box_shape]
        real(rk),allocatable :: handles(:,:)
        real(rk),allocatable :: before(:,:)
        integer :: rank,p,id,other,g,axis
        logical :: changed

        call reset_project_document(model,.false.)
        call set_document_project_directory(model,folder%path())
        do rank=1,3
            call construct_studio_primitive(primitive(rank),'Lattice fixture',[0.0_rk,0.0_rk,0.0_rk],[2.0_rk,1.0_rk,1.0_rk], &
                p,id,error,catalog=model%patches)
            call check_error()
            if(p/=rank)error stop 'Unexpected primitive rank'
            call begin_deformation_edit(model,p,[id],0,edit,error,reshape([id,1],[2,1]))
            call check_error()
            axis=rank
            call edit_lattice_structure(edit,'domain',axis,error,-2.0_rk,upper=2.0_rk)
            call check_error()
            call edit_lattice_structure(edit,'insert',axis,error,0.25_rk)
            call check_error()
            if(edit%lattice%volume%get_nc(axis)/=4)error stop 'Knot insertion did not add a lattice control row'
            call edit_lattice_structure(edit,'elevate',axis,error)
            call check_error()
            if(edit%lattice%volume%get_degree(axis)/=3)error stop 'Wrong elevated lattice degree'
            call edit_lattice_structure(edit,'reduce',axis,error)
            call check_error()
            call edit_lattice_structure(edit,'remove',axis,error,0.25_rk)
            call check_error()
            if(edit%lattice%volume%get_nc(axis)/=3)error stop 'Lattice knot removal failed'
            call apply_deformation_edit(model,edit,changed,error)
            call check_error()
            if(changed)error stop 'Editing the fitted basis alone added a project Undo'
            handles=edit%lattice%volume%get_Xc()
            handles(:,3)=handles(:,3)+0.25_rk
            call edit%lattice%volume%modify_Xc(handles)
            call apply_deformation_edit(model,edit,changed,error)
            call check_error()
            if(.not.changed)error stop 'Failed to edit one control'
            call read_single_patch_controls(p,controls,id,model%patches)
            if(any(controls%points(:,2:)/=transpose(edit%original(2:,:))))error stop 'Unselected controls moved'
            if(abs(controls%points(3,1)-edit%original(1,3)-0.25_rk)>1.0e-12_rk)error stop 'Wrong local lattice displacement'
            call undo_document_edit(model,undone)
            if(.not.undone%changed)error stop 'Failed to undo the single-patch lattice'
            call commit_single_patch_split(p,1,0.5_rk,other,error,catalog=model%patches,patch_id=id)
            call check_error()
            group%name='Joined lattice fixture '//achar(48+rank)
            group%kind=p
            group%members=[id,other]
            group%joins=[multipatch_join(patch_a=id,side_a=2,patch_b=other,side_b=1)]
            g=0
            call save_multipatch(model%multipatches,g,group,error,catalog=model%patches)
            call check_error()
            call begin_deformation_edit(model,p,group%members,g,edit,error)
            call check_error()
            handles=edit%lattice%volume%get_Xc()
            handles(:,3)=handles(:,3)+0.2_rk*handles(:,1)
            call edit%lattice%volume%modify_Xc(handles)
            call edit%lattice%volume%modify_Wc(1.5_rk,14)
            call preview_deformation_edit(edit,error)
            call check_error()
            before=edit%mapped
            call edit_lattice_structure(edit,'domain',axis,error,3.0_rk,upper=7.0_rk)
            call check_error()
            call edit_lattice_structure(edit,'insert',axis,error,4.0_rk)
            call check_error()
            call edit_lattice_structure(edit,'elevate',axis,error)
            call check_error()
            if(maxval(abs(edit%mapped-before))>1.0e-11_rk)error stop 'Refining a weighted lattice lost a bound control'
            call edit_lattice_structure(edit,'move',axis,error,4.0_rk,upper=8.0_rk)
            if(len(error)==0.or.any(edit%lattice%volume%get_knot(axis)>7.0_rk))error stop 'Moved knot past the active domain'
            call edit_lattice_structure(edit,'move',axis,error,4.0_rk,upper=4.5_rk)
            call check_error()
            if(count(edit%lattice%volume%get_knot(axis)==4.5_rk)/=2)error stop 'Knot group multiplicity changed'
            call apply_deformation_edit(model,edit,changed,error)
            call check_error()
            if(.not.changed.or..not.model%multipatches%groups(g)%validation%valid)error stop 'Invalid deformed multipatch'
            call undo_document_edit(model,undone)
            if(.not.undone%changed)error stop 'Failed to undo multipatch deformation'
            group%joins(1)%continuity=1
            group%joins(1)%geometric=.true.
            group%joins(1)%reparameterization=[1.0_rk]
            call save_multipatch(model%multipatches,g,group,error,catalog=model%patches)
            call check_error()
            if(.not.model%multipatches%groups(g)%validation%valid)error stop 'Invalid reference smooth join'
            call begin_deformation_edit(model,p,[id],0,edit,error)
            call check_error()
            handles=edit%lattice%volume%get_Xc()
            where(handles(:,1)==minval(handles(:,1)))handles(:,3)=handles(:,3)+0.4_rk
            call edit%lattice%volume%modify_Xc(handles)
            call apply_deformation_edit(model,edit,changed,error)
            if(changed.or.len(error)==0)error stop 'Broken tangent continuity was accepted'
        end do
    end subroutine

    subroutine check_partial_join_edit()
        type(multipatch_join) :: joins(2)
        integer :: third

        call commit_single_patch_split(kind,1,0.75_rk,third,error,catalog=document%patches,patch_id=right)
        call check_error()
        joins = [multipatch_join(patch_a=left,side_a=2,patch_b=right,side_b=1), &
                 multipatch_join(patch_a=right,side_a=2,patch_b=third,side_b=1)]
        assembly%members = [left,right,third]
        assembly%joins = joins
        call save_group(first,'Renamed')
        call mesh_group(first)
        assembly%joins = joins(2:1:-1)
        call save_group(first,'Renamed')
        if (.not.document_mesh_valid(document,1)) error stop 'Reordering joins must preserve the same connectivity'
        assembly%joins = joins(1:1)
        call save_group(first,'Renamed')
        if (document_mesh_valid(document,1)) error stop 'Removing one of two joins must invalidate the welded mesh'
        call mesh_group(first)
        if (.not.document_mesh_valid(document,1)) error stop 'Remeshing must use the remaining join'
        assembly%joins = joins(2:2)
        call save_group(first,'Renamed')
        if (document_mesh_valid(document,1)) error stop 'Moving the welded interface must invalidate the mesh'
        call undo_document_edit(document,undone)
        if (.not.document_mesh_valid(document,1)) error stop 'Undo must restore the matching single join'
        call undo_document_edit(document,undone)
        if (document_mesh_valid(document,1)) error stop 'Undo remesh must restore the stale two-join mesh'
        call undo_document_edit(document,undone)
        if (.not.document_mesh_valid(document,1)) error stop 'Undo join removal must restore the two-join mesh'
    end subroutine check_partial_join_edit

    subroutine save_group(id,name)
        integer, intent(inout) :: id
        character(*), intent(in) :: name

        assembly%name = name
        call save_multipatch(document%multipatches,id,assembly,error,catalog=document%patches,meshes=document%meshes)
        call check_error()
    end subroutine save_group

    subroutine mesh_group(id)
        integer, intent(in) :: id

        source = read_document_mesh_source(document,kind,0,id,0)
        call generate_document_mesh(document,source,[2,2,2],.true.,0,.false.,publication,error)
        call check_error()
    end subroutine mesh_group

    subroutine check_source(model,mesh_id,id,name)
        type(studio_document_t), intent(in) :: model
        integer, intent(in) :: mesh_id,id
        character(*), intent(in) :: name
        type(mesh_source_t) :: linked

        if (.not.document_mesh_valid(model,mesh_id)) error stop 'Assembly mesh lost its source'
        linked = read_document_mesh_source(model,kind,0,0,mesh_id)
        if (linked%assembly_id/=id.or.size(linked%members)/=2) error stop 'Wrong assembly for remeshing'
        if (any(linked%members/=[left,right])) error stop 'Wrong remesh members'
        if (model%meshes(mesh_id)%source_group/=name) error stop 'Wrong stored source name'
    end subroutine check_source

    subroutine check_error()
        if (len(error)>0) error stop error
    end subroutine check_error
end program assembly_edits
