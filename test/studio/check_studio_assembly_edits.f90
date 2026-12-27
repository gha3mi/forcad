module test_assembly
    use studio_state, only: studio_t, initialize_state
    use studio_operations, only: execute_operation
    use studio_diagnostics, only: show_studio_diagnostic,studio_diagnostic_summary,clear_studio_diagnostic
    use fordebug, only: debug
    use forcad, only: nurbs_multipatch_volume,multipatch_connection
    use qt, only: QMainWindow,QWidget
    use qt, only: QJsonArray, QJsonDocument, QJsonDocument_fromJson, QJsonObject, QJsonValue
    use studio_single_patch, only: commit_single_patch_split, rename_single_patch, single_patch_name, &
        copy_single_patch_geometry, scene_transform_step, scene_rotate, scene_translate, commit_scene_transforms, &
        active_patch_id, single_patch_count, studio_native_patch, single_patch_controls, read_single_patch_controls, &
        publish_native_patches
    use studio_edit_history, only: document_undo_result_t, undo_document_edit, redo_document_edit, document_undo_stamp
    use studio_mcp_effects, only: studio_tool_effect, studio_tool_result_effect, review_studio_change
    use studio_mcp_construction, only: preview_model, build_model, construct_existing
    use forunittest, only: unit_tests
    use studio_forcad, only: rk, box_shape, affine_transform_t, rectangle_shape, line_shape, evaluate_patch
    use studio_construction, only: construct_studio_primitive, construction_normal, construction_axis, &
        resolve_construction_profile, selected_placement
    use studio_document, only: studio_document_t, document_has_changes, document_mesh_valid, set_document_project_directory, &
        record_document_properties, mark_document_saved, move_studio_document, document_mesh_count, commit_working_frames
    use studio_project_file, only: reset_project_document, save_project_document, open_project_document
    use studio_selection, only: selection_target_t, selection_assembly, selection_patch, pick_face, pick_vertex, pick_edge, &
        selection_add
    use studio_document_deletion, only: delete_document_selection
    use studio_mesh_operations, only: mesh_source_t, mesh_publication_t, read_document_mesh_source, generate_document_mesh
    use studio_scene, only: texture_anchor_frame
    use studio_multipatch, only: multipatch_draft, multipatch_join
    use studio_multipatch_collection, only: save_multipatch, count_multipatches, extend_assembly_face
    use forcad, only: coordinate_frame, make_coordinate_frame, nurbs_volume, nurbs_control_lattice, nurbs_curve, nurbs_surface
    use studio_geometry_operations, only: commit_document_transform, commit_patch_range
    use studio_mcp_inspection, only: query_closest_point, inspect_scene, inspect_assembly, inspect_patch, default_scene_page
    use, intrinsic :: iso_fortran_env, only: int64
    use studio_presentation_text, only: integer_text
    use studio_mcp_mesh, only: inspect_mesh_quality, mesh_finding_revision, preview_mesh, mesh_approval_summary
    use studio_mesh_updates, only: mesh_update_batch, prepare_mesh_updates, run_mesh_updates, publish_mesh_updates
    use studio_boundary_operations, only: publish_boundary_feature
    use studio_patterns, only: pattern_geometry, geometry_pattern, mirror_copy, linear_pattern, circular_pattern, &
        prepare_pattern_draft, publish_pattern_draft, pattern_full
    use studio_construction_draft, only: construction_draft
    use studio_mcp_paths, only: checked_export_path
    use studio_assistant_results, only: result_history, tool_link
    use studio_mcp_interfaces, only: preview_interfaces, interface_preview_revision, reviewed_assembly
    use studio_mcp_geometry_edits, only: assemble_patches,mesh_selection
    use forcad_test_studio_working_frames, only: verify_assistant_lattice_frames
    use studio_ui, only: build_ui, new_studio_project
    use studio_coordinate_frames, only: frame_collection
    use studio_units, only: unit_mm
    use studio_mcp_transforms, only: pattern_selected, handle_deformation_request
    use studio_live_viewport, only: save_viewport_image
    use studio_mcp_schema, only: studio_mcp_catalog, studio_mcp_tool_schema, studio_mcp_valid_arguments
    use studio_deformation_edit, only: deformation_edit, begin_deformation_edit, preview_deformation_edit, &
        apply_deformation_edit, edit_lattice_structure
    implicit none
    private
    public :: run_assembly_tests

contains

    subroutine run_assembly_tests(ut, ti, output_dir)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        character(*), intent(in) :: output_dir
        type(studio_document_t) :: document, reopened
        type(multipatch_draft) :: assembly
        type(document_undo_result_t) :: undone
        type(mesh_source_t) :: source
        type(mesh_publication_t) :: publication
        type(selection_target_t) :: selected(2)
        integer :: kind, left, right, first, second, removed
        character(:), allocatable :: path, error

        path = output_dir//'assemblies.fcad'
        call reset_project_document(document,.false.)
        call set_document_project_directory(document,output_dir)
        call construct_studio_primitive(box_shape,'Block',[0.0_rk,0.0_rk,0.0_rk],[2.0_rk,1.0_rk,1.0_rk], &
            kind,left,error,catalog=document%patches)
        call check_error()
        call rename_single_patch(kind,left,'Renamed block',error,document%patches)
        call check_error()
        call undo_document_edit(document,undone)
        call check('Undo patch rename', undone%changed)
        call check('Undo must restore the original patch name', single_patch_name(kind,left,document%patches)=='Block')
        call check('Redo patch rename', redo_document_edit(document))
        call check('Redo must restore the edited patch name', single_patch_name(kind,left,document%patches)=='Renamed block')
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
        call check('Clean project after save', .not.document_has_changes(document))
        call check_geometry_patterns()
        call check('Undo pattern must preserve saved visibility before the first display refresh', &
            .not.document_has_changes(document))
        call check_assistant_changes()
        call check_assistant_assembly_inspection()
        call check_assistant_mesh_preview()
        call check_connected_extension()
        call check_nurbs_construction()
        call check_parameter_edits()
        call check_wrapped_volume()
        call check_mesh_split()
        call check_face_inheritance()

        selected = [selection_target_t(category=selection_assembly,id=first),selection_target_t(category=selection_assembly,id=second)]
        call delete_document_selection(document,selected,removed,error)
        call check_error()
        call check('Both unmeshed assemblies must be deleted', &
            removed==2 .and. count_multipatches(document%multipatches)==0)
        call check('Bulk assembly deletion must mark the project as changed', document_has_changes(document))
        call undo_document_edit(document,undone)
        call check('Undo must return to the saved assemblies', undone%changed .and. .not.document_has_changes(document))
        call check('Redo bulk deletion', redo_document_edit(document))
        call check('Redone deletion must mark the project as changed', document_has_changes(document))
        call save_project_document(document,path,error,remember_path=.true.)
        call check_error()
        call undo_document_edit(document,undone)
        call check('Undo after save must report unsaved changes', undone%changed .and. document_has_changes(document))
        call check('Redo saved deletion', redo_document_edit(document))
        call check('Redo must return to the saved deletion', .not.document_has_changes(document))
        call undo_document_edit(document,undone)

        call mesh_group(first)
        call mesh_group(second)
        call check_assistant_lattice_schema()
        call check_preview_arguments()
        call check_profile_construction_previews()
        call check_deformation_edit()
        call check('Expected a conforming mesh', allocated(document%meshes(1)%connected_cells))
        deallocate(assembly%joins)
        call save_group(first,'First')
        call check('Removed join must invalidate the welded mesh', .not.document_mesh_valid(document,1))
        call check('Unedited assembly mesh must remain current', document_mesh_valid(document,2))
        call save_project_document(document,path,error)
        call check_error()
        call open_project_document(reopened,path,error)
        call check_error()
        call check('Reopening must preserve stale connectivity', .not.document_mesh_valid(reopened,1))
        call undo_document_edit(document,undone)
        call check('Undo must restore the welded interface', undone%changed .and. document_mesh_valid(document,1))
        call check('Redo join removal', redo_document_edit(document))
        call check('Redo must invalidate the conforming mesh', .not.document_mesh_valid(document,1))
        call undo_document_edit(document,undone)
        assembly%joins = document%multipatches%groups(first)%definition%joins
        call save_group(first,'Renamed')
        call check_source(document,1,first,'Renamed')
        call check_source(document,2,second,'Second')
        call undo_document_edit(document,undone)
        call check('Undo assembly rename', undone%changed)
        call check_source(document,1,first,'First')
        call check('Redo assembly rename', redo_document_edit(document))
        call check_source(document,1,first,'Renamed')
        call save_project_document(document,path,error,remember_path=.true.)
        call check_error()
        call open_project_document(reopened,path,error)
        call check_error()
        call check_source(reopened,1,first,'Renamed')
        call check_source(reopened,2,second,'Second')
        source = read_document_mesh_source(reopened,kind,0,0,1)
        call generate_document_mesh(reopened,source,[3,3,3],.true.,1,publication,error)
        call check_error()
        call check('Remesh must replace only the renamed assembly mesh', publication%remeshed .and. size(reopened%meshes)==2)
        call check_working_frames()
        call check_quality_report()
        call check_picked_fill()
        call check_construction_preview()
        call check_partial_join_edit()
        call check_independent_joins()
        call check_deformation_ranks()
        call check_linked_patterns()
        call check_planar_deformation_source()

    contains

        subroutine check(name, passed)
            character(*), intent(in) :: name
            logical, intent(in) :: passed

            call ut%test(ti)%check(name=name, group='studio_assembly_edits', res=passed, expected=.true.)
            ti = ti + 1
        end subroutine check

        subroutine check_working_frames()
            type(studio_t),target :: state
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
            call initialize_state(state)
            file=output_dir//'working-frames.fcad'
            call reset_project_document(project,.false.)
            call set_document_project_directory(project,output_dir)
            call mark_document_saved(project)
            call make_coordinate_frame(origin,[1.0_rk,0.0_rk,1.0_rk],[-1.0_rk,0.0_rk,1.0_rk],frame,ok)
            call check('Define a tilted working frame', ok)
            call check('Frame history', record_document_properties(project,'Create frame',frames=.true.))
            call check('Register the named frame', project%frames%append('Flange',frame))
            call check('Frame edits mark the project as changed', document_has_changes(project))
            call undo_document_edit(project,undone)
            call check('Undo frame', undone%changed .and. project%frames%count()==0 .and. .not.document_has_changes(project))
            call check('Redo frame', redo_document_edit(project))
            call construct_studio_primitive(box_shape,'Flange block',zero,xyz,rank,id,error,project%patches,frame=frame)
            call check_error()
            call copy_single_patch_geometry(rank,id,geom,project%patches)
            select type(geom)
            type is(nurbs_volume)
                actual=geom%cmp_Xg([1.0_rk,1.0_rk,1.0_rk])
                call check('Tilted box dimensions', maxval(abs(frame%point_to_local(actual)-xyz))<=1.0e-10_rk)
            class default
                error stop 'Missing box'
            end select
            transform%offset=frame%vector_to_world([0.0_rk,0.0_rk,3.0_rk])
            call commit_document_transform(project,rank,[id],0,transform,ok,error)
            call check_error()
            call check('Move on local Z', ok)
            call copy_single_patch_geometry(rank,id,geom,project%patches)
            select type(geom)
            type is(nurbs_volume)
                actual=geom%cmp_Xg(zero)
                call check('Move uses the local displacement', maxval(abs(frame%point_to_local(actual)-[0,0,3]))<=1.0e-10_rk)
            end select
            call undo_document_edit(project,undone)
            call check('Undo preserves the working frame', undone%changed .and. project%frames%active==1)
            call save_project_document(project,file,error)
            call check_error()
            call open_project_document(restored,file,error)
            call check_error()
            call move_studio_document(restored,state%document)
            call check('Reopening and switching tabs preserve the frame', project%frames%equivalent(state%document%frames))
            json=QJsonDocument_fromJson('{"steps":[{"op":"box","name":"Flange","frame":"Flange","origin":[0,0,0],"values":[2,4,8]}]}')
            args=json%object()
            result=QJsonObject()
            call preview_model(state,args,result,error)
            call check_error()
            if(.not.allocated(state%construction))error stop 'Missing frame preview'
            select type(g=>state%construction%patches(1)%geometry)
            type is(nurbs_volume)
                actual=g%cmp_Xg([1.0_rk,1.0_rk,1.0_rk])
                call check('Assistant uses the named frame', maxval(abs(frame%point_to_local(actual)-xyz))<=1.0e-10_rk)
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
            call check('Closest point is returned in the requested frame', &
                result%stringValue('frame')=='Flange' .and. norm2(actual-[1,2,8])<=1.0e-8_rk)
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
                call check('Rotation and translation use the working frame', norm2(actual-[-4,2,11])<=1.0e-9_rk)
            end select
            call undo_document_edit(state%document,undone)
            call check('Batch transform needs one Undo', undone%changed .and. document_undo_stamp(state%document)==before)
            call copy_single_patch_geometry(rank,id,geom,state%document%patches)
            select type(geom)
            type is(nurbs_volume)
                controls=geom%get_Xc()
                actual=frame%point_to_local(geom%cmp_Xg([1.0_rk,1.0_rk,1.0_rk]))
                call check('Undo restores the original shape after the batch transform', norm2(actual-xyz)<=1.0e-9_rk)
            end select
            call lattice%fit(controls,error,frame=frame)
            call check_error()
            handles=lattice%volume%get_Xc()
            call check('Lower lattice corner in local coordinates', norm2(frame%point_to_local(handles(1,:)))<=1.0e-9_rk)
            call check('Upper lattice corner in local coordinates', &
                norm2(frame%point_to_local(handles(size(handles,1),:))-xyz)<=1.0e-9_rk)
            call lattice%evaluate(evaluated,error)
            call check_error()
            call check('Binding preserves the source geometry', .not.any(evaluated/=controls))
            call lattice%volume%transform(identity%axes,frame%axes(:,3))
            call lattice%evaluate(evaluated,error)
            call check_error()
            call check('Lattice displacement uses local axes once', &
                maxval(abs(evaluated-controls-spread(frame%axes(:,3),1,size(controls,1))))<=1.0e-9_rk)
        end subroutine check_working_frames

        subroutine check_quality_report()
            type(studio_t) :: state
            type(QJsonObject) :: args,result
            type(mesh_source_t) :: target
            type(mesh_publication_t) :: generated
            character(:),allocatable :: ticket
            integer :: prior_mesh
            call initialize_state(state)
            call open_project_document(state%document,path,error)
            call check_error()
            target=read_document_mesh_source(state%document,kind,0,first,0)
            call generate_document_mesh(state%document,target,[3,3,3],.true.,0,generated,error)
            call check_error()
            args=QJsonObject()
            result=QJsonObject()
            call args%insert('id',generated%id)
            call args%insert('offset',7)
            call args%insert('limit',3)
            call inspect_mesh_quality(state,args,result,error)
            call check_error()
            call check('Cell quality page', &
                result%intValue('inspected_cells')==3 .and. result%intValue('next_offset')==10)
            call check('Regular cells pass the quality checks', &
                result%intValue('inverted')==0 .and. result%intValue('near_degenerate')==0)
            ticket=result%stringValue('finding_revision')
            call check('Quality report revision', len(ticket)>0 .and. ticket==mesh_finding_revision(state,generated%id))
            prior_mesh=generated%id
            call generate_document_mesh(state%document,target,[4,4,4],.true.,prior_mesh,generated,error)
            call check_error()
            call check('Remeshing clears the previous quality finding', ticket/=mesh_finding_revision(state,generated%id))
            call args%delete()
            call result%delete()
        end subroutine

        subroutine check_face_inheritance()
            use studio_scene, only: refresh_studio_scene,commit_studio_material
            use studio_geometry_operations, only: commit_patch_reverse,commit_patch_section
            type(studio_document_t) :: project
            type(multipatch_draft) :: pair
            type(studio_native_patch) :: members(2)
            type(nurbs_volume) :: solid
            integer :: a,b,i,id,child,side
            integer,allocatable :: children(:,:)
            integer(int64) :: before
            real(rk) :: xyz(8,3)
            logical :: changed

            call reset_project_document(project,.false.)
            call set_document_project_directory(project,output_dir)
            do i=0,7
                xyz(i+1,:)=real([ibits(i,0,1),ibits(i,1,1),ibits(i,2,1)],rk)
            end do
            call solid%set(nc=[2,2,2],Xc=xyz)
            allocate(members(1)%geometry,source=solid)
            xyz(:,1)=xyz(:,1)+1
            xyz(:,2:3)=xyz(:,[3,2])
            call solid%set(nc=[2,2,2],Xc=xyz)
            allocate(members(2)%geometry,source=solid)
            call publish_native_patches(members,['Left ','Right'],pair%kind,b,error,catalog=project%patches)
            call check_error()
            a=b-1
            call refresh_studio_scene(project%scene,project%patches)
            changed=commit_studio_material(project%scene,3,[a,b],catalog=project%patches,action='create',name='Body',error=error)
            call check_error()
            do side=1,6
                changed=commit_studio_material(project%scene,3,[a],rgb=[side,20,30],catalog=project%patches,action='create', &
                    name='Side '//integer_text(side),face=side,error=error)
                call check_error()
                changed=commit_studio_material(project%scene,3,[b],catalog=project%patches,action='assign', &
                    name='Side '//integer_text(side),face=7-side,error=error)
                call check_error()
            end do
            before=document_undo_stamp(project)
            call commit_patch_reverse(project,3,a,3,changed,error)
            call check_error()
            call check('Reversing W exchanges only the W face links',changed.and.all(project%scene%catalog(3)%entries(a)%face_ids==[2,3,4,5,7,6]))
            call undo_document_edit(project,undone)
            call check('Undo reversal restores the original links with the volume',undone%changed.and.document_undo_stamp(project)==before.and. &
                all(project%scene%catalog(3)%entries(a)%face_ids==[2,3,4,5,6,7]))
            changed=redo_document_edit(project)
            call check('Redo reversal exchanges the face links again',changed.and.all(project%scene%catalog(3)%entries(a)%face_ids==[2,3,4,5,7,6]))
            call undo_document_edit(project,undone)

            call commit_patch_range(project,3,a,1,0.3_rk,0.3_rk,.true.,child,error)
            call check_error()
            associate(volumes=>project%scene%catalog(3)%entries)
                call check('Both new cut faces use the shared volume material',all(volumes(a)%face_ids==[2,0,4,5,6,7]).and. &
                    all(volumes(child)%face_ids==[0,3,4,5,6,7]).and.volumes(a)%material_id==1.and.volumes(child)%material_id==1)
            end associate
            call undo_document_edit(project,undone)
            call check('One Undo reunites the exterior faces',undone%changed.and.document_undo_stamp(project)==before.and. &
                all(project%scene%catalog(3)%entries(a)%face_ids==[2,3,4,5,6,7]))
            call commit_patch_range(project,3,a,2,0.25_rk,1.0_rk,.false.,child,error)
            call check_error()
            call check('Restriction keeps only original boundaries',all(project%scene%catalog(3)%entries(child)%face_ids==[2,3,0,5,6,7]))
            call commit_patch_section(project,3,a,2,1.0_rk,child,error)
            call check_error()
            call check('Extracted V max surface shares the face definition',project%scene%catalog(2)%entries(child)%material_id==5)
            call commit_patch_section(project,3,a,2,0.4_rk,child,error)
            call check_error()
            call check('Interior section shares the volume definition',project%scene%catalog(2)%entries(child)%material_id==1)

            pair%name='Swapped boundaries'
            pair%members=[a,b]
            pair%joins=[multipatch_join(patch_a=a,side_a=2,patch_b=b,side_b=1,swap=.true.)]
            id=0
            call save_multipatch(project%multipatches,id,pair,error,catalog=project%patches)
            call check_error()
            before=document_undo_stamp(project)
            call commit_patch_range(project,3,a,2,0.3_rk,0.3_rk,.true.,child,error,children)
            call check_error()
            associate(volumes=>project%scene%catalog(3)%entries)
                call check('A propagated split follows the local V and W axes',all(volumes(a)%face_ids==[2,3,4,0,6,7]).and. &
                    all(volumes(b)%face_ids==[7,6,5,4,3,0]).and.all(volumes(child)%face_ids==[2,3,0,5,6,7]).and. &
                    all(volumes(children(2,2))%face_ids==[7,6,5,4,0,2]))
            end associate
            call undo_document_edit(project,undone)
            call check('One Undo restores both sets of exterior links',undone%changed.and.document_undo_stamp(project)==before.and. &
                all(project%scene%catalog(3)%entries(a)%face_ids==[2,3,4,5,6,7]).and.all(project%scene%catalog(3)%entries(b)%face_ids==[7,6,5,4,3,2]))
            call refresh_studio_scene(project%scene,project%patches)
            changed=redo_document_edit(project)
            associate(volumes=>project%scene%catalog(3)%entries)
                call check('One Redo restores all four split volumes and links',changed.and.all(volumes(a)%face_ids==[2,3,4,0,6,7]).and. &
                    all(volumes(b)%face_ids==[7,6,5,4,3,0]).and.all(volumes(child)%face_ids==[2,3,0,5,6,7]).and. &
                    all(volumes(children(2,2))%face_ids==[7,6,5,4,0,2]))
            end associate
        end subroutine check_face_inheritance

        subroutine attach_shared_texture(project,a,b)
            use forcad_raster, only: raster_mapping,projection_planar
            use studio_scene, only: refresh_studio_scene,commit_studio_material,commit_studio_texture
            type(studio_document_t),intent(inout) :: project
            integer,intent(in) :: a,b
            logical :: changed

            call refresh_studio_scene(project%scene,project%patches)
            changed=commit_studio_material(project%scene,3,[a,b],catalog=project%patches,action='create',name='Grid',error=error)
            if(.not.changed)error stop error
            changed=commit_studio_texture(project%scene,project%patches,'Grid',error,field='u',anchor=[3,b], &
                mapping=raster_mapping(projection=projection_planar,patch_local=.true.,scale=[0.125_rk,0.5_rk]))
            if(.not.changed)error stop error
        end subroutine

        subroutine check_mesh_split()
            type(studio_document_t),target :: project
            type(multipatch_draft) :: group
            type(mesh_source_t) :: source_
            type(mesh_publication_t) :: mesh
            logical :: redone,valid
            type(coordinate_frame) :: placement
            integer(int64) :: before
            integer :: geometry_kind,a,b,group_id,child,mesh_id
            integer,allocatable :: split_members(:,:),updated(:)
            type(mesh_update_batch) :: batch
            integer(int64) :: edited

            call reset_project_document(project,.false.)
            call set_document_project_directory(project,output_dir)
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
            call attach_shared_texture(project,a,b)
            source_=read_document_mesh_source(project,3,0,group_id,0)
            call generate_document_mesh(project,source_,[2,2,2],.true.,0,mesh,error)
            call check_error()
            mesh_id=mesh%id
            call check('Expected a conforming two-volume mesh', document_mesh_valid(project,mesh_id) .and. mesh%cells==16)
            before=document_undo_stamp(project)
            call commit_patch_range(project,3,a,2,0.5_rk,0.5_rk,.true.,child,error,split_members)
            call check_error()
            if(.not.allocated(split_members))error stop 'Missing split members'
            call check('A split across the join must report both patches', .not.any(shape(split_members)/=[2,2]))
            call check('Split reports the new member IDs', &
                .not.any(split_members(1,:)/=[a,b]) .and. .not.any(split_members(2,:)/=[child,child+1]))
            associate(entries=>project%scene%catalog(3)%entries,item=>project%scene%library%items(1))
                call check('All split children inherit one anchor on the lower member', &
                    all(entries([a,b,child,child+1])%material_id==1).and.all(item%anchor==[3,b]))
            end associate
            call check('Split invalidates the previous mesh', .not.document_mesh_valid(project,mesh_id))
            call check('The requested upper child must be selected', &
                child==b+1 .and. active_patch_id(3,project%patches)==child)
            call undo_document_edit(project,undone)
            call check('Undo split must restore the mesh source revisions and joins', &
                undone%changed .and. document_undo_stamp(project)==before .and. document_mesh_valid(project,mesh_id))
            redone=redo_document_edit(project)
            call check('Redo split must invalidate the previous mesh', redone .and. .not.document_mesh_valid(project,mesh_id))
            source_=read_document_mesh_source(project,3,0,0,mesh_id)
            call check('Remeshing should resolve all propagated children', size(source_%members)==4)
            call generate_document_mesh(project,source_,[2,2,2],.true.,0,mesh,error)
            call check_error()
            call check('A four-volume split must replace its linked mesh in place', &
                mesh%id==mesh_id .and. document_mesh_count(project)==1 .and. mesh%cells==32 .and. &
                document_mesh_valid(project,mesh_id))
            call check('Split remesh preserves conforming connectivity', allocated(project%meshes(mesh_id)%connected_cells))
            associate(item=>project%scene%library%items(1))
                call texture_anchor_frame(project%scene,project%patches,item%anchor,placement,valid)
                call check('Remeshing keeps the common origin and physical tile lengths',valid.and. &
                    all(abs(placement%origin-[1,0,0])<1.0e-12_rk).and.all(item%mapping%scale==[0.125_rk,0.5_rk]))
            end associate
            call undo_document_edit(project,undone)
            call undo_document_edit(project,undone)
            call commit_patch_range(project,3,a,2,0.5_rk,0.5_rk,.true.,child,error,split_members)
            call check_error()
            edited=document_undo_stamp(project)
            call prepare_mesh_updates(project,.true.,batch)
            call run_mesh_updates(batch)
            call publish_mesh_updates(project,batch,0,updated,error)
            call check_error()
            call check('A split rebuilds the four-member welded mesh in the original history step', &
                size(updated)==1.and.document_mesh_valid(project,mesh_id).and.document_undo_stamp(project)==edited.and. &
                project%meshes(mesh_id)%elements==32.and.allocated(project%meshes(mesh_id)%connected_cells))
            call undo_document_edit(project,undone)
            call check('One Undo restores the original two joined volumes and their conforming mesh', &
                undone%changed.and.document_undo_stamp(project)==before.and.document_mesh_valid(project,mesh_id).and. &
                project%meshes(mesh_id)%elements==16)
            redone=redo_document_edit(project)
            call check('One Redo restores the four-volume conforming mesh',redone.and.document_mesh_valid(project,mesh_id).and. &
                project%meshes(mesh_id)%elements==32.and.document_undo_stamp(project)==edited)
            group_id=0
            group%name='Lower pair'
            group%members=[b,a]
            call save_multipatch(project%multipatches,group_id,group,error,catalog=project%patches)
            call check_error()
            associate(item=>project%scene%library%items(1))
                call texture_anchor_frame(project%scene,project%patches,item%anchor,placement,valid)
                call check('Overlapping groups with reversed member order keep the same anchor', &
                    group_id==2.and.valid.and.all(item%anchor==[3,b]).and.all(abs(placement%origin-[1,0,0])<1.0e-12_rk))
            end associate
        end subroutine check_mesh_split

        subroutine check_wrapped_volume()
            type(studio_t),target :: state
            type(studio_native_patch) :: patches(2)
            type(multipatch_draft) :: pair
            type(nurbs_volume) :: ring
            type(debug) :: diagnostic
            type(QJsonObject) :: args,result,reported
            real(rk),parameter :: knots(7)=[0,0,1,2,3,4,4],linear(4)=[0,0,1,1]
            real(rk) :: xyz(20,3)
            integer :: group,id,rank,i

            ! Two square annuli. Increasing radius along V reverses the orientation.
            call initialize_state(state)
            call reset_project_document(state%document,.false.)
            call set_document_project_directory(state%document,output_dir)
            xyz(:5,1)=[1,0,-1,0,1]
            xyz(:5,2)=[0,1,0,-1,0]
            xyz(6:10,:2)=2*xyz(:5,:2)
            xyz(11:,:2)=xyz(:10,:2)
            do i=1,2
                xyz(:10,3)=i-1
                xyz(11:,3)=i
                call ring%set(knots,linear,linear,xyz,degree=[1,1,1],wrap_parameters=[.true.,.false.,.false.])
                allocate(patches(i)%geometry,source=ring)
            end do
            call publish_native_patches(patches,['Lower','Upper'],rank,id,error,catalog=state%document%patches)
            call check_error()
            pair%name='Wrapped assembly'
            pair%kind=rank
            pair%members=[id-1,id]
            pair%joins=[multipatch_join(patch_a=id-1,side_a=6,patch_b=id,side_b=5)]
            group=0
            call save_multipatch(state%document%multipatches,group,pair,error,catalog=state%document%patches)
            call check_error()
            call check_rejected_extension(state,group,id-1,1401,'Periodic seam',diagnostic)
            args=QJsonObject()
            call args%insert('kind','assembly')
            call args%insert('id',group)
            call execute_operation(state,'measure',args,result)
            reported=result%objectValue('diagnostic')
            call check('An orientation warning preserves the unsigned assembly volume in the Assistant', &
                result%boolValue('ok').and.abs(result%doubleValue('value')-12.0_rk)<1.0e-10_rk.and. &
                reported%intValue('code')==1301.and.reported%stringValue('severity')=='warning'.and. &
                reported%stringValue('location')=='cmp_volume')
            call reported%delete()
            call result%delete()
            call args%delete()
        end subroutine

        subroutine check_rejected_extension(state,group,id,expected_code,label,diagnostic)
            type(studio_t),intent(inout),target :: state
            integer,intent(in) :: group,id,expected_code
            character(*),intent(in) :: label
            type(debug),intent(out) :: diagnostic
            type(debug) :: original
            type(QJsonDocument) :: json
            type(QJsonObject) :: args,result,reported
            type(nurbs_volume) :: solid
            type(multipatch_connection) :: join
            type(QWidget) :: workspace
            integer(int64) :: before
            integer :: added
            real(rk),parameter :: normal(3)=[1,0,0]

            before=document_undo_stamp(state%document)
            call extend_assembly_face(state%document%multipatches,group,id,2,normal,'Extension',added,diagnostic,state%document%patches)
            select type(native=>state%document%multipatches%groups(group)%native)
            type is(nurbs_multipatch_volume)
                call native%prepare_face_extension(1,2,normal,solid,join,original)
            end select
            call check(label//' · A protected face rejects extension without changing history', &
                diagnostic%has_error().and.added==0.and.document_undo_stamp(state%document)==before)
            call check(label//' · Studio forwards the original face diagnostic',original%get_code()==expected_code.and. &
                diagnostic%get_code()==original%get_code().and.diagnostic%get_category()==original%get_category().and. &
                diagnostic%get_location()==original%get_location().and.diagnostic%get_message()==original%get_message().and. &
                diagnostic%get_suggestion()==original%get_suggestion().and.diagnostic%get_severity()==original%get_severity())
            state%window=QMainWindow()
            workspace=QWidget(state%window)
            call state%status%build(state%window,workspace)
            call show_studio_diagnostic(state,diagnostic,2500)
            call check(label//' · The Qt status bar and Assistant context share the cause and suggestion', &
                state%status%currentMessage()==original%get_message().and. &
                studio_diagnostic_summary(state)==trim(original%get_message())//new_line('a')//trim(original%get_suggestion()))
            call clear_studio_diagnostic(state,'extend_face')
            json=QJsonDocument_fromJson('{"op":"extrude","name":"Extension","assembly":'//integer_text(group)// &
                ',"targets":[{"kind":"volume","id":'//integer_text(id)//',"feature":"face","index":2}],"vector":[1,0,0]}')
            args=json%object()
            call execute_operation(state,'construct',args,result)
            reported=result%objectValue('diagnostic')
            call check(label//' · The Assistant receives the unchanged six fields on a rejected edit', &
                .not.result%boolValue('ok').and.result%stringValue('error')==original%get_message().and. &
                reported%intValue('code')==original%get_code().and.reported%stringValue('category')==original%get_category().and. &
                reported%stringValue('location')==original%get_location().and.reported%stringValue('severity')=='error'.and. &
                reported%stringValue('message')==original%get_message().and.reported%stringValue('suggestion')==original%get_suggestion().and. &
                document_undo_stamp(state%document)==before)
            call reported%delete()
            call result%delete()
            call args%delete()
            call json%delete()
            call state%window%delete()
        end subroutine

        subroutine check_nurbs_construction()
            type(studio_t),target :: state
            type(QJsonDocument) :: json
            type(QJsonObject) :: args,result,reported
            type(nurbs_surface) :: surface
            character(*),parameter :: start='{"steps":[{"op":"nurbs","name":"Panel",'
            character(*),parameter :: net='"knots":[[0,1,2,3,4,5],[0,1,2,3,4,5]],'// &
                '"points":[[0,0],[1,0],[2,0],[3,0],[0,1],[1,1],[2,1],[3,1],[0,2],[1,2],[2,2],[3,2]]}]}'
            real(rk),parameter :: knots(6)=[0,1,2,3,4,5]
            real(rk) :: xyz(12,3)
            integer(int64) :: before
            integer :: i

            call initialize_state(state)
            call build_ui(state,empty_document=.true.)
            call new_studio_project(state,output_dir)
            before=document_undo_stamp(state%document)
            do i=1,12
                xyz(i,:)=real([mod(i-1,4),(i-1)/4,0],rk)
            end do
            call surface%set(knots,knots,xyz)
            json=QJsonDocument_fromJson(start//net)
            args=json%object()
            call execute_operation(state,'preview_model',args,result)
            reported=result%objectValue('diagnostic')
            associate(issue=>surface%err)
                call check('An ambiguous preview returns the original core diagnostic',issue%get_code()==1138.and. &
                    .not.result%boolValue('ok').and.reported%intValue('code')==issue%get_code().and. &
                    reported%stringValue('category')==issue%get_category().and.reported%stringValue('location')==issue%get_location().and. &
                    reported%stringValue('message')==issue%get_message().and.reported%stringValue('suggestion')==issue%get_suggestion().and. &
                    reported%stringValue('severity')=='error'.and..not.allocated(state%construction))
            end associate
            call reported%delete()
            call result%delete()
            call execute_operation(state,'build_model',args,result)
            reported=result%objectValue('diagnostic')
            call check('Ambiguous direct construction leaves the project unchanged',.not.result%boolValue('ok').and. &
                reported%intValue('code')==1138.and.document_undo_stamp(state%document)==before)
            call reported%delete()
            call result%delete()
            call args%delete()
            call json%delete()

            json=QJsonDocument_fromJson(start//'"degrees":[1,2],'//net)
            args=json%object()
            call execute_operation(state,'build_model',args,result)
            call check('Explicit degrees resolve the same control net',result%boolValue('ok').and. &
                .not.result%contains('diagnostic').and.document_undo_stamp(state%document)/=before)
            call result%delete()
            call args%delete()
            call json%delete()
            call undo_document_edit(state%document,undone)
            call check('One Undo removes the corrected surface',undone%changed.and.document_undo_stamp(state%document)==before)

            json=QJsonDocument_fromJson(start//'"knots":[[0,0,1,1],[0,0,1,1]],"weights":[1,2,1,1],'// &
                '"points":[[0,0],[1,0],[0,1],[1,1]]}]}')
            args=json%object()
            call execute_operation(state,'build_model',args,result)
            call check('The Assistant can omit unambiguous degrees on a rational surface',result%boolValue('ok').and. &
                document_undo_stamp(state%document)/=before)
            call result%delete()
            call args%delete()
            call json%delete()
            call verify_guarded_batch(state)
            call state%window%delete()
        end subroutine check_nurbs_construction

        subroutine verify_guarded_batch(state)
            type(studio_t),intent(inout),target :: state
            type(studio_tool_effect) :: effect
            type(QJsonDocument) :: json
            type(QJsonObject) :: args,result,item,schema
            type(QJsonArray) :: page,catalog
            type(QJsonValue) :: value
            character(:),allocatable :: revision,current
            integer(int64) :: before,after
            integer :: bytes,source
            integer,parameter :: copies=2*default_scene_page

            args=QJsonObject()
            call args%insert('scope','summary')
            call execute_operation(state,'inspect',args,result)
            bytes=len(result%toJson(.true.))
            revision=result%stringValue('design_revision')
            call check('One summary identifies the initial scene without a geometry payload', &
                result%boolValue('ok').and.result%intValue('object_count')==1.and.len(revision)>0.and..not.result%contains('objects'))
            call result%delete()
            call args%delete()

            source=active_patch_id(2,state%document%patches)
            before=document_undo_stamp(state%document)
            json=QJsonDocument_fromJson('{"op":"linear","copies":'//integer_text(copies)//',"distance":5,"axis":"Y",'// &
                '"targets":[{"kind":"surface","id":'//integer_text(source)//'}],"if_revision":"'//revision//'"}')
            args=json%object()
            call json%delete()
            catalog=studio_mcp_catalog()
            schema=studio_mcp_tool_schema(catalog,'pattern_selection')
            value=QJsonValue(args)
            call check('Pattern restrictions allow the revision on the tool envelope',studio_mcp_valid_arguments(value,schema))
            call value%delete()
            call schema%delete()
            call catalog%delete()
            call execute_operation(state,'pattern_selection',args,result)
            current=result%stringValue('design_revision')
            after=document_undo_stamp(state%document)
            page=result%arrayValue('created_objects')
            call check('A guarded pattern returns one page and selects every copy', &
                result%boolValue('ok').and.len(current)>0.and.current/=revision.and.after/=before.and. &
                result%intValue('created_object_count')==copies.and.state%selection%count()==copies.and. &
                result%intValue('next_selected_offset')==default_scene_page.and.page%size()==default_scene_page)
            item=QJsonObject()
            call item%insert('ok',.true.)
            call item%insert('created',page)
            call item%insert('created_truncated',.true.)
            call item%insert('created_patch_count',copies)
            effect=studio_tool_result_effect(state,'build_model',args,item,.true.)
            call check('A paged construction reports the full count without a partial Locate action', &
                effect%summary=='Created '//integer_text(copies)//' patches'.and..not.allocated(effect%targets).and.effect%id==0)
            call item%delete()
            call page%delete()
            call result%delete()
            call execute_operation(state,'pattern_selection',args,result)
            call check('A stale retry cannot duplicate a grouped edit',.not.result%boolValue('ok').and. &
                index(result%stringValue('error'),'stale')>0.and.document_undo_stamp(state%document)==after)
            call result%delete()
            call args%delete()

            args=QJsonObject()
            call args%insert('scope','summary')
            call execute_operation(state,'inspect',args,result)
            call check('One summary stays compact after adding a large selection', &
                result%intValue('object_count')==copies+1.and.result%intValue('selected_count')==copies.and. &
                len(result%toJson(.true.))<=bytes+64.and..not.result%contains('selected_items'))
            call result%delete()
            call args%insert('scope','selection')
            call args%insert('offset',copies-1)
            call args%insert('if_revision',current)
            call execute_operation(state,'inspect',args,result)
            page=result%arrayValue('selected_items')
            item=page%objectAt(0)
            call check('Selection-only paging reaches the last copy without reading controls', &
                result%boolValue('ok').and.page%size()==1.and.result%intValue('next_offset')==copies.and. &
                item%intValue('id')==source+copies.and..not.result%contains('objects').and..not.result%contains('controls'))
            call item%delete()
            call page%delete()
            call result%delete()
            call args%insert('scope','objects')
            call args%insert('offset',copies)
            call execute_operation(state,'inspect',args,result)
            page=result%arrayValue('objects')
            item=page%objectAt(0)
            call check('A small object page preserves full scene IDs and counts', &
                page%size()==1.and.result%intValue('object_count')==copies+1.and.item%intValue('id')==source+copies)
            call item%delete()
            call page%delete()
            call result%delete()
            call args%delete()
            args=QJsonObject()
            call args%insert('command','design.inspect')
            call args%insert('if_revision',revision)
            call execute_operation(state,'execute',args,result)
            call check('Registry commands reject stale design IDs before routing', &
                .not.result%boolValue('ok').and.index(result%stringValue('error'),'stale')>0)
            call args%delete()
            call result%delete()
            call undo_document_edit(state%document,undone)
            call check('One Undo removes the complete guarded pattern',undone%changed.and. &
                document_undo_stamp(state%document)==before.and.single_patch_count(2,state%document%patches)==source)
        end subroutine verify_guarded_batch

        subroutine check_parameter_edits()
            use studio_multipatch_refinement, only: edit_document_knots,move_document_knots
            use studio_single_patch, only: patch_inspection,read_patch_inspection
            type(studio_t),target :: state
            type(patch_inspection) :: data
            type(debug) :: issue
            integer :: rank,id,applied
            integer(int64) :: before,inserted,moved
            logical :: changed
            character(:),allocatable :: target

            call initialize_state(state)
            call build_ui(state,empty_document=.true.)
            call new_studio_project(state,output_dir)
            call construct_studio_primitive(box_shape,'Knot edits',[0.0_rk,0.0_rk,0.0_rk],[2.0_rk,1.0_rk,1.0_rk], &
                rank,id,error,catalog=state%document%patches)
            call check_error()
            target='"target":{"kind":"volume","id":'//integer_text(id)//'},"axis":"U",'
            before=document_undo_stamp(state%document)
            call check_parameter_request(state,target//'"op":"reduce_degree","count":2',1132,'reduce_degree')
            call check_degree_requests(state,target)
            call check_parameter_request(state,target//'"op":"split","value":0',1113,'split')
            call check_parameter_request(state,target//'"op":"extract","lower":-1,"upper":1',1115,'restrict')
            call check_parameter_request(state,target//'"op":"set_interval","lower":1,"upper":1',1114,'reparameterize')
            call check_parameter_request(state,target//'"op":"insert_knot","value":0.5,"count":3',1118,'insert_knots')
            call check_parameter_request(state,target//'"op":"remove_knot","value":0.5',1119,'remove_knots')
            call check_parameter_request(state,target//'"op":"move_knot","value":0,"to":-1',1109,'modify_knots')
            call edit_document_knots(state%document,rank,id,1,0.5_rk,2,.false.,applied,error,issue)
            inserted=document_undo_stamp(state%document)
            call check('Valid insertion after rejection records the accepted count once',issue%ok.and.applied==2.and. &
                len(error)==0.and.inserted/=before)
            call check_parameter_request(state,target//'"op":"set_knot_values","values":[0,0,0.2,0.5,1,1]',1110,'modify_knots')
            call move_document_knots(state%document,rank,id,1,[0.0_rk,0.0_rk,0.5_rk,0.5_rk,1.0_rk,1.0_rk],changed,error,issue)
            call check('Unchanged knot groups do not create history',issue%ok.and.len(error)==0.and..not.changed.and. &
                document_undo_stamp(state%document)==inserted)
            call move_document_knots(state%document,rank,id,1,[0.0_rk,0.0_rk,0.25_rk,0.25_rk,1.0_rk,1.0_rk],changed,error,issue)
            moved=document_undo_stamp(state%document)
            call read_patch_inspection(rank,id,state%document%patches,data,0,6,0,0)
            call check('Retry updates the whole repeated group and cached inspection metadata',issue%ok.and.changed.and. &
                moved/=inserted.and.all(data%axes(1)%knots(3:4)==0.25_rk))
            call edit_document_knots(state%document,rank,id,1,0.25_rk,2,.true.,applied,error,issue)
            call check('Removal accepts just the copies that preserve the patch',issue%ok.and.applied==1.and.len(error)==0)
            call check_unchanged_removal(state,target)
            call undo_document_edit(state%document,undone)
            call check('One Undo restores the moved group before partial removal',undone%changed.and. &
                document_undo_stamp(state%document)==moved)
            call undo_document_edit(state%document,undone)
            call check('One Undo restores the insertion before the move',undone%changed.and. &
                document_undo_stamp(state%document)==inserted)
            call undo_document_edit(state%document,undone)
            call check('One Undo restores the original patch',undone%changed.and.document_undo_stamp(state%document)==before)
            call state%window%delete()
        end subroutine check_parameter_edits

        subroutine check_degree_requests(state,target)
            use studio_mcp_refinement, only: patch_approval_summary
            type(studio_t),intent(inout),target :: state
            character(*),intent(in) :: target
            type(debug) :: issue
            type(QJsonDocument) :: json
            type(QJsonObject) :: args,result,reported
            character(:),allocatable :: summary
            integer(int64) :: before,elevated
            logical :: ok

            before=document_undo_stamp(state%document)
            json=QJsonDocument_fromJson('{'//target//'"op":"reduce_degree","tolerance":-1}')
            args=json%object()
            call execute_operation(state,'edit_patch',args,result)
            reported=result%objectValue('diagnostic')
            call check('A negative tolerance fails at the schema boundary before geometry validation', &
                .not.result%boolValue('ok').and.index(result%stringValue('error'),'tolerance')>0.and. &
                reported%intValue('code')==2101.and.reported%stringValue('location')=='prepare_operation'.and. &
                document_undo_stamp(state%document)==before)
            call reported%delete()
            call result%delete()
            call args%delete()
            call json%delete()

            json=QJsonDocument_fromJson('{'//target//'"op":"reduce_degree","tolerance":0}')
            args=json%object()
            call patch_approval_summary(state,args,summary,error,issue)
            ok=len(error)==0.and.issue%get_code()==1136.and.len(summary)>0
            call execute_operation(state,'edit_patch',args,result)
            reported=result%objectValue('diagnostic')
            call check('A reduction outside tolerance reports the same warning and leaves no history', &
                ok.and.result%boolValue('ok').and..not.result%boolValue('changed').and.result%intValue('applied')==0.and. &
                reported%intValue('code')==1136.and.reported%stringValue('severity')=='warning'.and. &
                reported%stringValue('suggestion')==issue%get_suggestion().and.document_undo_stamp(state%document)==before)
            call reported%delete()
            call result%delete()
            call args%delete()
            call json%delete()

            json=QJsonDocument_fromJson('{'//target//'"op":"refine","divisions":1,"degree_steps":0}')
            args=json%object()
            call patch_approval_summary(state,args,summary,error,issue)
            call execute_operation(state,'edit_patch',args,result)
            call check('Identity refinement skips publication and Undo',issue%ok.and.len(error)==0.and.len(summary)>0.and. &
                result%boolValue('ok').and..not.result%boolValue('changed').and.document_undo_stamp(state%document)==before)
            call result%delete()
            call args%delete()
            call json%delete()

            json=QJsonDocument_fromJson('{'//target//'"op":"elevate_degree","count":1}')
            args=json%object()
            call execute_operation(state,'edit_patch',args,result)
            ok=result%boolValue('ok').and.result%boolValue('changed').and.result%intValue('applied')==1
            call result%delete()
            call args%delete()
            call json%delete()
            elevated=document_undo_stamp(state%document)
            json=QJsonDocument_fromJson('{'//target//'"op":"reduce_degree","count":2,"tolerance":1e-8}')
            args=json%object()
            call patch_approval_summary(state,args,summary,error,issue)
            ok=ok.and.len(error)==0.and.issue%has_warning().and.index(summary,'1 of 2')>0.and.document_undo_stamp(state%document)==elevated
            call execute_operation(state,'edit_patch',args,result)
            reported=result%objectValue('diagnostic')
            call check('Partial reduction commits the accepted step and reports its bound with the original warning', &
                ok.and.result%boolValue('ok').and.result%boolValue('changed').and.result%intValue('applied')==1.and. &
                result%contains('error_bound').and.result%doubleValue('error_bound')<=1.0e-8_rk.and.reported%intValue('code')==1136)
            call reported%delete()
            call result%delete()
            call args%delete()
            call json%delete()
            call undo_document_edit(state%document,undone)
            ok=undone%changed.and.elevated/=before.and.document_undo_stamp(state%document)==elevated
            call undo_document_edit(state%document,undone)
            call check('One Undo per accepted degree edit restores the original volume',ok.and.undone%changed.and. &
                document_undo_stamp(state%document)==before)
        end subroutine check_degree_requests

        subroutine check_unchanged_removal(state,target)
            use studio_mcp_refinement, only: patch_approval_summary
            type(studio_t),intent(inout),target :: state
            character(*),intent(in) :: target
            type(debug) :: issue
            type(QJsonDocument) :: json
            type(QJsonObject) :: args,result
            character(:),allocatable :: summary
            integer(int64) :: before

            before=document_undo_stamp(state%document)
            json=QJsonDocument_fromJson('{'//target//'"op":"remove_knot","value":0.25}')
            args=json%object()
            call patch_approval_summary(state,args,summary,error,issue)
            call execute_operation(state,'edit_patch',args,result)
            call check('An unremovable copy is a successful no-op, with no Undo or diagnostic',issue%ok.and. &
                len(error)==0.and.index(summary,'0 of 1')>0.and.result%boolValue('ok').and.result%intValue('applied')==0.and. &
                .not.result%boolValue('changed').and..not.result%contains('diagnostic').and.document_undo_stamp(state%document)==before)
            call result%delete()
            call args%delete()
            call json%delete()
        end subroutine check_unchanged_removal

        subroutine check_parameter_request(state,fields,code,location,inspect)
            use studio_mcp_refinement, only: patch_approval_summary,preview_refinement
            type(studio_t),intent(inout),target :: state
            character(*),intent(in) :: fields,location
            integer,intent(in) :: code
            logical,optional,intent(in) :: inspect
            type(debug) :: issue
            type(QJsonDocument) :: json
            type(QJsonObject) :: args,result,reported
            character(:),allocatable :: summary
            integer(int64) :: before
            logical :: ok

            before=document_undo_stamp(state%document)
            json=QJsonDocument_fromJson('{'//fields//'}')
            args=json%object()
            call patch_approval_summary(state,args,summary,error,issue)
            ok=issue%get_code()==code.and.issue%get_location()==location.and.issue%get_category()=='parameterization'.and. &
                issue%has_error().and.len_trim(issue%get_suggestion())>0.and.document_undo_stamp(state%document)==before
            if(present(inspect))then
                result=QJsonObject()
                call preview_refinement(state,args,result,error)
                reported=result%objectValue('diagnostic')
                ok=ok.and.reported%intValue('code')==code.and.reported%stringValue('location')==location
                call reported%delete()
                call result%delete()
            end if
            call execute_operation(state,'edit_patch',args,result)
            reported=result%objectValue('diagnostic')
            call check('Read-only approval and rejected edit share the cause for '//location,ok.and. &
                .not.result%boolValue('ok').and.reported%intValue('code')==code.and.reported%stringValue('location')==location.and. &
                reported%stringValue('category')==issue%get_category().and.reported%stringValue('severity')=='error'.and. &
                reported%stringValue('message')==issue%get_message().and.reported%stringValue('suggestion')==issue%get_suggestion().and. &
                document_undo_stamp(state%document)==before)
            call reported%delete()
            call result%delete()
            call args%delete()
            call json%delete()
        end subroutine check_parameter_request

        subroutine check_shared_weights(state,group,mesh_id)
            use studio_multipatch_controls, only: multipatch_controls_t,multipatch_control_preview_t, &
                read_document_multipatch_controls,preview_document_multipatch_controls,commit_document_multipatch_controls
            use studio_mcp_controls, only: control_approval_summary,edit_mcp_controls,preview_mcp_controls
            type(studio_t),intent(inout),target :: state
            integer,intent(in) :: group,mesh_id
            type(multipatch_controls_t) :: initial,edited,readback
            type(multipatch_control_preview_t) :: preview
            type(debug) :: issue,approval
            type(QJsonDocument) :: json
            type(QJsonObject) :: args,result,reported
            character(:),allocatable :: summary
            logical :: changed
            integer(int64) :: stamp
            integer :: id,kind,active

            call read_document_multipatch_controls(state%document,group,initial)
            if(.not.initial%valid)error stop initial%message
            id=findloc(initial%copies>1,.true.,dim=1)
            if(id<1)error stop 'Expected shared controls'
            stamp=document_undo_stamp(state%document)
            call commit_document_multipatch_controls(state%document,group,initial,changed,error,issue)
            call check('Unchanged shared controls keep the conforming mesh and history',issue%ok.and..not.changed.and. &
                len(error)==0.and.document_mesh_valid(state%document,mesh_id).and.document_undo_stamp(state%document)==stamp)
            edited=initial
            edited%weights(id)=0.0_rk
            call preview_document_multipatch_controls(state%document,group,edited,preview,error, &
                interactive=.true.,baseline=initial,diagnostic=issue)
            call check('Live validation also works without requesting display geometry',issue%get_code()==1003.and. &
                error==issue%get_message().and..not.allocated(preview%ids).and.document_undo_stamp(state%document)==stamp)
            call commit_document_multipatch_controls(state%document,group,edited,changed,error,issue)
            call check('A rejected shared weight keeps the core diagnostic',.not.changed.and.issue%get_code()==1003.and. &
                error==issue%get_message().and.document_mesh_valid(state%document,mesh_id).and.document_undo_stamp(state%document)==stamp)
            json=QJsonDocument_fromJson('{"op":"control","target":{"kind":"assembly","id":'//integer_text(group)// &
                '},"point":'//integer_text(id)//',"weight":0}')
            args=json%object()
            call control_approval_summary(state,args,summary,error,approval)
            call check('Approval reports the same control error',approval%get_code()==issue%get_code().and. &
                error==issue%get_message().and.len(summary)==0)
            result=QJsonObject()
            call preview_mcp_controls(state,args,result,error)
            reported=result%objectValue('diagnostic')
            call check('Control inspection preserves the diagnostic fields',reported%intValue('code')==issue%get_code().and. &
                reported%stringValue('category')==issue%get_category().and.reported%stringValue('location')==issue%get_location().and. &
                reported%stringValue('severity')=='error'.and.reported%stringValue('message')==issue%get_message().and. &
                reported%stringValue('suggestion')==issue%get_suggestion())
            call reported%delete()
            call result%delete()
            result=QJsonObject()
            call edit_mcp_controls(state,args,result,error,kind,active,changed)
            reported=result%objectValue('diagnostic')
            call read_document_multipatch_controls(state%document,group,readback)
            call check('Assistant rejection leaves both sides and mesh intact',.not.changed.and. &
                reported%intValue('code')==issue%get_code().and.all(readback%weights==initial%weights).and. &
                document_mesh_valid(state%document,mesh_id).and.document_undo_stamp(state%document)==stamp)
            call reported%delete()
            call result%delete()
            call args%delete()
            call json%delete()

            edited%weights(id)=1.25_rk*initial%weights(id)
            call commit_document_multipatch_controls(state%document,group,edited,changed,error,issue)
            call check('Retrying a shared edit clears the error and invalidates the mesh',changed.and.issue%ok.and. &
                len(error)==0.and..not.document_mesh_valid(state%document,mesh_id).and.document_undo_stamp(state%document)/=stamp)
            call undo_document_edit(state%document,undone)
            call read_document_multipatch_controls(state%document,group,readback)
            call check('One Undo restores shared weights and the conforming mesh',undone%changed.and. &
                all(readback%weights==initial%weights).and.document_mesh_valid(state%document,mesh_id).and. &
                document_undo_stamp(state%document)==stamp)
        end subroutine check_shared_weights

        subroutine check_connected_extension()
            type(studio_t),target :: state
            type(QJsonDocument) :: json
            type(QJsonObject) :: args,result
            type(selection_target_t) :: face,edge,vertices(2)
            type(debug) :: diagnostic
            type(studio_native_patch) :: boundary
            type(mesh_source_t) :: target
            type(mesh_publication_t) :: generated
            integer :: added,count
            integer(int64) :: before
            real(rk) :: normal(3),point(3),direction(3)
            real(rk),allocatable :: xyz(:)

            call initialize_state(state)
            call open_project_document(state%document,path,error)
            call check_error()
            count=single_patch_count(3,catalog=state%document%patches)
            before=document_undo_stamp(state%document)
            face=selection_target_t(selection_patch,right,3,item=2,feature=pick_face)
            call construction_normal(face,normal,error,state%document%patches)
            call check_error()
            call check('Outward planar face normal', maxval(abs(normal-[1.0_rk,0.0_rk,0.0_rk]))<=1.0e-12_rk)
            call selected_placement([face],point,direction,error,state%document%patches)
            call check_error()
            call check('Selected plane direction', maxval(abs(direction-normal))<=1.0e-12_rk)
            call resolve_construction_profile(face,boundary,error,state%document%patches)
            call check_error()
            select type(surface=>boundary%geometry)
            type is(nurbs_surface)
                xyz=surface%cmp_Xg([0.5_rk,0.5_rk])
                call check('Selected plane center', maxval(abs(point-xyz))<=1.0e-12_rk)
            class default
                error stop 'Selected plane resolution'
            end select
            edge=selection_target_t(selection_patch,right,3,item=9,feature=pick_edge)
            call construction_axis([edge],point,direction,error,state%document%patches)
            call check_error()
            call check('Volume edge axis', maxval(abs(direction-[0.0_rk,0.0_rk,1.0_rk]))<=1.0e-12_rk)
            vertices=[selection_target_t(selection_patch,right,3,item=1,feature=pick_vertex), &
                selection_target_t(selection_patch,right,3,item=5,feature=pick_vertex)]
            call construction_axis(vertices,point,direction,error,state%document%patches)
            call check_error()
            call resolve_construction_profile(edge,boundary,error,state%document%patches)
            call check_error()
            select type(curve=>boundary%geometry)
            type is(nurbs_curve)
                xyz=curve%cmp_Xg(curve%get_knot(curve%get_degree()+1))
                call check('Selected axis endpoints', maxval(abs(point-xyz))<=1.0e-12_rk)
            class default
                error stop 'Volume edge resolution'
            end select
            json=QJsonDocument_fromJson('{"steps":[{"op":"existing","name":"Side","target":{"kind":"volume","id":'// &
                 integer_text(right)//',"feature":"face","index":2}},{"op":"extrude","name":"Extension","source":1,"values":[1,0,0]}]}')
            args=json%object()
            result=QJsonObject()
            call preview_model(state,args,result,error)
            call check_error()
            call check('Read-only existing reference', &
                result%intValue('output_count')==1 .and. document_undo_stamp(state%document)==before)
            call result%delete()
            call args%delete()
            call json%delete()
            call extend_assembly_face(state%document%multipatches,0,left,2,normal,'Missing',added,diagnostic,state%document%patches)
            call check('A missing assembly fails in the workspace before geometry changes', &
                diagnostic%get_category()=='workspace'.and.diagnostic%get_code()==2002.and.added==0.and. &
                document_undo_stamp(state%document)==before)
            call check_rejected_extension(state,first,left,1402,'Connected face',diagnostic)
            call extend_assembly_face(state%document%multipatches,first,right,2,normal,'Extension',added,diagnostic,state%document%patches)
            call check('The retry clears the previous failure',diagnostic%ok.and.diagnostic%get_code()==0)
            call check('The extension connects to the selected assembly', &
                added==count+1 .and. size(state%document%multipatches%groups(first)%definition%members)==3)
            target=read_document_mesh_source(state%document,3,0,first,0)
            call generate_document_mesh(state%document,target,[2,2,2],.true.,0,generated,error)
            call check_error()
            associate(mesh=>state%document%meshes(generated%id))
                call check('Conforming extension mesh', allocated(mesh%connected_points) .and. size(mesh%parts)==3)
                call check('Joined faces share mesh nodes', mesh%nodes<sum([(size(mesh%parts(added)%points,1),added=1,3)]))
            end associate
            call check_parameter_request(state,'"op":"insert_knot","target":{"kind":"assembly","id":'//integer_text(first)// &
                '},"member":'//integer_text(left)//',"axis":"V","value":0',1113,'insert_knots',inspect=.true.)
            call check_shared_weights(state,first,generated%id)
            call undo_document_edit(state%document,undone)
            call check('Undo extension mesh', undone%changed)
            call undo_document_edit(state%document,undone)
            call check('Extension takes one Undo', undone%changed .and. document_undo_stamp(state%document)==before)
            call check('Undo removes the new patch', single_patch_count(3,state%document%patches)==count)
            call check('Undo removes the new join', size(state%document%multipatches%groups(first)%definition%members)==2)
            call check('Redo extension', redo_document_edit(state%document))
            call check('Redo restores the connected patch', size(state%document%multipatches%groups(first)%definition%members)==3)
        end subroutine

        subroutine check_picked_fill()
            type(studio_document_t),target :: project
            type(selection_target_t) :: faces(6),edges(4)
            integer :: i,rank,box,rectangle,new_id,ncurve,nsurface,nvolume
            call reset_project_document(project,.false.)
            call set_document_project_directory(project,output_dir)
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
            call check('Volume fill keeps intermediate faces private', &
                rank==3 .and. new_id==nvolume+1 .and. single_patch_count(2,project%patches)==nsurface)
            call undo_document_edit(project,undone)
            call check('Picked face fill Undo', undone%changed .and. .not.project%patches%patch_available(3,new_id))
            edges=[(selection_target_t(selection_patch,rectangle,2,item=i,feature=pick_edge),i=1,4)]
            call publish_boundary_feature(project%patches,1,edges,0,0.0_rk,'Filled face',rank,new_id,error)
            call check_error()
            call check('Surface fill keeps intermediate edges private', &
                rank==2 .and. new_id==nsurface+1 .and. single_patch_count(1,project%patches)==ncurve)
            call undo_document_edit(project,undone)
            call check('Picked edge fill Undo', undone%changed .and. .not.project%patches%patch_available(2,new_id))
        end subroutine

        subroutine check_construction_preview()
            type(studio_t),target :: state
            type(QJsonDocument) :: json
            type(QJsonObject) :: args,result
            integer :: extra
            type(debug) :: diagnostic
            integer(int64) :: before
            character(:),allocatable :: revision
            call initialize_state(state)
            call reset_project_document(state%document,.false.)
            before=document_undo_stamp(state%document)
            json=QJsonDocument_fromJson('{"steps":[{"op":"box","name":"First","origin":[0,0,0],"values":[1,1,1]},'// &
                '{"op":"box","name":"Second","origin":[1,0,0],"values":[1,1,1]}],"assembly":"Joined pair"}')
            args=json%object()
            result=QJsonObject()
            call preview_model(state,args,result,error)
            call check_error()
            call check('Connected draft is valid', result%boolValue('can_apply'))
            call check('Preview preserves history', document_undo_stamp(state%document)==before)
            revision=result%stringValue('preview_revision')
            call build_model(state,args,result,error)
            call check('Pending construction prevents direct mutation', index(error,'on screen')/=0)
            call args%delete()
            call result%delete()
            call json%delete()
            args=QJsonObject()
            result=QJsonObject()
            call args%insert('cancel',.true.)
            call args%insert('preview_revision',revision)
            call preview_model(state,args,result,error)
            call check_error()
            call check('Discard preserves the project', &
                .not.allocated(state%construction) .and. document_undo_stamp(state%document)==before)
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
            call check('Assembly extension is available', result%boolValue('can_apply'))
            call check('Extension preview preserves the model', document_undo_stamp(state%document)==before)
            call check('Preview joins the intended members', &
                state%construction%extension_join%patch_a==right .and. state%construction%extension_group==first)
            revision=result%stringValue('preview_revision')
            call check('Preview preserves the assembly member count', size(state%document%multipatches%groups(first)%definition%members)==2)
            call args%delete()
            call result%delete()
            call json%delete()
            args=QJsonObject()
            result=QJsonObject()
            call args%insert('preview_revision',revision)
            call extend_assembly_face(state%document%multipatches,first,right,2,[1.0_rk,0.0_rk,0.0_rk],'Another edit', &
                extra,diagnostic,state%document%patches,state%document%meshes)
            call check('A valid extension returns a clear diagnostic',diagnostic%ok)
            call build_model(state,args,result,error)
            call check('Reject a stale assembly extension', index(error,'preview changed')/=0)
            call check('Stale preview preserves the assembly', &
                size(state%document%multipatches%groups(first)%definition%members)==3)
            call args%delete()
            call result%delete()
        end subroutine

        subroutine check_geometry_patterns()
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
                call check('Pattern copy count', size(added)==request%copies)
                do i=1,size(added)
                    associate(entry=>document%multipatches%groups(added(i)%id))
                        call check('Pattern preserves the native join', entry%validation%valid .and. entry%validation%connections==1)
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
                            call check('Reflected volume keeps positive orientation', det>0)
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
                        call check('Pattern places each copy correctly', norm2(xyz-expected)<=1.0e-9_rk)
                    class default
                        error stop 'Pattern lost volume geometry'
                    end select
                end do
                call undo_document_edit(document,undone)
                call check('Pattern must undo once', &
                    undone%changed .and. document%patches%patch_count(kind)==npatch .and. &
                    count_multipatches(document%multipatches)==ngroups .and. document_undo_stamp(document)==before)
                call check('Pattern redo', redo_document_edit(document))
                call check('Pattern redo restores joins', count_multipatches(document%multipatches)==ngroups+request%copies)
                call undo_document_edit(document,undone)
            end do
            request=geometry_pattern(mode=mirror_copy,direction=[0.0_rk,0.0_rk,0.0_rk])
            call pattern_geometry(document,selection_target_t(selection_patch,left,kind),request,added,error)
            call check('Invalid mirror preserves the document', len(error)>0 .and. document_undo_stamp(document)==before)
        end subroutine

        subroutine check_linked_patterns()
            use studio_dimensions,only: dimension_edit,resolve_fields
            use studio_parametric,only: create_design_patch,manage_parameter
            use studio_fortran_export,only: export_project_fortran
            use studio_patterns,only: pattern_parameter_value
            use studio_scene,only: refresh_studio_scene
            use studio_document,only: clear_document_history
            type(studio_document_t) :: project,loaded
            type(dimension_edit) :: box
            type(selection_target_t) :: targets(1)
            type(selection_target_t),allocatable :: added(:)
            type(geometry_pattern) :: request
            class(*),allocatable :: geom
            integer :: pitch,turn,seed
            integer(int64) :: before
            real(rk) :: values(3),amount,xyz(3)
            logical :: changed

            call reset_project_document(project,.false.)
            call set_document_project_directory(project,output_dir)
            project%model_unit=unit_mm
            box%shape=box_shape
            box%kind=3
            seed=project%patches%patch_count(3)+1
            box%variant=seed
            box%placement%origin(1)=10
            call resolve_fields(project%patches%design,unit_mm,3,seed,[character(6)::'Width','Depth','Height'], &
                [character(8)::'2','3','1'],unit_mm,box%fields,values,error)
            call check_error()
            call create_design_patch(project%patches,box,'Seed',error)
            call check_error()
            call refresh_studio_scene(project%scene,project%patches)
            pitch=0
            turn=0
            call manage_parameter(project,'create',pitch,'Pitch','5','length',unit_mm,changed,error)
            call check_error()
            call manage_parameter(project,'create',turn,'Turn','90','angle',unit_mm,changed,error)
            call check_error()
            call pattern_parameter_value(project,'=Turn',.false.,amount,error)
            call check('Spacing requires a Length parameter',len(error)>0)
            call pattern_parameter_value(project,'=Pitch',.false.,amount,error)
            call check_error()
            targets(1)=selection_target_t(selection_patch,seed,3)
            request=geometry_pattern(mode=linear_pattern,copies=2,direction=[0.0_rk,amount,0.0_rk])
            before=document_undo_stamp(project)
            call pattern_geometry(project,targets,request,added,error,parameter='Pitch')
            call check_error()
            call check('Two linear instances are linked to the design',project%patches%linked_feature(3,seed+1)>0.and. &
                project%patches%linked_feature(3,seed+2)>0)
            call undo_document_edit(project,undone)
            call check('Undo removes both instances and the pattern together',undone%changed.and. &
                project%patches%patch_count(3)==seed.and.document_undo_stamp(project)==before)
            call check('Redo replays the linked pattern',redo_document_edit(project))
            call manage_parameter(project,'set',pitch,'','7','length',unit_mm,changed,error)
            call check_error()
            call copy_single_patch_geometry(3,seed+2,geom,catalog=project%patches)
            select type(geom)
            type is(nurbs_volume)
                xyz=geom%cmp_Xg([0.0_rk,0.0_rk,0.0_rk])
            class default
                error stop 'Missing linear pattern copy'
            end select
            call check('Changing pitch moves the second copy by two steps',maxval(abs(xyz-[10,14,0]))<1.0e-10_rk)

            request=geometry_pattern(mode=circular_pattern,copies=1,direction=[0.0_rk,0.0_rk,1.0_rk],angle=90.0_rk)
            call pattern_geometry(project,targets,request,added,error,parameter='Turn')
            call check_error()
            call save_project_document(project,output_dir//'linked-pattern.fcad',error)
            call check_error()
            call open_project_document(loaded,output_dir//'linked-pattern.fcad',error)
            call check_error()
            call check('Pattern links survive reopening',loaded%patches%linked_feature(3,seed+2)>0.and.loaded%patches%linked_feature(3,seed+3)>0)
            call export_project_fortran(loaded,output_dir//'linked-pattern.f90',error)
            call check_error()
            turn=loaded%patches%design%model%id('Turn')
            call manage_parameter(loaded,'set',turn,'','180','angle',unit_mm,changed,error)
            call check_error()
            call copy_single_patch_geometry(3,seed+3,geom,catalog=loaded%patches)
            select type(geom)
            type is(nurbs_volume)
                xyz=geom%cmp_Xg([0.0_rk,0.0_rk,0.0_rk])
            class default
                error stop 'Missing circular pattern copy'
            end select
            call check('Changing the linked angle rotates about the chosen axis',changed.and.maxval(abs(xyz-[-10,0,0]))<1.0e-10_rk)
            call clear_document_history(project)
            call clear_document_history(loaded)
        end subroutine

        subroutine check_shared_pattern_sources()
            type(debug) :: issue
            integer :: failed_copy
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
            call prepare_pattern_draft(document,targets,geometry_pattern(mode=circular_pattern,copies=4, &
                direction=[1,-1,2],angle=-120.0_rk),draft,error,issue,failed_copy)
            call check('A repeated intermediate position rejects the whole pattern', &
                issue%get_code()==1291.and.failed_copy==3.and..not.allocated(draft).and.document_undo_stamp(document)==before)
            call pattern_geometry(document,targets,geometry_pattern(mode=linear_pattern,copies=huge(1)-1),added,error,issue,failed_copy)
            call check('Reject an oversized pattern before allocating the patch arrays', &
                issue%get_code()==2020.and.failed_copy==0.and..not.allocated(added).and.document_undo_stamp(document)==before)
            call prepare_pattern_draft(document,targets,request,draft,error,issue,failed_copy)
            call check_error()
            call check('Pattern correction clears the error and the failed copy index',issue%ok.and.failed_copy==0)
            call check('Pattern preview must deduplicate repeated selections and shared assembly members', &
                document_undo_stamp(document)==before .and. size(draft%patches)==21 .and. draft%pattern%source_count==3)
            call prepare_pattern_draft(document,targets,request,stale,error)
            call check_error()
            call publish_pattern_draft(document,draft,added,error)
            call check_error()
            call check('Whole-circle mixed-source publication', &
                size(added)==21 .and. document%patches%patch_count(kind)==volumes+14 .and. &
                count_multipatches(document%multipatches)==assemblies+14)
            do i=assemblies+1,assemblies+14,2
                call check('Pattern shares member geometry', &
                    .not.any(document%multipatches%groups(i)%definition%members/=document%multipatches%groups(i+1)%definition%members))
            end do
            call publish_pattern_draft(document,stale,added,error,issue)
            call check('Reject a stale pattern preview', issue%get_code()==2021.and.issue%get_category()=='workspace')
            call undo_document_edit(document,undone)
            call check('Mixed pattern Undo', &
                document_undo_stamp(document)==before .and. count_multipatches(document%multipatches)==assemblies .and. &
                document%patches%patch_count(line_rank)==line_id .and. document%patches%patch_count(kind)==volumes)
            stale%pattern%document_revision=stale%pattern%document_revision+1
            call publish_pattern_draft(document,stale,added,error,issue)
            call check('A matching Undo stamp cannot authorize a different document', &
                issue%get_code()==2021.and.document_undo_stamp(document)==before)
            call check('Mixed pattern Redo', redo_document_edit(document))
            call check('Mixed pattern redo restores the source objects', &
                document%patches%patch_count(line_rank)==line_id+7 .and. &
                count_multipatches(document%multipatches)==assemblies+14)
            call undo_document_edit(document,undone)
            targets(5)=selection_target_t(selection_patch,volumes+1,kind)
            call pattern_geometry(document,targets,request,added,error)
            call check('Missing sources prevent partial publication', &
                len(error)>0 .and. document_undo_stamp(document)==before)
            call undo_document_edit(document,undone)
        end subroutine

        subroutine check_assistant_changes()
            type(result_history) :: links
            integer :: token
            type(studio_t) :: studio
            type(studio_tool_effect) :: effect
            type(QJsonDocument) :: json
            type(QJsonObject) :: args,result
            character(:),allocatable :: original

            call initialize_state(studio)
            studio%home_active=.false.
            call open_project_document(studio%document,path,error)
            call check_error()
            call set_document_project_directory(studio%document,output_dir)
            call check('Resolve an exported project',checked_export_path(studio,'assemblies.fcad')==path)
            call check('Reject export links outside the project',len(checked_export_path(studio,'../assemblies.fcad'))==0)
            call check('Reject missing exports',len(checked_export_path(studio,'missing.vtk'))==0)
            json=QJsonDocument_fromJson('{"steps":[{"op":"rotate","axis":"X","value":90},{"op":"move","axis":"Z","value":5,"unit":"mm"}]}')
            args=json%object()
            call review_studio_change(studio,'transform_scene',args,'',effect)
            call check('Review ordered transforms with units', &
                index(effect%summary,'Rotate X 90°')>0.and.index(effect%summary,'Move Z 5 mm')>index(effect%summary,'Rotate X 90°'))
            call check('Scene review identifies both volumes',size(effect%targets,2)==2.and.all(effect%targets(1,:)==3))
            call args%delete()
            call json%delete()

            original=single_patch_name(3,left,studio%document%patches)
            args=QJsonObject()
            call args%insert('kind','volume')
            call args%insert('id',left)
            call args%insert('name','Left block')
            call review_studio_change(studio,'rename_patch',args,'',effect)
            call check('Review rename before editing',index(effect%summary,original//' → Left block')>0.and..not.effect%undoable)
            call rename_single_patch(3,left,'Left block',error,studio%document%patches)
            call check_error()
            result=QJsonObject()
            call result%insert('ok',.true.)
            effect=studio_tool_result_effect(studio,'rename_patch',args,result,.true.)
            call check('Rename result points to the edited volume', &
                effect%id==left.and.effect%rank==3.and.index(effect%summary,'Left block')>0)
            call check('Only the committed edit can be undone', &
                effect%undoable.and.effect%stamp==document_undo_stamp(studio%document))
            call links%append(tool_link('rename_patch',effect))
            token=links%undo_token(studio)
            call check('The latest edit has a live result and one Undo action',token==1.and.links%items(1)%current(studio))
            call undo_document_edit(studio%document,undone)
            token=links%undo_token(studio)
            call check('Earlier result actions cannot undo a different edit',token==0.and..not.links%items(1)%current(studio))
            call check('Undo invalidates the result stamp',undone%changed.and.effect%stamp/=document_undo_stamp(studio%document))
            call result%insert('ok',.false.)
            call result%insert('path','assemblies.fcad')
            effect=studio_tool_result_effect(studio,'export_file',args,result,.false.)
            call check('No file link on a failed export',len(effect%path)==0.and..not.effect%undoable)
            call args%delete()
            call result%delete()
        end subroutine check_assistant_changes

        subroutine check_assistant_assembly_inspection()
            type(studio_t),target :: studio
            type(QJsonObject) :: args,result,row
            type(QJsonArray) :: page
            character(:),allocatable :: revision,ticket
            type(multipatch_draft) :: reviewed
            type(studio_tool_effect) :: effect
            integer :: reviewed_id

            call initialize_state(studio)
            studio%home_active=.false.
            call open_project_document(studio%document,path,error)
            call check_error()
            result=QJsonObject()
            call inspect_scene(studio,result,1,1,'assemblies')
            page=result%arrayValue('assemblies')
            row=page%objectAt(0)
            call check('Assembly-only page', &
                .not.result%contains('objects') .and. .not.result%contains('meshes') .and. .not.result%boolValue('has_more'))
            call check('Assembly page offset', &
                result%intValue('assembly_count')==2 .and. page%size()==1 .and. row%intValue('id')==second)
            call row%delete()
            call page%delete()
            call result%delete()
            args=QJsonObject()
            call args%insert('id',first)
            result=QJsonObject()
            call inspect_assembly(studio,args,result,error)
            call check_error()
            call check('Assembly summary', &
                result%intValue('join_count')==1 .and. .not.result%contains('joins') .and. &
                .not.result%contains('controls'))
            call result%delete()
            call args%insert('member_offset',1)
            call args%insert('member_limit',1)
            call execute_operation(studio,'inspect_assembly',args,result)
            row=result%objectValue('assembly')
            page=row%arrayValue('members')
            call check('One assembly member page preserves patch IDs without joining or sampling the geometry', &
                result%boolValue('ok').and.page%size()==1.and.page%intAt(0)==right.and.result%intValue('next_member_offset')==2.and. &
                .not.result%boolValue('members_have_more').and..not.result%contains('joins').and..not.result%contains('controls'))
            call page%delete()
            call row%delete()
            call result%delete()
            call args%remove('member_offset')
            call args%remove('member_limit')
            result=QJsonObject()
            call args%insert('detail','joins')
            call inspect_assembly(studio,args,result,error)
            call check_error()
            page=result%arrayValue('joins')
            row=page%objectAt(0)
            call check('Exact assembly join', &
                page%size()==1 .and. row%intValue('patch_a')==left .and. row%intValue('patch_b')==right)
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
            call result%insert('ok',.true.)
            effect=studio_tool_result_effect(studio,'preview_interfaces',args,result,.false.)
            call check('Interface result links both sides',size(effect%targets,2)==2.and.all(effect%targets(1,:)==3).and. &
                any(effect%targets(2,:)==left).and.any(effect%targets(2,:)==right).and..not.effect%undoable)
            call check('Interface plan revision', &
                len(ticket)>0 .and. ticket/=revision .and. interface_preview_revision(studio)==revision)
            call check('Reviewed join count', result%boolValue('can_apply') .and. result%intValue('proposed_join_count')==1)
            page=result%arrayValue('items')
            row=page%objectAt(0)
            call check('Saved join preview', &
                page%size()==1 .and. row%stringValue('status')=='matched' .and. row%intValue('saved_join_index')==1)
            call row%delete()
            call page%delete()
            call result%delete()
            result=QJsonObject()
            call args%insert('filter','issues')
            call preview_interfaces(studio,args,result,error)
            call check_error()
            call check('Filtered cached interface report', &
                result%intValue('total')==0 .and. result%stringValue('preview_revision')==ticket)
            call result%delete()
            result=QJsonObject()
            call args%delete()
            args=QJsonObject()
            call args%insert('preview_revision',ticket)
            call args%insert('name','Reviewed')
            call reviewed_assembly(studio,args,reviewed_id,reviewed,error)
            call check_error()
            call check('Complete reviewed definition', reviewed_id==first .and. size(reviewed%joins)==1)
            page=QJsonArray()
            call args%insert('joins',page)
            call page%delete()
            call assemble_patches(studio,args,result,error)
            call check('Reject an incomplete plan', &
                index(error,'differ from the reviewed plan')>0 .and. interface_preview_revision(studio)==revision)
            call args%insert('preview_revision','stale')
            call assemble_patches(studio,args,result,error)
            call check('Stale assembly preview', &
                index(error,'changed after the interface preview')>0 .and. interface_preview_revision(studio)==revision)
            call result%delete()
            call args%delete()
        end subroutine check_assistant_assembly_inspection

        subroutine check_assistant_mesh_preview()
            type(studio_t),target :: studio
            type(QJsonDocument) :: json
            type(QJsonObject) :: args,result,row
            type(QJsonArray) :: page
            character(:),allocatable :: revision,ticket,summary
            type(debug) :: issue
            type(mesh_source_t) :: target
            type(mesh_publication_t) :: built
            type(document_undo_result_t) :: undo
            integer :: counts(3,2)
            call initialize_state(studio)
            call open_project_document(studio%document,path,error)
            call check_error()
            revision=interface_preview_revision(studio)
            json=QJsonDocument_fromJson('{"target":{"kind":"assembly","id":'//integer_text(first)//'},"conforming":true,'// &
                '"patch_cells":[{"patch_id":'//integer_text(right)//',"cells":[2,5,3]},{"patch_id":'//integer_text(left)//',"cells":[2,2,3]}]}')
            args=json%object()
            result=QJsonObject()
            call preview_mesh(studio,args,result,error)
            call check_error()
            call check('Conflicting exact mesh preview', &
                .not.result%boolValue('can_apply') .and. result%intValue('total_cells')==42)
            row=result%objectValue('diagnostic')
            call check('A blocked mesh retains the core reason and corrective action', &
                row%intValue('code')==1502.and.row%stringValue('category')=='mesh'.and. &
                row%stringValue('location')=='resolve_mesh_cells'.and.row%stringValue('severity')=='error'.and. &
                len(row%stringValue('message'))>0.and.len(row%stringValue('suggestion'))>0)
            call row%delete()
            page=result%arrayValue('conflicts')
            row=page%objectAt(0)
            call check('Preview maps the interface counts', &
                page%size()==1 .and. row%intValue('patch_a')==left .and. row%stringValue('axis_b')=='V' .and. &
                row%intValue('synchronized')==5)
            call row%delete()
            call page%delete()
            ticket=result%stringValue('preview_revision')
            call result%delete()
            call mesh_approval_summary(studio,args,summary,error,issue)
            call check('Approval preserves a face count mismatch',issue%get_code()==1502.and.len(error)>0)
            result=QJsonObject()
            call mesh_selection(studio,args,result,error)
            row=result%objectValue('diagnostic')
            call check('Mesh execution preserves a rejected approval without edits', &
                row%intValue('code')==1502.and.len(error)>0.and.interface_preview_revision(studio)==revision)
            call row%delete()
            call result%delete()
            call args%insert('synchronize',.true.)
            call args%insert('preview_revision',ticket)
            call mesh_approval_summary(studio,args,summary,error)
            call check('Changed sizing needs a fresh preview', index(error,'changed after the mesh preview')/=0)
            call args%delete()
            args=json%object()
            call args%insert('synchronize',.true.)
            result=QJsonObject()
            call preview_mesh(studio,args,result,error)
            call check_error()
            call check('Synchronized mesh preview', &
                result%boolValue('can_apply') .and. result%intValue('total_cells')==60 .and. &
                result%intValue('patches_to_synchronize')==1.and.result%intValue('requested_total_cells')==42)
            call args%insert('preview_revision',result%stringValue('preview_revision'))
            call mesh_approval_summary(studio,args,summary,error)
            call check_error()
            call check('Read-only mesh approval', &
                index(summary,'60 hexes')>0 .and. interface_preview_revision(studio)==revision)
            call result%delete()
            call args%delete()
            call json%delete()
            json=QJsonDocument_fromJson('{"target":{"kind":"assembly","id":'//integer_text(first)//'},"cells":[50000,50000,50000]}')
            args=json%object()
            result=QJsonObject()
            call preview_mesh(studio,args,result,error)
            row=result%objectValue('diagnostic')
            call check('Oversized mesh preview returns the core index limit without sampling', &
                row%intValue('code')==1501.and.len(error)>0.and.interface_preview_revision(studio)==revision)
            call row%delete()
            call result%delete()
            call args%delete()
            call json%delete()

            target=read_document_mesh_source(studio%document,3,0,first,0)
            counts=reshape([2,2,3,2,5,3],[3,2])
            call generate_document_mesh(studio%document,target,[2,2,3],.true.,0,built,error,counts, &
                synchronize=.false.,diagnostic=issue)
            call check('Rejected sizing leaves the assembly and history intact', &
                issue%get_code()==1502.and.error==issue%get_message().and.document_mesh_count(studio%document)==0.and. &
                interface_preview_revision(studio)==revision)
            call generate_document_mesh(studio%document,target,[2,2,3],.true.,0,built,error,counts, &
                synchronize=.true.,diagnostic=issue)
            call check_error()
            associate(mesh=>studio%document%meshes(built%id))
                call check('The selected counts stitch a single shared face and clear the previous diagnostic', &
                    issue%ok.and.built%cells==60.and.mesh%synchronize.and.size(mesh%connected_points)==3*120.and. &
                    size(mesh%connected_cells)==8*60.and.all(mesh%parts(1)%samples==[3,6,4]))
            end associate
            studio%home_active=.false.
            args=QJsonObject()
            call args%insert('scope','mesh_parts')
            call args%insert('mesh_id',built%id)
            call args%insert('limit',1)
            call execute_operation(studio,'inspect',args,result)
            row=result%objectValue('mesh')
            page=row%arrayValue('patch_cells')
            call check('Inspect one mesh part without changing selection', &
                result%boolValue('ok').and.result%boolValue('has_more').and.page%size()==1.and. &
                result%intValue('next_offset')==1.and.row%intValue('patch_cell_count')==2.and.studio%selected_mesh==0)
            call page%delete()
            call row%delete()
            call args%delete()
            call result%delete()
            call undo_document_edit(studio%document,undo)
            call check('One Undo restores the unmeshed assembly',undo%changed.and.document_mesh_count(studio%document)==0)
        end subroutine

        subroutine check_profile_construction_previews()
            type(studio_t),target :: state
            character(*),parameter :: profile='{"op":"nurbs","name":"Section","degrees":[1],"knots":[[0,0,1,1]],"points":[[1,0,0],[2,0,0]]}'
            character(*),parameter :: rail='{"op":"nurbs","name":"Rail","degrees":[2],"knots":[[0,0,0,1,1,1]],'// &
                '"points":[[1,0,0],[1,0,1],[0,0,1]],"weights":[1,0.7071067811865475,1]}'
            character(*),parameter :: middle='{"op":"nurbs","name":"Middle","degrees":[1],"knots":[[0,0,1,1]],"points":[[1,0,3],[2,0,3]]}'
            character(*),parameter :: last='{"op":"nurbs","name":"Last","degrees":[1],"knots":[[0,0,1,1]],"points":[[1,0,6],[2,0,6]]}'
            call initialize_state(state)
            call build_ui(state,empty_document=.true.)
            call new_studio_project(state,output_dir)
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
            call verify_construction_retry(state,profile)
            call verify_boundary_previews(state)
            call verify_pattern_previews(state)
            call verify_assistant_lattice_frames(state,path)
            call state%window%delete()
        end subroutine

        subroutine verify_pattern_previews(state)
            type(studio_t),intent(inout),target :: state
            type(QJsonObject) :: cause
            integer :: mode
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

            do mode=1,2
                json=QJsonDocument_fromJson('{"op":"circular","copies":3,"axis":"Y","angle":-120,"preview":'// &
                    merge('true ','false',mode==1)//','//targets//'}')
                args=json%object()
                call execute_operation(state,'pattern_selection',args,result)
                cause=result%objectValue('diagnostic')
                call check('Assistant returns the failing circular copy for '//merge('preview','commit ',mode==1), &
                    .not.result%boolValue('ok').and.result%intValue('copy_index')==3.and.cause%intValue('code')==1291.and. &
                    cause%stringValue('location')=='pattern_placement'.and.cause%stringValue('category')=='construction'.and. &
                    cause%stringValue('severity')=='error'.and.index(cause%stringValue('suggestion'),'full circle')>0.and. &
                    index(cause%stringValue('message'),'coincides')>0.and.document_undo_stamp(state%document)==before.and. &
                    .not.allocated(state%construction))
                call cause%delete()
                call args%delete()
                call json%delete()
                call result%delete()
            end do
            call check_pattern_request(state,'{"op":"linear","copies":1,"direction":[0,0,0],"distance":1,'//targets//'}',result)
            cause=result%objectValue('diagnostic')
            call check('Assistant uses core for a zero direction with a signed distance', &
                cause%intValue('code')==1287.and.result%intValue('copy_index')==1.and.document_undo_stamp(state%document)==before)
            call cause%delete()
            call result%delete()

            call state%selection%clear()
            call state%selection%change(selection_target_t(selection_patch,active_patch_id(1,state%document%patches),1),selection_add)
            call check_pattern_request(state,'{"op":"circular","copies":2,"spacing":"full","preview":true,"references":['//line//']}',result)
            call check('Selected axis is excluded from copies', &
                len(error)>0 .and. document_undo_stamp(state%document)==before)
            call result%delete()
            call state%selection%change(selection_target_t(selection_patch,active_patch_id(3,state%document%patches),3),selection_add)
            call check_pattern_request(state,'{"op":"circular","copies":2,"spacing":"full","preview":true,"references":['//line//']}',result)
            call check_error()
            call check('Selected reference stays separate from the source', &
                result%intValue('source_count')==1 .and. result%intValue('created_object_count')==2)
            call result%delete()
            call check_pattern_request(state,'{"op":"mirror","preview":true,"targets":['//box//'],"references":['// &
                box(:len(box)-1)//',"feature":"face","index":1}]}',result)
            call check_error()
            call check('Explicit source and face datum', &
                result%intValue('source_count')==1 .and. result%intValue('created_object_count')==1)
            call result%delete()
            call check_pattern_request(state,'{"op":"linear","copies":2,"spacing":"extent","distance":2,"unit":"cm","preview":true,'// &
                '"references":['//line//'],'//targets//'}',result)
            call check_error()
            values=result%arrayValue('step')
            vector=values%toDoubles()
            call values%delete()
            call check('Linear pattern reports its step', size(vector)==3)
            call check('Linear reference, units or extent', &
                maxval(abs(vector-[sqrt(50.0_rk),sqrt(50.0_rk),0.0_rk]))<=1.0e-10_rk)
            stale=result%stringValue('preview_revision')
            call result%delete()

            call check_pattern_request(state,'{"op":"mirror","plane":"YZ","preview":true,"frame":{"origin":[2,3,4],'// &
                '"x_direction":[1,1,0],"z_direction":[0,0,1]},'//targets//'}',result)
            call check_error()
            values=result%arrayValue('direction')
            vector=values%toDoubles()
            call values%delete()
            call check('Mirror preview returns its normal', size(vector)==3)
            call check('Tilted frame mirror normal', maxval(abs(vector-[1,1,0]/sqrt(2.0_rk)))<=1.0e-10_rk)
            call result%delete()
            call check_pattern_request(state,'{"op":"circular","copies":3,"spacing":"full","reverse":true,"preview":true,'// &
                '"references":['//line//'],'//targets//'}',result)
            call check_error()
            call check('Circular preview counts', &
                result%intValue('instance_count')==4 .and. result%intValue('created_object_count')==6)
            call check('Full ring preserves winding and skips the endpoint', &
                abs(result%doubleValue('angle')+90.0_rk)<=1.0e-12_rk)
            call check('Pattern preview preserves Undo history', document_undo_stamp(state%document)==before)
            ticket=result%stringValue('preview_revision')
            args=QJsonObject()
            call args%insert('preview_revision',stale)
            call build_model(state,args,result,error)
            call check('Reject a superseded pattern ticket', &
                len(error)>0 .and. document_undo_stamp(state%document)==before)
            call args%insert('preview_revision',ticket)
            call build_model(state,args,result,error)
            call check_error()
            values=result%arrayValue('created_objects')
            call check('Pattern reports the created objects and their types', values%size()==6)
            call values%delete()
            call check('Pattern preserves its source', &
                .not.any([single_patch_count(1,state%document%patches),single_patch_count(3,state%document%patches)]/=prior+3))
            call undo_document_edit(state%document,undone)
            call check('Pattern must undo in one step', undone%changed .and. document_undo_stamp(state%document)==before)
            call check('Undo removes all copies', &
                .not.any([single_patch_count(1,state%document%patches),single_patch_count(3,state%document%patches)]/=prior))
            call args%delete()
            call result%delete()

            call check_pattern_request(state,'{"op":"linear","axis":"Z","distance":1,"copies":1,"preview":true,'//targets//'}',result)
            call check_error()
            ticket=result%stringValue('preview_revision')
            call result%delete()
            call check_pattern_request(state,'{"op":"linear","axis":"Z","distance":2,"copies":1,'//targets//'}',result)
            call check('Direct edits respect a pending pattern', &
                len(error)>0 .and. document_undo_stamp(state%document)==before)
            call result%delete()
            frames=state%document%frames
            call make_coordinate_frame([4.0_rk,5.0_rk,6.0_rk],[0.0_rk,1.0_rk,0.0_rk],[1.0_rk,0.0_rk,0.0_rk],placement,valid)
            call check('Test working frame', valid)
            call check('Append pattern frame', frames%append('Pattern frame',placement))
            call check('Change pattern working frame', commit_working_frames(state%document,frames,'Set pattern frame'))
            before=document_undo_stamp(state%document)
            args=QJsonObject()
            result=QJsonObject()
            call args%insert('preview_revision',ticket)
            call build_model(state,args,result,error)
            cause=result%objectValue('diagnostic')
            call check('Document edits invalidate pattern tickets', &
                cause%intValue('code')==2021.and.len(error)>0.and.document_undo_stamp(state%document)==before)
            call cause%delete()
            call args%delete()
            call result%delete()

            call check_pattern_request(state,'{"op":"linear","axis":"Z","distance":2,"copies":1,"preview":true,'//targets//'}',result)
            call check_error()
            values=result%arrayValue('step')
            vector=values%toDoubles()
            call values%delete()
            call check('Report the world step', size(vector)==3)
            call check('Implicit placement must use World', .not.any(vector/=[0,0,2]))
            call result%delete()
            call check_pattern_request(state,'{"op":"linear","axis":"Z","working_frame":true,"distance":2,"copies":1,"preview":true,'// &
                targets//'}',result)
            call check_error()
            values=result%arrayValue('step')
            vector=values%toDoubles()
            call values%delete()
            call check('Report the local step', size(vector)==3)
            call check('Use the working frame axis', .not.any(vector/=[2,0,0]))
            call result%delete()
        end subroutine verify_pattern_previews

        subroutine check_pattern_request(state,request,result)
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
            use forcad, only: chamfer_corners_checked
            type(nurbs_curve) :: profile,failed
            integer :: i
            integer(int64) :: revision
            character(:),allocatable :: tool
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
            call check('Corner inspection includes each spatial turn', &
                array%size()==1 .and. result%intValue('corner_count')==2)
            call check('Page reports the correct corner index', &
                array%intAt(0)==3 .and. .not.result%boolValue('has_more'))
            call array%delete()
            call args%delete()
            call result%delete()
            call json%delete()
            revision=state%document%patches%patch_revision(1,source)
            call profile%set([0,0,1,2,3,3]*1.0_rk,reshape([0,4,4,4,0,0,4,4,0,0,0,4],[4,3])*1.0_rk,degree=1)
            call chamfer_corners_checked(profile,[2,3],2.0_rk,failed,distance_out=2.5_rk)
            do i=1,2
                if(i==1)then
                    tool='construct'
                    request='{"op":"chamfer","name":"Overrun","kind":"curve","profiles":['//integer_text(source)// &
                        '],"corners":[2,3],"size":2,"second_distance":2.5}'
                else
                    tool='preview_model'
                    request='{"steps":['//polyline//',{"op":"chamfer","name":"Overrun","source":1,'// &
                        '"corners":[2,3],"size":2,"second_distance":2.5}],"outputs":[2]}'
                end if
                json=QJsonDocument_fromJson(request)
                args=json%object()
                call execute_operation(state,tool,args,result)
                row=result%objectValue('diagnostic')
                call check(tool//' preserves the shared corner failure without changing the source', &
                    .not.result%boolValue('ok').and.document_undo_stamp(state%document)==before.and. &
                    state%document%patches%patch_revision(1,source)==revision.and.row%intValue('code')==failed%err%get_code().and. &
                    row%stringValue('severity')=='error'.and.row%stringValue('category')==failed%err%get_category().and. &
                    row%stringValue('location')==failed%err%get_location().and.row%stringValue('message')==failed%err%get_message().and. &
                    row%stringValue('suggestion')==failed%err%get_suggestion())
                call row%delete()
                call args%delete()
                call result%delete()
                call json%delete()
            end do
            request='{"op":"chamfer","name":"Bevels","kind":"curve","profiles":['//integer_text(source)// &
                '],"corners":[2,3],"size":0.5,"second_distance":1,"preview":true}'
            json=QJsonDocument_fromJson(request)
            args=json%object()
            result=QJsonObject()
            call construct_existing(state,args,result,error)
            call check_error()
            call check('Corner preview preserves the source', document_undo_stamp(state%document)==before)
            array=result%arrayValue('corner_trims')
            call check('Preview must report both corner trims', array%size()==2)
            row=array%objectAt(0)
            position=row%arrayValue('outgoing')
            coords=position%toDoubles()
            call check('Preview identifies the corner and outgoing trim in XYZ',row%intValue('corner')==2.and.size(coords)==3)
            call check('Preview computes the outgoing setback', maxval(abs(coords-[4.0_rk,1.0_rk,0.0_rk]))<=1.0e-10_rk)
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
            call check('Reject a stale corner preview', &
                index(error,'changed')>0 .and. single_patch_count(1,state%document%patches)==prior)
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
            array=result%arrayValue('corner_trims')
            row=array%objectAt(1)
            call check('Commit keeps the second trim tied to its source control',array%size()==2.and.row%intValue('corner')==3)
            call row%delete()
            call array%delete()
            call check('Multiple corners must create one curve', single_patch_count(1,state%document%patches)==prior+1)
            call undo_document_edit(state%document,undone)
            call check('Multiple corners must undo together', &
                undone%changed .and. document_undo_stamp(state%document)==before)
            call args%delete()
            call result%delete()

            request=batch_fill(:index(batch_fill,'"anchor":2')-1)//'"auto_arrange":false}],"outputs":[8]}'
            json=QJsonDocument_fromJson(request)
            args=json%object()
            call execute_operation(state,'preview_model',args,result)
            row=result%objectValue('diagnostic')
            call check('The Assistant reports an incompatible ordered face without publishing the plan', &
                .not.result%boolValue('ok').and.row%intValue('code')==1280.and.row%stringValue('location')=='fill_boundary'.and. &
                document_undo_stamp(state%document)==before)
            call row%delete()
            call args%delete()
            call result%delete()
            call json%delete()
            json=QJsonDocument_fromJson(batch_fill)
            args=json%object()
            result=QJsonObject()
            prior=single_patch_count(3,state%document%patches)
            call preview_model(state,args,result,error)
            call check_error()
            array=result%arrayValue('boundary_sides')
            call check('Volume fill preview must identify all six sides', array%size()==6)
            row=array%objectAt(0)
            call check('Volume fill keeps the requested anchor', &
                row%stringValue('side')=='u_min' .and. row%intValue('input')==2)
            position=row%arrayValue('axes')
            call check('Volume fill preview must report both oriented axes', position%size()==2)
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
            array=result%arrayValue('boundary_sides')
            call check('Applying the staged volume preserves all six oriented sides',array%size()==6)
            call array%delete()
            call check('Batch fill must publish only its requested volume', &
                single_patch_count(3,state%document%patches)==prior+1)
            call undo_document_edit(state%document,undone)
            call check('Batch fill must undo in one step', undone%changed .and. document_undo_stamp(state%document)==before)
            call args%delete()
            call result%delete()
        end subroutine

        subroutine verify_construction_retry(state,profile)
            use forcad, only: extrude
            type(studio_t),intent(inout),target :: state
            character(*),intent(in) :: profile
            type(nurbs_curve) :: edge
            type(nurbs_surface) :: failed
            type(QJsonDocument) :: json
            type(QJsonObject) :: args,result,reported
            integer :: id,rank,prior,i
            integer(int64) :: stamp,source_revision
            character(:),allocatable :: request,tool
            real(rk),parameter :: zero(3)=0,endpoint(3)=[2,0,0]
            logical :: ok

            call construct_studio_primitive(line_shape,'Source',zero,endpoint,rank,id,error,catalog=state%document%patches)
            call check_error()
            call edge%set(Xc=reshape([0.0_rk,2.0_rk,0.0_rk,0.0_rk,0.0_rk,0.0_rk],[2,3]))
            failed=extrude(edge,zero)
            stamp=document_undo_stamp(state%document)
            source_revision=state%document%patches%patch_revision(1,id)
            prior=single_patch_count(2,state%document%patches)
            do i=1,3
                if(i==1)then
                    tool='preview_model'
                    request='{"steps":['//profile//',{"op":"extrude","name":"Wall","source":1,"values":[0,0,0]}]}'
                else
                    tool='construct'
                    request='{"op":"extrude","kind":"curve","profiles":['//integer_text(id)// &
                        '],"name":"Wall","vector":[0,0,'//merge('0','5',i==2)//']}'
                end if
                json=QJsonDocument_fromJson(request)
                args=json%object()
                call execute_operation(state,tool,args,result)
                ok=state%document%patches%patch_revision(1,id)==source_revision
                if(i<3)then
                    reported=result%objectValue('diagnostic')
                    call check(tool//' preserves all six extrusion fields and leaves the source untouched', &
                        ok.and..not.result%boolValue('ok').and.document_undo_stamp(state%document)==stamp.and. &
                        reported%intValue('code')==failed%err%get_code().and.reported%stringValue('severity')=='error'.and. &
                        reported%stringValue('category')==failed%err%get_category().and. &
                        reported%stringValue('location')==failed%err%get_location().and. &
                        reported%stringValue('message')==failed%err%get_message().and. &
                        reported%stringValue('suggestion')==failed%err%get_suggestion())
                    call reported%delete()
                else
                    ok=ok.and.result%boolValue('ok').and..not.result%contains('diagnostic').and. &
                        single_patch_count(2,state%document%patches)==prior+1
                    call undo_document_edit(state%document,undone)
                    call check('Retrying the extrusion publishes one surface in one Undo',ok.and.undone%changed.and. &
                        document_undo_stamp(state%document)==stamp.and.single_patch_count(2,state%document%patches)==prior)
                end if
                call result%delete()
                call args%delete()
                call json%delete()
            end do
            call undo_document_edit(state%document,undone)
        end subroutine

        subroutine verify_profile_preview(state,request,station,expected,guides,rejection)
            character(*),intent(in) :: request
            real(rk),intent(in) :: station,expected(3)
            integer,intent(in) :: guides
            character(*),optional,intent(in) :: rejection
            type(studio_t),intent(inout),target :: state
            type(QJsonDocument) :: json
            type(QJsonObject) :: args,result,cause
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
            call check('Profile preview preserves the Undo history', document_undo_stamp(state%document)==before)
            if(present(rejection))then
                cause=result%objectValue('diagnostic')
                call check('Construction diagnoses '//rejection,index(error,rejection)>0.and. &
                    cause%intValue('code')==merge(1216,1233,rejection=='parallel').and. &
                    index(cause%stringValue('message'),rejection)>0.and.len(cause%stringValue('suggestion'))>0)
                call cause%delete()
            else
                call check_error()
                call check('Valid profile construction must be applicable', result%boolValue('can_apply'))
                associate(d=>state%construction)
                    xyz=evaluate_patch(d%patches(1)%geometry,[1.0_rk,station,0.0_rk],[0,0,0])
                    call check('Profile coordinates match the construction', maxval(abs(xyz-expected))<=1.0e-9_rk)
                    if(guides>0)then
                        if(.not.allocated(d%outlines(1)%sections))error stop 'Missing section guides'
                        call check('Section guide count matches the request', size(d%outlines(1)%sections,3)==guides)
                        i=merge(guides,2,d%outlines(1)%sweep)
                        call check('Section guide lies at the requested station', &
                            maxval(abs(d%outlines(1)%sections(:,9,i)-expected))<=1.0e-9_rk)
                    end if
                end associate
                if(guides>0)then
                    call check('Render the section view', &
                        save_viewport_image(state,output_dir//'section-preview.png',640))
                end if
                revision=result%stringValue('preview_revision')
                call args%delete()
                args=QJsonObject()
                call args%insert('preview_revision',revision)
                call build_model(state,args,result,error)
                call check_error()
                call check('Apply must publish one constructed surface', &
                    single_patch_count(2,state%document%patches)==prior+1)
                call undo_document_edit(state%document,undone)
                call check('Construction takes one Undo', &
                    undone%changed .and. document_undo_stamp(state%document)==before)
                call check('Undo removes the constructed surface', single_patch_count(2,state%document%patches)==prior)
            end if
            call result%delete()
            call args%delete()
            call json%delete()
        end subroutine

        subroutine check_preview_arguments()
            type(QJsonArray) :: catalog
            type(QJsonObject) :: schema,object,response,cause
            type(QJsonDocument) :: json
            type(QJsonValue) :: arguments
            type(studio_t),allocatable,target :: state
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
            allocate(state)
            call initialize_state(state)
            do i=1,size(requests)
                json=QJsonDocument_fromJson(trim(requests(i)))
                object=json%object()
                arguments=QJsonValue(object)
                valid=studio_mcp_valid_arguments(arguments,schema,problem)
                call check('Preview argument validation agrees with the schema', valid.eqv.(len_trim(expected(i))==0))
                call check('Invalid arguments return a diagnostic', valid .or. index(problem,trim(expected(i)))==1)
                call check('Correct a named step reference to its numeric ID', &
                    index(requests(i),'"source":"Start"')==0 .or. index(problem,'{"source":1}')>0)
                call check('Valid preview returns no diagnostic', .not.valid .or. len(problem)==0)
                if(i==1)then
                    call execute_operation(state,'preview_model',object,response)
                    cause=response%objectValue('diagnostic')
                    call check('Malformed requests keep the argument path and never start a construction', &
                        .not.response%boolValue('ok').and.response%stringValue('error')==problem.and.cause%intValue('code')==2101.and. &
                        cause%stringValue('category')=='assistant'.and.cause%stringValue('severity')=='error'.and. &
                        .not.allocated(state%construction).and.document_undo_stamp(state%document)==0)
                    call cause%delete()
                    call response%delete()
                end if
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
                call check(tool//' diagnoses '//expected, .not.valid.and.index(problem,expected)>0)
            else
                call check(tool//' accepts valid arguments', valid)
            end if
            call schema%delete()
            call arguments%delete()
            call object%delete()
            call json%delete()
        end subroutine check_tool_arguments

        subroutine check_assistant_lattice_schema()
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
                call check('Assistant lattice tool schema', &
                    studio_mcp_valid_arguments(arguments,schema).eqv.(i<size(requests)))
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
            type(deformation_edit) :: edit
            type(single_patch_controls) :: controls
            type(debug) :: issue
            integer(int64) :: stamp
            real(rk),allocatable :: net(:,:)
            integer :: i,last
            logical :: changed

            stamp=document_undo_stamp(document)
            call begin_deformation_edit(document,kind,[left,right],first,edit,error)
            call check_error()
            call apply_deformation_edit(document,edit,changed,error)
            call check_error()
            call check('An unchanged lattice adds no Undo entry', .not.changed .and. stamp==document_undo_stamp(document))
            call check_lattice_pages(edit)
            edit%document_revision=edit%document_revision+1
            call apply_deformation_edit(document,edit,changed,error,evaluated=.true.,diagnostic=issue)
            call check('A stale deformation cannot replace geometry or invalidate its mesh', &
                issue%get_code()==2028.and..not.changed.and.stamp==document_undo_stamp(document).and.document_mesh_valid(document,1))
            edit%document_revision=document%document_revision
            net=edit%lattice%volume%get_Xc()
            net(:,3)=net(:,3)+0.25_rk*net(:,1)
            call edit%lattice%volume%modify_Xc(net)
            call preview_deformation_edit(edit,error)
            call check_error()
            call check('Lattice preview preserves the document', &
                stamp==document_undo_stamp(document) .and. document_mesh_valid(document,1))
            call apply_deformation_edit(document,edit,changed,error)
            call check_error()
            call check('Lattice must invalidate the old mesh', changed .and. .not.document_mesh_valid(document,1))
            do i=1,2
                call read_single_patch_controls(kind,controls,edit%ids(i),document%patches)
                last=edit%members(i)%last
                call check('Deformation updates the expected controls', &
                    .not.any(controls%points/=transpose(edit%mapped(edit%members(i)%first:last,:))))
            end do
            call undo_document_edit(document,undone)
            call check('All lattice members need one Undo', undone%changed .and. stamp==document_undo_stamp(document))
            call check('Undo must restore the previous mesh', document_mesh_valid(document,1))
            call check('Redo lattice', redo_document_edit(document))
            call check('Redo must invalidate the previous mesh', .not.document_mesh_valid(document,1))
            call undo_document_edit(document,undone)
            call begin_deformation_edit(document,kind,[left],0,edit,error)
            call check_error()
            net=edit%lattice%volume%get_Xc()
            net(:,1)=net(:,1)+0.5_rk
            call edit%lattice%volume%modify_Xc(net)
            call apply_deformation_edit(document,edit,changed,error)
            call check('Deformation preserves the connected seam', &
                .not.changed .and. len(error)>0 .and. stamp==document_undo_stamp(document))
        end subroutine

        subroutine check_lattice_pages(edit)
            type(QJsonDocument) :: json
            type(deformation_edit),intent(in) :: edit
            type(studio_t), target :: studio
            type(QJsonObject) :: args,result,item
            type(QJsonArray) :: page,xyz
            integer :: axis

            call initialize_state(studio)
            allocate(studio%deformation%draft,source=edit)
            studio%deformation%target='Test assembly'
            args=QJsonObject()
            call args%insert('control_limit',1)
            result=QJsonObject()
            call handle_deformation_request(studio,args,result,error,.true.)
            call check_error()
            call check('Independent control page', &
                .not.result%contains('handles') .and. result%intValue('next_control_offset')==1)
            call result%delete()
            result=QJsonObject()
            call args%insert('handle_offset',2)
            call args%insert('handle_limit',1)
            call handle_deformation_request(studio,args,result,error,.true.)
            call check_error()
            page=result%arrayValue('handles')
            item=page%objectAt(0)
            xyz=item%arrayValue('position')
            call check('Independent handle page', &
                page%size()==1 .and. item%intValue('id')==3 .and. result%intValue('next_handle_offset')==3)
            do axis=1,3
                call check('Paged handle coordinates', xyz%doubleAt(axis-1)==edit%lattice%volume%get_Xc(3,axis))
            end do
            call check('Paged handle weight', item%doubleValue('weight')==1.0_rk)
            call xyz%delete()
            call item%delete()
            call page%delete()
            call result%delete()
            call args%delete()

            json=QJsonDocument_fromJson('{"edits":[{"handle":1,"offset":[0,0,0.2]},'// &
                '{"op":"reduce","axis":"u","tolerance":0},{"handle":1,"offset":[1,0,0]}]}')
            args=json%object()
            result=QJsonObject()
            call handle_deformation_request(studio,args,result,error,.true.)
            item=result%objectValue('diagnostic')
            call check('A rejected lattice reduction stops the batch before later handle edits', &
                index(error,'edits[1]')>0.and.item%intValue('code')==1136.and.item%stringValue('severity')=='warning'.and. &
                .not.result%contains('handles').and.all(studio%deformation%draft%lattice%volume%get_Xc()==edit%lattice%volume%get_Xc()))
            call item%delete()
            call result%delete()
            call args%delete()
            call json%delete()

            json=QJsonDocument_fromJson('{"edits":[{"handle":1,"offset":[0,0,1]},{"handle":1,"row":"u","weight":0}]}')
            args=json%object()
            result=QJsonObject()
            call handle_deformation_request(studio,args,result,error,.true.)
            item=result%objectValue('diagnostic')
            call check('A failed row edit retains its core cause and reports the handle outside the record', &
                item%intValue('code')==1003.and.item%stringValue('location')=='edit_handle'.and. &
                result%intValue('edit_index')==1.and.result%intValue('handle')==1.and.result%stringValue('row')=='u'.and. &
                all(studio%deformation%draft%lattice%volume%get_Xc()==edit%lattice%volume%get_Xc()))
            call item%delete()
            call result%delete()
            call args%delete()
            call json%delete()
        end subroutine

        subroutine check_planar_deformation_source()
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
            call set_document_project_directory(model,output_dir)
            call curve%set(Xc=xy,Wc=weights,degree=2,nc=3)
            allocate(source_patches(1)%geometry,source=curve)
            call publish_native_patches(source_patches,['Planar curve'],rank,id,error,catalog=model%patches)
            call check_error()
            call begin_deformation_edit(model,rank,[id],0,edit,error)
            call check_error()
            call check('Planar embedding preserves physical coordinates', &
                .not.any(edit%original(:,1:2)/=xy) .and. .not.any(edit%original(:,3)/=0))
            before=document_undo_stamp(model)
            call apply_deformation_edit(model,edit,changed,error)
            call check_error()
            call check('Fitting a planar source adds no Undo entry', .not.changed .and. document_undo_stamp(model)==before)
            call edit%lattice%edit_handle(1,error,row=1,offset=[0.0_rk,0.0_rk,5.0_rk])
            call check_error()
            call apply_deformation_edit(model,edit,changed,error)
            call check_error()
            call check('The edited planar control net moves out of XY', changed .and. maxval(edit%mapped(:,3))>0.0_rk)
            call copy_single_patch_geometry(rank,id,stored,model%patches)
            select type(stored)
            type is(nurbs_curve)
                call check('Spatial edit preserves control data', &
                    .not.any(stored%get_Xc()/=edit%mapped) .and. .not.any(stored%get_Wc()/=weights))
                call check('Spatial edit preserves the basis', &
                    .not.any(stored%get_knot()/=curve%get_knot()) .and. stored%get_degree()==curve%get_degree())
            class default
                error stop 'Planar source lost its curve type'
            end select
            call check('Publishing preserves the original two-coordinate curve', .not.any(curve%get_Xc()/=xy))
            call undo_document_edit(model,undone)
            call check('The planar deformation needs one Undo', undone%changed .and. document_undo_stamp(model)==before)
        end subroutine

        subroutine check_deformation_ranks()
            type(debug) :: issue
            type(studio_document_t) :: model
            type(deformation_edit) :: edit
            type(multipatch_draft) :: group
            type(single_patch_controls) :: controls
            integer,parameter :: primitive(3)=[line_shape,rectangle_shape,box_shape]
            real(rk),allocatable :: handles(:,:)
            real(rk),allocatable :: before(:,:)
            integer :: rank,p,id,other,g,axis
            type(coordinate_frame) :: placement
            logical :: changed,valid

            call reset_project_document(model,.false.)
            call set_document_project_directory(model,output_dir)
            do rank=1,3
                call construct_studio_primitive(primitive(rank),'Lattice fixture',[0.0_rk,0.0_rk,0.0_rk],[2.0_rk,1.0_rk,1.0_rk], &
                    p,id,error,catalog=model%patches)
                call check_error()
                call check('Primitive has the expected rank', p==rank)
                call begin_deformation_edit(model,p,[id],0,edit,error,reshape([id,1],[2,1]))
                call check_error()
                axis=rank
                call edit_lattice_structure(edit,'domain',axis,error,-2.0_rk,upper=2.0_rk)
                call check_error()
                call edit_lattice_structure(edit,'insert',axis,error,0.25_rk)
                call check_error()
                call check('Knot insertion adds a lattice control row', edit%lattice%volume%get_nc(axis)==4)
                call edit_lattice_structure(edit,'elevate',axis,error)
                call check_error()
                call check('Elevation raises the lattice degree', edit%lattice%volume%get_degree(axis)==3)
                call edit_lattice_structure(edit,'reduce',axis,error)
                call check_error()
                call edit_lattice_structure(edit,'remove',axis,error,0.25_rk)
                call check_error()
                call check('Remove the inserted lattice knot', edit%lattice%volume%get_nc(axis)==3)
                call apply_deformation_edit(model,edit,changed,error)
                call check_error()
                call check('Editing only the fitted basis adds no Undo entry', .not.changed)
                handles=edit%lattice%volume%get_Xc()
                handles(:,3)=handles(:,3)+0.25_rk
                call edit%lattice%volume%modify_Xc(handles)
                call apply_deformation_edit(model,edit,changed,error)
                call check_error()
                call check('Edit the selected control', changed)
                call read_single_patch_controls(p,controls,id,model%patches)
                call check('Unselected controls stay fixed', .not.any(controls%points(:,2:)/=transpose(edit%original(2:,:))))
                call check('Lattice uses the local displacement', &
                    abs(controls%points(3,1)-edit%original(1,3)-0.25_rk)<=1.0e-12_rk)
                call undo_document_edit(model,undone)
                call check('Undo a single-patch deformation', undone%changed)
                call commit_single_patch_split(p,1,0.5_rk,other,error,catalog=model%patches,patch_id=id)
                call check_error()
                group%name='Joined lattice fixture '//achar(48+rank)
                group%kind=p
                group%members=[id,other]
                group%joins=[multipatch_join(patch_a=id,side_a=2,patch_b=other,side_b=1)]
                g=0
                call save_multipatch(model%multipatches,g,group,error,catalog=model%patches)
                call check_error()
                if(p==3)call attach_shared_texture(model,id,other)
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
                call check('Refinement preserves each bound control of a weighted lattice', maxval(abs(edit%mapped-before))<=1.0e-11_rk)
                call edit_lattice_structure(edit,'move',axis,error,4.0_rk,upper=8.0_rk,diagnostic=issue)
                call check('Reject moving a knot outside the domain', &
                    issue%get_code()==1110.and.error==issue%get_message().and.all(edit%lattice%volume%get_knot(axis)<=7.0_rk))
                call edit_lattice_structure(edit,'move',axis,error,4.0_rk,upper=4.5_rk,diagnostic=issue)
                call check_error()
                call check('Knot groups preserve multiplicity', issue%ok.and.count(edit%lattice%volume%get_knot(axis)==4.5_rk)==2)
                call apply_deformation_edit(model,edit,changed,error)
                call check_error()
                call check('The deformed multipatch stays valid', changed .and. model%multipatches%groups(g)%validation%valid)
                if(p==3)then
                    call texture_anchor_frame(model%scene,model%patches,model%scene%library%items(1)%anchor,placement,valid)
                    call read_single_patch_controls(p,controls,other,model%patches)
                    call check('The shared texture follows the deformed anchor before a redraw',valid.and.placement%origin(3)>0.and. &
                        all(abs(placement%origin-controls%points(:,1))<1.0e-12_rk))
                end if
                call undo_document_edit(model,undone)
                call check('Undo the multipatch deformation', undone%changed)
                group%joins(1)%continuity=1
                group%joins(1)%geometric=.true.
                group%joins(1)%reparameterization=[1.0_rk]
                call save_multipatch(model%multipatches,g,group,error,catalog=model%patches)
                call check_error()
                call check('The reference join is smooth', model%multipatches%groups(g)%validation%valid)
                call begin_deformation_edit(model,p,[id],0,edit,error)
                call check_error()
                handles=edit%lattice%volume%get_Xc()
                where(handles(:,1)==minval(handles(:,1)))handles(:,3)=handles(:,3)+0.4_rk
                call edit%lattice%volume%modify_Xc(handles)
                call apply_deformation_edit(model,edit,changed,error)
                call check('Reject broken tangent continuity', .not.changed .and. len(error)/=0)
            end do
        end subroutine

        subroutine check_independent_joins()
            use studio_mcp_interfaces, only: assembly_approval_summary
            use studio_multipatch_collection, only: commit_multipatch_patch_edits,refresh_multipatch,validate_multipatch_patch_edits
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
                call check_error()
            end do
            before=document_undo_stamp(state%document)
            fields='"kind":"volume","members":['//integer_text(ids(1))//','//integer_text(ids(2))//']'
            joins='"joins":[{"patch_a":'//integer_text(ids(1))//',"side_a":2,"patch_b":'//integer_text(ids(2))// &
                ',"side_b":1,"continuity":1}]'
            json=QJsonDocument_fromJson('{'//fields//','//joins//'}')
            args=json%object()
            result=QJsonObject()
            call preview_interfaces(state,args,result,error)
            call check_error()
            page=result%arrayValue('items')
            row=page%objectAt(0)
            reported=row%objectValue('diagnostic')
            ticket=result%stringValue('preview_revision')
            call check('A C1 mismatch reports the core cause during interface inspection', &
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
                call check('Approval and execution preserve the same seam failure '//integer_text(i), &
                    ok.and..not.result%boolValue('ok').and.reported%intValue('code')==issue%get_code().and. &
                    reported%stringValue('category')==issue%get_category().and.reported%stringValue('severity')=='error'.and. &
                    reported%stringValue('message')==issue%get_message().and.reported%stringValue('location')==issue%get_location().and. &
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
            call check_error()
            call check('A C0 retry validates both connections',issue%ok.and.state%document%multipatches%groups(id)%validation%checked_joins==2)
            json=QJsonDocument_fromJson('{"name":"Chain","preview_revision":"'//ticket//'"}')
            args=json%object()
            call assembly_approval_summary(state,args,summary,error,issue)
            call check('A changed revision takes priority over an old diagnostic',issue%ok.and.index(error,'changed')>0)
            call args%delete()
            call json%delete()

            before=document_undo_stamp(state%document)
            call copy_single_patch_geometry(rank,ids(3),candidate(1)%geometry,catalog=state%document%patches)
            select type(g=>candidate(1)%geometry)
            type is(nurbs_volume)
                call g%modify_Xc(3.1_rk,1,1)
            end select
            call commit_multipatch_patch_edits(state%document%multipatches,id,rank,ids(3:),candidate, &
                'control edit',state%document%patches,changed,error,diagnostic=issue)
            call check('A rejected member edit keeps the prior native assembly and history', &
                .not.changed.and.issue%get_code()==1429.and.index(error,'Join 2')>0.and. &
                state%document%multipatches%groups(id)%validation%valid.and.document_undo_stamp(state%document)==before)
            call copy_single_patch_geometry(rank,ids(3),candidate(1)%geometry,catalog=state%document%patches)
            select type(g=>candidate(1)%geometry)
            type is(nurbs_volume)
                call g%modify_Xc(4.1_rk,2,1)
            end select
            state%document%multipatches%groups(id)%definition%joins(1)%continuity=1
            call validate_multipatch_patch_edits(state%document%multipatches,id,rank,ids(3:),candidate, &
                state%document%patches,error,diagnostic=issue)
            call check('A changed continuity order invalidates the reuse of an unrelated seam', &
                issue%get_code()==1429.and.index(error,'Join 1')>0)
            call refresh_multipatch(state%document%multipatches,id,.false.,state%document%patches)
            call check('A new join order is checked even when the member revisions match', &
                .not.state%document%multipatches%groups(id)%validation%valid.and. &
                state%document%multipatches%groups(id)%validation%diagnostic%get_code()==1429)
            state%document%multipatches%groups(id)%definition%joins(1)%continuity=0
            call refresh_multipatch(state%document%multipatches,id,.false.,state%document%patches)
            call check('Restoring the join clears the cached failure',state%document%multipatches%groups(id)%validation%valid)
            call commit_multipatch_patch_edits(state%document%multipatches,id,rank,ids(3:),candidate, &
                'control edit',state%document%patches,changed,error,diagnostic=issue)
            call check('An exterior edit rechecks only the incident seam',changed.and.issue%ok.and. &
                state%document%multipatches%groups(id)%validation%checked_joins==1)
            call refresh_multipatch(state%document%multipatches,id,.true.,state%document%patches)
            call check('Forced revalidation checks both seams',state%document%multipatches%groups(id)%validation%valid.and. &
                state%document%multipatches%groups(id)%validation%checked_joins==2)
            call undo_document_edit(state%document,undone)
            call check('One Undo restores the previous validated chain',undone%changed.and.document_undo_stamp(state%document)==before)
            call state%window%delete()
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
            call check('Reordering joins must preserve the same connectivity', document_mesh_valid(document,1))
            assembly%joins = joins(1:1)
            call save_group(first,'Renamed')
            call check('Removing one of two joins must invalidate the welded mesh', .not.document_mesh_valid(document,1))
            call mesh_group(first)
            call check('Remeshing must use the remaining join', document_mesh_valid(document,1))
            assembly%joins = joins(2:2)
            call save_group(first,'Renamed')
            call check('Moving the welded interface must invalidate the mesh', .not.document_mesh_valid(document,1))
            call undo_document_edit(document,undone)
            call check('Undo must restore the matching single join', document_mesh_valid(document,1))
            call undo_document_edit(document,undone)
            call check('Undo remesh must restore the stale two-join mesh', .not.document_mesh_valid(document,1))
            call undo_document_edit(document,undone)
            call check('Undo join removal must restore the two-join mesh', document_mesh_valid(document,1))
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
            call generate_document_mesh(document,source,[2,2,2],.true.,0,publication,error)
            call check_error()
        end subroutine mesh_group

        subroutine check_source(model,mesh_id,id,name)
            type(studio_document_t), intent(in) :: model
            integer, intent(in) :: mesh_id,id
            character(*), intent(in) :: name
            type(mesh_source_t) :: linked

            call check('Assembly mesh retains its source', document_mesh_valid(model,mesh_id))
            linked = read_document_mesh_source(model,kind,0,0,mesh_id)
            call check('Remeshing resolves the correct assembly', linked%assembly_id==id .and. size(linked%members)==2)
            call check('Remesh source members match the assembly', .not.any(linked%members/=[left,right]))
            call check('Stored source name matches the assembly', model%meshes(mesh_id)%source_group==name)
        end subroutine check_source

        subroutine check_error()
            if (len(error)>0) error stop error
        end subroutine check_error
    end subroutine run_assembly_tests

end module test_assembly
