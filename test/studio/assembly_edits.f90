program assembly_edits
    use qt_core_classes, only: QTemporaryDir, QDir_currentPath, QDir_exists
    use studio_forcad, only: rk, box_shape
    use studio_construction, only: construct_studio_primitive
    use studio_single_patch, only: commit_single_patch_split, rename_single_patch, single_patch_name
    use studio_document, only: studio_document_t, document_has_changes, document_mesh_valid, set_document_project_directory, &
        document_mesh_freshness,mesh_current,mesh_geometry_changed,mesh_interfaces_changed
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
    call check_problem_interface_targets(document,first,left,right)
    call save_project_document(document,path,error,remember_path=.true.)
    call check_error()
    if (document_has_changes(document)) error stop 'Clean project after save'
    call check_geometry_patterns()
    call check_private_recovery()
    if(document_has_changes(document))error stop 'Undo pattern must preserve saved visibility before the first display refresh'
    call check_assistant_assembly_inspection()
    call check_assistant_mesh_preview()
    call check_canvas_mesh_plan()
    call check_fixed_grid_update()
    call check_independent_viewport_layers()
    call check_scene_control_bounds()
    call check_overlap_pick_order()
    call check_presentation_preserves_workspace()
    call check_knot_cache_idle_lookup()
    call check_navigation_mesh_budget()
    call check_project_native_nodes()
    call check_connected_extension()
    call check_live_connected_extension()
    call check_shared_partition_volume()
    call check_bow_partition_starter()
    call check_linked_construction_sources()
    call check_linked_extrusion_fixed_direction()
    call check_linked_loft_source()
    call check_canvas_profile_construction()
    call check_canvas_linked_shape_chain()
    call check_canvas_join_existing()
    call check_canvas_boundary_join()
    call check_canvas_nurbs_operations()
    call check_canvas_profile_tools()
    call check_curve_sketch_preview_parity()
    call check_linked_sections()
    call check_stale_upstream_loft()
    call check_linked_assembly_publication()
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
    call check_export_review(.true.)
    call check_assembly_export_validation()
    call check_tutorial_mesh_export()
    call check_assistant_lattice_schema()
    call check_preview_arguments()
    call check_deformation_edit()
    call check_boundary_pins()
    call check_lattice_member_evaluation()
    call check_exact_surface_grab()
    call check_curved_face_pull()
    call check_explicit_canvas_choices()
    if (.not.allocated(document%meshes(1)%connected_cells)) error stop 'Expected a conforming mesh'
    deallocate(assembly%joins)
    call save_group(first,'First')
    if (document_mesh_freshness(document,1)/=mesh_interfaces_changed)error stop 'Removed join needs an interface diagnosis'
    if (document_mesh_freshness(document,2)/=mesh_current)error stop 'Unedited assembly mesh must remain current'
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
    call check_quality_report()
    call check_picked_fill()
    call check_construction_preview()
    call check_face_pull_transaction()
    call check_canvas_box_draft()
    call check_partial_join_edit()
    call check_deformation_ranks()
    call finish_history_storage()
    call folder%delete()

contains

    subroutine check_quality_report()
        use studio_mcp_mesh, only: inspect_mesh_quality,mesh_finding_revision
        use studio_mesh_quality_scan, only: mesh_quality_page,scan_mesh_quality
        use studio_mesh_operations, only: mesh_quality_floor
        use studio_state, only: studio_t
        use qt, only: QJsonObject
        type(studio_t) :: state
        type(QJsonObject) :: args,result
        type(mesh_source_t) :: target
        type(mesh_publication_t) :: generated
        type(mesh_quality_page) :: page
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
        call scan_mesh_quality(state%document,generated%id,7,3,mesh_quality_floor,page,error)
        call check_error()
        if(page%last/=result%intValue('next_offset').or.page%used/=0)error stop 'Canvas and Assistant checks disagree'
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

    subroutine check_shared_partition_volume()
        use forcad, only: nurbs_volume, nurbs_multipatch_volume

        type(nurbs_volume) :: member
        type(nurbs_multipatch_volume) :: pair
        integer, parameter :: control(2) = [15, 13], rule(3) = [8, 8, 8]
        real(rk), parameter :: bow(2) = [1.50_rk, 1.75_rk], tolerance = 1.0e-8_rk
        real(rk) :: volume(2, 2)
        integer :: trial, side, id(2)

        do trial = 1, size(bow)
            call pair%finalize()
            do side = 1, size(id)
                call member%finalize()
                call member%set_hexahedron(L=[real(side, rk), 1.0_rk, 1.0_rk], nc=[3, 3, 3])
                if (side == 2) call member%translate_Xc([1.0_rk, 0.0_rk, 0.0_rk])
                call member%modify_Xc(X=bow(trial), num=control(side), dir=1)
                call member%modify_Wc(W=1.25_rk, num=control(side))
                if (.not.member%err%ok) error stop 'Could not build shared partition fixture'
                call pair%add_patch(member, id=id(side))
                if (.not.pair%err%ok) error stop 'Could not add shared partition patch'
            end do
            call pair%connect(id(1), 'u_max', id(2), 'u_min', continuity=0)
            if (.not.pair%err%ok.or..not.pair%is_valid()) error stop 'Shared partition join is invalid'
            do side = 1, size(id)
                member = pair%get_patch(id(side))
                call member%cmp_volume(volume(side, trial), ngauss=rule, strict=.true.)
                if (.not.member%err%ok) error stop 'Could not measure shared partition volume'
            end do
            if (abs(sum(volume(:, trial)) - 3.0_rk) > tolerance) error stop 'Partition changed exterior volume'
        end do
        if (volume(1, 2) <= volume(1, 1)) error stop 'Bowing the partition must grow the left volume'
        if (volume(2, 2) >= volume(2, 1)) error stop 'Bowing the partition must shrink the right volume'
    end subroutine check_shared_partition_volume

    subroutine check_bow_partition_starter()
        use forcad, only: nurbs_volume
        use studio_bow_partition, only: prepare_bow_partition,bow_edit_t,begin_bow_edit,validate_bow_edit,apply_bow_edit,bow_volumes
        use studio_construction_draft, only: construction_draft
        use studio_construction_transaction, only: publish_construction_draft
        use studio_edit_history, only: document_undo_stamp
        use studio_single_patch, only: copy_single_patch_geometry
        use, intrinsic :: iso_fortran_env, only: int64
        type(studio_document_t) :: project
        type(construction_draft),allocatable :: draft
        type(bow_edit_t) :: edit
        type(document_undo_result_t) :: reverted
        class(*),allocatable :: patch
        integer :: group,rank,id,members(2),side,rim,k
        integer(int64) :: before
        logical :: changed
        real(rk),parameter :: tol=1.0e-8_rk
        real(rk) :: values(2),seam_u
        real(rk),allocatable :: xyz(:)

        call reset_project_document(project,.false.)
        call prepare_bow_partition(draft,error)
        call check_error()
        if(.not.allocated(draft))error stop 'No Bow partition starter'
        if(.not.draft%ready)error stop 'Bow starter join did not validate'
        draft%stamp=document_undo_stamp(project)
        call publish_construction_draft(project,draft,group,rank,id,error)
        call check_error()
        if(group<1.or.rank/=3)error stop 'Bow starter did not publish an assembly'
        members=project%multipatches%groups(group)%definition%members
        before=document_undo_stamp(project)
        call begin_bow_edit(project,group,edit,error)
        call check_error()
        call validate_bow_edit(project,edit,0.0225_rk,error)
        call check_error()
        if(document_undo_stamp(project)/=before)error stop 'Bow preview modified the document'
        call apply_bow_edit(project,edit,0.0225_rk,changed,error)
        call check_error()
        if(.not.changed)error stop 'Bow did not publish its shared edit'
        do side=1,2
            call copy_single_patch_geometry(rank,members(side),patch,catalog=project%patches)
            if(.not.allocated(patch))error stop 'Could not read the edited Bow member'
            select type(volume=>patch)
            type is(nurbs_volume)
                seam_u=real(2-side,rk)
                xyz=volume%cmp_Xg([seam_u,0.5_rk,0.5_rk])
                if(any(abs(xyz-[1.0225_rk,0.5_rk,0.5_rk])>tol))error stop 'Wrong physical Bow wall travel'
                do rim=1,4
                    k=mod(rim,2)
                    if(rim<=2)then
                        xyz=volume%cmp_Xg([seam_u,real(k,rk),0.5_rk])
                    else
                        xyz=volume%cmp_Xg([seam_u,0.5_rk,real(k,rk)])
                    end if
                    if(abs(xyz(1)-1.0_rk)>tol)error stop 'Bow moved its fixed rim'
                end do
                xyz=volume%cmp_Xg([1.0_rk-seam_u,0.5_rk,0.5_rk])
                if(abs(xyz(1)-3.0_rk*real(side-1,rk))>tol)error stop 'Bow moved an exterior wall'
                call volume%cmp_volume(values(side),ngauss=[5,5,5],strict=.true.)
                if(.not.volume%err%ok)error stop 'Bow could not measure a partition volume'
            class default
                error stop 'Bow members are not volumes'
            end select
        end do
        if(any(abs(values-[1.01_rk,1.99_rk])>tol).or.abs(sum(values)-3.0_rk)>tol)error stop 'Wrong Bow volumes'
        if(any(abs(bow_volumes(0.0225_rk)-[values,sum(values)])>tol))error stop 'Bow overlay disagrees with measured volumes'
        call validate_bow_edit(project,edit,0.01_rk,error)
        if(len(error)==0)error stop 'Stale Bow preview was accepted'
        call undo_document_edit(project,reverted)
        if(.not.reverted%changed.or.document_undo_stamp(project)/=before)error stop 'Bow edit required more than one Undo'
    end subroutine check_bow_partition_starter

    subroutine check_linked_construction_sources()
        use forcad, only: nurbs_curve,nurbs_surface
        use studio_forcad, only: extrude_operation,affine_transform_t
        use studio_selection, only: selection_patch
        use studio_units, only: unitless
        use studio_single_patch, only: single_patch_controls,studio_native_patch,publish_native_patches, &
            read_single_patch_controls,commit_single_patch_controls,copy_single_patch_geometry, &
            single_patch_lineage,single_patch_link,commit_patch_transform,commit_scene_transforms, &
            scene_transform_step,scene_translate
        use studio_linked_construction, only: linked_recipe_t,capture_linked_recipe,stage_linked_result,linked_recipe_status, &
            publish_linked_result,linked_current,linked_changed,linked_replaced
        use studio_edit_history, only: document_undo_stamp,redo_document_edit
        use studio_construction_transaction, only: document_link_repair,stage_document_link_repair,apply_document_link_repair
        use studio_mcp_construction, only: preview_link_repair,discard_preview_click
        use studio_mcp_inspection, only: revision_text,inspect_patch
        use studio_link_report, only: studio_link_row,scan_patch_links
        use studio_single_patch, only: single_patch_revision
        use studio_state, only: studio_t
        use qt, only: QJsonObject,QJsonArray
        use, intrinsic :: iso_fortran_env, only: int64
        type(studio_t),target :: workspace
        type(studio_document_t) :: loaded
        type(QJsonObject) :: args,target,replacement,response,row
        type(QJsonArray) :: slots,replacements,link_page
        type(studio_link_row) :: link_rows(1)
        type(nurbs_curve) :: curve
        type(studio_native_patch) :: source(1),result
        type(single_patch_controls) :: controls
        type(linked_recipe_t) :: recipe,attached
        type(document_link_repair) :: repair
        type(affine_transform_t) :: transform
        type(document_undo_result_t) :: reverted
        class(*),allocatable :: native
        integer :: kind,id,rank,upper,other,output,total,used
        integer(int64) :: before,output_lineage,split_stamp
        character(:),allocatable :: linked_path,links_revision
        logical :: changed
        real(rk),allocatable :: xyz(:)

        associate(project=>workspace%document)
        call reset_project_document(project,.false.)
        call curve%set(knot=[0.0_rk,0.0_rk,1.0_rk,1.0_rk],degree=1, &
            Xc=reshape([0.0_rk,1.0_rk,0.0_rk,0.0_rk,0.0_rk,0.0_rk],[2,3]))
        allocate(source(1)%geometry,source=curve)
        call publish_native_patches(source,['Source'],kind,id,error,catalog=project%patches)
        call check_error()
        call publish_native_patches(source,['Other'],kind,other,error,catalog=project%patches)
        call check_error()
        call capture_linked_recipe(project%patches,extrude_operation,[selection_target_t(selection_patch,id,kind)], &
            recipe,error,vector=[0.0_rk,0.0_rk,1.0_rk])
        call check_error()
        before=document_undo_stamp(project)
        call stage_linked_result(project%patches,recipe,'Linked extrusion',result,rank,error)
        call check_error()
        if(rank/=2.or.document_undo_stamp(project)/=before)error stop 'Link staging did not produce only a draft'
        call publish_linked_result(project%patches,recipe,'Linked extrusion',rank,output,error)
        call check_error()
        output_lineage=single_patch_lineage(project%patches,rank,output)
        if(rank/=2.or.output_lineage<=0_int64)error stop 'Link did not publish its output'
        before=document_undo_stamp(project)
        call scan_patch_links(project,rank,output,0,link_rows,total,used)
        if(total/=1.or.used/=1)error stop 'Trace result did not find its source'
        if(.not.link_rows(1)%source.or.link_rows(1)%target%id/=id)error stop 'Trace result chose a different profile'
        call scan_patch_links(project,kind,id,0,link_rows,total,used)
        if(total/=1.or.used/=1)error stop 'Trace source did not find its dependent'
        if(link_rows(1)%source.or.link_rows(1)%target%id/=output)error stop 'Trace source chose a different result'
        workspace%home_active=.false.
        args=QJsonObject()
        response=QJsonObject()
        call args%insert('kind','curve')
        call args%insert('id',id)
        call args%insert('detail','links')
        call args%insert('limit',1)
        call inspect_patch(workspace,args,response,error)
        call check_error()
        link_page=response%arrayValue('links')
        if(link_page%size()/=1)error stop 'Assistant trace has the wrong count'
        row=link_page%objectAt(0)
        if(row%intValue('id')/=link_rows(1)%target%id.or.row%stringValue('relationship')/='dependent')then
            error stop 'Assistant and shared link trace disagree'
        end if
        links_revision=response%stringValue('links_revision')
        call row%delete()
        call link_page%delete()
        call args%delete()
        call response%delete()
        if(document_undo_stamp(project)/=before)error stop 'Link inspection changed the project'
        linked_path=folder%path()//'/linked-shapes.fcad'
        call save_project_document(project,linked_path,error)
        call check_error()
        call open_project_document(loaded,linked_path,error)
        call check_error()
        call single_patch_link(loaded%patches,rank,output,attached)
        if(linked_recipe_status(loaded%patches,attached)/=linked_current)error stop 'Reopen lost the linked recipe'
        call read_single_patch_controls(kind,controls,id,loaded%patches)
        controls%points(1,2)=2.0_rk
        call commit_single_patch_controls(kind,controls,changed,error,patch_id=id,catalog=loaded%patches)
        call check_error()
        call single_patch_link(loaded%patches,rank,output,attached)
        if(.not.changed.or.linked_recipe_status(loaded%patches,attached)/=linked_current)error stop 'Reopened link did not rebuild'
        call read_single_patch_controls(kind,controls,other,project%patches)
        controls%points(1,2)=2.0_rk
        call commit_single_patch_controls(kind,controls,changed,error,patch_id=other,catalog=project%patches)
        call check_error()
        if(.not.changed.or.linked_recipe_status(project%patches,recipe)/=linked_current)then
            error stop 'Unrelated source invalidated link'
        end if
        before=document_undo_stamp(project)

        call read_single_patch_controls(kind,controls,id,project%patches)
        controls%points(1,2)=3.0_rk
        call commit_single_patch_controls(kind,controls,changed,error,patch_id=id,catalog=project%patches)
        call check_error()
        if(.not.changed.or.linked_recipe_status(project%patches,recipe)/=linked_changed)error stop 'Link forgot its edited source'
        call single_patch_link(project%patches,rank,output,attached)
        if(linked_recipe_status(project%patches,attached)/=linked_current)error stop 'Attached link did not refresh'
        if(single_patch_lineage(project%patches,rank,output)/=output_lineage)error stop 'Rebuild changed output identity'
        call copy_single_patch_geometry(rank,output,native,catalog=project%patches)
        if(.not.allocated(native))error stop 'Linked output disappeared'
        select type(surface=>native)
        type is(nurbs_surface)
            xyz=surface%cmp_Xg([1.0_rk,1.0_rk])
            if(any(abs(xyz-[3.0_rk,0.0_rk,1.0_rk])>1.0e-8_rk))error stop 'Linked extrusion did not use the edited profile'
        class default
            error stop 'Linked extrusion did not produce a surface'
        end select
        call commit_single_patch_split(kind,1,0.5_rk,upper,error,catalog=project%patches,patch_id=id)
        call check_error()
        if(upper<1.or.linked_recipe_status(project%patches,recipe)/=linked_replaced)error stop 'Split silently rebound the link'
        call scan_patch_links(project,2,output,0,link_rows,total,used)
        if(total/=1.or.used/=1)error stop 'Trace forgot the split slot'
        if(link_rows(1)%target%id/=0.or.link_rows(1)%state/=linked_replaced)error stop 'Trace linked to a replacement by ID'
        call scan_patch_links(project,kind,id,0,link_rows,total,used)
        if(total/=0)error stop 'Split child inherited an unrelated outgoing link'
        args=QJsonObject()
        response=QJsonObject()
        call args%insert('kind','curve')
        call args%insert('id',id)
        call args%insert('detail','links')
        call args%insert('offset',1)
        call args%insert('links_revision',links_revision)
        call inspect_patch(workspace,args,response,error)
        if(len(error)==0)error stop 'Assistant accepted a link page from before the split'
        call args%delete()
        call response%delete()
        call save_project_document(project,linked_path,error)
        call check_error()
        call open_project_document(loaded,linked_path,error)
        call check_error()
        call single_patch_link(loaded%patches,2,output,attached)
        if(linked_recipe_status(loaded%patches,attached)/=linked_replaced)error stop 'Reopen quietly rebound the split source'
        call stage_linked_result(project%patches,recipe,'Linked extrusion',result,rank,error)
        if(len(error)==0.or.allocated(result%geometry))error stop 'Ambiguous link rebuilt without asking'

        split_stamp=document_undo_stamp(project)
        args=QJsonObject()
        target=QJsonObject()
        replacement=QJsonObject()
        response=QJsonObject()
        slots=QJsonArray()
        replacements=QJsonArray()
        call target%insert('kind','surface')
        call target%insert('id',output)
        call args%insert('target',target)
        call replacement%insert('kind','curve')
        call replacement%insert('id',other)
        call replacements%append(replacement)
        call args%insert('replacements',replacements)
        call slots%appendInts([1])
        call args%insert('slots',slots)
        call args%insert('revision','0')
        call preview_link_repair(workspace,args,response,error)
        if(len(error)==0.or.allocated(workspace%construction))error stop 'Relink accepted a stale result revision'
        call args%insert('revision',revision_text(single_patch_revision(2,output,project%patches)))
        call preview_link_repair(workspace,args,response,error)
        call check_error()
        if(.not.allocated(workspace%construction))error stop 'No common canvas preview for link repair'
        if(.not.response%boolValue('can_apply',.false.))error stop 'A valid source repair could not be applied'
        if(document_undo_stamp(project)/=split_stamp)error stop 'Relink preview changed project history'
        call discard_preview_click(workspace)
        if(allocated(workspace%construction))error stop 'Relink discard did not clear the preview'
        if(document_undo_stamp(project)/=split_stamp)error stop 'Relink discard changed project history'
        call args%delete()
        call target%delete()
        call replacement%delete()
        call response%delete()
        call slots%delete()
        call replacements%delete()
        call stage_document_link_repair(project,2,output,[1],[selection_target_t(selection_patch,output,2)],repair,result,error)
        if(len(error)==0)error stop 'Relink accepted the result itself as a profile'
        call stage_document_link_repair(project,2,output,[1],[selection_target_t(selection_patch,other,kind)],repair,result,error)
        call check_error()
        if(document_undo_stamp(project)/=split_stamp)error stop 'Relink preview changed project history'
        call apply_document_link_repair(project,repair,error)
        call check_error()
        if(single_patch_lineage(project%patches,2,output)/=output_lineage)error stop 'Relink changed output identity'
        call single_patch_link(project%patches,2,output,attached)
        if(attached%profiles(1)%target%id/=other)error stop 'Relink did not use explicitly chosen profile'
        call check_linked_endpoint(project,output,[2.0_rk,0.0_rk,1.0_rk])
        call undo_document_edit(project,reverted)
        if(.not.reverted%changed.or.document_undo_stamp(project)/=split_stamp)error stop 'Relink took more than one Undo'
        call single_patch_link(project%patches,2,output,attached)
        if(linked_recipe_status(project%patches,attached)/=linked_replaced)error stop 'Undo lost the stale recipe'
        changed=redo_document_edit(project,error)
        call check_error()
        if(.not.changed)error stop 'Could not redo relink'
        call check_linked_endpoint(project,output,[2.0_rk,0.0_rk,1.0_rk])
        call undo_document_edit(project,reverted)
        if(.not.reverted%changed.or.document_undo_stamp(project)/=split_stamp)error stop 'Redone relink did not undo'
        call undo_document_edit(project,reverted)
        if(.not.reverted%changed.or.linked_recipe_status(project%patches,recipe)/=linked_changed)then
            error stop 'Undo did not restore the linked source lineage'
        end if
        call undo_document_edit(project,reverted)
        if(.not.reverted%changed.or.document_undo_stamp(project)/=before)error stop 'Linked rebuild needed more than one Undo'
        call single_patch_link(project%patches,2,output,attached)
        if(linked_recipe_status(project%patches,attached)/=linked_current)error stop 'Undo did not restore the recipe'
        call copy_single_patch_geometry(2,output,native,catalog=project%patches)
        if(.not.allocated(native))error stop 'Undo lost the linked output'
        select type(surface=>native)
        type is(nurbs_surface)
            xyz=surface%cmp_Xg([1.0_rk,1.0_rk])
            if(any(abs(xyz-[1.0_rk,0.0_rk,1.0_rk])>1.0e-8_rk))error stop 'Undo did not restore the output geometry'
        class default
            error stop 'Undo restored the wrong output type'
        end select
        transform%offset=[0.0_rk,1.0_rk,0.0_rk]
        call commit_patch_transform(kind,[id],transform,changed,error,catalog=project%patches)
        call check_error()
        if(.not.changed)error stop 'Linked source move did not apply'
        call check_linked_endpoint(project,output,[1.0_rk,1.0_rk,1.0_rk])
        call undo_document_edit(project,reverted)
        if(.not.reverted%changed.or.document_undo_stamp(project)/=before)error stop 'Linked source move needed more than one Undo'
        call check_linked_endpoint(project,output,[1.0_rk,0.0_rk,1.0_rk])

        call commit_scene_transforms(reshape([kind,id],[2,1]), &
            [scene_transform_step(scene_translate,2,1.0_rk),scene_transform_step(scene_translate,2,2.0_rk)], &
            unitless,changed,error,project%patches)
        call check_error()
        if(.not.changed)error stop 'Linked sequence did not apply'
        call check_linked_endpoint(project,output,[1.0_rk,3.0_rk,1.0_rk])
        call undo_document_edit(project,reverted)
        if(.not.reverted%changed)error stop 'Linked sequence Undo failed'
        call check_linked_endpoint(project,output,[1.0_rk,1.0_rk,1.0_rk])
        call undo_document_edit(project,reverted)
        if(.not.reverted%changed.or.document_undo_stamp(project)/=before)error stop 'Linked sequence Undo lost its source'
        call check_linked_endpoint(project,output,[1.0_rk,0.0_rk,1.0_rk])
        end associate
    end subroutine check_linked_construction_sources

    subroutine check_linked_endpoint(project,output,expected)
        use forcad, only: nurbs_surface
        use studio_single_patch, only: copy_single_patch_geometry
        type(studio_document_t),intent(in) :: project
        integer,intent(in) :: output
        real(rk),intent(in) :: expected(3)
        class(*),allocatable :: native
        real(rk),allocatable :: xyz(:)
        call copy_single_patch_geometry(2,output,native,catalog=project%patches)
        if(.not.allocated(native))error stop 'Missing linked endpoint'
        select type(surface=>native)
        type is(nurbs_surface)
            xyz=surface%cmp_Xg([1.0_rk,1.0_rk])
            if(any(abs(xyz-expected)>1.0e-8_rk))error stop 'Linked endpoint did not follow transform history'
        class default
            error stop 'Wrong endpoint patch kind'
        end select
    end subroutine check_linked_endpoint

    subroutine check_canvas_mesh_plan()
        use studio_canvas_mesh_plan, only: canvas_mesh_plan_t,begin_canvas_mesh_plan,adjust_canvas_mesh_plan, &
            review_canvas_mesh_plan,canvas_mesh_plan_current,canvas_mesh_min_step,lock_canvas_mesh_interfaces
        use studio_edit_history, only: document_undo_stamp
        use, intrinsic :: iso_fortran_env, only: int64
        type(studio_document_t) :: draft_document
        type(canvas_mesh_plan_t) :: plan
        type(mesh_source_t) :: chosen
        type(mesh_publication_t) :: published
        integer(int64) :: before
        real(rk) :: initial_target

        call open_project_document(draft_document,path,error)
        call check_error()
        chosen=read_document_mesh_source(draft_document,kind,0,first,0)
        call begin_canvas_mesh_plan(draft_document,chosen,0.25_rk,plan,error)
        call check_error()
        before=document_undo_stamp(draft_document)
        initial_target=plan%target
        if(allocated(plan%cells).or..not.plan%conforming)error stop 'Mesh sizing did not start as a joined draft'
        if(size(plan%revisions)/=11.or.plan%revisions(11)/=int(assembly%joins(1)%continuity,int64))then
            error stop 'Sizing preview did not capture the complete join signature'
        end if
        call review_canvas_mesh_plan(draft_document,plan,error)
        call check_error()
        if(.not.allocated(plan%cells).or.plan%total<=0_int64)error stop 'Mesh sizing did not estimate cells'
        if(document_undo_stamp(draft_document)/=before)then
            error stop 'Sizing preview published a mesh'
        end if
        call adjust_canvas_mesh_plan(plan,canvas_mesh_min_step-100)
        if(plan%step/=canvas_mesh_min_step.or.plan%target>=initial_target.or.allocated(plan%cells))then
            error stop 'Finer sizing did not discard its previous estimate'
        end if
        call rename_single_patch(kind,left,'Changed during sizing',error,draft_document%patches)
        call check_error()
        if(canvas_mesh_plan_current(draft_document,plan))error stop 'Mesh sizing stayed current after an edit'
        call review_canvas_mesh_plan(draft_document,plan,error)
        if(len(error)==0.or.allocated(plan%cells))error stop 'Stale canvas sizing estimated a mesh'

        chosen=read_document_mesh_source(draft_document,kind,0,first,0)
        call generate_document_mesh(draft_document,chosen,[2,2,2],.true.,0,.false.,published,error)
        call check_error()
        chosen=read_document_mesh_source(draft_document,0,0,0,published%id)
        call begin_canvas_mesh_plan(draft_document,chosen,0.125_rk,plan,error)
        call check_error()
        call lock_canvas_mesh_interfaces(plan)
        call review_canvas_mesh_plan(draft_document,plan,error)
        call check_error()
        if(.not.plan%locked.or..not.allocated(plan%cells))error stop 'Mesh interface lock was not previewed'
        if(any(plan%cells(2:3,:)/=2))error stop 'Mesh interface lock changed a neighboring tangent count'
        draft_document%meshes(published%id)%parts(2)%samples(2)=4
        call lock_canvas_mesh_interfaces(plan)
        call lock_canvas_mesh_interfaces(plan)
        call review_canvas_mesh_plan(draft_document,plan,error)
        if(index(error,'Locked interface conflict')==0.or.allocated(plan%cells))error stop 'Incompatible lock was not blocked'
    end subroutine check_canvas_mesh_plan

    subroutine check_project_native_nodes()
        use studio_state, only: dp,viewport_transform_t,viewport_world_axes
        use studio_viewport_camera, only: viewport_camera,project_vertex
        use studio_viewport_primitives, only: project_native_nodes,project_section_nodes,preview_transform
        type(viewport_camera) :: camera
        type(viewport_transform_t) :: drag
        real(rk) :: xyz(4,3),xy(4,2)
        real(dp) :: output(3,4),world(3,4),point(3),expected(3)
        real(dp),parameter :: tol=256.0_dp*epsilon(1.0_dp)
        integer :: i

        camera%center=[1.0_dp,-2.0_dp,0.5_dp]
        camera%screen=[640.0_dp,360.0_dp]
        camera%radius=1.0_dp
        camera%floor=0.0_dp
        camera%scale=120.0_dp
        camera%yaw_sin=sin(0.7_dp)
        camera%yaw_cos=cos(0.7_dp)
        camera%pitch_sin=sin(0.3_dp)
        camera%pitch_cos=cos(0.3_dp)
        xyz=reshape([0.0_rk,1.0_rk,2.0_rk,4.0_rk,-0.5_rk,0.25_rk,1.5_rk,2.0_rk,0.0_rk,1.0_rk,0.5_rk,3.0_rk],[4,3])
        drag=viewport_transform_t(linear=viewport_world_axes,frame_basis=viewport_world_axes)
        drag%linear(2,2)=1.2_dp
        drag%pivot=[1.0_dp,0.0_dp,0.5_dp]
        drag%offset=[0.1_dp,0.0_dp,-0.2_dp]
        call project_native_nodes(camera,xyz,output,drag)
        do i=1,size(xyz,1)
            point=real(xyz(i,:),dp)
            expected=project_vertex(camera,preview_transform(drag,point))
            if(any(abs(output(:,i)-expected)>tol*max(1.0_dp,abs(expected))))error stop 'Moving batch projection disagrees'
        end do
        call project_section_nodes(camera,xyz,world,output,drag)
        do i=1,size(xyz,1)
            point=preview_transform(drag,real(xyz(i,:),dp))
            expected=project_vertex(camera,point)
            if(any(abs(world(:,i)-point)>tol*max(1.0_dp,abs(point))))error stop 'Section world points disagree'
            if(any(abs(output(:,i)-expected)>tol*max(1.0_dp,abs(expected))))error stop 'Section screen points disagree'
        end do
        call project_section_nodes(camera,xyz,world,output)
        if(any(abs(world-transpose(real(xyz,dp)))>tol))error stop 'Stationary section world points disagree'
        do i=1,size(xyz,1)
            expected=project_vertex(camera,real(xyz(i,:),dp))
            if(any(abs(output(:,i)-expected)>tol*max(1.0_dp,abs(expected))))error stop 'Stationary section screen points disagree'
        end do
        call project_native_nodes(camera,xyz,output)
        do i=1,size(xyz,1)
            expected=project_vertex(camera,real(xyz(i,:),dp))
            if(any(abs(output(:,i)-expected)>tol*max(1.0_dp,abs(expected))))error stop 'Stationary batch projection disagrees'
        end do
        xy=xyz(:,:2)
        call project_native_nodes(camera,xy,output)
        do i=1,size(xy,1)
            expected=project_vertex(camera,[real(xy(i,:),dp),0.0_dp])
            if(any(abs(output(:,i)-expected)>tol*max(1.0_dp,abs(expected))))error stop 'Planar batch projection disagrees'
        end do
    end subroutine check_project_native_nodes

    subroutine check_navigation_mesh_budget()
        use studio_viewport_mesh, only: mesh_navigation_sample_counts,mesh_navigation_node
        use studio_forcad_mesh, only: forcad_mesh_samples,cache_mesh_part_bounds,read_mesh_part_bounds
        type(forcad_mesh_samples) :: part
        integer :: limit
        integer,parameter :: native_counts(3)=[201,101,81],lower(3)=[4,2,1],upper(3)=[200,100,80]
        integer :: samples(3),first,last
        real(rk) :: bounds(2,3)

        samples=mesh_navigation_sample_counts(lower,upper)
        if(product(samples)>13**3)error stop 'Navigation exceeded the per-part projection budget'
        first=mesh_navigation_node([0,0,0],native_counts,lower,upper,samples)
        last=mesh_navigation_node(samples-1,native_counts,lower,upper,samples)
        if(first/=1+lower(1)+201*(lower(2)+101*lower(3)))error stop 'Navigation lost the first mesh corner'
        if(last/=1+upper(1)+201*(upper(2)+101*upper(3)))error stop 'Navigation lost the last mesh corner'
        do limit=512,2048,512
            samples=mesh_navigation_sample_counts(lower,upper,limit)
            if(product(samples)>limit.or.any(samples<2))error stop 'Dense navigation lost its bounded, full-domain sample grid'
            if(mesh_navigation_node(samples-1,native_counts,lower,upper,samples)/=last)then
                error stop 'The tighter navigation budget cut off the outer mesh corner'
            end if
        end do
        samples=mesh_navigation_sample_counts(lower,[upper(:2),lower(3)],512)
        if(samples(3)/=1.or.product(samples)>512)error stop 'A thin section was expanded past its bounds'
        part%points=reshape([0.0_rk,2.0_rk,4.0_rk,1.0_rk,3.0_rk,-1.0_rk],[3,2])
        call cache_mesh_part_bounds(part)
        if(.not.part%bounds_cached.or..not.read_mesh_part_bounds(part,bounds))error stop 'Mesh bounds did not cache'
        if(any(abs(bounds(1,:)-[0.0_rk,-1.0_rk,0.0_rk])>epsilon(1.0_rk)))error stop 'Wrong lower mesh bounds'
        if(any(abs(bounds(2,:)-[4.0_rk,3.0_rk,0.0_rk])>epsilon(1.0_rk)))error stop 'Wrong upper mesh bounds'
    end subroutine check_navigation_mesh_budget

    subroutine check_knot_cache_idle_lookup()
        use studio_physical_knots, only: physical_knot_grid,read_physical_knot_grid
        type(studio_document_t) :: project
        type(physical_knot_grid),pointer :: grid
        logical :: known

        call open_project_document(project,path,error)
        call check_error()
        call read_physical_knot_grid(kind,left,grid,catalog=project%patches,cached_only=.true.,known=known)
        if(known.or.associated(grid))error stop 'Paint-style lookup built a cold knot grid'
        call read_physical_knot_grid(kind,left,grid,catalog=project%patches,known=known,cache_budget_only=.true.)
        if(.not.known.or..not.associated(grid))error stop 'Idle evaluation did not cache the knot grid'
        nullify(grid)
        call read_physical_knot_grid(kind,left,grid,catalog=project%patches,cached_only=.true.,known=known)
        if(.not.known.or..not.associated(grid))error stop 'Paint-style lookup missed the warm knot grid'
        if(.not.allocated(grid%parameters))error stop 'Cached knot samples lost their native parameters'
        if(size(grid%parameters,1)/=size(grid%points,2).or.size(grid%parameters,2)/=kind)then
            error stop 'Cached knot parameters do not correspond to their displayed points'
        end if
    end subroutine check_knot_cache_idle_lookup

    subroutine check_scene_control_bounds()
        use studio_scene, only: refresh_studio_scene,studio_scene_set_visible
        type(studio_document_t) :: project
        integer :: rank,id

        call reset_project_document(project,.false.)
        call construct_studio_primitive(box_shape,'Culling box',[5.0_rk,-3.0_rk,2.0_rk],[2.0_rk,4.0_rk,6.0_rk], &
            rank,id,error,catalog=project%patches)
        call check_error()
        call studio_scene_set_visible(project%scene,rank,id,.true.,project%patches)
        call refresh_studio_scene(project%scene,project%patches)
        associate(entry=>project%scene%catalog(rank)%entries(id))
            if(.not.entry%patch%valid)error stop 'Fresh culling fixture could not be sampled'
            if(.not.entry%control_box_cached)error stop 'Visible patch controls did not cache their physical bounds'
            if(any(entry%control_box(:,1)/=minval(entry%patch%controls,dim=2)).or. &
                any(entry%control_box(:,2)/=maxval(entry%patch%controls,dim=2)))error stop 'Cached culling box clipped controls'
        end associate
    end subroutine check_scene_control_bounds

    subroutine check_independent_viewport_layers()
        use studio_state, only: studio_t,scene_mesh_drawn,dp
        use studio_viewport_scene, only: pick_scene_patch
        type(studio_t) :: state
        type(mesh_source_t) :: chosen
        type(mesh_publication_t) :: created_mesh
        integer :: picked_rank,picked_id

        call open_project_document(state%document,path,error)
        call check_error()
        chosen=read_document_mesh_source(state%document,kind,left,0,0)
        call generate_document_mesh(state%document,chosen,[2,2,2],.false.,0,.false.,created_mesh,error)
        call check_error()
        if(.not.scene_mesh_drawn(state,created_mesh%id))error stop 'Mesh layer did not show a current mesh'
        state%mesh_layer_on=.false.
        if(scene_mesh_drawn(state,created_mesh%id))error stop 'Hidden mesh layer can still be picked'
        if(.not.state%document%meshes(created_mesh%id)%visible)error stop 'Mesh layer changed an object visibility setting'
        state%geometry_layer_on=.false.
        call pick_scene_patch(state,0.0_dp,0.0_dp,picked_rank,picked_id)
        if(picked_rank/=0.or.picked_id/=0)error stop 'Hidden geometry layer can still be picked'
    end subroutine check_independent_viewport_layers

    subroutine check_fixed_grid_update()
        use studio_mesh, only: studio_mesh_t
        use studio_mesh_operations, only: update_fixed_grid_mesh,stage_fixed_grid_mesh
        use studio_state, only: studio_t
        use studio_document, only: move_studio_document
        use studio_mcp_mesh, only: preview_fixed_grid,fixed_grid_approval
        use qt, only: QJsonObject
        use studio_single_patch, only: single_patch_controls,read_single_patch_controls,commit_single_patch_controls
        use studio_edit_history, only: document_undo_stamp
        use, intrinsic :: iso_fortran_env, only: int64
        type(studio_document_t) :: project
        type(studio_t) :: studio
        type(QJsonObject) :: request,review
        character(:),allocatable :: summary
        type(studio_mesh_t) :: candidate,original
        type(single_patch_controls) :: controls
        type(mesh_source_t) :: source
        type(mesh_publication_t) :: mesh
        type(document_undo_result_t) :: restored
        integer :: rank,patch,id
        integer(int64) :: before
        logical :: changed

        call reset_project_document(project,.false.)
        call set_document_project_directory(project,folder%path())
        call construct_studio_primitive(box_shape,'Fixed grid box',[0.0_rk,0.0_rk,0.0_rk],[1.0_rk,1.0_rk,1.0_rk], &
            rank,patch,error,catalog=project%patches)
        call check_error()
        source=read_document_mesh_source(project,rank,patch,0,0)
        call generate_document_mesh(project,source,[2,2,2],.false.,0,.false.,mesh,error)
        call check_error()
        id=mesh%id
        if(id<=0)error stop 'No mesh for fixed grid test'
        original=project%meshes(id)
        call read_single_patch_controls(rank,controls,patch,project%patches)
        controls%points(3,:)=1.2_rk*controls%points(3,:)
        call commit_single_patch_controls(rank,controls,changed,error,patch_id=patch,catalog=project%patches)
        call check_error()
        if(.not.changed.or.document_mesh_freshness(project,id)/=mesh_geometry_changed)error stop 'Fixed grid did not become stale'
        before=document_undo_stamp(project)
        call move_studio_document(project,studio%document)
        request=QJsonObject()
        review=QJsonObject()
        call request%insert('id',id)
        call preview_fixed_grid(studio,request,review,error)
        call check_error()
        if(review%intValue('total_cells')/=8.or.review%stringValue('quality_status')/='checked_on_apply')then
            error stop 'Assistant fixed-grid preview did not describe cells and quality gate'
        end if
        call request%insert('preview_revision',review%stringValue('preview_revision'))
        call fixed_grid_approval(studio,request,summary,error)
        call check_error()
        if(index(summary,'keep 8 cells')==0.or.document_undo_stamp(studio%document)/=before)then
            error stop 'Fixed-grid approval changed the model or lost the outcome'
        end if
        studio%document%mesh_generation=studio%document%mesh_generation+1
        call fixed_grid_approval(studio,request,summary,error)
        if(index(error,'Run preview_fixed_grid again')==0)error stop 'Mesh preview accepted an intervening change'
        studio%document%mesh_generation=studio%document%mesh_generation-1
        call request%delete()
        call review%delete()
        call move_studio_document(studio%document,project)
        call stage_fixed_grid_mesh(project,id,candidate,error)
        call check_error()
        if(document_undo_stamp(project)/=before)error stop 'Fixed-grid review changed the project'
        if(any(candidate%parts(1)%cells/=original%parts(1)%cells))error stop 'Fixed grid connectivity changed'
        if(maxval(candidate%parts(1)%points(:,3))<1.19_rk)error stop 'Fixed grid did not use updated source geometry'
        call update_fixed_grid_mesh(project,id,id,.false.,error)
        call check_error()
        if(.not.document_mesh_valid(project,id))error stop 'Verified mesh update remained stale'
        call undo_document_edit(project,restored)
        if(.not.restored%changed.or.document_undo_stamp(project)/=before)error stop 'Fixed grid update needed more than one Undo'
        if(document_mesh_freshness(project,id)/=mesh_geometry_changed)error stop 'Undo did not restore old mesh eligibility'

        call read_single_patch_controls(rank,controls,patch,project%patches)
        controls%points(3,:)=1.0e-8_rk*controls%points(3,:)
        call commit_single_patch_controls(rank,controls,changed,error,patch_id=patch,catalog=project%patches)
        call check_error()
        if(.not.changed)error stop 'Thin volume test did not edit the source'
        before=document_undo_stamp(project)
        call update_fixed_grid_mesh(project,id,id,.false.,error)
        if(len(error)==0.or.document_undo_stamp(project)/=before)error stop 'Bad element quality replaced the old mesh'
        if(any(project%meshes(id)%parts(1)%points/=original%parts(1)%points))error stop 'Failed update changed the old nodes'
    end subroutine check_fixed_grid_update

    subroutine check_linked_extrusion_fixed_direction()
        use forcad, only: nurbs_curve,nurbs_surface,nurbs_volume,extrude
        use studio_forcad, only: extrude_operation
        use studio_selection, only: selection_patch
        use studio_single_patch, only: single_patch_controls,studio_native_patch,publish_native_patches, &
            read_single_patch_controls,commit_single_patch_controls,copy_single_patch_geometry
        use studio_linked_construction, only: linked_recipe_t,capture_linked_recipe,publish_linked_result
        type(studio_document_t) :: project
        type(nurbs_curve) :: curve
        type(nurbs_surface) :: surface
        type(studio_native_patch) :: source(1)
        type(single_patch_controls) :: controls
        type(linked_recipe_t) :: recipe
        class(*),allocatable :: native
        real(rk),allocatable :: bottom(:),top(:)
        integer :: kind,id,rank,output
        logical :: changed

        call reset_project_document(project,.false.)
        call curve%set(knot=[0.0_rk,0.0_rk,1.0_rk,1.0_rk],degree=1, &
            Xc=reshape([0.0_rk,1.0_rk,0.0_rk,0.0_rk,0.0_rk,0.0_rk],[2,3]))
        surface=extrude(curve,[0.0_rk,1.0_rk,0.0_rk])
        allocate(source(1)%geometry,source=surface)
        call publish_native_patches(source,['XY profile'],kind,id,error,catalog=project%patches)
        call check_error()
        call capture_linked_recipe(project%patches,extrude_operation,[selection_target_t(selection_patch,id,kind)], &
            recipe,error,vector=[0.0_rk,0.0_rk,2.0_rk])
        call check_error()
        call publish_linked_result(project%patches,recipe,'Linked block',rank,output,error)
        call check_error()
        call read_single_patch_controls(kind,controls,id,project%patches)
        controls%points(3,:)=0.5_rk*controls%points(2,:)
        controls%points(2,:)=0.5_rk*sqrt(3.0_rk)*controls%points(2,:)
        call commit_single_patch_controls(kind,controls,changed,error,patch_id=id,catalog=project%patches)
        call check_error()
        if(.not.changed.or.rank/=3)error stop 'Could not rotate linked extrusion source'
        call copy_single_patch_geometry(rank,output,native,catalog=project%patches)
        select type(volume=>native)
        type is(nurbs_volume)
            bottom=volume%cmp_Xg([0.5_rk,0.5_rk,0.0_rk])
            top=volume%cmp_Xg([0.5_rk,0.5_rk,1.0_rk])
            if(abs(bottom(3)-0.25_rk)>1.0e-8_rk)error stop 'Linked block did not follow its rotated source'
            if(any(abs(top-bottom-[0.0_rk,0.0_rk,2.0_rk])>1.0e-8_rk))error stop 'Linked extrusion vector changed'
        class default
            error stop 'Missing linked block after rotating its source'
        end select
    end subroutine check_linked_extrusion_fixed_direction

    subroutine check_private_recovery()
        use, intrinsic :: iso_fortran_env, only: int64
        use studio_assistant_system, only: set_process_environment
        use studio_document, only: mark_document_saved,move_studio_document
        use studio_project_file, only: checkpoint_project_document,open_recovery_document,discard_project_checkpoint
        type(studio_document_t) :: project,original,recovered,second,parked
        character(:),allocatable :: config,saved_file,recovery_file,second_file
        integer :: kind,id,other,length,status
        logical :: written,exists

        call get_environment_variable('FORCAD_STUDIO_CONFIG_DIR',length=length,status=status)
        allocate(character(max(0,length))::config)
        if(status==0.and.length>0)call get_environment_variable('FORCAD_STUDIO_CONFIG_DIR',value=config)
        status=set_process_environment('FORCAD_STUDIO_CONFIG_DIR',folder%path()//'/recovery-config')
        if(status/=0)error stop 'Could not isolate the recovery fixture'
        saved_file=folder%path()//'/untouched-original.fcad'
        call reset_project_document(project,.false.)
        call construct_studio_primitive(box_shape,'Original block',[0.0_rk,0.0_rk,0.0_rk],[1.0_rk,1.0_rk,1.0_rk], &
            kind,id,error,catalog=project%patches)
        call check_error()
        call save_project_document(project,saved_file,error,remember_path=.true.)
        call check_error()
        call rename_single_patch(kind,id,'Unsaved block',error,project%patches)
        call check_error()
        call checkpoint_project_document(project,written,error)
        call check_error()
        if(.not.written.or..not.document_has_changes(project))error stop 'Checkpoint did not preserve the unsaved state'
        recovery_file=project%recovery_path
        if(project%project_path/=saved_file.or.recovery_file==saved_file)error stop 'Checkpoint replaced the original target'
        call open_project_document(original,saved_file,error)
        call check_error()
        if(single_patch_name(kind,id,original%patches)/='Original block')error stop 'Checkpoint wrote into the saved project'

        call move_studio_document(project,parked)
        call move_studio_document(parked,project)
        project%document_revision=project%document_revision+1_int64
        call checkpoint_project_document(project,written,error)
        call check_error()
        if(written.or.project%recovery_path/=recovery_file)error stop 'Tab movement made another checkpoint'
        call open_recovery_document(recovered,recovery_file,error)
        call check_error()
        if(.not.document_has_changes(recovered).or.allocated(recovered%project_path))error stop 'Recovery did not require Save As'
        if(single_patch_name(kind,id,recovered%patches)/='Unsaved block')error stop 'Recovery did not include the latest edits'

        call reset_project_document(second,.false.)
        call mark_document_saved(second)
        call construct_studio_primitive(box_shape,'Another untitled block',[0.0_rk,0.0_rk,0.0_rk],[1.0_rk,1.0_rk,1.0_rk], &
            kind,other,error,catalog=second%patches)
        call check_error()
        if(other<1)error stop 'Could not create second recovery fixture'
        call checkpoint_project_document(second,written,error)
        call check_error()
        if(.not.written)error stop 'Second project was not checkpointed'
        second_file=second%recovery_path
        if(second_file==recovery_file)error stop 'Two project tabs shared one checkpoint file'
        call discard_project_checkpoint(second)
        inquire(file=second_file,exist=exists)
        if(exists)error stop 'Explicit discard did not clean up the checkpoint'

        call save_project_document(project,saved_file,error,remember_path=.true.)
        call check_error()
        inquire(file=recovery_file,exist=exists)
        if(exists.or.document_has_changes(project))error stop 'A clean save left a stale checkpoint'
        call save_project_document(recovered,folder%path()//'/recovered-copy.fcad',error,remember_path=.true.)
        call check_error()
        if(document_has_changes(recovered))error stop 'Save As did not clear the recovered-copy marker'
        status=set_process_environment('FORCAD_STUDIO_CONFIG_DIR',config)
        if(status/=0)error stop 'Could not restore the test configuration'
    end subroutine check_private_recovery

    subroutine check_make_independent(project,assembly_id,patch_id)
        use, intrinsic :: iso_fortran_env, only: int64
        use studio_single_patch, only: patch_has_source_link,single_patch_lineage,single_patch_revision,single_patch_mesh_revision
        use studio_construction_transaction, only: prepare_detach_draft,publish_construction_draft
        use studio_construction_draft, only: construction_draft
        use studio_edit_history, only: document_undo_stamp
        use studio_multipatch_collection, only: multipatch_validation_current
        type(studio_document_t),intent(inout) :: project
        integer,intent(in) :: assembly_id,patch_id
        type(construction_draft),allocatable :: draft
        type(document_undo_result_t) :: restored
        integer :: group,kind,id,count
        integer(int64) :: before,lineage,revision,mesh_revision
        logical :: verified

        before=document_undo_stamp(project)
        lineage=single_patch_lineage(project%patches,3,patch_id)
        revision=single_patch_revision(3,patch_id,project%patches)
        mesh_revision=single_patch_mesh_revision(3,patch_id,project%patches)
        count=size(project%multipatches%groups(assembly_id)%definition%joins)
        verified=multipatch_validation_current(project%multipatches,assembly_id,project%patches)
        call prepare_detach_draft(project,3,patch_id,draft,error)
        call check_error()
        if(document_undo_stamp(project)/=before)error stop 'Detach preview changed history'
        if(.not.patch_has_source_link(project%patches,3,patch_id))error stop 'Detach preview removed a link'
        if(size(draft%outlines)/=0)error stop 'Detach preview needlessly sampled geometry'
        call publish_construction_draft(project,draft,group,kind,id,error)
        call check_error()
        if(group/=0.or.kind/=3.or.id/=patch_id)error stop 'Detach did not preserve the result identity'
        if(patch_has_source_link(project%patches,3,patch_id))error stop 'Detach left a source recipe'
        if(single_patch_lineage(project%patches,3,patch_id)/=lineage)error stop 'Detach changed the lineage'
        if(single_patch_revision(3,patch_id,project%patches)/=revision)error stop 'Detach changed the geometry revision'
        if(single_patch_mesh_revision(3,patch_id,project%patches)/=mesh_revision)error stop 'Detach changed the mesh revision'
        if(size(project%multipatches%groups(assembly_id)%definition%joins)/=count)error stop 'Detach removed an actual join'
        if(verified.neqv.multipatch_validation_current(project%multipatches,assembly_id,project%patches))then
            error stop 'Detach invalidated a verified assembly'
        end if
        call undo_document_edit(project,restored)
        if(.not.restored%changed.or.document_undo_stamp(project)/=before)error stop 'Detachment took more than one Undo'
        if(.not.patch_has_source_link(project%patches,3,patch_id))error stop 'Undo did not put the link back'
        if(.not.redo_document_edit(project))error stop 'Redo did not detach'
        if(patch_has_source_link(project%patches,3,patch_id))error stop 'Redo restored rather than removed the link'
        call undo_document_edit(project,restored)
        if(.not.restored%changed)error stop 'Undo after redo did not restore the linked setup'
    end subroutine check_make_independent

    subroutine check_live_connected_extension()
        use, intrinsic :: iso_fortran_env, only: int64
        use, intrinsic :: iso_c_binding, only: c_double
        use studio_forcad, only: replace_native_controls,affine_transform_t
        use studio_geometry_operations, only: commit_document_transform
        use studio_multipatch_collection, only: extend_assembly_face,commit_multipatch_patch_edits,multipatch_validation_current, &
            remove_multipatch
        use studio_single_patch, only: single_patch_controls,read_single_patch_controls,commit_single_patch_controls, &
            copy_single_patch_geometry,studio_native_patch,single_patch_lineage,single_patch_link,single_patch_revision, &
            single_patch_mesh_revision
        use studio_linked_construction, only: linked_recipe_t,linked_current,linked_recipe_status,joined_face_operation
        use studio_edit_history, only: document_undo_stamp
        type(studio_document_t) :: project,loaded
        type(multipatch_draft) :: built
        type(document_undo_result_t) :: restored
        type(studio_native_patch) :: candidate(1)
        type(single_patch_controls) :: controls
        type(linked_recipe_t) :: link
        type(affine_transform_t) :: transform
        integer :: kind,source_id,below_id,extension_id,roof_id,group,roof_group
        integer,allocatable :: members(:)
        integer(int64) :: before,source_before,extension_before,lineage,mesh_before
        character(:),allocatable :: linked_path
        logical :: changed

        call reset_project_document(project,.false.)
        call construct_studio_primitive(box_shape,'Source block',[0.0_rk,0.0_rk,0.0_rk],[1.0_rk,1.0_rk,1.0_rk], &
            kind,source_id,error,catalog=project%patches)
        call check_error()
        call construct_studio_primitive(box_shape,'Below',[0.0_rk,0.0_rk,-1.0_rk],[1.0_rk,1.0_rk,1.0_rk], &
            kind,below_id,error,catalog=project%patches)
        call check_error()
        built%kind=3
        built%name='Linked volume assembly'
        built%members=[below_id,source_id]
        built%joins=[multipatch_join(patch_a=below_id,side_a=6,patch_b=source_id,side_b=5)]
        group=0
        call save_multipatch(project%multipatches,group,built,error,catalog=project%patches)
        call check_error()
        call extend_assembly_face(project%multipatches,group,source_id,6,[0.0_rk,0.0_rk,1.0_rk], &
            'Linked extension',extension_id,error,project%patches,linked=.true.)
        call check_error()

        linked_path=folder%path()//'/joined-extension.fcad'
        call save_project_document(project,linked_path,error)
        call check_error()
        call open_project_document(loaded,linked_path,error)
        call check_error()
        call single_patch_link(loaded%patches,3,extension_id,link)
        if(link%operation/=joined_face_operation.or.link%extension_side/=6)error stop 'Reload lost the native side'
        if(linked_recipe_status(loaded%patches,link)/=linked_current)error stop 'Reload lost the exact source'
        call check_make_independent(loaded,group,extension_id)
        before=document_undo_stamp(loaded)
        lineage=single_patch_lineage(loaded%patches,3,extension_id)
        source_before=single_patch_revision(3,source_id,loaded%patches)
        extension_before=single_patch_revision(3,extension_id,loaded%patches)
        mesh_before=single_patch_mesh_revision(3,extension_id,loaded%patches)
        call read_single_patch_controls(3,controls,source_id,loaded%patches)
        if(.not.controls%valid)error stop 'Could not load the source controls'
        if(count(controls%points(3,:)==1.0_c_double)/=4)error stop 'Could not identify the four top-face controls'
        ! Studio stores [coordinate, control]. Shift the planar top without touching the joined bottom.
        where(controls%points(3,:)==1.0_c_double)controls%points(3,:)=controls%points(3,:)+0.2_c_double
        call commit_single_patch_controls(3,controls,changed,error,catalog=loaded%patches,patch_id=source_id)
        if(changed.or.len(error)==0.or.document_undo_stamp(loaded)/=before)error stop 'Unscoped edit bypassed the linked seam'

        call copy_single_patch_geometry(3,source_id,candidate(1)%geometry,catalog=loaded%patches)
        if(.not.replace_native_controls(candidate(1)%geometry,transpose(real(controls%points,rk)), &
            real(controls%weights,rk),.true.,.false.))error stop 'Could not stage linked extension source'
        call commit_multipatch_patch_edits(loaded%multipatches,group,3,[source_id],candidate, &
            'linked extension fixture',loaded%patches,changed,error)
        call check_error()
        if(.not.changed)error stop 'Assembly edit did not commit'
        if(single_patch_lineage(loaded%patches,3,extension_id)/=lineage)error stop 'Extension identity changed'
        if(single_patch_revision(3,extension_id,loaded%patches)==extension_before)error stop 'Extension did not follow'
        if(single_patch_mesh_revision(3,extension_id,loaded%patches)==mesh_before)error stop 'Extension mesh still looks current'
        if(.not.multipatch_validation_current(loaded%multipatches,group,loaded%patches))error stop 'Joined cache was not reused'
        call single_patch_link(loaded%patches,3,extension_id,link)
        if(linked_recipe_status(loaded%patches,link)/=linked_current)error stop 'Updated source revision was not recorded'
        call undo_document_edit(loaded,restored)
        if(.not.restored%changed.or.document_undo_stamp(loaded)/=before)error stop 'Linked extension update needed multiple undos'
        if(single_patch_revision(3,source_id,loaded%patches)/=source_before)error stop 'Undo did not restore the linked source'
        if(single_patch_mesh_revision(3,extension_id,loaded%patches)/=mesh_before)error stop 'Undo lost previous mesh revision'

        call construct_studio_primitive(box_shape,'Roof',[0.0_rk,0.0_rk,2.0_rk],[1.0_rk,1.0_rk,1.0_rk], &
            kind,roof_id,error,catalog=loaded%patches)
        call check_error()
        built%name='Rigid far-side anchor'
        built%members=[extension_id,roof_id]
        built%joins=[multipatch_join(patch_a=extension_id,side_a=6,patch_b=roof_id,side_b=5)]
        roof_group=0
        call save_multipatch(loaded%multipatches,roof_group,built,error,catalog=loaded%patches)
        call check_error()
        if(.not.loaded%multipatches%groups(roof_group)%validation%valid)error stop 'Far-side join fixture is invalid'
        before=document_undo_stamp(loaded)
        call copy_single_patch_geometry(3,source_id,candidate(1)%geometry,catalog=loaded%patches)
        if(.not.replace_native_controls(candidate(1)%geometry,transpose(real(controls%points,rk)), &
            real(controls%weights,rk),.true.,.false.))error stop 'Could not restage linked extension source'
        call commit_multipatch_patch_edits(loaded%multipatches,group,3,[source_id],candidate, &
            'linked extension fixture',loaded%patches,changed,error)
        if(changed.or.index(error,'Rigid far-side anchor')==0)error stop 'Linked update ignored a second constrained seam'
        if(document_undo_stamp(loaded)/=before)error stop 'Rejected extension update changed Undo'

        call remove_multipatch(loaded%multipatches,roof_group,catalog=loaded%patches,error=error)
        call check_error()
        transform%offset=[0.25_c_double,0.0_c_double,0.0_c_double]
        members=loaded%multipatches%groups(group)%definition%members
        call commit_document_transform(loaded,3,members,group,transform,changed,error)
        call check_error()
        if(.not.changed.or.single_patch_lineage(loaded%patches,3,extension_id)/=lineage)then
            error stop 'Whole assembly translation lost the linked extension'
        end if
        call single_patch_link(loaded%patches,3,extension_id,link)
        if(linked_recipe_status(loaded%patches,link)/=linked_current)error stop 'Whole assembly translation lost the source'
    end subroutine check_live_connected_extension

    subroutine check_linked_assembly_publication()
        use, intrinsic :: iso_fortran_env, only: int64
        use, intrinsic :: iso_c_binding, only: c_double
        use studio_geometry_operations, only: commit_patch_section,commit_document_transform
        use studio_single_patch, only: single_patch_revision,single_patch_controls,read_single_patch_controls, &
            copy_single_patch_geometry,studio_native_patch
        use studio_forcad, only: replace_native_controls,affine_transform_t
        use studio_multipatch_collection, only: commit_multipatch_patch_edits,multipatch_validation_current, &
            validate_multipatch_patch_edits,remove_multipatch
        use studio_edit_history, only: document_undo_stamp
        type(studio_document_t) :: project
        type(multipatch_draft) :: built
        type(document_undo_result_t) :: restored
        type(studio_native_patch) :: candidate(1)
        type(single_patch_controls) :: controls
        type(affine_transform_t) :: transform
        character(:),allocatable :: preview_error
        integer :: kind,source_id,below_id,other_id,section_id,sheet_id,volumes,surfaces,i,mode
        integer(int64) :: stamp,source_revision,section_revision
        real(c_double) :: edge
        logical :: changed

        call reset_project_document(project,.false.)
        call construct_studio_primitive(box_shape,'Source block',[0.0_rk,0.0_rk,0.0_rk],[1.0_rk,1.0_rk,1.0_rk], &
            kind,source_id,error,catalog=project%patches)
        call check_error()
        call construct_studio_primitive(box_shape,'Below',[0.0_rk,0.0_rk,-1.0_rk],[1.0_rk,1.0_rk,1.0_rk], &
            kind,below_id,error,catalog=project%patches)
        call check_error()
        call construct_studio_primitive(box_shape,'Next to source',[1.0_rk,0.0_rk,0.0_rk],[1.0_rk,1.0_rk,1.0_rk], &
            kind,other_id,error,catalog=project%patches)
        call check_error()
        built%kind=3
        built%name='Volume assembly'
        built%members=[below_id,source_id]
        built%joins=[multipatch_join(patch_a=below_id,side_a=6,patch_b=source_id,side_b=5)]
        volumes=0
        call save_multipatch(project%multipatches,volumes,built,error,catalog=project%patches)
        call check_error()
        call commit_patch_section(project,3,source_id,3,0.5_c_double,section_id,error,linked=.true.)
        call check_error()
        call commit_patch_section(project,3,other_id,3,0.5_c_double,sheet_id,error)
        call check_error()
        built%kind=2
        built%name='Downstream surface assembly'
        built%members=[section_id,sheet_id]
        built%joins=[multipatch_join(patch_a=section_id,side_a=2,patch_b=sheet_id,side_b=1)]
        surfaces=0
        call save_multipatch(project%multipatches,surfaces,built,error,catalog=project%patches)
        call check_error()
        if(.not.project%multipatches%groups(volumes)%validation%valid)error stop 'Volume fixture did not join'
        if(.not.project%multipatches%groups(surfaces)%validation%valid)error stop 'Section fixture did not join'
        stamp=document_undo_stamp(project)
        source_revision=single_patch_revision(3,source_id,project%patches)
        section_revision=single_patch_revision(2,section_id,project%patches)

        do mode=1,2
            ! Moving a top control leaves the volume's bottom seam unchanged.
            ! The U-max control breaks the downstream join; the U-min control does not.
            edge=merge(1.0_c_double,0.0_c_double,mode==1)
            call read_single_patch_controls(3,controls,source_id,project%patches)
            if(.not.controls%valid)error stop 'Could not load linked assembly fixture controls'
            i=findloc(controls%points(1,:)==edge.and.controls%points(3,:)==1.0_c_double,.true.,dim=1)
            if(i==0)error stop 'Could not identify linked assembly fixture control'
            controls%points(3,i)=controls%points(3,i)+0.25_c_double
            call copy_single_patch_geometry(3,source_id,candidate(1)%geometry,catalog=project%patches)
            if(.not.replace_native_controls(candidate(1)%geometry,transpose(real(controls%points,rk)), &
                real(controls%weights,rk),.true.,.false.))error stop 'Could not stage linked assembly fixture'
            call validate_multipatch_patch_edits(project%multipatches,volumes,3,[source_id],candidate, &
                project%patches,preview_error)
            if(document_undo_stamp(project)/=stamp)error stop 'Reviewed preview changed Undo'
            if(.not.allocated(candidate(1)%geometry))error stop 'Reviewed preview consumed its native draft'
            call commit_multipatch_patch_edits(project%multipatches,volumes,3,[source_id],candidate, &
                'test linked volume edit',project%patches,changed,error)
            if(error/=preview_error)error stop 'Reviewed preview and Apply disagreed on downstream validation'
            if(mode==1)then
                if(changed.or.index(error,'Downstream surface assembly')==0)error stop 'A derived join violation was published'
                if(.not.allocated(candidate(1)%geometry))error stop 'Rejected preview could not be adjusted and retried'
                if(document_undo_stamp(project)/=stamp)error stop 'Rejected derived edit changed Undo'
                if(single_patch_revision(3,source_id,project%patches)/=source_revision)error stop 'Rejected source was written'
                if(single_patch_revision(2,section_id,project%patches)/=section_revision)error stop 'Rejected section was written'
            else
                call check_error()
                if(.not.changed)error stop 'The compatible edit did not publish'
                if(single_patch_revision(2,section_id,project%patches)==section_revision)error stop 'Section did not update'
                if(.not.multipatch_validation_current(project%multipatches,surfaces,project%patches))then
                    error stop 'The validated native assembly was not retained'
                end if
            end if
        end do
        call undo_document_edit(project,restored)
        if(.not.restored%changed.or.document_undo_stamp(project)/=stamp)error stop 'Derived edit required more than one Undo'

        ! The source need not itself belong to an assembly for its derived join to matter.
        call remove_multipatch(project%multipatches,volumes,catalog=project%patches,error=error)
        call check_error()
        stamp=document_undo_stamp(project)
        source_revision=single_patch_revision(3,source_id,project%patches)
        section_revision=single_patch_revision(2,section_id,project%patches)
        transform%offset=[0.25_c_double,0.0_c_double,0.0_c_double]
        call commit_document_transform(project,3,[source_id],0,transform,changed,error)
        if(changed.or.index(error,'Downstream surface assembly')==0)error stop 'Standalone Move opened a derived join'
        if(document_undo_stamp(project)/=stamp)error stop 'Rejected Move changed the Undo stack'
        if(single_patch_revision(3,source_id,project%patches)/=source_revision)error stop 'Rejected Move wrote the source'
        if(single_patch_revision(2,section_id,project%patches)/=section_revision)error stop 'Rejected Move wrote the section'
        call commit_document_transform(project,3,[other_id],0,transform,changed,error)
        call check_error()
        if(.not.changed)error stop 'An independent Move was unnecessarily blocked'
    end subroutine check_linked_assembly_publication

    subroutine check_stale_upstream_loft()
        use, intrinsic :: iso_fortran_env, only: int64
        use, intrinsic :: iso_c_binding, only: c_double
        use studio_forcad, only: loft_operation
        use studio_selection, only: selection_patch
        use studio_geometry_operations, only: commit_patch_section
        use studio_linked_construction, only: linked_recipe_t,capture_linked_recipe,publish_linked_result
        use studio_link_recipe_types, only: linked_waiting,linked_current
        use studio_single_patch, only: single_patch_revision,single_patch_lineage,single_patch_controls, &
            read_single_patch_controls,commit_single_patch_controls,studio_native_patch
        use studio_construction_transaction, only: document_link_repair,stage_document_link_repair,apply_document_link_repair
        use studio_link_report, only: studio_link_row,scan_patch_links
        use studio_problem_scan, only: studio_problem_t,scan_studio_problems
        use studio_edit_history, only: document_undo_stamp
        type(studio_document_t) :: project,loaded
        type(linked_recipe_t) :: recipe
        type(studio_link_row) :: rows(3)
        type(studio_problem_t) :: problems(6)
        type(single_patch_controls) :: controls
        type(document_link_repair) :: repair
        type(studio_native_patch) :: candidate
        type(document_undo_result_t) :: restored
        integer :: kind,source_id,section_id,other_id,loft_id,upper_id,total,used,i
        integer(int64) :: before,section_before,loft_before,loft_lineage,checkpoint
        logical :: changed,found

        call reset_project_document(project,.false.)
        call construct_studio_primitive(box_shape,'Source block',[0.0_rk,0.0_rk,0.0_rk],[2.0_rk,1.0_rk,1.0_rk], &
            kind,source_id,error,catalog=project%patches)
        call check_error()
        call commit_patch_section(project,3,source_id,3,0.5_c_double,section_id,error,linked=.true.)
        call check_error()
        call commit_patch_section(project,3,source_id,3,0.0_c_double,other_id,error)
        call check_error()
        call capture_linked_recipe(project%patches,loft_operation, &
            [selection_target_t(selection_patch,other_id,2),selection_target_t(selection_patch,section_id,2)], &
            recipe,error,degree=1)
        call check_error()
        call publish_linked_result(project%patches,recipe,'Loft from section',kind,loft_id,error)
        call check_error()
        call commit_single_patch_split(3,3,0.75_rk,upper_id,error,catalog=project%patches,patch_id=source_id)
        call check_error()
        if(upper_id==0)error stop 'Could not split the original section source'
        call save_project_document(project,folder%path()//'/blocked-loft.fcad',error)
        call check_error()
        call open_project_document(loaded,folder%path()//'/blocked-loft.fcad',error)
        call check_error()

        before=single_patch_revision(2,other_id,loaded%patches)
        section_before=single_patch_revision(2,section_id,loaded%patches)
        loft_before=single_patch_revision(3,loft_id,loaded%patches)
        loft_lineage=single_patch_lineage(loaded%patches,3,loft_id)
        call read_single_patch_controls(2,controls,other_id,loaded%patches)
        if(.not.controls%valid)error stop 'Could not load independent loft profile controls'
        controls%points(3,:)=controls%points(3,:)+0.25_c_double
        call commit_single_patch_controls(2,controls,changed,error,catalog=loaded%patches,patch_id=other_id)
        call check_error()
        if(.not.changed.or.single_patch_revision(2,other_id,loaded%patches)==before)error stop 'The independent edit was lost'
        if(single_patch_revision(2,section_id,loaded%patches)/=section_before)error stop 'The blocked source was rewritten'
        if(single_patch_revision(3,loft_id,loaded%patches)/=loft_before)error stop 'Loft used a stale upstream snapshot'
        call scan_patch_links(loaded,3,loft_id,0,rows,total,used)
        if(total/=2.or.used/=2)error stop 'The loft lost one of its two sources'
        if(rows(2)%state/=linked_waiting.or.rows(2)%blocker%id/=section_id.or.rows(2)%blocker_slot/=1)then
            error stop 'Trace Links did not show the actual upstream blocker'
        end if
        call scan_studio_problems(loaded,0,problems,total,used)
        found=.false.
        do i=1,used
            if(problems(i)%target%rank/=3.or.problems(i)%target%id/=loft_id)cycle
            found=problems(i)%code=='link_upstream_pending'
        end do
        if(.not.found)error stop 'Find Problems treated the stale loft as freshly rebuilt'

        checkpoint=document_undo_stamp(loaded)
        call stage_document_link_repair(loaded,2,section_id,[1],[selection_target_t(selection_patch,source_id,3)], &
            repair,candidate,error)
        call check_error()
        call apply_document_link_repair(loaded,repair,error)
        call check_error()
        if(single_patch_revision(3,loft_id,loaded%patches)==loft_before)error stop 'Repair did not rebuild the downstream loft'
        if(single_patch_lineage(loaded%patches,3,loft_id)/=loft_lineage)error stop 'Repair replaced the loft identity'
        call scan_patch_links(loaded,3,loft_id,0,rows,total,used)
        if(any(rows(:used)%state/=linked_current))error stop 'Repaired chain still reported a stale source'
        call undo_document_edit(loaded,restored)
        if(.not.restored%changed.or.document_undo_stamp(loaded)/=checkpoint)error stop 'Repair required multiple undo steps'
        call scan_patch_links(loaded,3,loft_id,0,rows,total,used)
        if(rows(2)%state/=linked_waiting)error stop 'Undo did not restore the blocked chain'
    end subroutine check_stale_upstream_loft

    subroutine check_linked_sections()
        use, intrinsic :: iso_fortran_env, only: int64
        use, intrinsic :: iso_c_binding, only: c_double
        use forcad, only: nurbs_surface,nurbs_volume
        use studio_forcad, only: extrude_operation
        use studio_geometry_operations, only: commit_patch_section
        use studio_selection, only: selection_patch
        use studio_linked_construction, only: linked_recipe_t,capture_linked_recipe,publish_linked_result, &
            section_operation,linked_recipe_status,linked_current,link_replacement_plan,preview_link_replacement
        use studio_single_patch, only: single_patch_controls,read_single_patch_controls,commit_single_patch_controls, &
            copy_single_patch_geometry,single_patch_revision,single_patch_lineage,single_patch_link,studio_native_patch
        use studio_edit_history, only: document_undo_stamp
        type(studio_document_t) :: project,loaded
        type(document_undo_result_t) :: restored
        type(linked_recipe_t) :: recipe
        type(link_replacement_plan) :: repair
        type(studio_native_patch) :: candidate
        type(single_patch_controls) :: controls
        class(*),allocatable :: native
        real(rk),allocatable :: xyz(:)
        character(:),allocatable :: linked_path
        integer :: kind,source_id,section_id,output_id,unrelated_id,upper_id,curve_id
        integer(int64) :: untouched,section_lineage,output_lineage,checkpoint
        logical :: changed

        call reset_project_document(project,.false.)
        call construct_studio_primitive(box_shape,'Source block',[0.0_rk,0.0_rk,0.0_rk],[2.0_rk,1.0_rk,1.0_rk], &
            kind,source_id,error,catalog=project%patches)
        call check_error()
        call construct_studio_primitive(box_shape,'Unrelated block',[0.0_rk,4.0_rk,0.0_rk],[1.0_rk,1.0_rk,1.0_rk], &
            kind,unrelated_id,error,catalog=project%patches)
        call check_error()
        call commit_patch_section(project,3,source_id,3,0.5_c_double,section_id,error,linked=.true.)
        call check_error()
        call commit_patch_section(project,2,section_id,1,0.25_c_double,curve_id,error,linked=.true.)
        call check_error()
        call capture_linked_recipe(project%patches,extrude_operation,[selection_target_t(selection_patch,section_id,2)], &
            recipe,error,vector=[0.0_rk,0.0_rk,2.0_rk])
        call check_error()
        call publish_linked_result(project%patches,recipe,'From section',kind,output_id,error)
        call check_error()
        checkpoint=document_undo_stamp(project)
        untouched=single_patch_revision(3,unrelated_id,project%patches)
        section_lineage=single_patch_lineage(project%patches,2,section_id)
        output_lineage=single_patch_lineage(project%patches,3,output_id)
        call read_single_patch_controls(3,controls,source_id,project%patches)
        if(.not.controls%valid)error stop 'Could not load linked section source controls'
        controls%points(1,:)=controls%points(1,:)+3.0_c_double
        call commit_single_patch_controls(3,controls,changed,error,catalog=project%patches,patch_id=source_id)
        call check_error()
        if(.not.changed)error stop 'Linked section source edit did not commit'
        if(single_patch_revision(3,unrelated_id,project%patches)/=untouched)error stop 'Unrelated patch was rebuilt'
        if(single_patch_lineage(project%patches,2,section_id)/=section_lineage)error stop 'Section identity changed'
        if(single_patch_lineage(project%patches,3,output_id)/=output_lineage)error stop 'Downstream identity changed'
        call single_patch_link(project%patches,1,curve_id,recipe)
        if(linked_recipe_status(project%patches,recipe)/=linked_current)error stop 'Linked curve did not update'
        call copy_single_patch_geometry(2,section_id,native,catalog=project%patches)
        select type(section=>native)
        type is(nurbs_surface)
            xyz=section%cmp_Xg([0.0_rk,0.0_rk])
            if(any(abs(xyz-[3.0_rk,0.0_rk,0.5_rk])>1.0e-8_rk))error stop 'Section moved from its native parameter'
        class default
            error stop 'No exact surface was produced'
        end select
        call copy_single_patch_geometry(3,output_id,native,catalog=project%patches)
        select type(volume=>native)
        type is(nurbs_volume)
            xyz=volume%cmp_Xg([0.0_rk,0.0_rk,1.0_rk])
            if(any(abs(xyz-[3.0_rk,0.0_rk,2.5_rk])>1.0e-8_rk))error stop 'Downstream extrusion did not follow'
        class default
            error stop 'No downstream volume was produced'
        end select
        call undo_document_edit(project,restored)
        if(.not.restored%changed.or.document_undo_stamp(project)/=checkpoint)error stop 'Section chain needed multiple undos'
        if(.not.redo_document_edit(project))error stop 'Could not redo linked section chain'

        linked_path=folder%path()//'/native-sections.fcad'
        call save_project_document(project,linked_path,error)
        call check_error()
        call open_project_document(loaded,linked_path,error)
        call check_error()
        call single_patch_link(loaded%patches,2,section_id,recipe)
        if(linked_recipe_status(loaded%patches,recipe)/=linked_current)error stop 'Saved linked section did not rebind'
        if(recipe%operation/=section_operation.or.recipe%section_axis/=3.or.recipe%section_parameter/=0.5_rk)then
            error stop 'Saved section lost its typed parameter payload'
        end if
        call single_patch_link(loaded%patches,1,curve_id,recipe)
        if(linked_recipe_status(loaded%patches,recipe)/=linked_current)error stop 'Saved linked curve did not rebind'
        call commit_single_patch_split(3,1,0.5_rk,upper_id,error,catalog=loaded%patches,patch_id=source_id)
        call check_error()
        if(upper_id==0)error stop 'Could not split linked section source'
        checkpoint=document_undo_stamp(loaded)
        call preview_link_replacement(loaded%patches,2,section_id,[1], &
            [selection_target_t(selection_patch,output_id,3)],repair,candidate,error)
        if(index(error,'circular link')==0.or.allocated(candidate%geometry))error stop 'Circular repair was previewed'
        if(document_undo_stamp(loaded)/=checkpoint)error stop 'Rejected repair changed undo history'
    end subroutine check_linked_sections

    subroutine check_curve_sketch_preview_parity()
        use, intrinsic :: iso_fortran_env, only: int64
        use forcad, only: nurbs_curve
        use qt, only: QJsonDocument,QJsonDocument_fromJson,QJsonObject
        use studio_state, only: studio_t
        use studio_construction_transaction, only: prepare_curve_sketch,publish_construction_draft
        use studio_construction_draft, only: construction_draft
        use studio_mcp_construction, only: preview_curve_sketch
        use studio_edit_history, only: document_undo_stamp
        type(studio_t),target :: workspace
        type(QJsonDocument) :: json
        type(QJsonObject) :: request,review
        type(construction_draft),allocatable :: draft
        type(document_undo_result_t) :: restored
        integer(int64) :: before
        integer :: group,kind,id
        real(rk),parameter :: sites(3,3)=reshape([0.0_rk,1.0_rk,8.0_rk,0.0_rk,1.0_rk,2.0_rk,0.0_rk,0.0_rk,0.0_rk],[3,3])
        real(rk),allocatable :: expected(:,:),actual(:,:)

        call reset_project_document(workspace%document,.false.)
        before=document_undo_stamp(workspace%document)
        call prepare_curve_sketch(workspace%document,sites,draft,error,start_handle=[0.6_rk,0.0_rk,0.0_rk])
        call check_error()
        if(.not.allocated(draft))error stop 'Canvas sketch did not produce a draft'
        select type(curve=>draft%patches(1)%geometry)
        type is(nurbs_curve)
            expected=curve%cmp_Xg([0.0_rk,0.25_rk,0.5_rk,0.75_rk,1.0_rk])
        class default
            error stop 'Canvas sketch did not produce a NURBS curve'
        end select
        json=QJsonDocument_fromJson('{"points":[[0,0,0],[1,1,0],[8,2,0]],"start_handle":[0.6,0,0]}')
        request=json%object()
        review=QJsonObject()
        call preview_curve_sketch(workspace,request,review,error)
        call check_error()
        if(.not.review%boolValue('can_apply'))error stop 'Assistant sketch did not produce a reviewable draft'
        if(document_undo_stamp(workspace%document)/=before)error stop 'Curve preview edited the project'
        select type(curve=>workspace%construction%patches(1)%geometry)
        type is(nurbs_curve)
            actual=curve%cmp_Xg([0.0_rk,0.25_rk,0.5_rk,0.75_rk,1.0_rk])
            if(any(abs(actual-expected)>512.0_rk*epsilon(1.0_rk)))error stop 'Sketch previews disagree'
        class default
            error stop 'Assistant sketch did not produce the same NURBS type'
        end select
        call publish_construction_draft(workspace%document,workspace%construction,group,kind,id,error)
        call check_error()
        if(group/=0.or.kind/=1.or.id<=0)error stop 'Sketch did not create one curve'
        call undo_document_edit(workspace%document,restored)
        if(.not.restored%changed.or.document_undo_stamp(workspace%document)/=before)error stop 'Sketch took more than one Undo'
        call request%delete()
        call review%delete()
        call json%delete()
    end subroutine check_curve_sketch_preview_parity

    subroutine check_problem_interface_targets(project,group,left,right)
        use studio_problem_scan, only: problem_interface_targets
        use studio_selection, only: selection_patch,pick_face
        type(studio_document_t),intent(in) :: project
        integer,intent(in) :: group,left,right
        type(selection_target_t) :: boundaries(2)
        character(:),allocatable :: breadcrumb

        if(problem_interface_targets(project,group,0,boundaries))error stop 'Accepted a missing interface number'
        if(.not.problem_interface_targets(project,group,1,boundaries,breadcrumb))error stop 'Cannot find the known seam'
        if(any(boundaries%category/=selection_patch).or.any(boundaries%feature/=pick_face))then
            error stop 'Volume seam did not resolve to exactly two faces'
        end if
        if(any(boundaries%id/=[left,right]).or.any(boundaries%item/=[2,1]))error stop 'Seam selected the wrong members or faces'
        if(index(breadcrumb,'First')==0.or.index(breadcrumb,'Interface 1')==0)error stop 'Seam lost its assembly path'
    end subroutine check_problem_interface_targets

    subroutine check_overlap_pick_order()
        use studio_viewport_scene, only: viewport_pick_candidate,insert_viewport_pick,next_viewport_pick
        type(viewport_pick_candidate) :: entries(3)
        integer :: n
        logical :: clipped

        n=0
        clipped=.false.
        call insert_viewport_pick(entries,n,clipped,viewport_pick_candidate(3,8,0.0_rk,-2.0_rk))
        call insert_viewport_pick(entries,n,clipped,viewport_pick_candidate(3,4,0.0_rk,4.0_rk))
        call insert_viewport_pick(entries,n,clipped,viewport_pick_candidate(3,6,9.0_rk,50.0_rk))
        if(n/=3.or.clipped)error stop 'Viewport pick list did not retain three distinct places'
        if(any(entries%id/=[4,8,6]))error stop 'Pick order was not direct hits first, then front to back'
        call insert_viewport_pick(entries,n,clipped,viewport_pick_candidate(3,3,0.0_rk,4.0_rk))
        if(n/=3.or..not.clipped)error stop 'Dense viewport pick list did not report truncation'
        if(any(entries%id/=[3,4,8]))error stop 'Viewport pick ties must remain stable independent of selection'
        if(next_viewport_pick(entries,3,4)/=3.or.next_viewport_pick(entries,3,8)/=1)error stop 'Viewport pick did not cycle'
        if(next_viewport_pick(entries,3,99)/=1)error stop 'Viewport pick did not start at the front for a new selection'
    end subroutine check_overlap_pick_order

    subroutine check_presentation_preserves_workspace()
        use studio_state, only: studio_t,set_presentation_mode
        use studio_edit_history, only: document_undo_stamp
        use studio_commands, only: quality_fine,viewport_layer_count
        use studio_selection, only: selection_patch,selection_replace
        use, intrinsic :: iso_fortran_env, only: int64
        type(studio_t) :: workspace
        integer(int64) :: before
        logical :: original_layers(viewport_layer_count)

        call reset_project_document(workspace%document,.false.)
        workspace%world_grid=.true.
        workspace%physical_knots=.true.
        workspace%viewport_quality=quality_fine
        workspace%pan_x=22.0_rk
        workspace%pan_y=-4.0_rk
        call workspace%selection%change(selection_target_t(selection_patch,1,1),selection_replace)
        before=document_undo_stamp(workspace%document)
        original_layers=workspace%layers
        workspace%dragging=.true.
        if(set_presentation_mode(workspace,.true.))error stop 'Presentation interrupted an active drag'
        workspace%dragging=.false.
        if(.not.set_presentation_mode(workspace,.true.))error stop 'Presentation did not open'
        if(.not.workspace%presenting)error stop 'Presentation mode was not recorded'
        if(set_presentation_mode(workspace,.true.))error stop 'Same presentation mode invalidated the frame'
        if(.not.set_presentation_mode(workspace,.false.))error stop 'Presentation did not exit'
        if(workspace%presenting.or.any(workspace%layers.neqv.original_layers))error stop 'Presentation changed display layers'
        if(.not.workspace%world_grid.or..not.workspace%physical_knots)error stop 'Presentation overwrote guide settings'
        if(workspace%viewport_quality/=quality_fine)error stop 'Presentation overwrote display quality'
        if(workspace%pan_x/=22.0_rk.or.workspace%pan_y/=-4.0_rk)error stop 'Presentation moved the camera'
        if(workspace%selection%count()/=1)error stop 'Presentation modified the selection'
        if(document_undo_stamp(workspace%document)/=before)error stop 'Presentation modified the model history'
    end subroutine check_presentation_preserves_workspace

    subroutine check_canvas_boundary_join()
        use, intrinsic :: iso_fortran_env, only: int64
        use studio_selection, only: selection_patch,pick_face
        use studio_construction_transaction, only: prepare_canvas_boundary_join,publish_construction_draft, &
            disconnect_canvas_boundary
        use studio_construction_draft, only: construction_draft
        use studio_edit_history, only: document_undo_stamp
        type(studio_document_t) :: project
        type(construction_draft),allocatable :: draft
        type(selection_target_t) :: face(2)
        type(document_undo_result_t) :: undo
        type(mesh_source_t) :: target
        type(mesh_publication_t) :: mesh
        integer :: i,rank,ids(3),group,initial_group,id
        character(8),parameter :: names(3)=[character(8)::'Block A','Block B','Block C']
        integer(int64) :: before

        call reset_project_document(project,.false.)
        do i=1,3
            call construct_studio_primitive(box_shape,trim(names(i)),[real(i-1,rk),0.0_rk,0.0_rk], &
                [1.0_rk,1.0_rk,1.0_rk],rank,ids(i),error,catalog=project%patches)
            call check_error()
        end do
        face=[selection_target_t(selection_patch,ids(1),3,item=2,feature=pick_face), &
            selection_target_t(selection_patch,ids(2),3,item=2,feature=pick_face)]
        before=document_undo_stamp(project)
        call prepare_canvas_boundary_join(project,face,.false.,draft,error)
        call check_error()
        if(.not.allocated(draft))error stop 'The mismatched boundaries should show a diagnosis'
        if(draft%ready.or.document_undo_stamp(project)/=before)error stop 'The picker must not discover a different touching side'

        face(2)%item=1
        call prepare_canvas_boundary_join(project,face,.false.,draft,error)
        call check_error()
        if(.not.allocated(draft))error stop 'The chosen boundaries did not stage'
        if(.not.draft%ready)error stop 'Matching picked faces must be joinable'
        call publish_construction_draft(project,draft,group,rank,id,error)
        call check_error()
        initial_group=group
        associate(seams=>project%multipatches%groups(group)%definition%joins)
            if(size(seams)/=1)error stop 'Only the picked seam may be joined'
            if(seams(1)%side_a/=2.or.seams(1)%side_b/=1)error stop 'The join must use the exact picked boundaries'
        end associate

        face(1)%id=ids(2)
        face(2)%id=ids(3)
        before=document_undo_stamp(project)
        call prepare_canvas_boundary_join(project,face,.false.,draft,error)
        call check_error()
        call publish_construction_draft(project,draft,group,rank,id,error)
        call check_error()
        if(group/=initial_group.or.count_multipatches(project%multipatches)/=1)error stop 'Attach must keep the original assembly'
        if(size(project%multipatches%groups(group)%definition%members)/=3)error stop 'Attach must keep all original members'
        if(size(project%multipatches%groups(group)%definition%joins)/=2)error stop 'Attach must keep the first join'
        call undo_document_edit(project,undo)
        if(.not.undo%changed.or.document_undo_stamp(project)/=before)error stop 'Attach must take one Undo'
        if(.not.redo_document_edit(project))error stop 'Attached boundary could not be redone'

        target=read_document_mesh_source(project,0,0,group,0)
        call generate_document_mesh(project,target,[2,2,2],.true.,1,.false.,mesh,error)
        call check_error()
        if(.not.document_mesh_valid(project,1))error stop 'The connected shape must generate a current mesh'
        before=document_undo_stamp(project)
        call disconnect_canvas_boundary(project,face(2),group,error)
        call check_error()
        if(size(project%multipatches%groups(group)%definition%joins)/=1)error stop 'Disconnect must leave the other seam intact'
        if(document_mesh_freshness(project,1)/=mesh_interfaces_changed)error stop 'Removing a seam must age the connected mesh'
        call undo_document_edit(project,undo)
        if(.not.undo%changed.or.document_undo_stamp(project)/=before.or..not.document_mesh_valid(project,1))then
            error stop 'Undo must restore the seam and the current mesh'
        end if
    end subroutine check_canvas_boundary_join

    subroutine check_canvas_profile_tools()
        use forcad, only: nurbs_curve
        use studio_selection, only: selection_patch,pick_vertex
        use studio_construction_transaction, only: prepare_canvas_extrude,prepare_canvas_boundary_feature, &
            prepare_canvas_boundary,publish_construction_draft
        use studio_construction_draft, only: construction_draft
        use studio_single_patch, only: studio_native_patch,publish_native_patches,patch_has_source_link
        type(studio_document_t) :: project
        type(nurbs_curve) :: curve
        type(studio_native_patch) :: source(1)
        type(selection_target_t) :: target
        type(construction_draft),allocatable :: draft
        integer :: kind,id,mode,group,created

        call reset_project_document(project,.false.)
        call curve%set(knot=[0.0_rk,0.0_rk,0.5_rk,1.0_rk,1.0_rk],degree=1, &
            Xc=reshape([0.0_rk,1.0_rk,1.0_rk,0.0_rk,0.0_rk,1.0_rk,0.0_rk,0.0_rk,0.0_rk],[3,3]))
        allocate(source(1)%geometry,source=curve)
        call publish_native_patches(source,['Canvas corner'],kind,id,error,catalog=project%patches)
        call check_error()
        target=selection_target_t(selection_patch,id,1)
        call prepare_canvas_extrude(project,target,[0.0_rk,0.0_rk,0.0_rk],draft,error)
        if(allocated(draft).or.len(error)==0)error stop 'Extrude assumed a nonzero displacement'
        call prepare_canvas_extrude(project,target,[0.25_rk,0.1_rk,2.0_rk],draft,error)
        call check_error()
        if(.not.allocated(draft))error stop 'Exact curve extrusion did not stage'
        call publish_construction_draft(project,draft,group,kind,created,error)
        call check_error()
        if(kind/=2.or..not.patch_has_source_link(project%patches,kind,created))error stop 'Extrude lost its source link'
        do mode=3,4
            call prepare_canvas_boundary_feature(project,[target],mode,2,0.2_rk,draft,error)
            call check_error()
            if(.not.allocated(draft))error stop 'The selected polyline corner did not create an exact result'
            call prepare_canvas_boundary_feature(project,[target],mode,1,0.2_rk,draft,error)
            if(allocated(draft).or.len(error)==0)error stop 'Corner tool silently changed the selected endpoint'
        end do
        call prepare_canvas_boundary(project,selection_target_t(selection_patch,id,1,item=2,feature=pick_vertex),draft,error)
        call check_error()
        if(.not.allocated(draft))error stop 'The exact picked endpoint did not extract as a point'
        target=selection_target_t(selection_patch,id,1,item=2,feature=pick_vertex)
        call prepare_canvas_extrude(project,target,[0.25_rk,0.1_rk,2.0_rk],draft,error)
        call check_error()
        if(.not.allocated(draft))error stop 'A selected vertex could not extrude directly'
        call publish_construction_draft(project,draft,group,kind,created,error)
        call check_error()
        if(kind/=1)error stop 'Extruding a vertex must produce a curve, not a collapsed surface'
    end subroutine check_canvas_profile_tools

    subroutine check_canvas_nurbs_operations()
        use, intrinsic :: iso_fortran_env, only: int64
        use forcad, only: nurbs_curve,nurbs_surface
        use studio_selection, only: selection_patch,pick_face,pick_edge
        use studio_canvas_parametric, only: canvas_insert,canvas_remove,canvas_elevate,canvas_reduce, &
            commit_canvas_parametric,nearest_editable_knot,sample_canvas_section,commit_canvas_knot_move,canvas_knot_handle
        use studio_construction_transaction, only: prepare_canvas_section,prepare_canvas_revolve,prepare_canvas_boundary, &
            publish_construction_draft
        use studio_construction_draft, only: construction_draft
        use studio_single_patch, only: studio_native_patch,publish_native_patches,patch_has_source_link
        use studio_edit_history, only: document_undo_stamp
        type(studio_document_t) :: project
        type(nurbs_curve) :: curve
        type(studio_native_patch) :: source(1)
        type(selection_target_t) :: target,profiles(2)
        type(construction_draft),allocatable :: draft
        real(rk),allocatable :: guide(:,:,:)
        type(document_undo_result_t) :: restored
        integer :: kind,id,created,assembly,i
        integer(int64) :: before
        logical :: changed,handle
        real(rk) :: knot,anchor(3),tangent(3),neighbors(3),bounds(2)
        real(rk),allocatable :: xyz(:)

        call reset_project_document(project,.false.)
        call construct_studio_primitive(box_shape,'NURBS fixture',[0.0_rk,0.0_rk,0.0_rk],[1.0_rk,1.0_rk,1.0_rk], &
            kind,id,error,catalog=project%patches)
        call check_error()
        target=selection_target_t(selection_patch,id,kind)
        call commit_canvas_parametric(project,target,1,canvas_insert,0.5_rk,created,assembly,changed,error)
        call check_error()
        if(.not.changed)error stop 'Canvas knot insert did not commit'
        if(.not.nearest_editable_knot(project,target,1,0.46_rk,knot))error stop 'Canvas could not identify the inserted knot'
        if(abs(knot-0.5_rk)>1.0e-8_rk)error stop 'Canvas snapped to the wrong knot'
        call canvas_knot_handle(project,selection_target_t(selection_patch,id,kind,item=3,feature=pick_face), &
            1,0.0_rk,anchor,tangent,neighbors,bounds,handle,[0.5_rk,0.0_rk,0.25_rk])
        if(.not.handle)error stop 'Could not grab the exact interior knot from a displayed volume boundary'
        if(any(abs(anchor-[0.5_rk,0.0_rk,0.25_rk])>1.0e-8_rk))error stop 'Knot handle did not honor the grabbed location'
        call canvas_knot_handle(project,target,1,0.5_rk,anchor,tangent,neighbors,bounds,handle,[0.4_rk,0.0_rk,0.25_rk])
        if(handle)error stop 'An explicit on-model knot pick must not snap to a different knot'
        before=document_undo_stamp(project)
        call commit_canvas_knot_move(project,target,1,knot,0.55_rk,changed,error)
        call check_error()
        if(.not.changed)error stop 'The on-shape knot move did not commit'
        if(.not.nearest_editable_knot(project,target,1,0.55_rk,knot))error stop 'Moved knot disappeared'
        if(abs(knot-0.55_rk)>1.0e-8_rk)error stop 'The knot did not move to its validated position'
        call undo_document_edit(project,restored)
        if(.not.restored%changed.or.document_undo_stamp(project)/=before)error stop 'Knot move must be one Undo'
        call commit_canvas_parametric(project,target,1,canvas_remove,0.46_rk,created,assembly,changed,error)
        call check_error()
        if(.not.changed)error stop 'Canvas knot removal did not commit'
        if(nearest_editable_knot(project,target,1,0.46_rk,knot))error stop 'Canvas left the interior knot'
        call commit_canvas_parametric(project,target,2,canvas_elevate,0.5_rk,created,assembly,changed,error)
        call check_error()
        if(.not.changed)error stop 'Canvas degree elevation did not commit'
        before=document_undo_stamp(project)
        call commit_canvas_parametric(project,target,2,canvas_reduce,0.5_rk,created,assembly,changed,error)
        call check_error()
        if(.not.changed)error stop 'Canvas could not reduce the exactly elevated direction'
        call undo_document_edit(project,restored)
        if(.not.restored%changed.or.document_undo_stamp(project)/=before)error stop 'Degree reduction required more than one Undo'
        call sample_canvas_section(project,target,3,0.4_rk,guide)
        if(.not.allocated(guide))error stop 'No canvas guide was sampled'
        if(any(shape(guide)/=[3,17,6]))error stop 'A volume canvas guide must stay within its sample budget'
        if(any(abs(guide(3,:,:)-0.4_rk)>1.0e-8_rk))error stop 'The guide did not follow the exact section'
        if(document_undo_stamp(project)/=before)error stop 'The canvas guide modified the document'
        call prepare_canvas_boundary(project,selection_target_t(selection_patch,target%id,3,item=6,feature=pick_face),draft,error)
        call check_error()
        if(.not.allocated(draft))error stop 'Selected face could not be extracted'
        select type(surface=>draft%patches(1)%geometry)
        type is(nurbs_surface)
            xyz=surface%cmp_Xg([0.5_rk,0.5_rk])
            if(any(abs(xyz-[0.5_rk,0.5_rk,1.0_rk])>1.0e-8_rk))error stop 'Extracted face was not exact'
        class default
            error stop 'Extracted face must be a surface'
        end select
        call prepare_canvas_boundary(project,selection_target_t(selection_patch,target%id,3,item=1,feature=pick_edge),draft,error)
        call check_error()
        if(.not.allocated(draft))error stop 'Selected edge could not be extracted'
        select type(edge=>draft%patches(1)%geometry)
        type is(nurbs_curve)
            xyz=edge%cmp_Xg(0.5_rk)
            if(any(abs(xyz-[0.5_rk,0.0_rk,0.0_rk])>1.0e-8_rk))error stop 'Extracted edge was not exact'
        class default
            error stop 'Extracted edge must be a curve'
        end select
        if(document_undo_stamp(project)/=before)error stop 'Boundary preview modified the document'
        call prepare_canvas_section(project,target,3,0.4_rk,.true.,draft,error)
        call check_error()
        if(.not.allocated(draft))error stop 'Exact section did not reach preview'
        if(document_undo_stamp(project)/=before)error stop 'Section preview modified the document'
        select type(surface=>draft%patches(1)%geometry)
        type is(nurbs_surface)
            xyz=surface%cmp_Xg([0.5_rk,0.5_rk])
            if(any(abs(xyz-[0.5_rk,0.5_rk,0.4_rk])>1.0e-8_rk))error stop 'Section preview was not exact'
        class default
            error stop 'Volume section must be a surface'
        end select
        call publish_construction_draft(project,draft,assembly,kind,id,error)
        call check_error()
        if(.not.patch_has_source_link(project%patches,kind,id))error stop 'Linked section did not retain its source'
        call undo_document_edit(project,restored)
        if(.not.restored%changed.or.document_undo_stamp(project)/=before)error stop 'Section required more than one Undo'

        do i=1,2
            call curve%set(knot=[0.0_rk,0.0_rk,1.0_rk,1.0_rk],degree=1, &
                Xc=reshape([real(2-i,rk),real(2-i,rk),0.0_rk,0.0_rk,0.0_rk,1.0_rk],[2,3]))
            allocate(source(1)%geometry,source=curve)
            call publish_native_patches(source,['Revolve fixture'],kind,id,error,catalog=project%patches)
            call check_error()
            deallocate(source(1)%geometry)
            profiles(i)=selection_target_t(selection_patch,id,kind)
        end do
        before=document_undo_stamp(project)
        call prepare_canvas_revolve(project,profiles,180.0_rk,draft,error)
        call check_error()
        if(.not.allocated(draft))error stop 'Canvas Revolve did not give a preview'
        if(document_undo_stamp(project)/=before)error stop 'Revolve preview modified the document'
        select type(surface=>draft%patches(1)%geometry)
        type is(nurbs_surface)
            xyz=surface%cmp_Xg([0.5_rk,1.0_rk])
            if(any(abs(xyz-[-1.0_rk,0.0_rk,0.5_rk])>1.0e-8_rk))error stop 'Revolve did not reach the picked angle'
        class default
            error stop 'Revolved curve must produce a surface'
        end select
    end subroutine check_canvas_nurbs_operations

    subroutine check_canvas_linked_shape_chain()
        use, intrinsic :: iso_fortran_env, only: int64
        use forcad, only: nurbs_curve
        use studio_selection, only: selection_patch
        use studio_construction_transaction, only: prepare_canvas_revolve,prepare_canvas_profiles,prepare_canvas_section, &
            publish_construction_draft
        use studio_construction_draft, only: construction_draft
        use studio_linked_construction, only: linked_recipe_t,linked_recipe_status,linked_current
        use studio_single_patch, only: studio_native_patch,publish_native_patches,read_single_patch_controls, &
            single_patch_controls,commit_single_patch_controls,single_patch_revision,single_patch_link
        use studio_edit_history, only: document_undo_stamp
        type(studio_document_t) :: project,restored
        type(nurbs_curve) :: curve
        type(studio_native_patch) :: source(1)
        type(selection_target_t) :: picks(2),section
        type(construction_draft),allocatable :: draft
        type(single_patch_controls) :: controls
        type(linked_recipe_t) :: recipe
        type(document_undo_result_t) :: undo
        character(:),allocatable :: roundtrip
        integer :: kind,id,group,profile,axis,revolved,derived,swept,lofted,loft_section
        integer(int64) :: before,old_revolve,old_section,old_sweep,old_loft
        logical :: changed

        call reset_project_document(project,.false.)
        call curve%set(knot=[0.0_rk,0.0_rk,1.0_rk,1.0_rk],degree=1, &
            Xc=reshape([1.0_rk,1.0_rk,0.0_rk,0.0_rk,0.0_rk,1.0_rk],[2,3]))
        allocate(source(1)%geometry,source=curve)
        call publish_native_patches(source,['Live profile'],kind,profile,error,catalog=project%patches)
        call check_error()
        deallocate(source(1)%geometry)
        call curve%set(knot=[0.0_rk,0.0_rk,1.0_rk,1.0_rk],degree=1, &
            Xc=reshape([0.0_rk,0.0_rk,0.0_rk,0.0_rk,0.0_rk,2.0_rk],[2,3]))
        allocate(source(1)%geometry,source=curve)
        call publish_native_patches(source,['Live axis'],kind,axis,error,catalog=project%patches)
        call check_error()
        deallocate(source(1)%geometry)
        picks=[selection_target_t(selection_patch,profile,1),selection_target_t(selection_patch,axis,1)]
        call prepare_canvas_revolve(project,picks,135.0_rk,draft,error)
        call check_error()
        call publish_construction_draft(project,draft,group,kind,revolved,error)
        call check_error()
        section=selection_target_t(selection_patch,revolved,2)
        call prepare_canvas_section(project,section,2,0.5_rk,.true.,draft,error)
        call check_error()
        call publish_construction_draft(project,draft,group,kind,derived,error)
        call check_error()

        call curve%set(knot=[0.0_rk,0.0_rk,1.0_rk,1.0_rk],degree=1, &
            Xc=reshape([0.0_rk,0.0_rk,0.0_rk,1.0_rk,2.0_rk,2.0_rk],[2,3]))
        allocate(source(1)%geometry,source=curve)
        call publish_native_patches(source,['Live loft section'],kind,loft_section,error,catalog=project%patches)
        call check_error()
        deallocate(source(1)%geometry)
        picks(2)%id=loft_section
        call prepare_canvas_profiles(project,picks,.false.,.true.,draft,error)
        call check_error()
        call publish_construction_draft(project,draft,group,kind,lofted,error)
        call check_error()

        call curve%set(knot=[0.0_rk,0.0_rk,1.0_rk,1.0_rk],degree=1, &
            Xc=reshape([0.0_rk,1.0_rk,0.0_rk,0.0_rk,0.0_rk,0.0_rk],[2,3]))
        allocate(source(1)%geometry,source=curve)
        call publish_native_patches(source,['Sweep profile'],kind,id,error,catalog=project%patches)
        call check_error()
        picks(1)%id=id
        picks(2)%id=axis
        call prepare_canvas_profiles(project,picks,.true.,.false.,draft,error)
        call check_error()
        call publish_construction_draft(project,draft,group,kind,swept,error)
        call check_error()

        roundtrip=folder%path()//'/live-shape-links.fcad'
        call save_project_document(project,roundtrip,error)
        call check_error()
        call open_project_document(restored,roundtrip,error)
        call check_error()
        call single_patch_link(restored%patches,2,revolved,recipe)
        if(recipe%revolve_angle/=135.0_rk)error stop 'The revolve angle must survive save and reopen'
        call single_patch_link(restored%patches,2,lofted,recipe)
        if(.not.recipe%flip_last)error stop 'Loft direction must survive save and reopen'
        old_revolve=single_patch_revision(2,revolved,restored%patches)
        old_section=single_patch_revision(1,derived,restored%patches)
        old_sweep=single_patch_revision(2,swept,restored%patches)
        old_loft=single_patch_revision(2,lofted,restored%patches)
        before=document_undo_stamp(restored)
        call read_single_patch_controls(1,controls,axis,restored%patches)
        if(.not.controls%valid)error stop 'The original axis should still be editable after reopen'
        controls%points(3,2)=3.0_rk
        call commit_single_patch_controls(1,controls,changed,error,catalog=restored%patches,patch_id=axis)
        call check_error()
        if(.not.changed)error stop 'Axis/path edit should commit'
        if(single_patch_revision(2,revolved,restored%patches)==old_revolve)error stop 'Revolve did not follow its axis'
        if(single_patch_revision(2,swept,restored%patches)==old_sweep)error stop 'Sweep did not follow its path'
        if(single_patch_revision(2,lofted,restored%patches)/=old_loft)error stop 'An unrelated Loft was rebuilt'
        if(single_patch_revision(1,derived,restored%patches)==old_section)error stop 'Nested section did not rebuild'
        call single_patch_link(restored%patches,1,derived,recipe)
        if(linked_recipe_status(restored%patches,recipe)/=linked_current)error stop 'Nested link stayed stale'
        call undo_document_edit(restored,undo)
        if(.not.undo%changed.or.document_undo_stamp(restored)/=before)error stop 'The entire shape chain must Undo once'
        if(single_patch_revision(2,revolved,restored%patches)/=old_revolve)error stop 'Undo did not restore the linked revolve'
        if(single_patch_revision(1,derived,restored%patches)/=old_section)error stop 'Undo did not restore the nested section'

        call read_single_patch_controls(1,controls,loft_section,restored%patches)
        controls%points(3,:)=controls%points(3,:)+0.25_rk
        call commit_single_patch_controls(1,controls,changed,error,catalog=restored%patches,patch_id=loft_section)
        call check_error()
        if(.not.changed.or.single_patch_revision(2,lofted,restored%patches)==old_loft)error stop 'Loft did not follow its section'
    end subroutine check_canvas_linked_shape_chain

    subroutine check_canvas_join_existing()
        use, intrinsic :: iso_fortran_env, only: int64
        use studio_commands, only: canvas_join_command,canvas_sweep_command
        use studio_canvas_build, only: canvas_build_target_valid
        use studio_construction_transaction, only: prepare_canvas_join,publish_construction_draft
        use studio_construction_draft, only: construction_draft
        use studio_edit_history, only: document_undo_stamp
        use studio_selection, only: selection_patch
        use studio_single_patch, only: single_patch_count,single_patch_lineage
        type(studio_document_t) :: project
        type(selection_target_t) :: pair(2)
        type(construction_draft),allocatable :: draft
        type(document_undo_result_t) :: restored
        integer :: kind,source,left,right,group,id,rank,count
        integer(int64) :: before,identity(2)

        call reset_project_document(project,.false.)
        call construct_studio_primitive(box_shape,'Unrelated',[10.0_rk,0.0_rk,0.0_rk],[1.0_rk,1.0_rk,1.0_rk], &
            kind,source,error,catalog=project%patches)
        call check_error()
        call construct_studio_primitive(box_shape,'Join fixture',[0.0_rk,0.0_rk,0.0_rk],[2.0_rk,1.0_rk,1.0_rk], &
            kind,left,error,catalog=project%patches)
        call check_error()
        if(source==left)error stop 'Expected different original patch IDs'
        call commit_single_patch_split(kind,1,0.5_rk,right,error,catalog=project%patches,patch_id=left)
        call check_error()
        pair=[selection_target_t(selection_patch,left,kind),selection_target_t(selection_patch,right,kind)]
        if(.not.canvas_build_target_valid(canvas_join_command,pair(:1),pair(2)))error stop 'Join rejected a second patch'
        if(canvas_build_target_valid(canvas_join_command,pair(:1),pair(1)))error stop 'Join accepted a duplicate patch'
        if(canvas_build_target_valid(canvas_sweep_command,pair(:1),pair(2)))error stop 'Sweep accepted a volume path'
        before=document_undo_stamp(project)
        identity=[single_patch_lineage(project%patches,kind,left),single_patch_lineage(project%patches,kind,right)]
        count=single_patch_count(kind,catalog=project%patches)
        call prepare_canvas_join(project,pair,draft,error)
        call check_error()
        if(.not.allocated(draft))error stop 'Could not preview the existing join'
        if(.not.draft%ready.or.size(draft%joins)/=1)error stop 'Matching pair did not offer exactly one join'
        if(document_undo_stamp(project)/=before)error stop 'Join preview edited the project'
        call publish_construction_draft(project,draft,group,rank,id,error)
        call check_error()
        if(group<=0.or.rank/=kind.or.id/=0)error stop 'Join did not create an assembly using existing parts'
        if(single_patch_count(kind,catalog=project%patches)/=count)error stop 'Join duplicated geometry'
        if(any(project%multipatches%groups(group)%definition%members/=[left,right]))error stop 'Join lost actual patch IDs'
        if(any([single_patch_lineage(project%patches,kind,left),single_patch_lineage(project%patches,kind,right)]/=identity))then
            error stop 'Join changed the identity of an input'
        end if
        call undo_document_edit(project,restored)
        if(.not.restored%changed.or.document_undo_stamp(project)/=before)error stop 'Join took more than one Undo'
        if(count_multipatches(project%multipatches)/=0)error stop 'Undo did not remove the new assembly'
    end subroutine check_canvas_join_existing

    subroutine check_canvas_profile_construction()
        use, intrinsic :: iso_fortran_env, only: int64
        use forcad, only: nurbs_curve,nurbs_surface
        use studio_construction_transaction, only: prepare_canvas_profiles,publish_construction_draft
        use studio_construction_draft, only: construction_draft
        use studio_edit_history, only: document_undo_stamp
        use studio_selection, only: selection_patch
        use studio_single_patch, only: studio_native_patch,publish_native_patches
        type(studio_document_t) :: project
        type(nurbs_curve) :: curve
        type(studio_native_patch) :: source(1)
        type(selection_target_t) :: profiles(2)
        type(construction_draft),allocatable :: draft
        type(document_undo_result_t) :: restored
        integer(int64) :: before
        integer :: i,kind,id,group
        real(rk),allocatable :: xyz(:)

        call reset_project_document(project,.false.)
        call curve%set(knot=[0.0_rk,0.0_rk,1.0_rk,1.0_rk],degree=1, &
            Xc=reshape([0.0_rk,1.0_rk,0.0_rk,0.0_rk,0.0_rk,0.0_rk],[2,3]))
        do i=1,2
            allocate(source(1)%geometry,source=curve)
            call publish_native_patches(source,['Canvas profile'],kind,id,error,catalog=project%patches)
            call check_error()
            deallocate(source(1)%geometry)
            profiles(i)=selection_target_t(selection_patch,id,kind)
            if(i==1)then
                call curve%set(knot=[0.0_rk,0.0_rk,1.0_rk,1.0_rk],degree=1, &
                    Xc=reshape([0.0_rk,0.0_rk,0.0_rk,1.0_rk,1.0_rk,1.0_rk],[2,3]))
            end if
        end do
        before=document_undo_stamp(project)
        call prepare_canvas_profiles(project,profiles(:1),.false.,.false.,draft,error)
        if(allocated(draft).or.len(error)==0)error stop 'Loft accepted only one profile'
        call prepare_canvas_profiles(project,profiles,.false.,.true.,draft,error)
        call check_error()
        if(.not.allocated(draft))error stop 'Canvas loft did not produce a draft'
        if(.not.draft%ready.or.document_undo_stamp(project)/=before)error stop 'Canvas loft preview edited the project'
        select type(surface=>draft%patches(1)%geometry)
        type is(nurbs_surface)
            xyz=surface%cmp_Xg([0.0_rk,1.0_rk])
            if(any(abs(xyz-[0.0_rk,1.0_rk,1.0_rk])>1.0e-8_rk))error stop 'Last section was not flipped'
        class default
            error stop 'Curve loft did not create a surface'
        end select
        call publish_construction_draft(project,draft,group,kind,id,error)
        call check_error()
        if(group/=0.or.kind/=2.or.id<=0)error stop 'Canvas loft was not published'
        call undo_document_edit(project,restored)
        if(.not.restored%changed.or.document_undo_stamp(project)/=before)error stop 'Canvas loft took more than one Undo'
    end subroutine check_canvas_profile_construction

    subroutine check_linked_loft_source()
        use forcad, only: nurbs_curve,nurbs_surface
        use studio_state, only: studio_t
        use studio_document, only: move_studio_document
        use studio_mcp_construction, only: construct_existing
        use studio_presentation_text, only: integer_text
        use qt, only: QJsonDocument,QJsonDocument_fromJson,QJsonObject
        use studio_forcad, only: loft_operation
        use studio_selection, only: selection_patch
        use studio_single_patch, only: single_patch_controls,studio_native_patch,publish_native_patches, &
            read_single_patch_controls,commit_single_patch_controls,copy_single_patch_geometry
        use studio_linked_construction, only: linked_recipe_t,capture_linked_recipe,publish_linked_result
        type(studio_document_t) :: project
        type(studio_t),target :: studio
        type(QJsonDocument) :: json
        type(QJsonObject) :: request,review
        type(nurbs_curve) :: curve
        type(studio_native_patch) :: source(1)
        type(single_patch_controls) :: controls
        type(linked_recipe_t) :: link
        class(*),allocatable :: native
        integer :: kind,sections(2),rank,output,i
        logical :: changed
        real(rk),allocatable :: xyz(:)
        call reset_project_document(project,.false.)
        call curve%set(knot=[0.0_rk,0.0_rk,1.0_rk,1.0_rk],degree=1, &
            Xc=reshape([0.0_rk,1.0_rk,0.0_rk,0.0_rk,0.0_rk,0.0_rk],[2,3]))
        do i=1,2
            allocate(source(1)%geometry,source=curve)
            call publish_native_patches(source,['Section'],kind,sections(i),error,catalog=project%patches)
            call check_error()
            deallocate(source(1)%geometry)
            call curve%translate_Xc([0.0_rk,0.0_rk,1.0_rk])
        end do
        call move_studio_document(project,studio%document)
        json=QJsonDocument_fromJson('{"op":"loft","kind":"curve","name":"Assistant linked loft","linked":true,"preview":true,'// &
            '"profiles":['//integer_text(sections(1))//','//integer_text(sections(2))//']}')
        request=json%object()
        review=QJsonObject()
        call construct_existing(studio,request,review,error)
        call check_error()
        if(.not.review%boolValue('can_apply').or.index(review%stringValue('summary'),'Linked to')==0)then
            error stop 'Assistant linked loft did not prepare a shared draft'
        end if
        call request%delete()
        call review%delete()
        call json%delete()
        call move_studio_document(studio%document,project)
        call capture_linked_recipe(project%patches,loft_operation, &
            [(selection_target_t(selection_patch,sections(i),kind),i=1,2)],link,error,degree=1)
        call check_error()
        call publish_linked_result(project%patches,link,'Linked loft',rank,output,error)
        call check_error()
        call read_single_patch_controls(kind,controls,sections(2),project%patches)
        controls%points(3,:)=2.0_rk
        call commit_single_patch_controls(kind,controls,changed,error,patch_id=sections(2),catalog=project%patches)
        call check_error()
        if(.not.changed.or.rank/=2.or.output<1)error stop 'Linked loft did not publish'
        call copy_single_patch_geometry(rank,output,native,catalog=project%patches)
        if(.not.allocated(native))error stop 'Linked loft output disappeared'
        select type(surface=>native)
        type is(nurbs_surface)
            xyz=surface%cmp_Xg([1.0_rk,1.0_rk])
            if(any(abs(xyz-[1.0_rk,0.0_rk,2.0_rk])>1.0e-8_rk))error stop 'Linked loft did not follow edited section'
        class default
            error stop 'Linked loft is not a surface'
        end select
    end subroutine check_linked_loft_source

    subroutine check_connected_extension()
        use studio_state,only: studio_t
        use studio_edit_history,only: document_undo_stamp
        use studio_multipatch_collection,only: extend_assembly_face
        use studio_mcp_construction,only: preview_model
        use studio_construction,only: construction_normal,construction_axis,resolve_construction_profile
        use studio_selection,only: selection_patch,pick_face,pick_vertex,pick_edge
        use studio_single_patch,only: single_patch_count,studio_native_patch
        use forcad,only: nurbs_curve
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

    subroutine check_face_pull_transaction()
        use studio_state,only: studio_t,viewport_face_pull_t,dp
        use studio_viewport_face_pull,only: prepare_face_pull_draft,cancel_face_pull,face_pull_model_distance,nudge_face_pull
        use studio_units,only: unit_m,unit_mm
        use studio_selection,only: selection_patch,pick_face
        use studio_construction_draft,only: construction_draft
        use studio_mcp_construction,only: display_construction_draft
        use studio_construction_transaction,only: publish_construction_draft
        use studio_edit_history,only: document_undo_stamp
        use,intrinsic :: iso_fortran_env,only: int64
        type(studio_t),target :: state
        type(viewport_face_pull_t) :: pull
        type(construction_draft),allocatable :: draft
        type(document_undo_result_t) :: reverted
        integer :: group,kind,id
        integer(int64) :: before

        call open_project_document(state%document,path,error)
        call check_error()
        state%document%model_unit=unit_m
        state%document%display_unit=unit_m
        before=document_undo_stamp(state%document)
        pull%target=selection_target_t(selection_patch,right,3,item=2,feature=pick_face)
        pull%group=first
        pull%document=state%document%document_revision
        pull%stamp=before
        pull%distance=face_pull_model_distance('250',unit_m,unit_mm)
        if(abs(pull%distance-0.25_dp)>epsilon(1.0_dp))error stop 'Exact pull did not use display units'
        if(abs(face_pull_model_distance('0,25',unit_m,unit_m)-0.25_dp)>epsilon(1.0_dp))error stop 'Decimal comma failed'
        if(face_pull_model_distance('0.2.5',unit_m,unit_mm)>0.0_dp)error stop 'Malformed pull distance was accepted'
        if(face_pull_model_distance('0',unit_m,unit_mm)>0.0_dp)error stop 'Zero pull distance was accepted'
        pull%normal=[1.0_dp,0.0_dp,0.0_dp]
        state%face_pull=pull
        call nudge_face_pull(state,1)
        if(abs(state%face_pull%distance-0.35_dp)>epsilon(1.0_dp))error stop 'Nudge used the wrong distance'
        call nudge_face_pull(state,-1)
        if(abs(state%face_pull%distance-0.25_dp)>epsilon(1.0_dp))error stop 'Nudge did not reverse'
        call cancel_face_pull(state)
        if(state%face_pull%group/=0.or.document_undo_stamp(state%document)/=before)error stop 'Cancel changed the project'

        pull%document=pull%document+1_int64
        call prepare_face_pull_draft(state,pull,draft,error)
        if(len(error)==0.or.allocated(draft))error stop 'Stale pull produced a draft'
        pull%document=state%document%document_revision
        call prepare_face_pull_draft(state,pull,draft,error)
        call check_error()
        if(.not.allocated(draft))error stop 'Face pull did not produce a draft'
        if(.not.draft%ready.or.draft%extension_join%patch_a/=right)error stop 'Face pull draft has the wrong join'
        if(document_undo_stamp(state%document)/=before)error stop 'Preparing a pull committed an edit'

        call display_construction_draft(state,draft)
        call publish_construction_draft(state%document,state%construction,group,kind,id,error)
        call check_error()
        if(group/=first.or.kind/=3.or.id<1)error stop 'Apply returned the wrong extension identity'
        deallocate(state%construction)
        if(size(state%document%multipatches%groups(first)%definition%members)/=3)error stop 'Apply did not extend the assembly'
        call undo_document_edit(state%document,reverted)
        if(.not.reverted%changed)error stop 'Apply did not register Undo'
        if(size(state%document%multipatches%groups(first)%definition%members)/=2)error stop 'Undo did not restore the assembly'
        if(document_undo_stamp(state%document)/=before)error stop 'Face pull required more than one Undo'
    end subroutine check_face_pull_transaction

    subroutine check_canvas_box_draft()
        use studio_state,only: studio_t,dp
        use studio_viewport_camera,only: viewport_camera,viewport_workplane_point,project_vertex
        use studio_viewport_box_draw,only: box_height,prepare_box_draw_draft
        use studio_construction_draft,only: construction_draft
        use studio_construction_transaction,only: publish_construction_draft
        use studio_edit_history,only: document_undo_stamp
        use,intrinsic :: iso_fortran_env,only: int64
        type(studio_t) :: state
        type(viewport_camera) :: camera
        type(construction_draft),allocatable :: draft
        type(document_undo_result_t) :: reverted
        real(dp) :: point(3),image(3)
        integer :: group,kind,id
        integer(int64) :: before
        logical :: valid

        camera%center=[1.0_dp,3.0_dp,0.5_dp]
        camera%screen=[320.0_dp,240.0_dp]
        camera%scale=50.0_dp
        camera%yaw_sin=sin(0.6_dp)
        camera%yaw_cos=cos(0.6_dp)
        camera%pitch_sin=sin(0.8_dp)
        camera%pitch_cos=cos(0.8_dp)
        image=project_vertex(camera,[2.0_dp,-1.0_dp,0.0_dp])
        call viewport_workplane_point(camera,image(:2),0.0_dp,point,valid)
        if(.not.valid.or.any(abs(point-[2.0_dp,-1.0_dp,0.0_dp])>1.0e-12_dp))error stop 'Box workplane pick is not invertible'
        camera%pitch_sin=0.0_dp
        call viewport_workplane_point(camera,image(:2),0.0_dp,point,valid)
        if(valid)error stop 'End-on workplane has no unique pick'

        call reset_project_document(state%document,.false.)
        before=document_undo_stamp(state%document)
        state%box_draw%phase=box_height
        state%box_draw%start=[2.0_dp,5.0_dp,0.0_dp]
        state%box_draw%corner=[-2.0_dp,3.0_dp,0.0_dp]
        state%box_draw%height=1.0_dp
        state%box_draw%document=state%document%document_revision+1_int64
        state%box_draw%stamp=before
        call prepare_box_draw_draft(state,draft,error)
        if(allocated(draft).or.len(error)==0)error stop 'Stale canvas box produced a draft'
        state%box_draw%document=state%document%document_revision
        call prepare_box_draw_draft(state,draft,error)
        call check_error()
        if(.not.allocated(draft))error stop 'Canvas box did not produce a draft'
        if(.not.draft%ready)error stop 'Canvas box preview was not ready'
        if(any(abs(draft%lower-[-2.0_rk,3.0_rk,0.0_rk])>1.0e-6_rk))error stop 'Canvas box has incorrect minimum corner'
        if(any(abs(draft%upper-[2.0_rk,5.0_rk,1.0_rk])>1.0e-6_rk))error stop 'Canvas box has incorrect maximum corner'
        if(document_undo_stamp(state%document)/=before)error stop 'Drawing a box changed the model before Apply'
        draft%stamp=before
        call publish_construction_draft(state%document,draft,group,kind,id,error)
        call check_error()
        if(group/=0.or.kind/=3.or.id<1)error stop 'Apply did not create an independent NURBS volume'
        call undo_document_edit(state%document,reverted)
        if(.not.reverted%changed)error stop 'Canvas box did not register Undo'
        if(document_undo_stamp(state%document)/=before)error stop 'Canvas box required more than one Undo'
    end subroutine check_canvas_box_draft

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
        call check_tool_arguments(catalog,'edit_patch','{"op":"move_knot","axis":"U","value":0.5}','arguments.to')
        call check_tool_arguments(catalog,'edit_patch','{"op":"move_knot","axis":"U","value":0.5,"to":0.7}')
        call check_tool_arguments(catalog,'edit_patch','{"op":"reverse","axis":"all"}','arguments.axis')
        call check_tool_arguments(catalog,'edit_patch','{"op":"refine","axis":"all","divisions":2}')
        call check_tool_arguments(catalog,'edit_patch','{"op":"refine","degree_steps":1}')
        call check_tool_arguments(catalog,'edit_patch','{"op":"elevate_degree","axis":"V","member":2}')
        call check_tool_arguments(catalog,'edit_patch','{"op":"reduce_degree","axis":"V","member":2}')
        call check_tool_arguments(catalog,'edit_patch', &
            '{"op":"reduce_degree","target":{"kind":"assembly","id":1},"axis":"V","member":2,"tolerance":0}')
        call check_tool_arguments(catalog,'edit_patch', &
            '{"op":"reduce_degree","axis":"V","member":2,"tolerance":-1}','arguments.tolerance')
        call check_tool_arguments(catalog,'edit_patch','{"op":"control","point":1,"position":[0,0,1],"weight":2}')
        call check_tool_arguments(catalog,'edit_patch','{"op":"control","controls":[{"point":3}]}','arguments.controls[0]')
        call check_tool_arguments(catalog,'preview_controls','{"point":1,"controls":[{"point":2,"weight":3}]}','exactly one')
        call check_tool_arguments(catalog,'preview_controls','{"controls":[{"point":1,"position":[1,1,1],"weight":2}]}')
        call check_tool_arguments(catalog,'preview_refinement','{"op":"insert_knot","member":3,"axis":"V"}','arguments.value')
        call check_tool_arguments(catalog,'preview_refinement','{"op":"elevate_degree","member":3,"axis":"V","offset":10}')
        call check_tool_arguments(catalog,'transform_selection','{"op":"scale","offset":[2,1,1]}','Remove the unsupported field .offset')
        call check_tool_arguments(catalog,'transform_selection','{"op":"rotate"}','arguments.angles')
        call check_tool_arguments(catalog,'transform_selection','{"op":"rotate","angles":[90,0,0],"pivot":[1,2,3],"unit":"mm"}')
        call check_tool_arguments(catalog,'transform_selection','{"op":"move","offset":[1,0,0],"pivot":[0,0,0]}','arguments.pivot')
        call check_tool_arguments(catalog,'transform_selection','{"op":"affine","matrix":[[1,0,0],[1,1],[0,0,1]]}','arguments.matrix[1]')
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
            '{"name":"Result","kind":"curve","profiles":[1],"op":"fillet","corner":2,"size":0.25,"preview":true}','arguments.preview')
        call check_tool_arguments(catalog,'construct', &
            '{"name":"Result","kind":"curve","profiles":[1],"op":"chamfer","corner":3,"size":0.5}')
        call check_tool_arguments(catalog,'construct', &
            '{"name":"Side","op":"extrude","targets":[{"kind":"volume","id":1,"feature":"face","index":4}],"assembly":1,"distance":2,"preview":true}')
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
            '{"edits":[{"op":"pin_boundary","patch_id":1,"side":6},{"op":"unpin_boundary","patch_id":1,"side":6}]}', &
            '{"edits":[{"op":"grab","patch_id":1,"side":2,"anchor":[1,0,0],"radius":1,"offset":[0,0.2,0]}]}', &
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
        call check_tool_arguments(catalog,'inspect_lattice','{"edits":[{"op":"pin_boundary","patch_id":2}]}', &
            'arguments.edits[0].side')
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
        if(.not.changed.or.document_mesh_freshness(document,1)/=mesh_geometry_changed)then
            error stop 'Lattice must invalidate the old mesh as changed geometry'
        end if
        call check_export_review(.false.)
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

    subroutine check_export_review(current)
        use, intrinsic :: iso_fortran_env, only: int64
        use studio_edit_history, only: document_undo_stamp
        use studio_export_review, only: export_review,describe_export,review_mesh_vtk,review_geometry_vtk,review_iges,review_fortran
        logical,intent(in) :: current
        type(export_review) :: review
        integer(int64) :: before

        before=document_undo_stamp(document)
        call describe_export(document,review_mesh_vtk,0,0,0,1,review)
        if(review%ready.neqv.current)error stop 'Mesh export review must enforce freshness'
        if(index(review%units,'This VTK export does not write a length unit')==0)error stop 'VTK review misstates units'
        if(current)then
            if(index(review%contents,'Current mesh:')==0)error stop 'Mesh review omitted current cells'
        else
            if(len(review%warning)==0)error stop 'Stale mesh review needs a reason'
        end if
        call describe_export(document,review_geometry_vtk,kind,left,0,0,review)
        if(.not.review%ready.or.index(review%contents,'not a generated mesh')==0)error stop 'Geometry VTK scope is ambiguous'
        call describe_export(document,review_iges,kind,left,0,0,review)
        if(review%ready.or.len(review%warning)==0)error stop 'IGES review accepted a volume'
        call describe_export(document,review_fortran,0,0,0,0,review)
        if(.not.review%ready.or.((review%stale_meshes==0).neqv.current))error stop 'Fortran review miscounts stale meshes'
        if(.not.current.and.index(review%warning,'stored snapshots')==0)error stop 'Fortran review must describe snapshots'
        if(before/=document_undo_stamp(document))error stop 'Export review must not edit the project'
    end subroutine check_export_review

    subroutine check_assembly_export_validation()
        use, intrinsic :: iso_fortran_env, only: int64
        use studio_edit_history, only: document_undo_stamp
        use studio_multipatch_collection, only: refresh_multipatch
        use studio_export_review, only: export_review,describe_export,review_geometry_vtk
        type(export_review) :: review
        type(multipatch_join) :: saved
        integer(int64) :: revision,before

        before=document_undo_stamp(document)
        call refresh_multipatch(document%multipatches,first,.false.,document%patches)
        call describe_export(document,review_geometry_vtk,kind,left,first,0,review)
        if(.not.review%ready)error stop 'Valid assembly should be ready for geometry VTK'
        associate(group=>document%multipatches%groups(first))
            revision=group%revisions(1)
            group%revisions(1)=revision-1_int64
            call describe_export(document,review_geometry_vtk,kind,left,first,0,review)
            if(review%ready.or.index(review%warning,'Validate the multipatch')==0)then
                error stop 'Stale assembly validation must not be reported as current'
            end if
            if(group%revisions(1)/=revision-1_int64.or..not.allocated(group%native))then
                error stop 'Review refreshed or removed an assembly cache'
            end if
            group%revisions(1)=revision
            saved=group%definition%joins(1)
            group%definition%joins(1)%side_a=5
        end associate
        call refresh_multipatch(document%multipatches,first,.true.,document%patches)
        associate(group=>document%multipatches%groups(first))
            if(group%validation%valid)error stop 'Expected a rejected interface fixture'
            call describe_export(document,review_geometry_vtk,kind,left,first,0,review)
            if(review%ready.or.index(review%warning,group%validation%message)==0)error stop 'Review hid the failed interface'
            group%definition%joins(1)=saved
        end associate
        call refresh_multipatch(document%multipatches,first,.true.,document%patches)
        if(before/=document_undo_stamp(document))error stop 'Assembly export review added an Undo entry'
    end subroutine check_assembly_export_validation

    subroutine check_tutorial_mesh_export()
        use studio_exchange, only: export_studio_mesh
        use studio_export_review, only: export_review,describe_export,review_mesh_vtk
        type(studio_document_t) :: project
        type(mesh_source_t) :: chosen
        type(mesh_publication_t) :: saved
        type(export_review) :: review
        character(256) :: line
        character(16) :: keyword
        character(:),allocatable :: output
        integer :: rank,id,unit,io,points,cells,length,cell,n,refs(8)
        logical :: got_points,got_cells

        call reset_project_document(project,.false.)
        call set_document_project_directory(project,folder%path())
        call construct_studio_primitive(box_shape,'Tutorial box',[0.0_rk,0.0_rk,0.0_rk],[2.0_rk,1.0_rk,1.0_rk], &
            rank,id,error,catalog=project%patches)
        call check_error()
        chosen=read_document_mesh_source(project,rank,id,0,0)
        call generate_document_mesh(project,chosen,[4,3,2],.false.,0,.false.,saved,error)
        call check_error()
        call describe_export(project,review_mesh_vtk,0,0,0,1,review)
        if(.not.review%ready.or.index(review%contents,'24 cells')==0)error stop 'Mesh review disagrees with the tutorial count'
        output=folder%path()//'/mesh-export-tutorial.vtk'
        call export_studio_mesh(project%meshes(1),output,error)
        call check_error()
        open(newunit=unit,file=output,status='old',action='read',iostat=io)
        if(io/=0)error stop 'Cannot read the tutorial VTK export'
        got_points=.false.
        got_cells=.false.
        do
            read(unit,'(a)',iostat=io)line
            if(io/=0)exit
            if(index(line,'POINTS ')==1)then
                read(line,*,iostat=io)keyword,points
                if(io/=0)error stop 'Invalid VTK points header'
                if(points/=60)error stop 'Tutorial export needs 60 VTK points'
                got_points=.true.
            else if(index(line,'CELLS ')==1)then
                read(line,*,iostat=io)keyword,cells,length
                if(io/=0)error stop 'Invalid VTK cells header'
                if(cells/=24.or.length/=216)error stop 'Tutorial export needs 24 hexahedra'
                do cell=1,cells
                    read(unit,*,iostat=io)n,refs
                    if(io/=0)error stop 'Invalid hexahedral VTK record'
                    if(n/=8.or.any(refs<0).or.any(refs>=60))error stop 'Hexahedron must reference eight exported points'
                end do
                got_cells=.true.
                exit
            end if
        end do
        close(unit)
        if(.not.got_points.or..not.got_cells)error stop 'Tutorial VTK geometry is incomplete'
    end subroutine check_tutorial_mesh_export

    subroutine check_boundary_pins()
        use, intrinsic :: iso_fortran_env, only: int64
        use studio_deformation_edit, only: deformation_edit,begin_deformation_edit,deformation_boundary_mask, &
            set_deformation_boundary_pin,pin_geometry_control,preview_deformation_edit
        use studio_edit_history, only: document_undo_stamp
        type(deformation_edit) :: edit
        logical,allocatable :: seam(:),opposite(:),rim(:),manual(:)
        real(rk),allocatable :: net(:,:)
        integer(int64) :: stamp
        integer :: point,i

        stamp=document_undo_stamp(document)
        call begin_deformation_edit(document,kind,[left,right],first,edit,error)
        call check_error()
        call deformation_boundary_mask(document,edit,left,2,seam,error)
        call check_error()
        call deformation_boundary_mask(document,edit,right,1,opposite,error)
        call check_error()
        if(any(seam.neqv.opposite))error stop 'Joined face controls must map to the same structural points'
        if(.not.any(seam(:edit%members(1)%last)).or..not.any(seam(edit%members(2)%first:)))then
            error stop 'Each joined patch must contribute controls'
        end if
        call deformation_boundary_mask(document,edit,left,5,rim,error)
        call check_error()
        if(.not.any(seam.and.rim).or..not.any(seam.and..not.rim))error stop 'Expected partly overlapping faces'
        point=findloc(seam.and..not.rim,.true.,dim=1)
        call pin_geometry_control(edit,point,.true.)
        manual=edit%pinned
        call set_deformation_boundary_pin(document,edit,left,2,.true.,error)
        call check_error()
        call set_deformation_boundary_pin(document,edit,left,5,.true.,error)
        call check_error()
        if(any(edit%pinned.neqv.(seam.or.rim.or.manual)))error stop 'Face and manual pins must combine'
        call set_deformation_boundary_pin(document,edit,left,2,.false.,error)
        call check_error()
        if(any(edit%pinned.neqv.(rim.or.manual)))error stop 'Removing one face must keep overlapping and manual pins'
        net=edit%lattice%volume%get_Xc()
        net(:,3)=net(:,3)+0.1_rk
        call edit%lattice%volume%modify_Xc(net)
        call preview_deformation_edit(edit,error)
        call check_error()
        do i=1,size(edit%pinned)
            if(.not.edit%pinned(i))cycle
            if(any(edit%mapped(i,:)/=edit%original(i,:)))error stop 'Pinned control moved in preview'
        end do
        if(all(edit%mapped==edit%original))error stop 'Unpinned controls should respond'
        if(stamp/=document_undo_stamp(document))error stop 'Toggling pins must not publish the preview'
        call set_deformation_boundary_pin(document,edit,left,7,.true.,error)
        if(len(error)==0.or.any(edit%pinned.neqv.(rim.or.manual)))error stop 'Invalid face altered pin state'
    end subroutine check_boundary_pins

    subroutine check_explicit_canvas_choices()
        use studio_state, only: studio_t,canvas_build_ready,canvas_profile_target
        use studio_commands, only: canvas_revolve_command
        use studio_selection, only: selection_patch,pick_face
        type(studio_t) :: state
        type(selection_target_t) :: picked

        state%canvas_only=.true.
        state%viewport_feature=[3,1,pick_face,4]
        picked=canvas_profile_target(state,selection_target_t(selection_patch,1,3))
        if(picked%feature/=0.or.picked%item/=0)error stop 'Canvas substituted a hovered face for the selected volume'
        picked=canvas_profile_target(state,selection_target_t(selection_patch,1,3,item=2,feature=pick_face))
        if(picked%item/=2)error stop 'Canvas did not retain the explicitly selected face'
        state%canvas_build%command=canvas_revolve_command
        state%canvas_build%picks%items=[selection_target_t(selection_patch,1,1),selection_target_t(selection_patch,2,1)]
        state%canvas_build%axis_valid=.true.
        if(canvas_build_ready(state%canvas_build))error stop 'Revolve assumed an angle without user input'
        state%canvas_build%sweep_angle=-37.25_rk
        if(.not.canvas_build_ready(state%canvas_build))error stop 'Revolve did not accept the chosen signed angle'
    end subroutine check_explicit_canvas_choices

    subroutine check_curved_face_pull()
        use, intrinsic :: iso_fortran_env, only: int64
        use studio_forcad, only: tube_shape
        use studio_deformation_edit, only: deformation_edit,begin_deformation_edit,prepare_surface_grab, &
            surface_pull_frame,set_deformation_boundary_pin,preview_validated_deformation,apply_deformation_edit
        use studio_edit_history, only: document_undo_stamp
        type(studio_document_t) :: project
        type(deformation_edit) :: edit
        type(document_undo_result_t) :: undo
        real(rk) :: anchor(3),normal(3),uv(3),point(3),parameters(3),moved(3),site(3),delta(3)
        real(rk),allocatable :: baseline(:,:),influence(:)
        real(rk),parameter :: pull=0.025_rk
        integer :: rank,id,i
        integer(int64) :: before
        logical :: changed,site_valid

        call reset_project_document(project,.false.)
        call construct_studio_primitive(tube_shape,'Curved face',[0.0_rk,0.0_rk,0.0_rk],[1.0_rk,2.0_rk,2.0_rk], &
            rank,id,error,catalog=project%patches)
        call check_error()
        call begin_deformation_edit(project,rank,[id],0,edit,error)
        call check_error()
        call set_deformation_boundary_pin(project,edit,id,3,.true.,error)
        call check_error()
        call surface_pull_frame(project,edit,1,3,anchor,normal,uv,error)
        if(len(error)==0)error stop 'A pinned curved face must not offer a pull'
        call surface_pull_frame(project,edit,1,4,anchor,normal,uv,error)
        call check_error()
        if(abs(norm2(anchor(:2))-2.0_rk)>1.0e-8_rk.or.dot_product(anchor(:2),normal(:2))<1.999_rk)then
            error stop 'The face handle must follow the actual outer cylindrical normal'
        end if

        site=[0.35_rk,1.0_rk,0.65_rk]
        call surface_pull_frame(project,edit,1,4,anchor,normal,uv,error,site=site,site_valid=site_valid)
        call check_error()
        if(.not.site_valid.or.any(uv/=site))error stop 'Pull silently changed the picked site'
        call prepare_surface_grab(project,edit,1,4,anchor,3.0_rk,point,influence,error,uv,parameters)
        call check_error()
        baseline=edit%lattice%volume%get_Xc()
        delta=pull*[0.3_rk,-0.4_rk,0.5_rk]
        call edit%lattice%move_grab(baseline,influence,delta,error)
        call check_error()
        call preview_validated_deformation(project,edit,error)
        call check_error()
        moved=evaluate_preview_volume(edit%candidates(1)%geometry,parameters, &
            'Face pull must keep the NURBS volume')
        if(norm2(moved-point-delta)>1.0e-8_rk)error stop 'The picked face did not follow the custom direction'
        do i=1,size(edit%pinned)
            if(edit%pinned(i))then
                if(any(edit%mapped(i,:)/=edit%original(i,:)))error stop 'A pinned face moved'
            end if
        end do
        before=document_undo_stamp(project)
        call apply_deformation_edit(project,edit,changed,error)
        call check_error()
        if(.not.changed)error stop 'The curved pull should commit'
        call undo_document_edit(project,undo)
        if(.not.undo%changed.or.document_undo_stamp(project)/=before)error stop 'One Undo must reverse the curved pull'
    end subroutine check_curved_face_pull

    subroutine check_lattice_member_evaluation()
        use forcad, only: nurbs_control_lattice
        type(nurbs_control_lattice) :: lattice
        real(rk) :: points(9,3)
        real(rk),allocatable :: full(:,:),member(:,:),weights(:),response(:)
        logical :: movable(9),pinned(9)
        integer :: i

        do i=1,size(points,1)
            points(i,:)=[real(i,rk),real(mod(i,3),rk),real(mod(i,2),rk)]
        end do
        movable=[.true.,.false.,.true.,.false.,.false.,.true.,.false.,.true.,.true.]
        pinned=.false.
        pinned(6)=.true.
        call lattice%fit(points,error,movable=movable)
        call check_error()
        lattice%volume=lattice%volume%reparameterize(2,-2.0_rk,3.0_rk)
        if(.not.lattice%volume%is_valid())error stop 'Could not change the lattice domain'
        call lattice%volume%modify_Wc(1.7_rk,14)
        call lattice%grab_influence(points(8,:),10.0_rk,weights,error)
        call check_error()
        call lattice%move_grab(lattice%volume%get_Xc(),weights,[0.25_rk,0.0_rk,0.0_rk],error)
        call check_error()
        call lattice%evaluate(full,error,pinned)
        call check_error()
        call lattice%evaluate(member,error,pinned(6:8),first=6,last=8)
        call check_error()
        if(any(shape(member)/=[3,3]))error stop 'The lattice returned the wrong member shape'
        if(any(abs(member-full(6:8,:))>256.0_rk*epsilon(1.0_rk)))error stop 'Local and full lattice evaluations differ'
        if(any(member(:2,:)/=points(6:7,:)))error stop 'A pinned or inactive local row moved'
        if(abs(member(3,1)-points(8,1))<=epsilon(1.0_rk))error stop 'The active local row did not move'
        allocate(response(3))
        call lattice%grab_response(weights,6,pinned(6:8),response,error)
        call check_error()
        if(any(response(:2)/=0.0_rk).or.response(3)<=0.0_rk)error stop 'The member grip response is wrong'
        call lattice%evaluate(member,error,first=4,last=5)
        call check_error()
        if(any(shape(member)/=[2,3]))error stop 'An inactive range returned the wrong shape'
        if(any(member/=points(4:5,:)))error stop 'An inactive range moved'
        call lattice%evaluate(member,error,first=6)
        if(len(error)==0.or.allocated(member))error stop 'The evaluator accepted an incomplete range'
    end subroutine check_lattice_member_evaluation

    subroutine check_exact_surface_grab()
        use, intrinsic :: iso_fortran_env, only: int64
        use studio_deformation_edit, only: deformation_edit,begin_deformation_edit,prepare_surface_grab, &
            set_deformation_boundary_pin,preview_validated_deformation
        use studio_edit_history, only: document_undo_stamp
        type(deformation_edit) :: edit
        real(rk),parameter :: query(3)=[0.35_rk,0.55_rk,1.0_rk],delta(3)=[0.04_rk,0.03_rk,0.05_rk]
        real(rk) :: exact(3),parameter(3),achieved(3),unused(3)
        real(rk),allocatable :: baseline(:,:),influence(:)
        integer(int64) :: stamp
        integer :: i

        stamp=document_undo_stamp(document)
        call begin_deformation_edit(document,kind,[left,right],first,edit,error)
        call check_error()
        call edit%lattice%volume%modify_Wc(1.7_rk,14)
        call set_deformation_boundary_pin(document,edit,left,5,.true.,error)
        call check_error()
        call set_deformation_boundary_pin(document,edit,right,5,.true.,error)
        call check_error()
        call prepare_surface_grab(document,edit,1,6,query,1.4_rk,exact,influence,error,query,parameter)
        call check_error()
        baseline=edit%lattice%volume%get_Xc()
        call edit%lattice%move_grab(baseline,influence,delta,error)
        call check_error()
        call preview_validated_deformation(document,edit,error)
        call check_error()
        achieved=evaluate_preview_volume(edit%candidates(1)%geometry,parameter, &
            'Exact grab did not retain the native volume')
        if(maxval(abs(achieved-exact-delta))>1024.0_rk*epsilon(1.0_rk))error stop 'Exact surface grab did not follow'
        do i=1,size(edit%pinned)
            if(.not.edit%pinned(i))cycle
            if(any(edit%mapped(i,:)/=edit%original(i,:)))error stop 'Calibrated grab moved a pinned control'
        end do
        call prepare_surface_grab(document,edit,1,5,query*[1.0_rk,1.0_rk,0.0_rk],1.4_rk,unused,influence,error, &
            query*[1.0_rk,1.0_rk,0.0_rk])
        if(len(error)==0.or.allocated(influence))error stop 'Grab was allowed on a pinned face'
        if(stamp/=document_undo_stamp(document))error stop 'Exact grab should not publish its preview'
    end subroutine check_exact_surface_grab

    function evaluate_preview_volume(native,parameters,diagnostic) result(point)
        use forcad, only: nurbs_volume
        class(*),allocatable,intent(in) :: native
        real(rk),intent(in) :: parameters(3)
        character(*),intent(in) :: diagnostic
        real(rk) :: point(3)

        if(.not.allocated(native))error stop diagnostic
        select type(native)
        type is(nurbs_volume)
            point=native%cmp_Xg(parameters)
        class default
            error stop diagnostic
        end select
    end function evaluate_preview_volume

    subroutine check_lattice_pages(edit)
        use qt, only: QJsonObject,QJsonArray
        use studio_state, only: studio_t
        use studio_deformation_edit, only: deformation_edit
        use studio_mcp_transforms, only: handle_deformation_request
        type(deformation_edit),intent(in) :: edit
        type(studio_t) :: studio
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
