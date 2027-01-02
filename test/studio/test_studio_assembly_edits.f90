module test_studio_assembly_edits
    use test_studio_checks, only: check_result, setup_failed
    use forcad_core, only: rk
    use forcad_studio_edit_history, only: document_undo_result_t, undo_document_edit, redo_document_edit
    use forunittest, only: unit_tests
    use forcad_studio_core_primitives, only: box_shape
    use forcad_studio_construction, only: construct_studio_primitive
    use forcad_studio_document, only: studio_document_t
    use forcad_studio_project_file, only: reset_project_document, save_project_document, open_project_document
    use forcad_studio_selection, only: selection_target_t, selection_assembly
    use forcad_studio_document_delete, only: delete_document_selection
    use forcad_studio_mesh_ops, only: mesh_source_t, mesh_publication_t, read_document_mesh_source, &
        generate_document_mesh
    use forcad_studio_multipatch, only: multipatch_draft, multipatch_join
    use forcad_studio_patch_groups, only: save_multipatch, count_multipatches
    use test_studio_multipatch_edits, only: check_quality_report, check_face_inheritance, check_mesh_split, &
        check_wrapped_volume, check_independent_joins
    use test_studio_construction_edits, only: check_working_frames, check_nurbs_construction, check_picked_fill, &
        check_extension_review
    use test_studio_refinement_edits, only: check_refinement_inputs, check_connected_extension
    use test_studio_pattern_edits, only: check_geometry_patterns, check_linked_patterns
    use test_studio_assistant_inspection, only: check_assistant_changes, check_assistant_assembly_inspection, &
        check_assistant_mesh_preview
    use test_studio_assistant_construction, only: check_profile_construction
    use test_studio_deformation_edits, only: check_deformation_edit, check_planar_deformation_source, &
        check_deformation_ranks
    implicit none(type, external)
    private

    integer, parameter, public :: assembly_edits_checks = 677
    public :: run_assembly_edits_tests

    character(*), parameter :: check_group = 'studio_assembly_edits'

contains

    subroutine run_assembly_edits_tests(ut, ti, output_dir)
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
        call document%set_directory(output_dir)
        call construct_studio_primitive(box_shape,'Block',[0.0_rk,0.0_rk,0.0_rk],[2.0_rk,1.0_rk,1.0_rk], &
            kind,left,error,catalog=document%patches)
        if (setup_failed(ut, ti, check_group, error)) return
        call document%patches%rename(kind,left,'Renamed block',error)
        if (setup_failed(ut, ti, check_group, error)) return
        call undo_document_edit(document,undone)
        call check_result(ut, ti, check_group, 'Undo patch rename', undone%changed)
        call check_result(ut, ti, check_group, &
            'Undo must restore the original patch name', document%patches%patch_name(kind,left)=='Block')
        call check_result(ut, ti, check_group, 'Redo patch rename', redo_document_edit(document))
        call check_result(ut, ti, check_group, &
            'Redo must restore the edited patch name', document%patches%patch_name(kind,left)=='Renamed block')
        call document%patches%split(kind,1,0.5_rk,right,error,patch_id=left)
        if (setup_failed(ut, ti, check_group, error)) return
        assembly%kind = kind
        assembly%members = [left,right]
        assembly%joins = [multipatch_join(patch_a=left,side_a=2,patch_b=right,side_b=1)]
        first = 0
        second = 0
        call save_group(first,'First')
        call save_group(second,'Second')
        call save_project_document(document,path,error,remember_path=.true.)
        if (setup_failed(ut, ti, check_group, error)) return
        call check_result(ut, ti, check_group, 'Clean project after save', .not.document%modified())
        call check_geometry_patterns(ut, ti, document, kind, left, first, second)
        call check_result(ut, ti, check_group, &
            'Undo pattern keeps saved visibility before first redraw', &
            .not.document%modified())
        call check_assistant_changes(ut, ti, output_dir, path, left)
        call check_assistant_assembly_inspection(ut, ti, path, left, right, first, second)
        call check_assistant_mesh_preview(ut, ti, path, left, right, first)
        call check_connected_extension(ut, ti, path, left, right, first)
        call check_nurbs_construction(ut, ti, output_dir)
        call check_refinement_inputs(ut, ti, output_dir)
        call check_wrapped_volume(ut, ti, output_dir)
        call check_mesh_split(ut, ti, output_dir)
        call check_face_inheritance(ut, ti, output_dir)

        selected = [selection_target_t(category=selection_assembly,id=first),selection_target_t(category=selection_assembly, &
            id=second)]
        call delete_document_selection(document,selected,removed,error)
        if (setup_failed(ut, ti, check_group, error)) return
        call check_result(ut, ti, check_group, 'Both unmeshed assemblies must be deleted', &
            removed==2 .and. count_multipatches(document%multipatches)==0)
        call check_result(ut, ti, check_group, &
            'Bulk assembly deletion must mark the project as changed', document%modified())
        call undo_document_edit(document,undone)
        call check_result(ut, ti, check_group, &
            'Undo must return to the saved assemblies', undone%changed .and. .not.document%modified())
        call check_result(ut, ti, check_group, 'Redo bulk deletion', redo_document_edit(document))
        call check_result(ut, ti, check_group, 'Redone deletion must mark the project as changed', document%modified())
        call save_project_document(document,path,error,remember_path=.true.)
        if (setup_failed(ut, ti, check_group, error)) return
        call undo_document_edit(document,undone)
        call check_result(ut, ti, check_group, &
            'Undo after save must report unsaved changes', undone%changed .and. document%modified())
        call check_result(ut, ti, check_group, 'Redo saved deletion', redo_document_edit(document))
        call check_result(ut, ti, check_group, 'Redo must return to the saved deletion', .not.document%modified())
        call undo_document_edit(document,undone)

        call mesh_group(first)
        call mesh_group(second)
        call check_profile_construction(ut, ti, output_dir, path)
        call check_deformation_edit(ut, ti, document, kind, left, right, first)
        call check_result(ut, ti, check_group, 'Expected a conforming mesh', allocated(document%meshes(1)%connected_cells))
        deallocate(assembly%joins)
        call save_group(first,'First')
        call check_result(ut, ti, check_group, 'Removed join must invalidate the welded mesh', .not.document%mesh_valid(1))
        call check_result(ut, ti, check_group, 'Unedited assembly mesh must remain current', document%mesh_valid(2))
        call save_project_document(document,path,error)
        if (setup_failed(ut, ti, check_group, error)) return
        call open_project_document(reopened,path,error)
        if (setup_failed(ut, ti, check_group, error)) return
        call check_result(ut, ti, check_group, 'Reopening must preserve stale connectivity', .not.reopened%mesh_valid(1))
        call undo_document_edit(document,undone)
        call check_result(ut, ti, check_group, &
            'Undo must restore the welded interface', undone%changed .and. document%mesh_valid(1))
        call check_result(ut, ti, check_group, 'Redo join removal', redo_document_edit(document))
        call check_result(ut, ti, check_group, 'Redo must invalidate the conforming mesh', .not.document%mesh_valid(1))
        call undo_document_edit(document,undone)
        assembly%joins = document%multipatches%groups(first)%definition%joins
        call save_group(first,'Renamed')
        call check_source(document,1,first,'Renamed')
        call check_source(document,2,second,'Second')
        call undo_document_edit(document,undone)
        call check_result(ut, ti, check_group, 'Undo assembly rename', undone%changed)
        call check_source(document,1,first,'First')
        call check_result(ut, ti, check_group, 'Redo assembly rename', redo_document_edit(document))
        call check_source(document,1,first,'Renamed')
        call save_project_document(document,path,error,remember_path=.true.)
        if (setup_failed(ut, ti, check_group, error)) return
        call open_project_document(reopened,path,error)
        if (setup_failed(ut, ti, check_group, error)) return
        call check_source(reopened,1,first,'Renamed')
        call check_source(reopened,2,second,'Second')
        source = read_document_mesh_source(reopened,kind,0,0,1)
        call generate_document_mesh(reopened,source,[3,3,3],.true.,1,publication,error)
        if (setup_failed(ut, ti, check_group, error)) return
        call check_result(ut, ti, check_group, &
            'Remesh must replace only the renamed assembly mesh', publication%remeshed .and. size(reopened%meshes)==2)
        call check_working_frames(ut, ti, output_dir)
        call check_quality_report(ut, ti, path, kind, first)
        call check_picked_fill(ut, ti, output_dir)
        call check_extension_review(ut, ti, path, right, first)
        call check_partial_join_edit()
        call check_independent_joins(ut, ti, output_dir)
        call check_deformation_ranks(ut, ti, output_dir)
        call check_linked_patterns(ut, ti, output_dir)
        call check_planar_deformation_source(ut, ti, output_dir)

    contains

        subroutine check_partial_join_edit()
            type(multipatch_join) :: joins(2)
            integer :: third

            call document%patches%split(kind,1,0.75_rk,third,error,patch_id=right)
            if (setup_failed(ut, ti, check_group, error)) return
            joins = [multipatch_join(patch_a=left,side_a=2,patch_b=right,side_b=1), &
                     multipatch_join(patch_a=right,side_a=2,patch_b=third,side_b=1)]
            assembly%members = [left,right,third]
            assembly%joins = joins
            call save_group(first,'Renamed')
            call mesh_group(first)
            assembly%joins = joins(2:1:-1)
            call save_group(first,'Renamed')
            call check_result(ut, ti, check_group, &
                'Reordering joins must preserve the same connectivity', document%mesh_valid(1))
            assembly%joins = joins(1:1)
            call save_group(first,'Renamed')
            call check_result(ut, ti, check_group, &
                'Removing one of two joins must invalidate the welded mesh', .not.document%mesh_valid(1))
            call mesh_group(first)
            call check_result(ut, ti, check_group, 'Remeshing must use the remaining join', document%mesh_valid(1))
            assembly%joins = joins(2:2)
            call save_group(first,'Renamed')
            call check_result(ut, ti, check_group, &
                'Moving the welded interface must invalidate the mesh', .not.document%mesh_valid(1))
            call undo_document_edit(document,undone)
            call check_result(ut, ti, check_group, 'Undo must restore the matching single join', document%mesh_valid(1))
            call undo_document_edit(document,undone)
            call check_result(ut, ti, check_group, &
                'Undo remesh must restore the stale two-join mesh', .not.document%mesh_valid(1))
            call undo_document_edit(document,undone)
            call check_result(ut, ti, check_group, 'Undo join removal must restore the two-join mesh', document%mesh_valid(1))
        end subroutine check_partial_join_edit

        subroutine save_group(id,name)
            integer, intent(inout) :: id
            character(*), intent(in) :: name

            assembly%name = name
            call save_multipatch(document%multipatches,id,assembly,error,catalog=document%patches,meshes=document%meshes)
            if (setup_failed(ut, ti, check_group, error)) return
        end subroutine save_group

        subroutine mesh_group(id)
            integer, intent(in) :: id

            source = read_document_mesh_source(document,kind,0,id,0)
            call generate_document_mesh(document,source,[2,2,2],.true.,0,publication,error)
            if (setup_failed(ut, ti, check_group, error)) return
        end subroutine mesh_group

        subroutine check_source(model,mesh_id,id,name)
            type(studio_document_t), intent(in) :: model
            integer, intent(in) :: mesh_id,id
            character(*), intent(in) :: name
            type(mesh_source_t) :: linked

            call check_result(ut, ti, check_group, 'Assembly mesh retains its source', model%mesh_valid(mesh_id))
            linked = read_document_mesh_source(model,kind,0,0,mesh_id)
            call check_result(ut, ti, check_group, &
                'Remeshing resolves the correct assembly', linked%assembly_id==id .and. size(linked%members)==2)
            call check_result(ut, ti, check_group, &
                'Remesh source members match the assembly', .not.any(linked%members/=[left,right]))
            call check_result(ut, ti, check_group, &
                'Stored source name matches the assembly', model%meshes(mesh_id)%source_group==name)
        end subroutine check_source
    end subroutine run_assembly_edits_tests

end module test_studio_assembly_edits
