program assembly_edits
    use qt_core_classes, only: QTemporaryDir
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

    folder = QTemporaryDir()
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
    call check_partial_join_edit()
    call finish_history_storage()
    call folder%delete()

contains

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
