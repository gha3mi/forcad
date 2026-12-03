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
    call check_assistant_assembly_inspection()
    call check_assistant_mesh_preview()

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
    call check_quality_report()
    call check_construction_preview()
    call check_partial_join_edit()
    call check_deformation_ranks()
    call finish_history_storage()
    call folder%delete()

contains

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

    subroutine check_construction_preview()
        use qt, only: QJsonDocument,QJsonDocument_fromJson,QJsonObject
        use studio_state, only: studio_t
        use studio_mcp_construction, only: preview_model,build_model
        use studio_edit_history, only: document_undo_stamp
        use, intrinsic :: iso_fortran_env, only: int64
        type(studio_t) :: state
        type(QJsonDocument) :: json
        type(QJsonObject) :: args,result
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
    end subroutine

    subroutine check_assistant_assembly_inspection()
        use studio_mcp_interfaces, only: preview_interfaces,interface_preview_revision
        use studio_mcp_geometry_edits, only: assemble_patches
        use qt, only: QJsonObject,QJsonArray
        use studio_state, only: studio_t
        use studio_mcp_inspection, only: inspect_scene,inspect_assembly
        type(studio_t) :: studio
        type(QJsonObject) :: args,result,row
        type(QJsonArray) :: page
        character(:),allocatable :: revision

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
        if(result%stringValue('preview_revision')/=revision.or.interface_preview_revision(studio)/=revision)error stop 'Preview changed the project'
        page=result%arrayValue('items')
        row=page%objectAt(0)
        if(page%size()/=1.or.row%stringValue('status')/='matched'.or.row%intValue('saved_join_index')/=1)error stop 'Saved join preview'
        call row%delete()
        call page%delete()
        call result%delete()
        result=QJsonObject()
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
