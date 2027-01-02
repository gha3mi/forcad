module test_studio_deformation_edits
    use test_studio_checks, only: check_result, setup_failed, fail_case
    use forcad_studio_state, only: studio_t, initialize_state
    use fordebug, only: debug
    use forcad_core, only: frame_t => frame, curve_t => curve, rk
    use qt, only: QJsonArray, QJsonDocument, QJsonDocument_fromJson, QJsonObject
    use forcad_studio_patch, only: studio_native_patch, single_patch_controls
    use forcad_studio_edit_history, only: document_undo_result_t, undo_document_edit, redo_document_edit, &
        document_undo_stamp
    use forunittest, only: unit_tests
    use forcad_studio_core_primitives, only: box_shape, rectangle_shape, line_shape
    use forcad_studio_construction, only: construct_studio_primitive
    use forcad_studio_document, only: studio_document_t
    use forcad_studio_project_file, only: reset_project_document
    use forcad_studio_scene, only: texture_anchor_frame
    use forcad_studio_multipatch, only: multipatch_draft, multipatch_join
    use forcad_studio_patch_groups, only: save_multipatch
    use, intrinsic :: iso_fortran_env, only: int64
    use forcad_studio_mcp_transforms, only: handle_deformation_request
    use forcad_studio_deform_edit, only: deformation_edit, begin_deformation_edit, preview_deformation_edit, &
        apply_deformation_edit, edit_lattice_structure
    use test_studio_edit_fixtures, only: attach_shared_texture
    implicit none(type, external)
    private

    public :: check_deformation_edit, check_planar_deformation_source, check_deformation_ranks

    character(*), parameter :: check_group = 'studio_deformation_edits'

contains

    subroutine check_deformation_edit(ut, ti, document, kind, left, right, first)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(studio_document_t), intent(inout) :: document
        integer, intent(in) :: kind, left, right, first
        character(:), allocatable :: error
        type(document_undo_result_t) :: undone
        type(deformation_edit) :: edit
        type(single_patch_controls) :: controls
        type(debug) :: issue
        integer(int64) :: stamp
        real(rk),allocatable :: net(:,:)
        integer :: i,last
        logical :: changed

        stamp=document_undo_stamp(document)
        call begin_deformation_edit(document,kind,[left,right],first,edit,error)
        if (setup_failed(ut, ti, check_group, error)) return
        call apply_deformation_edit(document,edit,changed,error)
        if (setup_failed(ut, ti, check_group, error)) return
        call check_result(ut, ti, check_group, &
            'An unchanged lattice adds no Undo entry', .not.changed .and. stamp==document_undo_stamp(document))
        call check_lattice_pages(ut, ti, edit)
        edit%document_revision=edit%document_revision+1
        call apply_deformation_edit(document,edit,changed,error,evaluated=.true.,diagnostic=issue)
        call check_result(ut, ti, check_group, 'Stale deformation preserves geometry and mesh', &
            issue%get_code()==2028.and..not.changed.and.stamp==document_undo_stamp(document).and.document%mesh_valid(1))
        edit%document_revision=document%document_revision
        net=edit%lattice%volume%control_points()
        net(:,3)=net(:,3)+0.25_rk*net(:,1)
        call edit%lattice%volume%set_control_points(net)
        call preview_deformation_edit(edit,error)
        if (setup_failed(ut, ti, check_group, error)) return
        call check_result(ut, ti, check_group, 'Lattice preview preserves the document', &
            stamp==document_undo_stamp(document) .and. document%mesh_valid(1))
        call apply_deformation_edit(document,edit,changed,error)
        if (setup_failed(ut, ti, check_group, error)) return
        call check_result(ut, ti, check_group, &
            'Lattice must invalidate the old mesh', changed .and. .not.document%mesh_valid(1))
        do i=1,2
            call document%patches%read_controls(kind,controls,edit%ids(i))
            last=edit%members(i)%last
            call check_result(ut, ti, check_group, 'Deformation updates the expected controls', &
                .not.any(controls%points/=transpose(edit%mapped(edit%members(i)%first:last,:))))
        end do
        call undo_document_edit(document,undone)
        call check_result(ut, ti, check_group, &
            'All lattice members need one Undo', undone%changed .and. stamp==document_undo_stamp(document))
        call check_result(ut, ti, check_group, 'Undo must restore the previous mesh', document%mesh_valid(1))
        call check_result(ut, ti, check_group, 'Redo lattice', redo_document_edit(document))
        call check_result(ut, ti, check_group, 'Redo must invalidate the previous mesh', .not.document%mesh_valid(1))
        call undo_document_edit(document,undone)
        call begin_deformation_edit(document,kind,[left],0,edit,error)
        if (setup_failed(ut, ti, check_group, error)) return
        net=edit%lattice%volume%control_points()
        net(:,1)=net(:,1)+0.5_rk
        call edit%lattice%volume%set_control_points(net)
        call apply_deformation_edit(document,edit,changed,error)
        call check_result(ut, ti, check_group, 'Deformation preserves the connected seam', &
            .not.changed .and. len(error)>0 .and. stamp==document_undo_stamp(document))
    end subroutine check_deformation_edit

    subroutine check_lattice_pages(ut, ti, edit)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        character(:), allocatable :: error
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
        if (setup_failed(ut, ti, check_group, error)) return
        call check_result(ut, ti, check_group, 'Independent control page', &
            .not.result%contains('handles') .and. result%intValue('next_control_offset')==1)
        call result%delete()
        result=QJsonObject()
        call args%insert('handle_offset',2)
        call args%insert('handle_limit',1)
        call handle_deformation_request(studio,args,result,error,.true.)
        if (setup_failed(ut, ti, check_group, error)) return
        page=result%arrayValue('handles')
        item=page%objectAt(0)
        xyz=item%arrayValue('position')
        call check_result(ut, ti, check_group, 'Independent handle page', &
            page%size()==1 .and. item%intValue('id')==3 .and. result%intValue('next_handle_offset')==3)
        do axis=1,3
            call check_result(ut, ti, check_group, &
                'Paged handle coordinates', xyz%doubleAt(axis-1)==edit%lattice%volume%control_points(3,axis))
        end do
        call check_result(ut, ti, check_group, 'Paged handle weight', item%doubleValue('weight')==1.0_rk)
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
        call check_result(ut, ti, check_group, 'Rejected lattice reduction blocks subsequent handle edits', &
            index(error,'edits[1]')>0.and.item%intValue('code')==1136.and.item%stringValue('severity')=='warning'.and. &
            .not.result%contains('handles').and. &
            all(studio%deformation%draft%lattice%volume%control_points()==edit%lattice%volume%control_points()))
        call item%delete()
        call result%delete()
        call args%delete()
        call json%delete()

        json=QJsonDocument_fromJson('{"edits":[{"handle":1,"offset":[0,0,1]},{"handle":1,"row":"u","weight":0}]}')
        args=json%object()
        result=QJsonObject()
        call handle_deformation_request(studio,args,result,error,.true.)
        item=result%objectValue('diagnostic')
        call check_result(ut, ti, check_group, &
            'Failed row edit retains Core cause and identifies the handle', &
            item%intValue('code')==1003.and.item%stringValue('location')=='edit_handle'.and. &
            result%intValue('edit_index')==1.and.result%intValue('handle')==1.and.result%stringValue('row')=='u'.and. &
            all(studio%deformation%draft%lattice%volume%control_points()==edit%lattice%volume%control_points()))
        call item%delete()
        call result%delete()
        call args%delete()
        call json%delete()
    end subroutine check_lattice_pages

    subroutine check_planar_deformation_source(ut, ti, output_dir)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        character(*), intent(in) :: output_dir
        character(:), allocatable :: error
        type(document_undo_result_t) :: undone
        type(studio_document_t) :: model
        type(studio_native_patch) :: source_patches(1)
        type(curve_t) :: curve
        type(deformation_edit) :: edit
        class(*),allocatable :: stored
        real(rk),parameter :: xy(3,2)=reshape([0,2,4,0,1,0],[3,2]),weights(3)=[1,2,1]
        integer :: rank,id
        integer(int64) :: before
        logical :: changed

        call reset_project_document(model,.false.)
        call model%set_directory(output_dir)
        call curve%define(points=xy,weights=weights,degree=2,counts=3)
        allocate(source_patches(1)%geometry,source=curve)
        call model%patches%publish(source_patches,['Planar curve'],rank,id,error)
        if (setup_failed(ut, ti, check_group, error)) return
        call begin_deformation_edit(model,rank,[id],0,edit,error)
        if (setup_failed(ut, ti, check_group, error)) return
        call check_result(ut, ti, check_group, 'Planar embedding preserves physical coordinates', &
            .not.any(edit%original(:,1:2)/=xy) .and. .not.any(edit%original(:,3)/=0))
        before=document_undo_stamp(model)
        call apply_deformation_edit(model,edit,changed,error)
        if (setup_failed(ut, ti, check_group, error)) return
        call check_result(ut, ti, check_group, &
            'Fitting a planar source adds no Undo entry', .not.changed .and. document_undo_stamp(model)==before)
        call edit%lattice%edit_handle(1,error,row=1,offset=[0.0_rk,0.0_rk,5.0_rk])
        if (setup_failed(ut, ti, check_group, error)) return
        call apply_deformation_edit(model,edit,changed,error)
        if (setup_failed(ut, ti, check_group, error)) return
        call check_result(ut, ti, check_group, &
            'The edited planar control net moves out of XY', changed .and. maxval(edit%mapped(:,3))>0.0_rk)
        call model%patches%copy_geometry(rank,id,stored)
        select type(stored)
        type is(curve_t)
            call check_result(ut, ti, check_group, 'Spatial edit preserves control data', &
                .not.any(stored%control_points()/=edit%mapped) .and. .not.any(stored%stored_weights()/=weights))
            call check_result(ut, ti, check_group, 'Spatial edit preserves the basis', &
                .not.any(stored%knots()/=curve%knots()) .and. stored%degree()==curve%degree())
        class default
            call fail_case(ut, ti, check_group, 'Planar source lost its curve type')
            return
        end select
        call check_result(ut, ti, check_group, &
            'Publishing preserves the original two-coordinate curve', .not.any(curve%control_points()/=xy))
        call undo_document_edit(model,undone)
        call check_result(ut, ti, check_group, &
            'The planar deformation needs one Undo', undone%changed .and. document_undo_stamp(model)==before)
    end subroutine check_planar_deformation_source

    subroutine check_deformation_ranks(ut, ti, output_dir)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        character(*), intent(in) :: output_dir
        character(:), allocatable :: error
        type(document_undo_result_t) :: undone
        type(debug) :: issue
        type(studio_document_t) :: model
        type(deformation_edit) :: edit
        type(multipatch_draft) :: group
        type(single_patch_controls) :: controls
        integer,parameter :: primitive(3)=[line_shape,rectangle_shape,box_shape]
        real(rk),allocatable :: handles(:,:)
        real(rk),allocatable :: before(:,:)
        integer :: rank,p,id,other,g,axis
        type(frame_t) :: placement
        logical :: changed,valid

        call reset_project_document(model,.false.)
        call model%set_directory(output_dir)
        do rank=1,3
            call construct_studio_primitive(primitive(rank),'Lattice fixture',[0.0_rk,0.0_rk,0.0_rk],[2.0_rk,1.0_rk,1.0_rk], &
                p,id,error,catalog=model%patches)
            if (setup_failed(ut, ti, check_group, error)) return
            call check_result(ut, ti, check_group, 'Primitive has the expected rank', p==rank)
            call begin_deformation_edit(model,p,[id],0,edit,error,reshape([id,1],[2,1]))
            if (setup_failed(ut, ti, check_group, error)) return
            axis=rank
            call edit_lattice_structure(edit,'domain',axis,error,-2.0_rk,upper=2.0_rk)
            if (setup_failed(ut, ti, check_group, error)) return
            call edit_lattice_structure(edit,'insert',axis,error,0.25_rk)
            if (setup_failed(ut, ti, check_group, error)) return
            call check_result(ut, ti, check_group, &
                'Knot insertion adds a lattice control row', edit%lattice%volume%control_count(axis)==4)
            call edit_lattice_structure(edit,'elevate',axis,error)
            if (setup_failed(ut, ti, check_group, error)) return
            call check_result(ut, ti, check_group, 'Elevation raises the lattice degree', edit%lattice%volume%degree(axis)==3)
            call edit_lattice_structure(edit,'reduce',axis,error)
            if (setup_failed(ut, ti, check_group, error)) return
            call edit_lattice_structure(edit,'remove',axis,error,0.25_rk)
            if (setup_failed(ut, ti, check_group, error)) return
            call check_result(ut, ti, check_group, &
                'Remove the inserted lattice knot', edit%lattice%volume%control_count(axis)==3)
            call apply_deformation_edit(model,edit,changed,error)
            if (setup_failed(ut, ti, check_group, error)) return
            call check_result(ut, ti, check_group, 'Editing only the fitted basis adds no Undo entry', .not.changed)
            handles=edit%lattice%volume%control_points()
            handles(:,3)=handles(:,3)+0.25_rk
            call edit%lattice%volume%set_control_points(handles)
            call apply_deformation_edit(model,edit,changed,error)
            if (setup_failed(ut, ti, check_group, error)) return
            call check_result(ut, ti, check_group, 'Edit the selected control', changed)
            call model%patches%read_controls(p,controls,id)
            call check_result(ut, ti, check_group, &
                'Unselected controls stay fixed', .not.any(controls%points(:,2:)/=transpose(edit%original(2:,:))))
            call check_result(ut, ti, check_group, 'Lattice uses the local displacement', &
                abs(controls%points(3,1)-edit%original(1,3)-0.25_rk)<=1.0e-12_rk)
            call undo_document_edit(model,undone)
            call check_result(ut, ti, check_group, 'Undo a single-patch deformation', undone%changed)
            call model%patches%split(p,1,0.5_rk,other,error,patch_id=id)
            if (setup_failed(ut, ti, check_group, error)) return
            group%name='Joined lattice fixture '//achar(48+rank)
            group%kind=p
            group%members=[id,other]
            group%joins=[multipatch_join(patch_a=id,side_a=2,patch_b=other,side_b=1)]
            g=0
            call save_multipatch(model%multipatches,g,group,error,catalog=model%patches)
            if (setup_failed(ut, ti, check_group, error)) return
            if(p==3)call attach_shared_texture(ut, ti, model,id,other)
            call begin_deformation_edit(model,p,group%members,g,edit,error)
            if (setup_failed(ut, ti, check_group, error)) return
            handles=edit%lattice%volume%control_points()
            handles(:,3)=handles(:,3)+0.2_rk*handles(:,1)
            call edit%lattice%volume%set_control_points(handles)
            call edit%lattice%volume%set_weights(1.5_rk,14)
            call preview_deformation_edit(edit,error)
            if (setup_failed(ut, ti, check_group, error)) return
            before=edit%mapped
            call edit_lattice_structure(edit,'domain',axis,error,3.0_rk,upper=7.0_rk)
            if (setup_failed(ut, ti, check_group, error)) return
            call edit_lattice_structure(edit,'insert',axis,error,4.0_rk)
            if (setup_failed(ut, ti, check_group, error)) return
            call edit_lattice_structure(edit,'elevate',axis,error)
            if (setup_failed(ut, ti, check_group, error)) return
            call check_result(ut, ti, check_group, &
                'Refinement preserves each bound control of a weighted lattice', maxval(abs(edit%mapped-before))<=1.0e-11_rk)
            call edit_lattice_structure(edit,'move',axis,error,4.0_rk,upper=8.0_rk,diagnostic=issue)
            call check_result(ut, ti, check_group, 'Reject moving a knot outside the domain', &
                issue%get_code()==1110.and.error==issue%get_message().and.all(edit%lattice%volume%knots(axis)<=7.0_rk))
            call edit_lattice_structure(edit,'move',axis,error,4.0_rk,upper=4.5_rk,diagnostic=issue)
            if (setup_failed(ut, ti, check_group, error)) return
            call check_result(ut, ti, check_group, &
                'Knot groups preserve multiplicity', issue%ok.and.count(edit%lattice%volume%knots(axis)==4.5_rk)==2)
            call apply_deformation_edit(model,edit,changed,error)
            if (setup_failed(ut, ti, check_group, error)) return
            call check_result(ut, ti, check_group, &
                'The deformed multipatch stays valid', changed .and. model%multipatches%groups(g)%validation%valid)
            if(p==3)then
                call texture_anchor_frame(model%scene,model%patches,model%scene%library%items(1)%anchor,placement,valid)
                call model%patches%read_controls(p,controls,other)
                call check_result(ut, ti, check_group, &
                    'The shared texture follows the deformed anchor before a redraw',valid.and.placement%origin(3)>0.and. &
                    all(abs(placement%origin-controls%points(:,1))<1.0e-12_rk))
            end if
            call undo_document_edit(model,undone)
            call check_result(ut, ti, check_group, 'Undo the multipatch deformation', undone%changed)
            group%joins(1)%continuity=1
            group%joins(1)%geometric=.true.
            group%joins(1)%reparameterization=[1.0_rk]
            call save_multipatch(model%multipatches,g,group,error,catalog=model%patches)
            if (setup_failed(ut, ti, check_group, error)) return
            call check_result(ut, ti, check_group, 'The reference join is smooth', model%multipatches%groups(g)%validation%valid)
            call begin_deformation_edit(model,p,[id],0,edit,error)
            if (setup_failed(ut, ti, check_group, error)) return
            handles=edit%lattice%volume%control_points()
            where(handles(:,1)==minval(handles(:,1)))handles(:,3)=handles(:,3)+0.4_rk
            call edit%lattice%volume%set_control_points(handles)
            call apply_deformation_edit(model,edit,changed,error)
            call check_result(ut, ti, check_group, 'Reject broken tangent continuity', .not.changed .and. len(error)/=0)
        end do
    end subroutine check_deformation_ranks

end module test_studio_deformation_edits
