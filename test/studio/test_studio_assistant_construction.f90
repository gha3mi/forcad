module test_studio_assistant_construction
    use test_studio_checks, only: check_result, require_result, setup_failed
    use forcad_studio_state, only: studio_t, initialize_state
    use forcad_studio_operations, only: execute_operation
    use forcad_core, only: frame_t => frame, curve_t => curve, surface_t => surface, rk
    use qt, only: QJsonArray, QJsonDocument, QJsonDocument_fromJson, QJsonObject
    use forcad_studio_edit_history, only: document_undo_result_t, undo_document_edit, document_undo_stamp
    use forcad_studio_mcp_construction, only: preview_model, build_model, construct_existing
    use forunittest, only: unit_tests
    use forcad_studio_core_primitives, only: line_shape
    use forcad_studio_core_evaluation, only: evaluate_patch
    use forcad_studio_construction, only: construct_studio_primitive
    use forcad_studio_selection, only: selection_target_t, selection_patch
    use forcad_studio_mcp_inspection, only: inspect_patch
    use, intrinsic :: iso_fortran_env, only: int64
    use forcad_studio_labels, only: integer_text
    use forcad_studio_ui, only: build_ui, new_studio_project
    use forcad_studio_coordinate_frames, only: frame_collection
    use forcad_studio_units, only: unit_mm
    use forcad_studio_mcp_transforms, only: pattern_selected
    use forcad_studio_live_viewport, only: save_viewport_image
    implicit none(type, external)
    private

    public :: check_profile_construction

    character(*), parameter :: check_group = 'studio_assistant_construction'

contains

    subroutine check_profile_construction(ut, ti, output_dir, lattice_path)
        use test_studio_working_frames, only: verify_assistant_lattice_frames
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        character(*), intent(in) :: output_dir
        character(*), intent(in) :: lattice_path
        type(studio_t),target :: state
        character(*),parameter :: profile='{"op":"nurbs","name":"Section","degrees":[1],'// &
            '"knots":[[0,0,1,1]],"points":[[1,0,0],[2,0,0]]}'
        character(*),parameter :: rail='{"op":"nurbs","name":"Rail","degrees":[2],"knots":[[0,0,0,1,1,1]],'// &
            '"points":[[1,0,0],[1,0,1],[0,0,1]],"weights":[1,0.7071067811865475,1]}'
        character(*),parameter :: middle='{"op":"nurbs","name":"Middle","degrees":[1],'// &
            '"knots":[[0,0,1,1]],"points":[[1,0,3],[2,0,3]]}'
        character(*),parameter :: last='{"op":"nurbs","name":"Last","degrees":[1],"knots":[[0,0,1,1]],"points":[[1,0,6],[2,0,6]]}'
        call initialize_state(state)
        call build_ui(state,empty_document=.true.)
        call new_studio_project(state,output_dir)
        call verify_profile_preview(ut, ti, output_dir, &
            state,'{"steps":['//profile//',{"op":"extrude","name":"Wall","source":1,"values":[2,0,0],'// &
            '"profile_frame":{"origin":[4,5,6],"x_direction":[0,1,0],"z_direction":[1,0,0]}}],"outputs":[2]}', &
            1.0_rk,[6.0_rk,7.0_rk,6.0_rk],0)
        call verify_profile_preview(ut, ti, output_dir, &
            state,'{"steps":['//profile//',{"op":"revolve","name":"Turn","source":1,'// &
            '"origin":[0,0,0],"values":[0,1,0],"angle":-90}],"outputs":[2]}',1.0_rk,[0.0_rk,0.0_rk,2.0_rk],0)
        call verify_profile_preview(ut, ti, output_dir, &
            state,'{"steps":['//profile//','//rail//',{"op":"sweep","name":"Follow","source":1,'// &
            '"spine":2,"follow_tolerance":0.001}],"outputs":[3]}',1.0_rk,[0.0_rk,0.0_rk,2.0_rk],3)
        call verify_profile_preview(ut, ti, output_dir, &
            state,'{"steps":['//profile//','//middle//','//last//',{"op":"loft","name":"Through",'// &
            '"sections":[1,2,3],"parameters":[-1,0.25,2],"match_sections":true}],"outputs":[4]}',0.25_rk,[2.0_rk,0.0_rk,3.0_rk],3)
        call verify_profile_preview(ut, ti, output_dir, &
            state,'{"steps":['//profile//','//rail//',{"op":"sweep","name":"Follow","source":1,'// &
            '"spine":2,"follow_tolerance":0.001,"reference":[0,0,1]}],"outputs":[3]}',1.0_rk,[0.0_rk,0.0_rk,0.0_rk],0,'parallel')
        call verify_profile_preview(ut, ti, output_dir, &
            state,'{"steps":['//profile//','//middle//','//last//',{"op":"loft","name":"Through",'// &
            '"sections":[1,2,3],"parameters":[0,0,1]}],"outputs":[4]}',0.0_rk,[0.0_rk,0.0_rk,0.0_rk],0,'increasing')
        call verify_construction_retry(ut, ti, state,profile)
        call verify_boundary_previews(ut, ti, state)
        call verify_pattern_previews(ut, ti, state)
        call verify_assistant_lattice_frames(ut, ti, state, lattice_path)
        call state%window%delete()
    end subroutine check_profile_construction

    subroutine verify_pattern_previews(ut, ti, state)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        character(:), allocatable :: error
        type(document_undo_result_t) :: undone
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
        type(frame_t) :: placement
        logical :: valid

        state%document%model_unit=unit_mm
        json=QJsonDocument_fromJson('{"steps":[{"op":"nurbs","name":"Axis","degrees":[1],"knots":[[0,0,1,1]],'// &
            '"points":[[2,3,4],[3,4,4]]},{"op":"box","name":"Source","origin":[0,0,0],"values":[2,3,4]}]}')
        args=json%object()
        result=QJsonObject()
        call build_model(state,args,result,error)
        if (setup_failed(ut, ti, check_group, error)) return
        call args%delete()
        call json%delete()
        call result%delete()
        line='{"kind":"curve","id":'//integer_text(state%document%patches%active_id(1))//'}'
        box='{"kind":"volume","id":'//integer_text(state%document%patches%active_id(3))//'}'
        targets='"targets":['//box//','//line//']'
        prior=[state%document%patches%patch_count(1),state%document%patches%patch_count(3)]
        before=document_undo_stamp(state%document)

        do mode=1,2
            json=QJsonDocument_fromJson('{"op":"circular","copies":3,"axis":"Y","angle":-120,"preview":'// &
                merge('true ','false',mode==1)//','//targets//'}')
            args=json%object()
            call execute_operation(state,'pattern_selection',args,result)
            cause=result%objectValue('diagnostic')
            call check_result(ut, ti, check_group, &
                'Assistant returns the failing circular copy for '//merge('preview','commit ',mode==1), &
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
        call check_pattern_request(error, state,'{"op":"linear","copies":1,"direction":[0,0,0],"distance":1,'//targets//'}',result)
        cause=result%objectValue('diagnostic')
        call check_result(ut, ti, check_group, 'Assistant uses core for a zero direction with a signed distance', &
            cause%intValue('code')==1287.and.result%intValue('copy_index')==1.and.document_undo_stamp(state%document)==before)
        call cause%delete()
        call result%delete()

        call state%selection%clear()
        call state%selection%add(selection_target_t(selection_patch,state%document%patches%active_id(1),1))
        call check_pattern_request(error, &
            state,'{"op":"circular","copies":2,"spacing":"full","preview":true,"references":['//line//']}',result)
        call check_result(ut, ti, check_group, 'Selected axis is excluded from copies', &
            len(error)>0 .and. document_undo_stamp(state%document)==before)
        call result%delete()
        call state%selection%add(selection_target_t(selection_patch,state%document%patches%active_id(3),3))
        call check_pattern_request(error, &
            state,'{"op":"circular","copies":2,"spacing":"full","preview":true,"references":['//line//']}',result)
        if (setup_failed(ut, ti, check_group, error)) return
        call check_result(ut, ti, check_group, 'Selected reference stays separate from the source', &
            result%intValue('source_count')==1 .and. result%intValue('created_object_count')==2)
        call result%delete()
        call check_pattern_request(error, state,'{"op":"mirror","preview":true,"targets":['//box//'],"references":['// &
            box(:len(box)-1)//',"feature":"face","index":1}]}',result)
        if (setup_failed(ut, ti, check_group, error)) return
        call check_result(ut, ti, check_group, 'Explicit source and face datum', &
            result%intValue('source_count')==1 .and. result%intValue('created_object_count')==1)
        call result%delete()
        call check_pattern_request(error, &
            state,'{"op":"linear","copies":2,"spacing":"extent","distance":2,"unit":"cm","preview":true,'// &
            '"references":['//line//'],'//targets//'}',result)
        if (setup_failed(ut, ti, check_group, error)) return
        values=result%arrayValue('step')
        vector=values%toDoubles()
        call values%delete()
        call check_result(ut, ti, check_group, 'Linear pattern reports its step', size(vector)==3)
        call check_result(ut, ti, check_group, 'Linear reference, units or extent', &
            maxval(abs(vector-[sqrt(50.0_rk),sqrt(50.0_rk),0.0_rk]))<=1.0e-10_rk)
        stale=result%stringValue('preview_revision')
        call result%delete()

        call check_pattern_request(error, state,'{"op":"mirror","plane":"YZ","preview":true,"frame":{"origin":[2,3,4],'// &
            '"x_direction":[1,1,0],"z_direction":[0,0,1]},'//targets//'}',result)
        if (setup_failed(ut, ti, check_group, error)) return
        values=result%arrayValue('direction')
        vector=values%toDoubles()
        call values%delete()
        call check_result(ut, ti, check_group, 'Mirror preview returns its normal', size(vector)==3)
        call check_result(ut, ti, check_group, &
            'Tilted frame mirror normal', maxval(abs(vector-[1,1,0]/sqrt(2.0_rk)))<=1.0e-10_rk)
        call result%delete()
        call check_pattern_request(error, state,'{"op":"circular","copies":3,"spacing":"full","reverse":true,"preview":true,'// &
            '"references":['//line//'],'//targets//'}',result)
        if (setup_failed(ut, ti, check_group, error)) return
        call check_result(ut, ti, check_group, 'Circular preview counts', &
            result%intValue('instance_count')==4 .and. result%intValue('created_object_count')==6)
        call check_result(ut, ti, check_group, 'Full ring preserves winding and skips the endpoint', &
            abs(result%doubleValue('angle')+90.0_rk)<=1.0e-12_rk)
        call check_result(ut, ti, check_group, &
            'Pattern preview preserves Undo history', document_undo_stamp(state%document)==before)
        ticket=result%stringValue('preview_revision')
        args=QJsonObject()
        call args%insert('preview_revision',stale)
        call build_model(state,args,result,error)
        call check_result(ut, ti, check_group, 'Reject a superseded pattern ticket', &
            len(error)>0 .and. document_undo_stamp(state%document)==before)
        call args%insert('preview_revision',ticket)
        call build_model(state,args,result,error)
        if (setup_failed(ut, ti, check_group, error)) return
        values=result%arrayValue('created_objects')
        call check_result(ut, ti, check_group, 'Pattern reports the created objects and their types', values%size()==6)
        call values%delete()
        call check_result(ut, ti, check_group, 'Pattern preserves its source', &
            .not.any([state%document%patches%patch_count(1),state%document%patches%patch_count(3)]/=prior+3))
        call undo_document_edit(state%document,undone)
        call check_result(ut, ti, check_group, &
            'Pattern must undo in one step', undone%changed .and. document_undo_stamp(state%document)==before)
        call check_result(ut, ti, check_group, 'Undo removes all copies', &
            .not.any([state%document%patches%patch_count(1),state%document%patches%patch_count(3)]/=prior))
        call args%delete()
        call result%delete()

        call check_pattern_request(error, &
            state,'{"op":"linear","axis":"Z","distance":1,"copies":1,"preview":true,'//targets//'}',result)
        if (setup_failed(ut, ti, check_group, error)) return
        ticket=result%stringValue('preview_revision')
        call result%delete()
        call check_pattern_request(error, state,'{"op":"linear","axis":"Z","distance":2,"copies":1,'//targets//'}',result)
        call check_result(ut, ti, check_group, 'Direct edits respect a pending pattern', &
            len(error)>0 .and. document_undo_stamp(state%document)==before)
        call result%delete()
        frames=state%document%frames
        call placement%define([4.0_rk,5.0_rk,6.0_rk],[0.0_rk,1.0_rk,0.0_rk],[1.0_rk,0.0_rk,0.0_rk],valid)
        call check_result(ut, ti, check_group, 'Test working frame', valid)
        call check_result(ut, ti, check_group, 'Append pattern frame', frames%append('Pattern frame',placement))
        call check_result(ut, ti, check_group, &
            'Change pattern working frame', state%document%commit_frames(frames,'Set pattern frame'))
        before=document_undo_stamp(state%document)
        args=QJsonObject()
        result=QJsonObject()
        call args%insert('preview_revision',ticket)
        call build_model(state,args,result,error)
        cause=result%objectValue('diagnostic')
        call check_result(ut, ti, check_group, 'Document edits invalidate pattern tickets', &
            cause%intValue('code')==2021.and.len(error)>0.and.document_undo_stamp(state%document)==before)
        call cause%delete()
        call args%delete()
        call result%delete()

        call check_pattern_request(error, &
            state,'{"op":"linear","axis":"Z","distance":2,"copies":1,"preview":true,'//targets//'}',result)
        if (setup_failed(ut, ti, check_group, error)) return
        values=result%arrayValue('step')
        vector=values%toDoubles()
        call values%delete()
        call check_result(ut, ti, check_group, 'Report the world step', size(vector)==3)
        call check_result(ut, ti, check_group, 'Implicit placement must use World', .not.any(vector/=[0,0,2]))
        call result%delete()
        call check_pattern_request(error, &
            state,'{"op":"linear","axis":"Z","working_frame":true,"distance":2,"copies":1,"preview":true,'// &
            targets//'}',result)
        if (setup_failed(ut, ti, check_group, error)) return
        values=result%arrayValue('step')
        vector=values%toDoubles()
        call values%delete()
        call check_result(ut, ti, check_group, 'Report the local step', size(vector)==3)
        call check_result(ut, ti, check_group, 'Use the working frame axis', .not.any(vector/=[2,0,0]))
        call result%delete()
    end subroutine verify_pattern_previews

    subroutine check_pattern_request(error, state,request,result)
        character(:), allocatable, intent(out) :: error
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

    subroutine verify_boundary_previews(ut, ti, state)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        character(:), allocatable :: error
        type(document_undo_result_t) :: undone
        type(curve_t) :: profile,failed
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
        character(*),parameter :: batch_fill='{"steps":[{"op":"box","name":"Block",'// &
            '"origin":[3,4,5],"values":[2,3,4],"normal":[0,1,1]},'// &
            '{"op":"boundary","name":"A","source":1,"side":4},{"op":"boundary","name":"B","source":1,"side":1},'// &
            '{"op":"boundary","name":"C","source":1,"side":6},{"op":"boundary","name":"D","source":1,"side":3},'// &
            '{"op":"boundary","name":"E","source":1,"side":5},{"op":"boundary","name":"F","source":1,"side":2},'// &
            '{"op":"fill_volume","name":"Filled","sections":[2,3,4,5,6,7],"anchor":2}],"outputs":[8]}'

        json=QJsonDocument_fromJson('{"steps":['//polyline//']}')
        args=json%object()
        result=QJsonObject()
        call build_model(state,args,result,error)
        if (setup_failed(ut, ti, check_group, error)) return
        call args%delete()
        call json%delete()
        call result%delete()
        source=state%document%patches%active_id(1)
        prior=state%document%patches%patch_count(1)
        before=document_undo_stamp(state%document)
        json=QJsonDocument_fromJson('{"kind":"curve","id":'//integer_text(source)//',"detail":"corners","offset":1,"limit":1}')
        args=json%object()
        result=QJsonObject()
        call inspect_patch(state,args,result,error)
        if (setup_failed(ut, ti, check_group, error)) return
        array=result%arrayValue('corners')
        call check_result(ut, ti, check_group, 'Corner inspection includes each spatial turn', &
            array%size()==1 .and. result%intValue('corner_count')==2)
        call check_result(ut, ti, check_group, 'Page reports the correct corner index', &
            array%intAt(0)==3 .and. .not.result%boolValue('has_more'))
        call array%delete()
        call args%delete()
        call result%delete()
        call json%delete()
        revision=state%document%patches%patch_revision(1,source)
        call profile%define([0,0,1,2,3,3]*1.0_rk,reshape([0,4,4,4,0,0,4,4,0,0,0,4],[4,3])*1.0_rk,degree=1)
        call failed%chamfer(profile,[2,3],2.0_rk,distance_out=2.5_rk)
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
            call check_result(ut, ti, check_group, tool//' preserves the shared corner failure without changing the source', &
                .not.result%boolValue('ok').and.document_undo_stamp(state%document)==before.and. &
                state%document%patches%patch_revision(1,source)==revision.and.row%intValue('code')==failed%err%get_code().and. &
                row%stringValue('severity')=='error'.and.row%stringValue('category')==failed%err%get_category().and. &
                row%stringValue('location')==failed%err%get_location().and. &
                row%stringValue('message')==failed%err%get_message().and. &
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
        if (setup_failed(ut, ti, check_group, error)) return
        call check_result(ut, ti, check_group, &
            'Corner preview preserves the source', document_undo_stamp(state%document)==before)
        array=result%arrayValue('corner_trims')
        call check_result(ut, ti, check_group, 'Preview must report both corner trims', array%size()==2)
        row=array%objectAt(0)
        position=row%arrayValue('outgoing')
        coords=position%toDoubles()
        call check_result(ut, ti, check_group, &
            'Preview identifies the corner and outgoing trim in XYZ',row%intValue('corner')==2.and.size(coords)==3)
        call check_result(ut, ti, check_group, &
            'Preview computes the outgoing setback', maxval(abs(coords-[4.0_rk,1.0_rk,0.0_rk]))<=1.0e-10_rk)
        call position%delete()
        call row%delete()
        call array%delete()
        ticket=result%stringValue('preview_revision')
        call args%delete()
        call json%delete()
        args=QJsonObject()
        call args%insert('preview_revision',ticket)
        call state%document%patches%rename(1,source,'Renamed spatial profile',error)
        if (setup_failed(ut, ti, check_group, error)) return
        call build_model(state,args,result,error)
        call check_result(ut, ti, check_group, 'Reject a stale corner preview', &
            index(error,'changed')>0 .and. state%document%patches%patch_count(1)==prior)
        call args%delete()
        call result%delete()
        json=QJsonDocument_fromJson(request)
        args=json%object()
        result=QJsonObject()
        before=document_undo_stamp(state%document)
        call construct_existing(state,args,result,error)
        if (setup_failed(ut, ti, check_group, error)) return
        ticket=result%stringValue('preview_revision')
        call args%delete()
        call json%delete()
        args=QJsonObject()
        call args%insert('preview_revision',ticket)
        call build_model(state,args,result,error)
        if (setup_failed(ut, ti, check_group, error)) return
        array=result%arrayValue('corner_trims')
        row=array%objectAt(1)
        call check_result(ut, ti, check_group, &
            'Commit keeps the second trim tied to its source control',array%size()==2.and.row%intValue('corner')==3)
        call row%delete()
        call array%delete()
        call check_result(ut, ti, check_group, &
            'Multiple corners must create one curve', state%document%patches%patch_count(1)==prior+1)
        call undo_document_edit(state%document,undone)
        call check_result(ut, ti, check_group, 'Multiple corners must undo together', &
            undone%changed .and. document_undo_stamp(state%document)==before)
        call args%delete()
        call result%delete()

        request=batch_fill(:index(batch_fill,'"anchor":2')-1)//'"auto_arrange":false}],"outputs":[8]}'
        json=QJsonDocument_fromJson(request)
        args=json%object()
        call execute_operation(state,'preview_model',args,result)
        row=result%objectValue('diagnostic')
        call check_result(ut, ti, check_group, &
            'Assistant rejects incompatible face order before publication', &
            .not.result%boolValue('ok').and.row%intValue('code')==1280.and.row%stringValue('location')=='fill'.and. &
            document_undo_stamp(state%document)==before)
        call row%delete()
        call args%delete()
        call result%delete()
        call json%delete()
        json=QJsonDocument_fromJson(batch_fill)
        args=json%object()
        result=QJsonObject()
        prior=state%document%patches%patch_count(3)
        call preview_model(state,args,result,error)
        if (setup_failed(ut, ti, check_group, error)) return
        array=result%arrayValue('boundary_sides')
        call check_result(ut, ti, check_group, 'Volume fill preview must identify all six sides', array%size()==6)
        row=array%objectAt(0)
        call check_result(ut, ti, check_group, 'Volume fill keeps the requested anchor', &
            row%stringValue('side')=='u_min' .and. row%intValue('input')==2)
        position=row%arrayValue('axes')
        call check_result(ut, ti, check_group, 'Volume fill preview must report both oriented axes', position%size()==2)
        call position%delete()
        call row%delete()
        call array%delete()
        ticket=result%stringValue('preview_revision')
        call args%delete()
        call json%delete()
        args=QJsonObject()
        call args%insert('preview_revision',ticket)
        call build_model(state,args,result,error)
        if (setup_failed(ut, ti, check_group, error)) return
        array=result%arrayValue('boundary_sides')
        call check_result(ut, ti, check_group, 'Applying the staged volume preserves all six oriented sides',array%size()==6)
        call array%delete()
        call check_result(ut, ti, check_group, 'Batch fill must publish only its requested volume', &
            state%document%patches%patch_count(3)==prior+1)
        call undo_document_edit(state%document,undone)
        call check_result(ut, ti, check_group, &
            'Batch fill must undo in one step', undone%changed .and. document_undo_stamp(state%document)==before)
        call args%delete()
        call result%delete()
    end subroutine verify_boundary_previews

    subroutine verify_construction_retry(ut, ti, state,profile)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        character(:), allocatable :: error
        type(document_undo_result_t) :: undone
        type(studio_t),intent(inout),target :: state
        character(*),intent(in) :: profile
        type(curve_t) :: edge
        type(surface_t) :: failed
        type(QJsonDocument) :: json
        type(QJsonObject) :: args,result,reported
        integer :: id,rank,prior,i
        integer(int64) :: stamp,source_revision
        character(:),allocatable :: request,tool
        real(rk),parameter :: zero(3)=0,endpoint(3)=[2,0,0]
        logical :: ok

        call construct_studio_primitive(line_shape,'Source',zero,endpoint,rank,id,error,catalog=state%document%patches)
        if (setup_failed(ut, ti, check_group, error)) return
        call edge%define(points=reshape([0.0_rk,2.0_rk,0.0_rk,0.0_rk,0.0_rk,0.0_rk],[2,3]))
        call failed%extrude(edge,zero)
        stamp=document_undo_stamp(state%document)
        source_revision=state%document%patches%patch_revision(1,id)
        prior=state%document%patches%patch_count(2)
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
                call check_result(ut, ti, check_group, &
                    tool//' preserves all six extrusion fields and leaves the source untouched', &
                    ok.and..not.result%boolValue('ok').and.document_undo_stamp(state%document)==stamp.and. &
                    reported%intValue('code')==failed%err%get_code().and.reported%stringValue('severity')=='error'.and. &
                    reported%stringValue('category')==failed%err%get_category().and. &
                    reported%stringValue('location')==failed%err%get_location().and. &
                    reported%stringValue('message')==failed%err%get_message().and. &
                    reported%stringValue('suggestion')==failed%err%get_suggestion())
                call reported%delete()
            else
                ok=ok.and.result%boolValue('ok').and..not.result%contains('diagnostic').and. &
                    state%document%patches%patch_count(2)==prior+1
                call undo_document_edit(state%document,undone)
                call check_result(ut, ti, check_group, &
                    'Retrying the extrusion publishes one surface in one Undo',ok.and.undone%changed.and. &
                    document_undo_stamp(state%document)==stamp.and.state%document%patches%patch_count(2)==prior)
            end if
            call result%delete()
            call args%delete()
            call json%delete()
        end do
        call undo_document_edit(state%document,undone)
    end subroutine verify_construction_retry

    subroutine verify_profile_preview(ut, ti, output_dir, state,request,station,expected,guides,rejection)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        character(*), intent(in) :: output_dir
        character(:), allocatable :: error
        type(document_undo_result_t) :: undone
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
        prior=state%document%patches%patch_count(2)
        json=QJsonDocument_fromJson(request)
        args=json%object()
        result=QJsonObject()
        call preview_model(state,args,result,error)
        call check_result(ut, ti, check_group, &
            'Profile preview preserves the Undo history', document_undo_stamp(state%document)==before)
        if(present(rejection))then
            cause=result%objectValue('diagnostic')
            call check_result(ut, ti, check_group, 'Construction diagnoses '//rejection,index(error,rejection)>0.and. &
                cause%intValue('code')==merge(1216,1233,rejection=='parallel').and. &
                index(cause%stringValue('message'),rejection)>0.and.len(cause%stringValue('suggestion'))>0)
            call cause%delete()
        else
            if (setup_failed(ut, ti, check_group, error)) return
            call check_result(ut, ti, check_group, &
                'Valid profile construction must be applicable', result%boolValue('can_apply'))
            associate(d=>state%construction)
                xyz=evaluate_patch(d%patches(1)%geometry,[1.0_rk,station,0.0_rk],[0,0,0])
                call check_result(ut, ti, check_group, &
                    'Profile coordinates match the construction', maxval(abs(xyz-expected))<=1.0e-9_rk)
                if(guides>0)then
                    if (.not. require_result(ut, ti, check_group, 'Find section guides', &
                        allocated(d%outlines(1)%sections))) return
                    call check_result(ut, ti, check_group, &
                        'Section guide count matches the request', size(d%outlines(1)%sections,3)==guides)
                    i=merge(guides,2,d%outlines(1)%sweep)
                    call check_result(ut, ti, check_group, 'Section guide lies at the requested station', &
                        maxval(abs(d%outlines(1)%sections(:,9,i)-expected))<=1.0e-9_rk)
                end if
            end associate
            if(guides>0)then
                call check_result(ut, ti, check_group, 'Render the section view', &
                    save_viewport_image(state,output_dir//'section-preview.png',640))
            end if
            revision=result%stringValue('preview_revision')
            call args%delete()
            args=QJsonObject()
            call args%insert('preview_revision',revision)
            call build_model(state,args,result,error)
            if (setup_failed(ut, ti, check_group, error)) return
            call check_result(ut, ti, check_group, 'Apply must publish one constructed surface', &
                state%document%patches%patch_count(2)==prior+1)
            call undo_document_edit(state%document,undone)
            call check_result(ut, ti, check_group, 'Construction takes one Undo', &
                undone%changed .and. document_undo_stamp(state%document)==before)
            call check_result(ut, ti, check_group, &
                'Undo removes the constructed surface', state%document%patches%patch_count(2)==prior)
        end if
        call result%delete()
        call args%delete()
        call json%delete()
    end subroutine verify_profile_preview

end module test_studio_assistant_construction
