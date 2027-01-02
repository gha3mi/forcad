module test_studio_assistant_schema
    use test_studio_checks, only: check_result
    use forcad_studio_state, only: studio_t, initialize_state
    use forcad_studio_operations, only: execute_operation
    use qt, only: QJsonArray, QJsonDocument, QJsonDocument_fromJson, QJsonObject, QJsonValue
    use forcad_studio_edit_history, only: document_undo_stamp
    use forunittest, only: unit_tests
    use forcad_studio_mcp_schema, only: studio_mcp_catalog, studio_mcp_tool_schema, studio_mcp_valid_arguments
    implicit none(type, external)
    private

    public :: run_assistant_schema_tests
    integer, parameter, public :: assistant_schema_checks = 119

    character(*), parameter :: check_group = 'studio_assistant_schema'

contains

    subroutine run_assistant_schema_tests(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(QJsonArray) :: catalog

        catalog = studio_mcp_catalog()
        call check_assistant_lattice_schema(ut, ti, catalog)
        call check_construction_arguments(ut, ti, catalog)
        call catalog%delete()
    end subroutine run_assistant_schema_tests

    subroutine check_construction_arguments(ut, ti, catalog)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(QJsonArray), intent(in) :: catalog
        type(QJsonObject) :: schema,object,response,cause
        type(QJsonDocument) :: json
        type(QJsonValue) :: arguments
        type(studio_t),allocatable,target :: state
        character(:),allocatable :: problem
        integer :: i
        character(*), parameter :: scenario(*) = [character(25) :: &
            'Short line vector', 'Missing sweep spine', 'Extra loft values', 'Null control point', &
            'Conflicting revision', 'Missing name', 'Unknown operation', 'Named step reference', &
            'Extruded profile', 'Weighted spline']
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
            '{"steps":[{"op":"nurbs","name":"Spline","degrees":[1],"knots":[[0,0,1,1]],'// &
                '"points":[[0,0,0],[1,1,0]],"weights":[1,2]}]}']
        character(*),parameter :: expected(*)=[character(100) :: &
            'arguments.steps[0].values: expected exactly 3 items, got 2', 'arguments.steps[1].spine: required', &
            'arguments.steps[0].values: unrecognized', 'arguments.steps[0].points[1][1]: expected JSON type number', &
            'arguments: supply exactly one', 'arguments.steps[0].name: required', 'arguments.steps[0].op: choose one of', &
            'arguments.steps[1].source: expected JSON type integer', '', '']
        logical :: valid

        schema=studio_mcp_tool_schema(catalog,'preview_model')
        allocate(state)
        call initialize_state(state)
        do i=1,size(requests)
            json=QJsonDocument_fromJson(trim(requests(i)))
            object=json%object()
            arguments=QJsonValue(object)
            valid=studio_mcp_valid_arguments(arguments,schema,problem)
            call check_result(ut, ti, check_group, trim(scenario(i))//' validation', &
                valid .eqv. (len_trim(expected(i)) == 0))
            if (len_trim(expected(i)) == 0) then
                call check_result(ut, ti, check_group, trim(scenario(i))//' has no diagnostic', len(problem) == 0)
            else
                call check_result(ut, ti, check_group, trim(scenario(i))//' diagnostic', &
                    index(problem, trim(expected(i))) == 1)
            end if
            if (index(requests(i), '"source":"Start"') /= 0) then
                call check_result(ut, ti, check_group, 'Correct a named step reference to its numeric ID', &
                    index(problem, '{"source":1}') > 0)
            end if
            if(i==1)then
                call execute_operation(state,'preview_model',object,response)
                cause=response%objectValue('diagnostic')
                call check_result(ut, ti, check_group, 'Malformed input reports the field path and skips construction', &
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
        call check_tool_arguments(ut, ti, &
            catalog,'set_working_frame', &
            '{"name":"Flange","definition":{"origin":[1,2,3],"x_direction":[1,1,0],"z_direction":[0,0,1]}}')
        call check_tool_arguments(ut, ti, &
            catalog,'set_working_frame','{"name":"Flange","definition":{"origin":[1,2,3]}}','arguments.definition.x_direction')
        call check_tool_arguments(ut, ti, &
            catalog,'preview_model','{"steps":[{"op":"box","name":"Placed","origin":[0,0,0],"values":[1,2,3],"frame":"Flange"}]}')
        call check_tool_arguments(ut, ti, &
            catalog,'transform_selection','{"op":"rotate","angles":[0,0,90],"working_frame":true,"pivot":"selection_center"}')
        call check_tool_arguments(ut, ti, &
            catalog,'transform_scene','{"steps":[{"op":"scale","axis":"X","value":2}],"pivot":"scene_center","working_frame":true}')
        call check_tool_arguments(ut, ti, catalog,'transform_selection','{"op":"align","source":"World","destination":"Flange"}')
        call check_tool_arguments(ut, ti, catalog,'transform_selection','{"op":"align","destination":"World"}')
        call check_tool_arguments(ut, ti, catalog,'transform_selection','{"op":"align","source":"World"}','destination')
        call check_tool_arguments(ut, ti, catalog,'transform_selection','{"op":"move","offset":[0,0,2],"frame":"Flange"}')
        call check_tool_arguments(ut, ti, &
            catalog,'pattern_selection','{"op":"linear","direction":[1,0,0],"copies":2,"frame":"World"}')
        call check_tool_arguments(ut, ti, &
            catalog,'pattern_selection','{"op":"circular","axis":"Z","copies":5,"spacing":"full","preview":true}')
        call check_tool_arguments(ut, ti, &
            catalog,'pattern_selection','{"op":"mirror","plane":"XY","working_frame":true,"targets":[{"kind":"assembly","id":3}]}')
        call check_tool_arguments(ut, ti, catalog,'pattern_selection','{"op":"linear","axis":"Y","copies":2}','arguments.distance')
        call check_tool_arguments(ut, ti, catalog,'pattern_selection','{"op":"mirror","plane":"XY","copies":3}','arguments.copies')

        call check_tool_arguments(ut, ti, &
            catalog,'construct','{"op":"extrude","name":"Rib","kind":"surface","profiles":[1],"vector":[0,0,1],"frame":"Flange"}')
        call check_tool_arguments(ut, ti, catalog,'edit_patch','{"op":"move_knot","axis":"U","value":0.5}','arguments.to')
        call check_tool_arguments(ut, ti, catalog,'edit_patch','{"op":"move_knot","axis":"U","value":0.5,"to":0.7}')
        call check_tool_arguments(ut, ti, catalog,'edit_patch','{"op":"reverse","axis":"all"}','arguments.axis')
        call check_tool_arguments(ut, ti, catalog,'edit_patch','{"op":"refine","axis":"all","divisions":2}')
        call check_tool_arguments(ut, ti, catalog,'edit_patch','{"op":"refine","degree_steps":1}')
        call check_tool_arguments(ut, ti, catalog,'edit_patch','{"op":"elevate_degree","axis":"V","member":2}')
        call check_tool_arguments(ut, ti, catalog,'edit_patch','{"op":"reduce_degree","axis":"V","member":2}','arguments.member')
        call check_tool_arguments(ut, ti, catalog,'edit_patch','{"op":"control","point":1,"position":[0,0,1],"weight":2}')
        call check_tool_arguments(ut, ti, catalog,'edit_patch','{"op":"control","controls":[{"point":3}]}','arguments.controls[0]')
        call check_tool_arguments(ut, ti, &
            catalog,'preview_controls','{"point":1,"controls":[{"point":2,"weight":3}]}','exactly one')
        call check_tool_arguments(ut, ti, catalog,'preview_controls','{"controls":[{"point":1,"position":[1,1,1],"weight":2}]}')
        call check_tool_arguments(ut, ti, &
            catalog,'preview_controls','{"point":2,"offset":[0,0,5],"working_frame":true,"unit":"mm"}')
        call check_tool_arguments(ut, ti, catalog,'preview_controls','{"controls":[{"point":2,"offset":[0,0,1]}],"offset":2}')
        call check_tool_arguments(ut, ti, &
            catalog,'preview_controls','{"controls":[{"point":2,"offset":[0,0,1],"position":[0,0,1]}]}','cannot be combined')
        call check_tool_arguments(ut, ti, catalog,'preview_controls','{"point":1,"position":[1,2,3],"offset":0,"limit":1}')
        call check_tool_arguments(ut, ti, &
            catalog,'preview_controls','{"point":1,"position":[1,2,3],"offset":[0,0,0]}','arguments.offset')
        call check_tool_arguments(ut, ti, &
            catalog,'edit_patch','{"op":"control","point":1,"position":[1,2,3],"offset":[0,0,0]}','cannot be combined')
        call check_tool_arguments(ut, ti, &
            catalog,'edit_patch','{"op":"control","point":1,"frame":"World","working_frame":true,"weight":1}','cannot be combined')
        call check_tool_arguments(ut, ti, &
            catalog,'edit_patch','{"op":"control","point":1,"snap":{"kind":"volume","id":1,"vertex":5},"constraint":"xy"}')
        call check_tool_arguments(ut, ti, &
            catalog,'edit_patch','{"op":"control","point":1,"snap":{"kind":"volume","id":1,"vertex":5,"face":1}}','arguments.snap')
        call check_tool_arguments(ut, ti, catalog,'edit_patch','{"op":"control","point":1,"snap":{"grid_step":5},"unit":"mm"}')
        call check_tool_arguments(ut, ti, catalog,'set_workspace','{"grid_step":2,"constraint":"z","snap":"grid"}')
        call check_tool_arguments(ut, ti, &
            catalog,'preview_refinement','{"op":"insert_knot","member":3,"axis":"V"}','arguments.value')
        call check_tool_arguments(ut, ti, catalog,'preview_refinement','{"op":"elevate_degree","member":3,"axis":"V","offset":10}')
        call check_tool_arguments(ut, ti, &
            catalog,'transform_selection','{"op":"scale","offset":[2,1,1]}','Remove the unsupported field .offset')
        call check_tool_arguments(ut, ti, catalog,'transform_selection','{"op":"rotate"}','arguments.angles')
        call check_tool_arguments(ut, ti, &
            catalog,'transform_selection','{"op":"rotate","angles":[90,0,0],"pivot":[1,2,3],"unit":"mm"}')
        call check_tool_arguments(ut, ti, &
            catalog,'transform_selection','{"op":"move","offset":[1,0,0],"pivot":[0,0,0]}','arguments.pivot')
        call check_tool_arguments(ut, ti, &
            catalog,'transform_selection','{"op":"affine","matrix":[[1,0,0],[1,1],[0,0,1]]}','arguments.matrix[1]')
        call check_tool_arguments(ut, ti, &
            catalog,'transform_scene','{"frame":"Flange","steps":[{"op":"move","axis":"Z","value":2}]}')
        call check_tool_arguments(ut, ti, catalog,'closest_point','{"frame":"Flange","kind":"volume","id":1,"point":[0,0,1]}')
        call check_tool_arguments(ut, ti, &
            catalog,'build_curved_volume','{"frame":"Flange","name":"Flange","levels":[{"z":0,"radius":1},{"z":2,"radius":2}]}')
        call check_tool_arguments(ut, ti, catalog,'set_mesh_view','{"section_axis":"Z","section_offset":-1.25}')
        call check_tool_arguments(ut, ti, &
            catalog,'set_mesh_view', &
            '{"section_plane":{"point":[0,0,5],"normal":[0,0,1],"working_frame":true,"unit":"mm"},"keep_side":"positive"}')
        call check_tool_arguments(ut, ti, catalog,'set_mesh_view','{"section_axis":"grid","section_percent":75}')
        call check_tool_arguments(ut, ti, catalog,'set_mesh_view','{"section_axis":"face"}')
        call check_tool_arguments(ut, ti, &
            catalog,'transform_scene','{"steps":[{"op":"rotate","axis":"X","value":90,"unit":"m"}]}','arguments.steps[0].unit')
        call check_tool_arguments(ut, ti, catalog,'transform_scene', &
            '{"steps":[{"op":"rotate","axis":"X","value":90},{"op":"move","axis":"Z","value":10,"unit":"cm"}]}')
        call check_tool_arguments(ut, ti, &
            catalog,'pattern_selection','{"op":"circular","direction":[0,0,1],"copies":2}','arguments.angle')
        call check_tool_arguments(ut, ti, catalog,'construct', &
            '{"name":"Result","kind":"curve","profiles":[1],"op":"extrude","vector":[0,0,1],"distance":2}','exactly one')
        call check_tool_arguments(ut, ti, catalog,'construct', &
            '{"name":"Result","kind":"curve","profiles":[1],"op":"extrude",'// &
                '"axis_targets":[{"kind":"curve","id":1,"feature":"edge","index":1}]}','arguments.distance')
        call check_tool_arguments(ut, ti, catalog,'construct', &
            '{"name":"Result","kind":"curve","profiles":[1],"op":"extrude","distance":2}')
        call check_tool_arguments(ut, ti, catalog,'construct', &
            '{"name":"Result","kind":"curve","profiles":[1],"op":"revolve","axis_point":[0,0,0],"angle_degrees":90}', &
            'arguments.vector')
        call check_tool_arguments(ut, ti, catalog,'construct', &
            '{"name":"Result","kind":"curve","profiles":[1],"op":"revolve",'// &
                '"axis_point":[0,0,0],"angle_degrees":90,"vector":[1,0,0]}')
        call check_tool_arguments(ut, ti, &
            catalog,'construct','{"name":"Result","kind":"curve","profiles":[1],"op":"sweep"}','spine')
        call check_tool_arguments(ut, ti, catalog,'construct', &
            '{"name":"Result","kind":"curve","profiles":[1],"op":"sweep","spine":2,"reference":[0,0,1]}', &
            'arguments.follow_tolerance')
        call check_tool_arguments(ut, ti, catalog,'construct', &
            '{"name":"Result","kind":"curve","profiles":[1],"op":"sweep","spine":2,"reference":[0,0,1],"follow_tolerance":0.1}')
        call check_tool_arguments(ut, ti, &
            catalog,'construct','{"name":"Result","kind":"curve","profiles":[1],"op":"loft"}','arguments.profiles')
        call check_tool_arguments(ut, ti, catalog,'construct','{"name":"Result","kind":"curve","profiles":[1,2],"op":"loft"}')
        call check_tool_arguments(ut, ti, catalog,'construct', &
            '{"name":"Result","kind":"curve","profiles":[1,2,3,4],"op":"fill_surface"}')
        call check_tool_arguments(ut, ti, catalog,'construct', &
            '{"name":"Result","kind":"surface","profiles":[1,2,3],"op":"fill_volume"}','arguments.profiles')
        call check_tool_arguments(ut, ti, catalog,'construct', &
            '{"name":"Result","kind":"curve","profiles":[1],"op":"fillet","corner":2,"size":0.25,"preview":true}')
        call check_tool_arguments(ut, ti, catalog,'construct', &
            '{"name":"Result","kind":"curve","profiles":[1],"op":"chamfer","corner":3,"size":0.5}')
        call check_tool_arguments(ut, ti, catalog,'construct', &
            '{"name":"Side","op":"extrude","targets":[{"kind":"volume","id":1,'// &
                '"feature":"face","index":4}],"assembly":1,"distance":2,"preview":true}')
        call check_tool_arguments(ut, ti, catalog,'construct', &
            '{"name":"Rounded","kind":"curve","profiles":[1],"op":"fillet","corners":[2,4],"size":0.5}')
        call check_tool_arguments(ut, ti, catalog,'construct', &
            '{"name":"Rounded","kind":"curve","profiles":[1],"op":"fillet","corner":2,"corners":[4],"size":0.5}','exactly one')
        call check_tool_arguments(ut, ti, catalog,'construct', &
            '{"name":"Rounded","kind":"curve","profiles":[1],"op":"fillet","corner":2,"size":0.5,"second_distance":1}', &
            'arguments.second_distance')
        call check_tool_arguments(ut, ti, catalog,'preview_model', &
            '{"steps":[{"op":"chamfer","source":1,"name":"Bevel","corners":[2,3],"size":0.5,"second_distance":0.75}]}')
        call check_tool_arguments(ut, ti, catalog,'preview_model', &
            '{"steps":[{"op":"fill_surface","name":"Fill","sections":[2,4,3,1],"anchor":5}]}','arguments.steps[0].anchor')
        call schema%delete()
    end subroutine check_construction_arguments

    subroutine check_tool_arguments(ut, ti, catalog,tool,request,expected)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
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
            call check_result(ut, ti, check_group, tool//' diagnoses '//expected, .not.valid.and.index(problem,expected)>0)
        else
            call check_result(ut, ti, check_group, tool//' accepts valid arguments', valid)
        end if
        call schema%delete()
        call arguments%delete()
        call object%delete()
        call json%delete()
    end subroutine check_tool_arguments

    subroutine check_assistant_lattice_schema(ut, ti, catalog)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(QJsonArray), intent(in) :: catalog
        type(QJsonObject) :: schema,object
        type(QJsonDocument) :: json
        type(QJsonValue) :: arguments
        integer :: i
        character(*), parameter :: scenario(*) = [character(32) :: &
            'Insert and elevate', 'Move and pin', 'Apply', 'Cancel', 'Inspect reduction', 'Reject invalid axis']
        character(*),parameter :: requests(*)=[character(150) :: &
            '{"mode":"preview","edits":[{"op":"insert","axis":"w","value":0.5},{"op":"elevate","axis":"u"}]}', &
            '{"edits":[{"handle":2,"row":"v","position":[1,1,1],"weight":2},{"op":"pin","patch_id":1,"control":1}]}', &
            '{"mode":"apply"}','{"mode":"cancel"}','{"control_offset":0,"edits":[{"op":"reduce","axis":"w"}]}', &
            '{"edits":[{"op":"insert","axis":"x","value":0.3}]}']
        do i=1,size(requests)
            if(i==5)then
                schema=studio_mcp_tool_schema(catalog,'inspect_lattice')
            else
                schema=studio_mcp_tool_schema(catalog,'deform_selection')
            end if
            json=QJsonDocument_fromJson(trim(requests(i)))
            object=json%object()
            arguments=QJsonValue(object)
            call check_result(ut, ti, check_group, 'Lattice schema '//trim(scenario(i)), &
                studio_mcp_valid_arguments(arguments,schema).eqv.(i<size(requests)))
            call arguments%delete()
            call object%delete()
            call json%delete()
            call schema%delete()
        end do
        call check_tool_arguments(ut, ti, &
            catalog,'deform_selection','{"mode":"cancel","edits":[{"handle":1,"weight":1}]}','arguments.edits')
        call check_tool_arguments(ut, ti, catalog,'inspect_lattice','{"edits":[{"op":3,"axis":"u"}]}','arguments.edits[0].op')
        call check_tool_arguments(ut, ti, &
            catalog,'inspect_lattice','{"edits":[{"op":"move","axis":"v","value":0.5}]}','arguments.edits[0].to')
        call check_tool_arguments(ut, ti, &
            catalog,'deform_selection','{"edits":[{"op":"elevate","axis":"u","value":2}]}','arguments.edits[0].value')
        call check_tool_arguments(ut, ti, &
            catalog,'inspect_lattice','{"edits":[{"op":"pin","patch_id":2}]}','arguments.edits[0].control')
        call check_tool_arguments(ut, ti, &
            catalog,'deform_selection','{"edits":[{"handle":2,"offset":[0,1,0],"position":[1,1,1]}]}','cannot be combined')
        call check_tool_arguments(ut, ti, catalog,'inspect_lattice','{"edits":[{"handle":2}]}','arguments.edits[0]')
        call check_tool_arguments(ut, ti, &
            catalog,'deform_selection','{"edits":[{"handle":2,"weight":1.5},{"op":"domain","axis":"w","value":0}]}', &
            'arguments.edits[1].to')
        call check_tool_arguments(ut, ti, catalog,'inspect_lattice','{"edits":[{"op":"domain","axis":"w","value":0,"to":2}]}')
        call check_tool_arguments(ut, ti, catalog,'inspect_lattice','{"frame":"Tilted frame","unit":"cm","control_limit":1}')
        call check_tool_arguments(ut, ti, catalog,'inspect_lattice','{"working_frame":true,"control_limit":1}')
        call check_tool_arguments(ut, ti, &
            catalog,'inspect_lattice','{"frame":{"origin":[1,2,3],"x_direction":[0,1,0],"z_direction":[1,0,0]}}')
        call check_tool_arguments(ut, ti, catalog,'inspect_lattice','{"working_frame":true,"frame":"lattice"}','cannot be combined')
        call check_tool_arguments(ut, ti, catalog,'deform_selection','{"working_frame":false,"frame":"World"}','cannot be combined')
        call check_tool_arguments(ut, ti, &
            catalog,'deform_selection', &
            '{"frame":"lattice","unit":"mm","mode":"preview","edits":[{"handle":1,"row":"u","offset":[0,0,5]}]}')
        call check_tool_arguments(ut, ti, catalog,'deform_selection','{"mode":"preview","unit":"yard"}','arguments.unit')
        call check_tool_arguments(ut, ti, catalog,'deform_selection','{"mode":"cancel","frame":"World"}','arguments.frame')
    end subroutine check_assistant_lattice_schema

end module test_studio_assistant_schema
