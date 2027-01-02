module forcad_studio_mcp_schema
    use, intrinsic :: iso_c_binding, only: c_double,c_associated
    use forcad_studio_ai_guidance, only: skill_ids
    use forcad_studio_command_registry, only: command_entry, direct_command,operation_records_edit,explicit_target_field
    use forcad_studio_commands, only: project_remove_command,remove_multipatch_command,frame_choice_command, &
        new_multipatch_command,grid_spacing_command,sampling_command
    use forcad_studio_labels, only: integer_text, number_text
    use qt, only: QJsonValue_String,QJsonArray,QJsonDocument,QJsonDocument_fromJson,QJsonObject,QJsonValue,qt_string
    implicit none(type, external)
    private
    public :: command_input_schema
    public :: studio_mcp_catalog, studio_mcp_tool_schema, studio_mcp_valid_arguments, studio_rpc_token, construction_step_hint

    character(*), parameter :: lowercase='abcdefghijklmnopqrstuvwxyz', uppercase='ABCDEFGHIJKLMNOPQRSTUVWXYZ', digits='0123456789'

    character(*), parameter :: construct_xyz = '{"type":"array","items":{"type":"number"},"minItems":3,"maxItems":3}'
    character(*),parameter :: frame_schema='{"description":"World or a named frame returned by inspect, or a temporary frame in world model units.",'// &
        '"oneOf":[{"type":"string","minLength":1},{"type":"object","properties":{"origin":'//construct_xyz//',"x_direction":'//construct_xyz// &
        ',"z_direction":'//construct_xyz//'},"required":["origin","x_direction","z_direction"],"additionalProperties":false}]}'

    character(*),parameter :: coordinate_fields='"frame":'//frame_schema//',"working_frame":{"type":"boolean","description":"Use the active working frame. Omitting both frame fields uses World."},'// &
        '"unit":{"type":"string","enum":["mm","cm","m","in","ft"],"description":"Requested length unit. Defaults to model units except measure, which uses the project display unit."}'
    character(*),parameter :: exclusive_frame='"not":{"required":["frame","working_frame"]}'
    character(*),parameter :: control_constraint='"constraint":{"type":"string","enum":["free","x","y","z","xy"],"description":"Allowed displacement axes in the requested frame. Defaults to free."}'

    character(*), parameter :: tool_inspect = &
        '{"name":"inspect","description":"Read the live ForCAD Studio design, object IDs, selection, mesh summaries and '// &
        'diagnostics. Use summary for counts, selection for selected IDs or mesh_parts with mesh_id for per-patch cells. '// &
        'Collections use zero-based offset. Follow next_offset while has_more is true. Guard later calls with if_revision equal to design_revision. '// &
        'Use assemblies to find an assembly ID. The materials scope lists definitions by id. Match object material_id to that id. '// &
        'face_material_ids maps faces 1 to 6, with zero inheriting the base material. '// &
        'Use probe to read the current probe in an optional frame and unit without moving it.",'// &
        '"inputSchema":{"type":"object","properties":{'//coordinate_fields//',"scope":{"type":"string","enum":["all","summary","objects","assemblies","meshes","mesh_parts","selection","frames","materials","probe"]},'// &
        '"mesh_id":{"type":"integer","minimum":1,"maximum":2147483647},'// &
        '"offset":{"type":"integer","minimum":0,"maximum":2147483647},'// &
        '"limit":{"type":"integer","minimum":1,"maximum":128}},"required":[],"additionalProperties":false},'// &
        '"annotations":{"openWorldHint":false,"readOnlyHint":true}}'

    character(*), parameter :: tool_list_commands = &
        '{"name":"list_commands","description":"Find available actions by name, shortcut or keyword. Use the exact name and include_schema=true for inputs. '// &
        'Run any returned name with execute(command, arguments).",'// &
        '"inputSchema":{"type":"object","properties":{"query":{"type":"string"},"include_schema":{"type":"boolean"}},"required":[],"additionalProperties":false},'// &
        '"annotations":{"openWorldHint":false,"readOnlyHint":true}}'

    character(*), parameter :: tool_studio_skill = &
        '{"name":"studio_skill","description":"Optional reference for unfamiliar operations or diagnostics. Omit the ID to list guides. '// &
        'Pass a listed id for its Markdown guidance on demand. The native tool schemas remain authoritative.",'// &
        '"inputSchema":{"type":"object","properties":{"id":{"type":"string","minLength":1}},'// &
        '"required":[],"additionalProperties":false},"annotations":{"openWorldHint":false,"readOnlyHint":true}}'

    character(*), parameter :: tool_execute = &
        '{"name":"execute","description":"Run a registered action. Use list_commands with include_schema to get arguments. Omit arguments for buttons. Set enabled explicitly for switches.",'// &
        '"inputSchema":{"type":"object","properties":{"command":{"type":"string","pattern":"^[a-z][a-z0-9_.-]{0,'// &
        '63}$"},"arguments":{"type":"object","additionalProperties":true}},"required":["command"],"additionalProperties":false},"annotations":{"openWorldHint":false}}'

    character(*), parameter :: tool_select = &
        '{"name":"select","description":"Select a patch, assembly or mesh by kind and ID returned by inspect.",'// &
        '"inputSchema":{"type":"object","properties":{"kind":{"type":"string","enum":["curve","surface","volume",'// &
        '"assembly","mesh"]},"id":{"type":"integer","minimum":1,"maximum":2147483647}},"required":["kind","id"],'// &
        '"additionalProperties":false},"annotations":{"openWorldHint":false}}'

    character(*), parameter :: tool_set_selection = &
        '{"name":"set_selection","description":"Select, add, or toggle exact objects and subfeatures. IDs come '// &
        'from inspect; feature indexes are one-based. For shared controls use one assembly ID and control indexes from '// &
        'inspect_assembly. A mesh cell uses a part-local index and part number. Replay its mesh_revision and optional hex face. Use an empty items array with replace to clear selection.",'// &
        '"inputSchema":{"type":"object","properties":{"mode":{"type":"s'// &
        'tring","enum":["replace","add","toggle"]},"items":{"type":"array","items":{"type":"object",'// &
        '"properties":{"kind":{"type":"string","enum":["curve","surface","volume","assembly","mesh"]},'// &
        '"id":{"type":"integer","minimum":1,"maximum":2147483647},"feature":{"type":"string","enum":["face","edge",'// &
        '"vertex","control","cell"]},"index":{"type":"integer","minimum":1,"maximum":2147483647},'// &
        '"part":{"type":"integer","minimum":1,"maximum":2147483647},'// &
        '"face":{"type":"integer","minimum":0,"maximum":6},"mesh_revision":{"type":"string"}},"required":["kind","id"],'// &
        '"additionalProperties":false}}},"required":["items"],"additionalProperties":false},'// &
        '"annotations":{"openWorldHint":false}}'

    character(*), parameter :: tool_select_region = &
        '{"name":"select_region","description":"Select from the current viewport using canvas-relative logical XY '// &
        'pixels. Use inspect_view for the drawable bounds. Box takes two diagonal points. Left to right selects '// &
        'enclosed geometry and right to left selects crossing geometry. Lasso takes at least three points and '// &
        'selects touched geometry.","inputSchema":{"type":"object","properties":{"mode":{"type":"string",'// &
        '"enum":["replace","add","toggle"]},"shape":{"type":"string","enum":["box","lasso"]},'// &
        '"points":{"type":"array","minItems":2,"items":{"type":"array","items":{"type":"number"},"minItems":2,'// &
        '"maxItems":2}}},"required":["shape","points"],"additionalProperties":false},'// &
        '"annotations":{"openWorldHint":false}}'

    character(*), parameter :: tool_inspect_patch = &
        '{"name":"inspect_patch","description":"Default summary returns degrees, parameter ranges, control and knot counts. '// &
        'Request knots or controls for a local edit. Full returns both. For curve fillets and chamfers, corners returns eligible control indices. Offsets are zero-based. '// &
        'Without detail, offset and limit request controls and knot_offset and knot_limit request knots.","inputSchema":{"type":"object",'// &
        '"properties":{'//coordinate_fields//',"detail":{"type":"string","enum":["summary","knots","controls","full","corners"]},"kind":{"type":"string","enum":["curve","surface","volume"]},"id":{"type":"integer",'// &
        '"minimum":1,"maximum":2147483647},"offset":{"type":"integer","minimum":0,"maximum":2147483647},'// &
        '"limit":{"type":"integer","minimum":1,"maximum":128},"knot_offset":{"type":"integer","minimum":0,'// &
        '"maximum":2147483647},"knot_limit":{"type":"integer","minimum":1,"maximum":128}},"required":["kind","id"],'// &
        exclusive_frame//',"additionalProperties":false},"annotations":{"openWorldHint":false,"readOnlyHint":true}}'

    character(*), parameter :: tool_inspect_assembly = &
        '{"name":"inspect_assembly","description":"Default summary gives identity, validation, member and join counts. '// &
        'For an interface or shared-control edit, request members, joins or controls as needed. Full includes all three. '// &
        'Member, join and control offsets are zero-based. Without detail, paging requests only the specified lists.",'// &
        '"inputSchema":{"type":"object","properties":{'//coordinate_fields//',"detail":{"type":"string","enum":["summary","members","joins","controls","full"]},"id":{"type":"integer","minimum":1,"maximum":2147483647},"join_offset":{"type":"integer",'// &
        '"minimum":0,"maximum":2147483647},"join_limit":{"type":"integer","minimum":1,"maximum":128},'// &
        '"member_offset":{"type":"integer","minimum":0,"maximum":2147483647},'// &
        '"member_limit":{"type":"integer","minimum":1,"maximum":128},'// &
        '"control_offset":{"type":"integer","minimum":0,"maximum":2147483647},'// &
        '"control_limit":{"type":"integer","minimum":1,"maximum":128}},'// &
        '"required":["id"],'//exclusive_frame//',"additionalProperties":false},"annotations":{"openWorldHint":false,"readOnlyHint":true}}'

    character(*), parameter :: tool_inspect_view = &
        '{"name":"inspect_view","description":"Read the exact camera, transform pivot, drawable viewport bounds, ribbon tab, panel '// &
        'visibility, Scene search, lighting and display options. Read lighting.sources with zero-based light_offset and '// &
        'light_limit (default 16). See lighting.environment for sky settings and last_frame_warnings for rendering problems. '// &
        'Use {} for the latest camera and trace_state. Use if_revision for later light pages only. '// &
        'Use pick [x,y] in canvas pixels to query the current patch feature. A direct face hit includes original '// &
        'parameters and world_point. A miss returns null.",'// &
        '"inputSchema":{"type":"object","properties":{"light_offset":{"type":"integer","minimum":0,"maximum":2147483647},'// &
        '"pick":{"type":"array","items":{"type":"number"},"minItems":2,"maxItems":2},'// &
        '"light_limit":{"type":"integer","minimum":1,"maximum":128}},"required":[],"additionalProperties":false},'// &
        '"annotations":{"openWorldHint":false,"readOnlyHint":true}}'

    character(*), parameter :: workspace_prefix = &
        '{"name":"set_workspace","description":"Set the ribbon tab, panel visibility, Canvas Only, Scene filter or '// &
        'search, parameter axis or tool, display, pick mode, selection, and snap. Set view_options.direct_nurbs to 1 '// &
        'for direct CAD face picking and Trace or 0 for sampled quads. Read the current settings with '// &
        'inspect_view.","inputSchema":{"type":"object","properties":{"tab":{"type":"string","enum":["project",'// &
        '"create","model","patch","multipatch","mesh","view"]},"canvas_only":{"type":"boolean"},'// &
        '"scene_search":{"type":"string","minLength":0,"maxLength":1024},"scene_filter":{"type":"string",'// &
        '"enum":["all","geometry","multipatches","meshes","hidden","needs_update","curves","surfaces","volumes"]},'// &
        '"parameter_axis":{"type":"string","enum":["U","V","W"]},'// &
        '"viewport_tool":{"type":"string","enum":["select","orbit"]},"selection_tool":{"type":"string","enum":["click","box","lasso"]},'// &
        '"pick_mode":{"type":"string","enum":["automatic","face","edge","vertex","control","multipatch"]},'// &
        '"snap":{"type":"string","enum":["off","vertex","closest","grid"]},"grid_plane":{"type":"string","enum":["XY","XZ","YZ"]},"grid_step":{"type":"number","exclusiveMinimum":0,"description":"Grid spacing in model units."},'//control_constraint//','// &
        '"domain_tool":{"type":"string","enum":["probe","select_knot","insert_knot","remove_knot","split"]},'// &
        '"spacing_px":{"type":"number","exclusiveMinimum":0,"description":"Base display grid spacing in pixels."},'// &
        '"tolerance_px":{"type":"number","exclusiveMinimum":0,"description":"Display error target for adaptive refinement."},'
    character(*), parameter :: workspace_suffix = &
        '"auto_fps":{"type":"boolean","description":"Adjust detail only during camera navigation."},'// &
        '"refinement_mib":{"type":"integer","minimum":0,"description":"Adaptive grid budget in MiB. 0 uses available memory."},'// &
        '"target_fps":{"type":"number","exclusiveMinimum":0},"render_samples_per_pixel":{"type":"integer","enum":[1,2,4,8,16,32,64]},'// &
        '"samples_per_pixel":{"type":"integer","enum":[1,2,4,8,16,32,64]},"adaptive":{"type":"boolean"},'// &
        '"display_style":{"type":"string","enum":["shaded","shaded_edges","wireframe"]},"panels":{"type":"object",'// &
        '"properties":{"scene":{"type":"boolean"},"inspector":{"type":"boolean"},"parameter_space":{"type":"boolean'// &
        '"},"basis_plot":{"type":"boolean"},"assistant":{"type":"boolean"}},"required":[],'// &
        '"additionalProperties":false},"inspector":{"type":"object","properties":{"selection_probe":{"type":"boolea'// &
        'n"},"diagnostics":{"type":"boolean"}},"required":[],"additionalProperties":false},'// &
        '"display":{"type":"object","properties":{"edges":{"type":"boolean","description":"Boundary overlay in Shaded mode"},"shaded":{"type":"boolean"},"wireframe":{"type":"boolean"},'// &
        '"control_net":{"type":"boolean"},"control_points":{"type":"boolean"},"parameter_lines":{"type":"boolean"},'// &
        '"knot_boundaries":{"type":"boolean"},"ground_grid":{"type":"boolean"},'// &
        '"mesh_shading":{"type":"boolean"},"geometry":{"type":"boolean"},"meshes":{"type":"boolean"},"render":{"type":"boolean"},"mesh_picking":{"type":"boolean"}},"required":[],'// &
        '"additionalProperties":false},"domain":{"type":"object","properties":{"grid":{"type":"boolean"},'// &
        '"knots":{"type":"boolean"},"elements":{"type":"boolean"},"basis_support":{"type":"boolean"},'// &
        '"selected_element":{"type":"boolean"}},"required":[],"additionalProperties":false},'// &
        '"basis":{"type":"object","properties":{"derivative":{"type":"boolean"},"legend":{"type":"boolean"},'// &
        '"probe":{"type":"boolean"}},"required":[],"additionalProperties":false}},"required":[],'// &
        '"additionalProperties":false,"minProperties":1},"annotations":{"openWorldHint":false}}'

    character(*), parameter :: tool_set_project_units = &
        '{"name":"set_project_units","description":"Set the model length unit and display length unit, without '// &
        'rescaling the stored geometry. Use same to display in the model unit.","inputSchema":{"type":"object",'// &
        '"properties":{"model":{"type":"string","enum":["unitless","mm","cm","m","in","ft"]},'// &
        '"display":{"type":"string","enum":["same","mm","cm","m","in","ft"]}},"required":[],'// &
        '"additionalProperties":false,"minProperties":1},"annotations":{"openWorldHint":false}}'

    character(*), parameter :: orbit_properties = &
        '"frames":{"type":"integer","minimum":1},"fps":{"type":"integer","minimum":1},"rotation_degrees":{"type":"number"},'// &
        '"fps_denominator":{"type":"integer","minimum":1,"description":"Use fps as numerator, e.g. 30000 over 1001."},'// &
        '"include_endpoint":{"type":"boolean"},"axis":'//construct_xyz//',"pivot":'//construct_xyz//',"translation":'//construct_xyz
    character(*), parameter :: orbit_requirements = &
        '"fps":["frames"],"rotation_degrees":["frames"],"fps_denominator":["frames"],"include_endpoint":["frames"],'// &
        '"axis":["frames","pivot"],"pivot":["frames","axis"],"translation":["frames"]'
    character(*), parameter :: output_fields = &
        '"samples","bounces","output_scale","seed","seconds","tolerance","aperture","focus","occlusion_radius",'// &
        '"area_budget","pilot","stratified"'
    character(*), parameter :: tool_set_camera = &
        '{"name":"set_camera","description":"Set one or more exact camera fields. Yaw and pitch are absolute '// &
        'World angles. Choose a preset with world or working reference, or normal_to_grid. Pan is in pixels. '// &
        'For perspective set sensor width and either focal length or horizontal FOV. Supply eye and target in World model units '// &
        'with an up direction instead of a preset, reference or angles. Send still image settings separately from the pose. '// &
        'Send frames, fps and rotation_degrees to configure motion without writing. Supply World axis and pivot together to override camera up and target. '// &
        'Pivot and translation use World model units. Set include_endpoint=false for loops. Settings alone configure the next image. Add trace=start with Render on to render it. Send pause or resume for sequences, or stop, as a single trace action. '// &
        'Poll inspect_view with {} for camera.trace_state finished before saving a screenshot. No geometry change or Undo.","inputSchema":{"type":"object","properties":{'// &
        orbit_properties//',"trace":{"type":"string","enum":["start","stop","pause","resume"]},'// &
        '"filter":{"type":"string","enum":["raw","spatial"]},'// &
        '"samples":{"type":"integer","minimum":1,"maximum":1000000},"bounces":{"type":"integer","minimum":0,"maximum":8},'// &
        '"output_scale":{"type":"integer","minimum":1,"maximum":8},"seed":{"type":"integer","minimum":0},'// &
        '"seconds":{"type":"number","minimum":0},"tolerance":{"type":"number","minimum":0,"maximum":1},'// &
        '"aperture":{"type":"number","minimum":0},"focus":{"type":"number","minimum":0},'// &
        '"occlusion_radius":{"type":"number","minimum":0,"description":"Zero bounces only. Lengths use model units."},'// &
        '"area_budget":{"type":"integer","minimum":0,"maximum":256,'// &
        '"description":"Maximum draws per area light. Zero uses all light samples."},'// &
        '"pilot":{"type":"integer","minimum":0,"maximum":1000000,'// &
        '"description":"Use 0 to disable or 4 through samples with positive tolerance and no time limit."},'// &
        '"stratified":{"type":"boolean","description":"Stratify light samples."},'// &
        '"projection":{"type":"string","enum":["orthographic","perspective"]},'// &
        '"sensor_width_mm":{"type":"number","exclusiveMinimum":0},"focal_length_mm":{"type":"number","exclusiveMinimum":0},'// &
        '"fov_degrees":{"type":"number","exclusiveMinimum":0,"exclusiveMaximum":180},'// &
        '"eye":'//construct_xyz//',"target":'//construct_xyz//',"up":'//construct_xyz//','// &
        '"reference":{"type":"string","enum":["world","working"]},'// &
        '"preset":{"type":"string","enum":["isometric","front","back","left","right","top","bottom","normal_to_grid"]},"yaw_degrees":{"type":"number"},'// &
        '"pitch_degrees":{"type":"number"},"zoom":{"type":"number","exclusiveMinimum":0},'// &
        '"pan_x":{"type":"number"},"pan_y":{"type":"number"}},"required":[],'// &
        '"not":{"required":["focal_length_mm","fov_degrees"]},'// &
        '"dependentRequired":{"target":["eye"],"up":["eye"],"filter":["trace"],'//orbit_requirements//'},'// &
        '"allOf":[{"if":{"required":["trace"],"properties":{"trace":{"enum":["stop","pause","resume"]}}},'// &
        '"then":{"propertyNames":{"enum":["trace"]},"description":"Send pause or resume for sequences, or stop, as a single trace action."}},'// &
        '{"if":{"required":["trace"],"properties":{"trace":{"enum":["start"]}}},'// &
        '"then":{"propertyNames":{"enum":["trace","filter",'//output_fields//']},"description":"Set the pose before trace=start."}},'// &
        '{"if":{"required":["frames"]},'// &
        '"then":{"required":["frames","fps","rotation_degrees"],"propertyNames":{"enum":["frames","fps","rotation_degrees",'// &
        '"fps_denominator","include_endpoint","axis","pivot","translation"]}}},'// &
        '{"if":{"required":["eye"]},'// &
        '"then":{"required":["eye","target","up"],"propertyNames":{"enum":["eye","target","up","projection",'// &
        '"sensor_width_mm","focal_length_mm","fov_degrees","zoom","pan_x","pan_y"]}}}],'// &
        '"additionalProperties":false,"minProperties":1},"annotations":{"openWorldHint":false}}'

    character(*), parameter :: tool_set_parameter_view = &
        '{"name":"set_parameter_view","description":"Set exact Parameter Space zoom and pan for a single patch, '// &
        'and absolute yaw and pitch in degrees or fixed_axis for volume sections. Get the native ranges and current camera from '// &
        'inspect_view.","inputSchema":{"type":"object","properties":{"zoom":{"type":"number","minimum":0.65,'// &
        '"maximum":24},"pan_x":{"type":"number"},"pan_y":{"type":"number"},"yaw_degrees":{"type":"number"},'// &
        '"fixed_axis":{"type":"string","enum":["U","V","W"]},"pitch_degrees":{"type":"number"}},"required":[],"additionalProperties":false,"minProperties":1},'// &
        '"annotations":{"openWorldHint":false}}'

    character(*), parameter :: tool_set_mesh_view = &
        '{"name":"set_mesh_view","description":"Change the visible volume mesh presentation or its section. Use the U/V/W '// &
        'axis and one-based layer, a working-frame axis or grid, a selected planar face, or a fixed point and normal. '// &
        'A section_offset is signed in model units. keep_side selects the retained half. Results give the resolved World point and unit normal. '// &
        'Set section_axis to off to remove the cut. This changes the view only.",'// &
        '"inputSchema":{"type":"object","properties":{"mode":{"type":"string","enum":["exterior","lattice","layer"]},'// &
        '"axis":{"type":"string","enum":["U","V","W"]},"layer":{"type":"integer","minimum":1,"maximum":2147483647},'// &
        '"section_axis":{"type":"string","enum":["off","X","Y","Z","grid","face"]},"section_plane":{"type":"object","properties":{'//coordinate_fields//',"point":'//construct_xyz//',"normal":'//construct_xyz//'},'// &
        '"required":["point","normal"],'//exclusive_frame//',"additionalProperties":false},"keep_side":{"type":"string","enum":["negative","positive"]},"section_offset":{"type":"number"},"section_percent":{"type":"integer","minimum":0,"maximum":100}},'// &
        '"required":[],"minProperties":1,"additionalProperties":false},"annotations":{"openWorldHint":false}}'

    character(*), parameter :: tool_measure = &
        '{"name":"measure","description":"Measure selected geometry or a patch or assembly by kind and id. For distance and signed XYZ displacement, '// &
        'select two vertices in order or supply vertices. Scalar measures are frame independent. Units default to project display units.",'// &
        '"inputSchema":{"type":"object","properties":{'//coordinate_fields//',"kind":{"type":"string","enum":["curve","surface","volume","assembly"]},'// &
        '"id":{"type":"integer","minimum":1},"vertices":{"type":"array","minItems":2,"maxItems":2,"items":{"type":"object","properties":{'// &
        '"kind":{"type":"string","enum":["curve","surface","volume"]},"id":{"type":"integer","minimum":1},"vertex":{"type":"integer","minimum":1,"maximum":8}},'// &
        '"required":["kind","id","vertex"],"additionalProperties":false}}},'//exclusive_frame//',"additionalProperties":false},'// &
        '"annotations":{"openWorldHint":false,"readOnlyHint":true}}'

    character(*), parameter :: scene_transform_rules = &
        '[{"if":{"required":["op"],"properties":{"op":{"enum":["move"]}}},"then":{"required":[],"propertyNames":{"enum":["op","axis","value","unit"]},'// &
        '"description":"Value is a displacement on the chosen frame axis. Unit defaults to project units."}},'// &
        '{"if":{"required":["op"],"properties":{"op":{"enum":["rotate","scale"]}}},"then":{"required":[],"propertyNames":{"enum":["op","axis","value"]},'// &
        '"description":"Rotate uses degrees. Scale uses a nonzero factor."}}]'
    character(*), parameter :: tool_transform_scene = &
        '{"name":"transform_scene","description":"Apply ordered rotations, axial scales and '// &
        'frame-axis moves to all scene patches. One Undo restores the whole call. A move without a step unit uses the request unit or '// &
        'project coordinates. The frame defaults to World.","inputSchema":{"type":"object","properties":{'//coordinate_fields//','// &
        '"pivot":{"oneOf":[{"type":"string","enum":["frame_origin","scene_center"]},'//construct_xyz//']},"steps":{"type":"array","minItems":1,'// &
        '"items":{"type":"object","properties":{"op":{"type":"string","enum":["rotate","move","scale"]},'// &
        '"axis":{"type":"string","enum":["X","Y","Z"]},"value":{"type":"number"},"unit":{"type":"string",'// &
        '"enum":["mm","cm","m","in","ft"]}},"required":["op","axis","value"],"allOf":'//scene_transform_rules//',"additionalProperties":false}}},'// &
        '"required":["steps"],'//exclusive_frame//',"additionalProperties":false},"annotations":{"openWorldHint":false}}'

    character(*), parameter :: construction_target = '{"type":"object","properties":{"kind":{"type":"string","enum":["curve","surface","volume"]},'// &
        '"id":{"type":"integer","minimum":1},"feature":{"type":"string","enum":["face","edge","vertex"]},"index":{"type":"integer","minimum":1}},'// &
        '"required":["kind","id"],"dependentRequired":{"index":["feature"],"feature":["index"]},"additionalProperties":false}'
    character(*), parameter :: profile_options = &
        '"profile_frame":'//frame_schema//',"parameters":{"description":"One strictly increasing knot-domain parameter per ordered loft section.","type":"array","minItems":2,"items":{"type":"number"}}'
    character(*), parameter :: loft_axes_schema = '"orientations":{"type":"array","minItems":2,"items":{"type":"array","minItems":1,"maxItems":2,'// &
        '"items":{"type":"integer","minimum":-2,"maximum":2}}}'
    character(*), parameter :: boundary_options = &
        '"auto_arrange":{"type":"boolean","default":true,"description":"Match sides and orientations from shared endpoints or face corners."},'// &
        '"anchor":{"type":"integer","minimum":1,"description":"One-based input position for U min in automatic mode. Defaults to 1."},'// &
        '"corner":{"type":"integer","minimum":2},"corners":{"type":"array","minItems":1,"uniqueItems":true,"items":{"type":"integer","minimum":2}},'// &
        '"size":{"type":"number","exclusiveMinimum":0},"second_distance":{"type":"number","exclusiveMinimum":0,"description":"Outgoing chamfer setback. Defaults to size."}'
    character(*), parameter :: corner_choice = '"oneOf":[{"required":["corner"]},{"required":["corners"]}]'
    character(*), parameter :: corner_hint = 'Supply one interior control index or several distinct indices. The adjacent spans must be straight. Size is a radius for fillet or incoming setback for chamfer.'
    character(*), parameter :: primitive_dimensions = &
        'For line, values is the second endpoint. Rectangle uses [width,height,0], box [width,depth,height], circle [radius,0,0], '// &
        'arc [radius,start_degrees,sweep_degrees], cylinder [radius,height,0], tube [inner_radius,outer_radius,height].'
    character(*),parameter :: tool_working_frame='{"name":"set_working_frame","description":"Activate a project frame by name. '// &
        'Include definition to create and activate a new frame. Frame origins use world model units. One Undo per change.",'// &
        '"inputSchema":{"type":"object","properties":{"name":{"type":"string","minLength":1},"definition":'//frame_schema// &
        '},"required":["name"],"additionalProperties":false},"annotations":{"openWorldHint":false}}'
    character(*),parameter :: design_node = &
        '{"oneOf":[{"type":"string","minLength":1},{"type":"integer","minimum":1,"maximum":2147483647}],"description":"Parameter or feature name or numeric design id from inspect_design."}'
    character(*),parameter :: design_stamp = '"design_revision":{"type":"string","minLength":1,"description":"Copy from the latest inspect_design."}'
    character(*),parameter :: input_fields = &
        '"value":{"type":"number","description":"Model units or degrees."},"expression":{"type":"string","minLength":1},'// &
        '"parameter":'//design_node//'},"oneOf":[{"required":["value"]},{"required":["expression"]},{"required":["parameter"]}],"additionalProperties":false}'
    character(*),parameter :: new_dimension = &
        '{"type":"object","properties":{"name":{"type":"string","minLength":1},'//input_fields
    character(*),parameter :: tool_inspect_design = &
        '{"name":"inspect_design","description":"Read linked parameters, features and dependencies without geometry. '// &
        'Use target plus scope parameters for all drivers of a patch. Use node with inputs or users for direct dependencies beyond the first eight. '// &
        'Study a node or target with driver and flat samples or optional step. For ordered drivers and responses use rows of samples '// &
        'or optional steps per driver. Use model units or radians. Sweep returns trials by responses, sensitivity responses by drivers. '// &
        'Copy design_revision before writing. Follow next_offset for more definitions.",'// &
        '"inputSchema":{"type":"object","properties":{"scope":{"type":"string","enum":["all","parameters","features","inputs","users","sweep","sensitivity"]},'// &
        '"driver":'//design_node//',"drivers":{"type":"array","minItems":1,"maxItems":128,"items":'//design_node//'},'// &
        '"responses":{"type":"array","minItems":1,"maxItems":128,"items":'//design_node//'},'// &
        '"samples":{"type":"array","minItems":1,"maxItems":128,"items":{"oneOf":[{"type":"number"},'// &
        '{"type":"array","minItems":1,"maxItems":128,"items":{"type":"number"}}]}},'// &
        '"step":{"type":"number","exclusiveMinimum":0},"steps":{"type":"array","minItems":1,"maxItems":128,'// &
        '"items":{"type":"number","exclusiveMinimum":0}},'// &
        '"node":'//design_node//',"target":{"type":"object","properties":{"kind":{"type":"string","enum":["curve","surface","volume"]},'// &
        '"id":{"type":"integer","minimum":1}},"required":["kind","id"],"additionalProperties":false},'// &
        '"offset":{"type":"integer","minimum":0},"limit":{"type":"integer","minimum":1,"maximum":128}},'// &
        '"not":{"required":["node","target"]},"additionalProperties":false},"annotations":{"openWorldHint":false,"readOnlyHint":true}}'

    character(*), parameter :: primitive_rules = &
        '[{"if":{"required":["op"],"properties":{"op":{"enum":["point"]}}},"then":{"required":["origin"],"propertyNames":{"enum":["op","name","origin","values","frame"]},'// &
        '"description":"Use origin [x,y,z] in model units."}},'// &
        '{"if":{"required":["op"],"properties":{"op":{"enum":["line"]}}},"then":{"required":["origin","values"],"propertyNames":{"enum":["op","name","origin","values","frame"]},'// &
        '"description":"Use origin [x,y,z] and three numbers in values. '//primitive_dimensions//'"}},'// &
        '{"if":{"required":["op"],"properties":{"op":{"enum":["circle","arc","rectangle","box","cylinder","tube"]}}},"then":{"required":["origin","values"],"propertyNames":{"enum":["op","name","origin","values","normal","frame"]},'// &
        '"description":"Optional normal sets the local positive Z direction. '//primitive_dimensions//'"}},'
    character(*),parameter :: construction_tail = &
        '{"if":{"required":["op"],"properties":{"op":{"enum":["existing"]}}},"then":{"required":["target"],"propertyNames":{"enum":["op","name","target"]},'// &
        '"description":"Use target with a live kind and id from inspect. For a picked feature provide feature and its one-based index."}},'// &
        '{"if":{"required":["op"],"properties":{"op":{"enum":["nurbs"]}}},"then":{"required":["knots","points"],"propertyNames":{"enum":["op","name","degrees","knots","points","weights","wrap","frame"]},'// &
        '"description":"Provide a full knot vector per axis and control points in U-fastest order (X, XY or XYZ; omitted trailing coordinates are zero). ForCAD infers degrees when omitted. If ambiguous, supply one degree per axis. Each axis has knot count minus degree minus one controls. If supplied, use one positive weight per point and one wrap flag per axis."}},'// &
        '{"if":{"required":["op"],"properties":{"op":{"enum":["boundary"]}}},"then":{"required":["source","side"],"propertyNames":{"enum":["op","name","source","side"]},'// &
        '"description":"Use an earlier surface or volume step as source. Number sides U min/max, V min/max, W min/max starting at 1."}},'// &
        '{"if":{"required":["op"],"properties":{"op":{"enum":["extrude"]}}},"then":{"required":["source","values"],"propertyNames":{"enum":["op","name","source","values","frame","profile_frame"]},'// &
        '"description":"Use an earlier source step and values [dx,dy,dz] as the displacement."}},'// &
        '{"if":{"required":["op"],"properties":{"op":{"enum":["revolve"]}}},"then":{"required":["source","origin","values","angle"],"propertyNames":{"enum":["op","name","source","origin","values","angle","frame","profile_frame"]},'// &
        '"description":"Use an earlier source step, origin as a point on the axis, values as its XYZ direction, and angle in degrees."}},'// &
        '{"if":{"required":["op"],"properties":{"op":{"enum":["sweep"]}}},"then":{"required":["source","spine"],"propertyNames":{"enum":["op","name","source","spine","attachment","reference","follow_tolerance","frame","profile_frame"]},'// &
        '"description":"Use an earlier profile step as source and a different earlier curve step as spine. Set follow_tolerance alone for minimum twist, or also set reference for a fixed direction."}},'// &
        '{"if":{"required":["op"],"properties":{"op":{"enum":["loft"]}}},"then":{"required":["sections"],"propertyNames":{"enum":["op","name","sections","degree","match_sections","orientations","parameters","profile_frame"]},'// &
        '"description":"Use at least two earlier section step numbers in order. When supplying orientations, match_sections must be true or omitted."}},'// &
        '{"if":{"required":["op"],"properties":{"op":{"enum":["fill_surface"]}}},"then":{"required":["sections"],"propertyNames":{"enum":["op","name","sections","auto_arrange","anchor"]},'// &
        '"properties":{"sections":{"minItems":4,"maxItems":4},"anchor":{"maximum":4}},"description":"Supply 4 earlier curves. Automatic mode matches and orients them. Manual order is U min/max, then V min/max."}},'// &
        '{"if":{"required":["op"],"properties":{"op":{"enum":["fill_volume"]}}},"then":{"required":["sections"],"propertyNames":{"enum":["op","name","sections","auto_arrange","anchor"]},'// &
        '"properties":{"sections":{"minItems":6,"maxItems":6},"anchor":{"maximum":6}},"description":"Supply 6 earlier surfaces. Automatic mode matches and orients them. Manual order is U min/max, then V min/max, then W min/max."}},'// &
        '{"if":{"required":["op"],"properties":{"op":{"enum":["fillet"]}}},"then":{"required":["source","size"],"propertyNames":{"enum":["op","name","source","corner","corners","size"]},'// &
        corner_choice//',"description":"'//corner_hint//'"}},'// &
        '{"if":{"required":["op"],"properties":{"op":{"enum":["chamfer"]}}},"then":{"required":["source","size"],"propertyNames":{"enum":["op","name","source","corner","corners","size","second_distance"]},'// &
        corner_choice//',"description":"'//corner_hint//' Use second_distance for unequal setbacks."}}]'
    character(*),parameter :: construction_rules=primitive_rules//construction_tail
    character(*),parameter :: linked_choice='"oneOf":[{"required":["values"]},{"required":["dimensions","design_revision"]}],'// &
        '"dependentRequired":{"design_revision":["dimensions"]},'
    character(*),parameter :: linked_rules= &
        '[{"if":{"required":["op"],"properties":{"op":{"enum":["point"]}}},"then":{"required":["origin"],"propertyNames":{"enum":["op","name","origin","values","frame"]}}},'// &
        '{"if":{"required":["op"],"properties":{"op":{"enum":["line","circle","arc","rectangle","box","cylinder","tube"]}}},"then":{"required":["origin"],'// &
        linked_choice//'"propertyNames":{"enum":["op","name","origin","values","normal","frame","dimensions","design_revision"]},'// &
        '"description":"Use numeric values or dimension objects in the same order, omitting unused entries. A linked line takes endpoint XYZ or length and angle. '//primitive_dimensions//'"}},'//construction_tail
    character(*),parameter :: linked_fields=design_stamp//',"dimensions":{"type":"array","minItems":1,"maxItems":3,"items":'//new_dimension//'},'
    character(*), parameter :: construction_steps_prefix = &
        '"steps":{"type":"array","description":"Each step needs op and a distinct name. References (source, spine, sections) are one-based indices of earlier steps. Primitives take origin [x,y,z] and values [a,b,c] in model units (point needs only origin). '// &
        primitive_dimensions//' '// &
        'Fill accepts boundary sections in any order. Fillet/chamfer takes source, corner or corners, and size. Extrude uses source and values as displacement. Boundary takes source and a side numbered U min, U max, V min, V max, W min, W max.",'// &
        '"items":{"type":"object","title":"Construction step",'// &
        '"properties":{"op":{"type":"string","enum":["point","line","circle","arc","rectangle","box","cylinder",'// &
        '"tube","extrude","revolve","sweep","loft","existing","nurbs","boundary","fill_surface","fill_volume","fillet","chamfer"]},"name":{"type":"string","minLength":1,"maxLength":64},'// &
        '"frame":'//frame_schema//',"normal":'//construct_xyz//','//boundary_options//','// &
        '"target":'//construction_target//',"attachment":'//construct_xyz//',"reference":'//construct_xyz//','// &
        profile_options//','//loft_axes_schema//',"match_sections":{"type":"boolean"},"follow_tolerance":{"type":"number","exclusiveMinimum":0},'// &
        '"degrees":{"type":"array","minItems":1,"maxItems":3,"items":{"type":"integer","minimum":0}},'// &
        '"knots":{"type":"array","items":{"type":"array","items":{"type":"number"}}},"points":{"type":"array",'// &
        '"items":{"type":"array","minItems":1,"maxItems":3,"items":{"type":"number"}}},'// &
        '"weights":{"type":"array","items":{"type":"number","exclusiveMinimum":0}},"wrap":{"type":"array","items":{"type":"boolean"}},'// &
        '"side":{"type":"integer","minimum":1,"maximum":6},"origin":'//construct_xyz//',"values":'//construct_xyz//','
    character(*),parameter :: step_references = &
        '"source":{"type":"integer","minimum":1,"description":"Use a one-based earlier step number. For the first step write the JSON number 1, without quotes or its name."},'// &
        '"spine":{"type":"integer","minimum":1,"description":"Use the one-based number of the earlier path curve. For the second step write the JSON number 2."},"angle":{"type":"number","minimum":-360,'// &
        '"maximum":360},"degree":{"type":"integer","minimum":0},"sections":{"type":"array","description":"Use an array of earlier step numbers, for example [1,2].",'// &
        '"items":{"type":"integer","minimum":1},"minItems":2}},"required":["op","name"],'// &
        '"allOf":'
    character(*), parameter :: construction_steps_suffix = ',"additionalProperties":false},"minItems":1}'

    character(*), parameter :: interface_schema = &
        '{"type":"object","properties":{"patch_a":{"type":"integer","minimum":1},"patch_b":{"type":"integer","minimum":1},'// &
        '"side_a":{"type":"integer","minimum":1,"maximum":6},"side_b":{"type":"integer","minimum":1,"maximum":6},'// &
        '"reverse":{"type":"boolean"},"swap":{"type":"boolean"},"flip":{"type":"array","minItems":2,"maxItems":2,"items":{"type":"boolean"}},'// &
        '"continuity":{"type":"integer","minimum":-1,"maximum":2147483647},"geometric":{"type":"boolean"},'// &
        '"reparameterization":{"type":"array","minItems":1,"items":{"type":"number"},"description":"For geometric order n > 0, give n normal transition derivatives of B with respect to A."}},'// &
        '"required":["patch_a","side_a","patch_b","side_b"],"additionalProperties":false}'

    character(*), parameter :: tool_preview_model_prefix = &
        '{"name":"preview_model","description":"Preview ordered construction steps in the viewport. After an argument error, correct the indicated field and retry the full steps array. '// &
        'For nurbs, pass full knots per axis, optional degrees, X, XY or XYZ points (U fastest), optional positive weights and wrap. Boundary takes source and side. Optional outputs lists step indices to keep. To join same-rank outputs provide assembly name. Expected pairs '// &
        'use one-based output positions and numbered sides. An expected join can request parametric or geometric continuity. Without expected, propose all unique C0 matches. Review the '// &
        'highlighted joins. Page the report with preview_revision, offset and limit. Use build_model with only preview_revision to apply. Cancel with cancel and preview_revision.",'// &
        '"inputSchema":{"type":"object","properties":{'
    character(*), parameter :: tool_preview_model_suffix = &
        ',"outputs":{"type":"array","minItems":1,"items":{"type":"integer","minimum":1}},'// &
        '"assembly":{"type":"string","minLength":1,"maxLength":96},"expected":{"type":"array","items":'//interface_schema//'},'// &
        '"cancel":{"type":"boolean"},"preview_revision":{"type":"string"},"offset":{"type":"integer","minimum":0},'// &
        '"limit":{"type":"integer","minimum":1,"maximum":128}},"oneOf":[{"required":["steps"]},{"required":["preview_revision"]}],'// &
        '"additionalProperties":false},"annotations":{"openWorldHint":false}}'

    character(*), parameter :: tool_build_model_prefix = &
        '{"name":"build_model","description":"Build ordered steps directly. For one linked primitive use dimensions and design_revision in the step instead of values. Omit outputs and assembly for linked creation. Optionally select outputs and create a connected assembly with expected joins. '// &
        'Native construction references are one-based indices of earlier steps. One Undo restores the previous model.",'// &
        '"inputSchema":{"type":"object","properties":{'
    character(*), parameter :: tool_build_model_suffix = &
        ',"outputs":{"type":"array","minItems":1,"items":{"type":"integer","minimum":1}},'// &
        '"assembly":{"type":"string","minLength":1,"maxLength":96},"expected":{"type":"array","items":'//interface_schema//'},'// &
        '"preview_revision":{"type":"string","minLength":1}},'// &
        '"oneOf":[{"required":["steps"]},{"required":["preview_revision"]}],"additionalProperties":false},"annotations":{"openWorldHint":false}}'

    character(*), parameter :: tool_build_curved_volume = &
        '{"name":"build_curved_volume","description":"Build an exact round NURBS multipatch solid from two or more '// &
        'user-defined axial levels around frame Z (World by default). Use strictly ascending z and positive outer radii in '// &
        'project units. Omit control_radius and sectors on the first level. Each later level describes the span '// &
        'ending there. The optional control_radius sets its middle quadratic control radius, defaulting to the '// &
        'linear midpoint. Omit sectors for a full disk span, or select distinct 45-degree annular sectors 1 to 8 '// &
        'counterclockwise from +X for partial spans. Partial spans must connect through matching full faces. '// &
        'mesh_cells optionally builds one conforming hex mesh with the specified cells per patch direction. The '// &
        'volume and mesh are one undoable edit.","inputSchema":{"type":"object","properties":{"frame":'//frame_schema//',"name":{"type":"strin'// &
        'g","minLength":1,"maxLength":96},"levels":{"type":"array","items":{"type":"object",'// &
        '"properties":{"z":{"type":"number"},"radius":{"type":"number","exclusiveMinimum":0},'// &
        '"control_radius":{"type":"number","exclusiveMinimum":0},"sectors":{"type":"array",'// &
        '"items":{"type":"integer","minimum":1,"maximum":8},"minItems":1,"maxItems":8}},"required":["z","radius"],'// &
        '"additionalProperties":false},"minItems":2},"mesh_cells":{"type":"array",'// &
        '"items":{"type":"integer","minimum":1,"maximum":2147483646},"minItems":3,"maxItems":3}},'// &
        '"required":["name","levels"],"additionalProperties":false},"annotations":{"openWorldHint":false}}'

    character(*), parameter :: control_target_schema = &
        '"target":{"type":"object","properties":{"kind":{"type":"string","enum":["curve","surface","volume","assembly","multipatch"]},'// &
        '"id":{"type":"integer","minimum":1,"maximum":2147483647}},"required":["kind","id"],"additionalProperties":false}'

    character(*), parameter :: control_snap_schema = &
        '{"oneOf":[{"type":"object","properties":{"grid_step":{"type":"number","exclusiveMinimum":0}},'// &
        '"required":["grid_step"],"additionalProperties":false},{"type":"object","properties":{'// &
        '"kind":{"type":"string","enum":["curve","surface","volume"]},"id":{"type":"integer","minimum":1},'// &
        '"vertex":{"type":"integer","minimum":1,"maximum":8},"edge":{"type":"integer","minimum":1,"maximum":12},'// &
        '"face":{"type":"integer","minimum":1,"maximum":6}},'// &
        '"maxProperties":3,"description":"Supply at most one face, edge or vertex.",'// &
        '"required":["kind","id"],"additionalProperties":false}]}'
    character(*), parameter :: control_fields = &
        '"point":{"type":"integer","minimum":1,"maximum":2147483647},"position":'//construct_xyz//','// &
        '"snap":'//control_snap_schema//',"weight":{"type":"number","exclusiveMinimum":0}'
    character(*), parameter :: control_change = '{"required":["position"]},{"required":["offset"]},{"required":["weight"]},{"required":["snap"]}'
    character(*), parameter :: controls_array_schema = &
        '"controls":{"type":"array","minItems":1,"items":{"type":"object","properties":{'//control_fields//',"offset":'//construct_xyz// &
        '},"required":["point"],"not":{"required":["position","offset"]},"anyOf":['//control_change//'],"additionalProperties":false}}'
    character(*), parameter :: control_forms = &
        '"oneOf":[{"required":["point"]},{"required":["controls"]}],'// &
        '"anyOf":['//control_change//',{"required":["controls"]}],"dependentRequired":{"position":["point"],"weight":["point"],"snap":["point"]}'
    character(*), parameter :: tool_preview_controls = &
        '{"name":"preview_controls","description":"Preview the exact edit_patch control request, including requested and dependent points and weights. '// &
        'Use position for an absolute point or offset for a displacement in the requested frame and unit. snap accepts a patch kind and ID plus a vertex '// &
        '(one-based, U fastest) or optional volume face for closest-point projection, or grid_step in the requested unit. A position or offset supplies the snap '// &
        'query; otherwise the current point is used. Use page_offset and limit for dependents. Legacy integer offset is a page offset.",'// &
        '"inputSchema":{"type":"object","properties":{"op":{"type":"string","enum":["control"]},'//control_target_schema//','// &
        coordinate_fields//','//control_constraint//','//control_fields//','//controls_array_schema//','// &
        '"page_offset":{"type":"integer","minimum":0},"offset":{"oneOf":[{"type":"integer","minimum":0},'//construct_xyz//']},'// &
        '"limit":{"type":"integer","minimum":1,"maximum":128}},'//exclusive_frame//','//control_forms//','// &
        '"allOf":[{"if":{"required":["position"]},"then":{"properties":{"offset":{"type":"integer","minimum":0}}}},'// &
        '{"if":{"required":["controls"]},"then":{"properties":{"offset":{"type":"integer","minimum":0}}}}],'// &
        '"additionalProperties":false},"annotations":{"openWorldHint":false,"readOnlyHint":true}}'

    character(*), parameter :: patch_edit_rules = &
        '[{"if":{"required":["op"],"properties":{"op":{"enum":["dimension"]}}},"then":{"required":["design_revision"],'// &
        '"propertyNames":{"enum":["op","target","parameter","input","design_revision","replace_expression","action","name","quantity"]},'// &
        '"description":"Default set requires parameter and input. For create supply name, quantity and input. '// &
        'For rename or duplicate supply parameter and name. For delete supply an unused parameter."}},'// &
        '{"if":{"required":["op"],"properties":{"op":{"enum":["control"]}}},"then":{"required":[],"propertyNames":{"enum":["op","target","point","position","offset","snap","weight","controls","frame","working_frame","unit","constraint"]},'// &
        control_forms//',"not":{"required":["position","offset"]},'// &
        '"description":"Use point with position, offset, snap or weight. For several points send controls rows."}},'// &
        '{"if":{"required":["op"],"properties":{"op":{"enum":["insert_knot"]}}},"then":{"required":["axis","value"],"propertyNames":{"enum":["op","target","axis","value","count","member"]},'// &
        '"properties":{"axis":{"enum":["U","V","W"]}},'// &
        '"description":"Use an active axis and a knot value in its native interval. An assembly also needs the starting member ID."}},'// &
        '{"if":{"required":["op"],"properties":{"op":{"enum":["remove_knot"]}}},"then":{"required":["axis","value"],"propertyNames":{"enum":["op","target","axis","value","count","tolerance"]},'// &
        '"properties":{"axis":{"enum":["U","V","W"]}},'// &
        '"description":"Use an existing knot. Count is the requested multiplicity. Tolerance and returned error_bound are distances in model units."}},'// &
        '{"if":{"required":["op"],"properties":{"op":{"enum":["move_knot"]}}},"then":{"required":["axis","value","to"],"propertyNames":{"enum":["op","target","axis","value","to"]},'// &
        '"properties":{"axis":{"enum":["U","V","W"]}},'// &
        '"description":"Supply value (the existing knot) and to (the requested destination) as JSON numbers on the same axis."}},'// &
        '{"if":{"required":["op"],"properties":{"op":{"enum":["set_knot_values"]}}},"then":{"required":["axis","values"],"propertyNames":{"enum":["op","target","axis","values"]},'// &
        '"properties":{"axis":{"enum":["U","V","W"]}},'// &
        '"description":"Provide the full ordered knot vector on the specified axis."}},'// &
        '{"if":{"required":["op"],"properties":{"op":{"enum":["elevate_degree"]}}},"then":{"required":["axis"],"propertyNames":{"enum":["op","target","axis","count","member"]},'// &
        '"properties":{"axis":{"enum":["U","V","W"]}},'// &
        '"description":"Count is the degree increase. An assembly also needs the starting member ID."}},'// &
        '{"if":{"required":["op"],"properties":{"op":{"enum":["reduce_degree"]}}},"then":{"required":["axis"],"propertyNames":{"enum":["op","target","axis","count","tolerance"]},'// &
        '"properties":{"axis":{"enum":["U","V","W"]}},'// &
        '"description":"Count is the degree decrease. An optional nonnegative tolerance controls approximation."}},'// &
        '{"if":{"required":["op"],"properties":{"op":{"enum":["refine"]}}},"then":{"required":[],"propertyNames":{"enum":["op","target","axis","divisions","degree_steps"]},'// &
        '"description":"Omit axis or use all for every direction. Divisions and degree_steps control refinement."}},'// &
        '{"if":{"required":["op"],"properties":{"op":{"enum":["set_interval","extract"]}}},"then":{"required":["axis","lower","upper"],"propertyNames":{"enum":["op","target","axis","lower","upper"]},'// &
        '"properties":{"axis":{"enum":["U","V","W"]}},'// &
        '"description":"Give both bounds in native parameter coordinates on the chosen axis."}},'// &
        '{"if":{"required":["op"],"properties":{"op":{"enum":["reverse"]}}},"then":{"required":["axis"],"propertyNames":{"enum":["op","target","axis"]},'// &
        '"properties":{"axis":{"enum":["U","V","W"]}},'// &
        '"description":"Choose an active parameter axis to reverse."}},'// &
        '{"if":{"required":["op"],"properties":{"op":{"enum":["split","extract_section"]}}},"then":{"required":["axis","value"],"propertyNames":{"enum":["op","target","axis","value"]},'// &
        '"properties":{"axis":{"enum":["U","V","W"]}},'// &
        '"description":"Give an active parameter axis and a position within its interval."}},'// &
        '{"if":{"required":["op"],"properties":{"op":{"enum":["sketch"]}}},"then":{"required":["design_revision","name","vertices","constraints"],'// &
        '"propertyNames":{"enum":["op","name","vertices","constraints","closed","dimensions","frame","design_revision"]},'// &
        '"properties":{"frame":{"type":"string","minLength":1}},"description":"Solve a linked XY or XYZ sketch in model units. Frame defaults to World. '// &
        'Use 1-based vertex indices and driver indices into dimensions. Angular values use degrees. Edit drivers with design.edit."}},'// &
        '{"if":{"required":["op"],"properties":{"op":{"enum":["sketch_edge"]}}},"then":{"required":["design_revision","name","segment"],'// &
        '"propertyNames":{"enum":["op","name","target","segment","design_revision"]},"description":"Link a one-based segment of a sketch in vertex order."}},'// &
        '{"if":{"required":["op"],"properties":{"op":{"enum":["bezier"]}}},"then":{"propertyNames":{"enum":["op","target","element"]},'// &
        '"description":"Extract one Bézier element or all active spans in U-fastest order. The source remains available."}},'// &
        '{"if":{"required":["op"],"properties":{"op":{"enum":["fit_bspline"]}}},"then":{"required":["counts","parameters","points"],'// &
        '"propertyNames":{"enum":["op","target","counts","parameters","points"]},"description":"Create a separate polynomial fit using the selected nonrational basis."}},'// &
        '{"if":{"required":["op"],"properties":{"op":{"enum":["fit_nurbs"]}}},"then":{"required":["counts","parameters","points"],'// &
        '"propertyNames":{"enum":["op","target","counts","parameters","points","max_iterations","tolerance","regularization","damping","weight_regularization"]},'// &
        '"description":"Create a separate rational fit on convergence. Tolerance is relative cost decrease."}},'// &
        '{"if":{"required":["op"],"properties":{"op":{"enum":["extract_edge"]}}},"then":{"required":["edge"],"propertyNames":{"enum":["op","target","edge"]},'// &
        '"description":"Extract a surface edge 1 to 4 or a volume edge 1 to 12 as a curve."}},'// &
        '{"if":{"required":["op"],"properties":{"op":{"enum":["extract_face"]}}},"then":{"required":["face"],"propertyNames":{"enum":["op","target","face"]},'// &
        '"description":"Choose a volume face numbered 1 to 6 in U min/max, V min/max, W min/max order."}}]'
    character(*), parameter :: tool_edit_patch_prefix = &
        '{"name":"edit_patch","description":"Edit a patch. Use target with an exact kind and ID from inspect so '// &
        'the edit follows the intended patch if the user selects another object. Omit target to use the current '// &
        'selection. Control edits use a one-based point ID with an absolute position, relative offset, snap target or weight, as in preview_controls. Use a global point '// &
        'from inspect_assembly with kind assembly or multipatch. Linked member IDs use patch-local numbering. '// &
        'Pass controls for several point and weight edits in one Undo. Use preview_controls to inspect dependent changes when needed. '// &
        'On an assembly, insert_knot or elevate_degree take the starting member patch ID in member, its axis and optional count. '// &
        'Use preview_refinement to inspect propagation across the assembly when needed. '// &
        'Split returns split_members with the retained lower and new upper patch IDs for every affected member. '// &
        'Use dimension to edit a named parameter with input and design_revision from inspect_design. '// &
        'Parameter edits use U, V or W. Move a knot group with value and to, or use set_knot_values with the full values array. Extract '// &
        'an exact section from a surface or volume using extract_section, axis and value. Extract a volume '// &
        'boundary using extract_face and face 1–6 in U min, U max, V min, V max, W min, W max order.",'// &
        '"inputSchema":{"type":"object","properties":{"op":{"type":"string","enum":["dimension","control","insert_knot",'// &
        '"remove_knot","move_knot","set_knot_values","elevate_degree","reduce_degree","refine","set_interval",'// &
        '"reverse","split","extract","extract_section","extract_face","extract_edge","bezier","fit_bspline","fit_nurbs","sketch","sketch_edge"]},'//control_target_schema//','// &
        design_stamp//',"parameter":'//design_node//',"input":{"type":"object","properties":{'//input_fields//','// &
        '"action":{"type":"string","enum":["set","create","rename","duplicate","delete"]},'// &
        '"name":{"type":"string","minLength":1},"quantity":{"type":"string","enum":["length","angle","number"]},'// &
        '"replace_expression":{"type":"boolean","description":"Set true only when explicitly replacing a linked formula."},'// &
        '"member":{"type":"integer","minimum":1,"maximum":2147483647},"axis":{"type":"string","enum":["U","V","W","all"]},'// &
        coordinate_fields//','//control_constraint//','//control_fields//',"offset":'//construct_xyz//','//controls_array_schema//',"value":{"type":"number"},"to":{"type":"number"},'// &
        '"values":{"type":"array","minItems":1,"items":{"type":"number"}},"count":{"type":"integer","minimum":1,'// &
        '"maximum":2147483647},"tolerance":{"type":"number","minimum":0},"divisions":{"type":"integer","minimum":1,'// &
        '"maximum":2147483647},"degree_steps":{"type":"integer","minimum":0,"maximum":2147483647},'
    character(*), parameter :: tool_edit_patch_properties = &
        '"vertices":{"type":"array","minItems":2,"items":{"type":"array","minItems":2,"maxItems":3,"items":{"type":"number"}}},'// &
        '"closed":{"type":"boolean"},"segment":{"type":"integer","minimum":1,"maximum":2147483647},'// &
        '"dimensions":{"type":"array","items":'//new_dimension//'},'// &
        '"constraints":{"type":"array","minItems":1,"items":{"type":"object","properties":{'// &
        '"kind":{"type":"string","enum":["fix","x","y","z","dx","dy","dz","horizontal","vertical","along_z","coincident","distance","angle",'// &
        '"distance_xy","distance_yz","distance_xz","angle_xy","angle_yz","angle_xz","perpendicular","parallel","equal","coplanar","line_distance"]},'// &
        '"a":{"type":"integer","minimum":1,"maximum":2147483647},"b":{"type":"integer","minimum":1,"maximum":2147483647},'// &
        '"c":{"type":"integer","minimum":1,"maximum":2147483647},"d":{"type":"integer","minimum":1,"maximum":2147483647},'// &
        '"driver":{"type":"integer","minimum":1,"maximum":2147483647}},"required":["kind","a"],"additionalProperties":false}},'// &
        '"element":{"type":"integer","minimum":1,"maximum":2147483647},"max_iterations":{"type":"integer","minimum":1,"maximum":2147483647},'// &
        '"regularization":{"type":"number","minimum":0},"damping":{"type":"number","minimum":0},"weight_regularization":{"type":"number","minimum":0},'// &
        '"counts":{"description":"Samples per parameter direction, U first.","type":"array","minItems":1,"maxItems":3,"items":{"type":"integer","minimum":1,"maximum":2147483647}},'// &
        '"parameters":{"type":"array","description":"One parameter row per grid point, U fastest.","minItems":1,"items":{"type":"array","minItems":1,"maxItems":3,"items":{"type":"number"}}},'// &
        '"points":{"type":"array","description":"Corresponding coordinate rows in World model units.","minItems":1,"items":{"type":"array","minItems":1,"maxItems":3,"items":{"type":"number"}}},'// &
        '"edge":{"type":"integer","minimum":1,"maximum":12},'// &
        '"lower":{"type":"number"},"upper":{"type":"number"},"face":{"type":"integer","minimum":1,"maximum":6}},'// &
        '"required":["op"],'//exclusive_frame//',"allOf":'
    character(*), parameter :: tool_edit_patch_suffix = &
        ',"additionalProperties":false},"annotations":{"openWorldHint":false}}'

    character(*), parameter :: tool_preview_interfaces = &
        '{"name":"preview_interfaces","description":"Find complete C0-compatible endpoints, edges or faces with ForCAD before assemble. '// &
        'Use id to audit saved joins, or kind and members for a draft. Supply additional expected boundary pairs in either mode to detect gaps. '// &
        'For a deliberate replacement pass joins as the complete intended list, including [] to remove all joins. Omit orientation to discover it. '// &
        'Each proposed row belongs to the complete plan. Page or filter by preview_revision alone. Apply that revision when can_apply is true. Unconstrained joins require no coincident geometry. '// &
        'ForCAD checks saved and requested continuity. For geometric order n > 0, give n reparameterization derivatives from A to B.","inputSchema":{"type":"object","properties":{'// &
        '"id":{"type":"integer","minimum":1},"kind":{"type":"string","enum":["curve","surface","volume"]},'// &
        '"members":{"type":"array","minItems":2,"items":{"type":"integer","minimum":1}},'// &
        '"expected":{"type":"array","items":'//interface_schema//'},"joins":{"type":"array","items":'//interface_schema//'},"preview_revision":{"type":"string","minLength":1},'// &
        '"filter":{"type":"string","enum":["interfaces","issues","all","unjoined","matched","ambiguous","missing","wrong_orientation","continuity_mismatch","unconstrained","open"]},'// &
        '"offset":{"type":"integer","minimum":0},"limit":{"type":"integer","minimum":1,"maximum":128}},'// &
        '"oneOf":[{"required":["id"]},{"required":["kind","members"]},{"required":["preview_revision"]}],"additionalProperties":false},'// &
        '"annotations":{"openWorldHint":false,"readOnlyHint":true}}'

    character(*), parameter :: tool_assemble = &
        '{"name":"assemble","description":"Apply the whole reviewed plan with name and preview_revision. If repeated, id, kind, members and joins must agree with the preview. For direct edits supply kind, members and joins. Supply an '// &
        'existing assembly ID to replace its definition with one Undo. Pass an empty joins array to save an '// &
        'unjoined assembly, or use continuity -1 to record an unconstrained interface. For geometric continuity '// &
        'of order n greater than zero, set geometric to true and provide n finite normal transition derivatives in '// &
        'reparameterization. For an existing definition request members and the relevant joins from inspect_assembly.",'// &
        '"inputSchema":{"type":"object","properties":{"id":{"type":"integer","minimum":1,"maximum":2147483647},'// &
        '"preview_revision":{"type":"string","minLength":1},"name":{"type":"string","minLength":1},"kind":{"type":"string","enum":["curve","surface",'// &
        '"volume"]},"members":{"type":"array","items":{"type":"integer","minimum":1,"maximum":2147483647},'// &
        '"minItems":2},"joins":{"type":"array","items":'//interface_schema//'}},'// &
        '"required":["name"],"anyOf":[{"required":["preview_revision"]},{"required":["kind","members","joins"]}],"additionalProperties":false},'// &
        '"annotations":{"openWorldHint":false}}'

    character(*), parameter :: refinement_rules = &
        '[{"if":{"required":["op"],"properties":{"op":{"enum":["insert_knot"]}}},"then":{"required":["value"],"propertyNames":{"enum":["op","member","axis","target","count","value","offset","limit"]},'// &
        '"description":"Give the knot value in the starting member parameter interval."}},'// &
        '{"if":{"required":["op"],"properties":{"op":{"enum":["elevate_degree"]}}},"then":{"required":[],"propertyNames":{"enum":["op","member","axis","target","count","offset","limit"]},'// &
        '"description":"Count is the degree increase on the starting member axis."}}]'
    character(*), parameter :: tool_preview_refinement = &
        '{"name":"preview_refinement","description":"Validate an assembly knot insertion or degree elevation without editing. '// &
        'Returns affected member IDs, mapped parameter directions and exact knot values. Use the same op, target, member, '// &
        'axis, count and value as edit_patch. Supply value for insert_knot. Omit target to use the selected multipatch. '// &
        'Use next_offset for additional rows.",'// &
        '"inputSchema":{"type":"object","properties":{"op":{"type":"string","enum":["insert_knot","elevate_degree"]},'// &
        '"target":{"type":"object","properties":{"kind":{"type":"string","enum":["assembly","multipatch"]},'// &
        '"id":{"type":"integer","minimum":1,"maximum":2147483647}},"required":["kind","id"],"additionalProperties":false},'// &
        '"member":{"type":"integer","minimum":1,"maximum":2147483647},"axis":{"type":"string","enum":["U","V","W"]},'// &
        '"count":{"type":"integer","minimum":1,"maximum":2147483647},"value":{"type":"number"},'// &
        '"offset":{"type":"integer","minimum":0,"maximum":2147483647},"limit":{"type":"integer","minimum":1,"maximum":128}},'// &
        '"required":["op","member","axis"],"allOf":'//refinement_rules//',"additionalProperties":false},'// &
        '"annotations":{"openWorldHint":false,"readOnlyHint":true}}'

    character(*), parameter :: mesh_target = &
        '"target":{"type":"object","properties":{"kind":{"type":"string","enum":["curve","surface","volume","assembly","mesh"]},'// &
        '"id":{"type":"integer","minimum":1,"maximum":2147483647}},"required":["kind","id"],'// &
        '"additionalProperties":false}'

    character(*), parameter :: analysis_page = &
        '"offset":{"type":"integer","minimum":0,"maximum":2147483647},"limit":{"type":"integer","minimum":1,"maximum":128}'
    character(*), parameter :: analysis_read = &
        ',"additionalProperties":false},"annotations":{"openWorldHint":false,"readOnlyHint":true}}'
    character(*), parameter :: analysis_component = &
        '"component":{"type":"integer","minimum":0,"maximum":2147483647,"description":"Zero for magnitude or one-based component."}'
    character(*), parameter :: tool_inspect_simulation = &
        '{"name":"inspect_simulation","description":"Check the current host solver connection, permissions, update policy, '// &
        'state and generation. No solver code or field arrays are returned.","inputSchema":{"type":"object","properties":{}'//analysis_read
    character(*), parameter :: tool_set_simulation = &
        '{"name":"set_simulation","description":"Control only the solver already connected and authorized by the host. '// &
        'Run schedules a solve. Stop cancels it. Accept stores current results in one Undo. Manual, automatic and deferred '// &
        'change when solving starts. Use inspect_simulation first and pass its generation unchanged.",'// &
        '"inputSchema":{"type":"object","properties":{"generation":{"type":"string","minLength":1,"maxLength":20},'// &
        '"action":{"type":"string","enum":["run","stop","accept","manual","automatic","deferred"]}},'// &
        '"required":["generation","action"],"additionalProperties":false},"annotations":{"openWorldHint":true}}'
    character(*), parameter :: tool_inspect_sets = &
        '{"name":"inspect_sets","description":"List named sets on a current mesh or IGA source. Pass name to page one set by member. '// &
        'Use the returned design_revision as if_revision on later pages and edits.",'// &
        '"inputSchema":{"type":"object","properties":{'//mesh_target//',"name":{"type":"string","minLength":1},'// &
        analysis_page//'},"required":["target"]'//analysis_read
    character(*), parameter :: tool_edit_set = &
        '{"name":"edit_set","description":"Add a named set with location and one-based ids. Update replaces membership. '// &
        'For side sets supply cell ids and matching local sides. Rename takes new_name. Remove takes only target, name and action.",'// &
        '"inputSchema":{"type":"object","properties":{'//mesh_target//',"action":{"type":"string","enum":["add","update","rename","remove"]},'// &
        '"name":{"type":"string","minLength":1},"new_name":{"type":"string","minLength":1},'// &
        '"location":{"type":"string","enum":["node","cell","side","coefficient","element"]},'// &
        '"ids":{"type":"array","minItems":1,"items":{"type":"integer","minimum":1,"maximum":2147483647}},'// &
        '"sides":{"type":"array","minItems":1,"items":{"type":"integer","minimum":1,"maximum":6}}},'// &
        '"required":["target","action","name"],"additionalProperties":false},"annotations":{"openWorldHint":false}}'
    character(*), parameter :: tool_inspect_fields = &
        '{"name":"inspect_fields","description":"List solver field metadata on a mesh or IGA source. Pass name for a range, '// &
        'optionally with component. Transient fields include step count and times in seconds. Use probe_field for one entity.",'// &
        '"inputSchema":{"type":"object","properties":{'//mesh_target//',"name":{"type":"string","minLength":1},'// &
        analysis_component//','//analysis_page//'},"required":["target"]'//analysis_read
    character(*), parameter :: tool_set_field_view = &
        '{"name":"set_field_view","description":"Display a mesh result or sample an IGA field on its existing mesh. Omit lower and upper for auto range, or supply both. '// &
        'Use global_range for all recorded steps or a nodal/coefficient deformation for display only. An empty name disables. '// &
        'For the displayed target and name, action playback accepts only step (one-based) or time (seconds), playing, '// &
        'speed (positive multiplier), loop, interpolate, follow (latest results), and global_range.",'// &
        '"inputSchema":{"type":"object","properties":{'//mesh_target//',"name":{"type":"string"},'//analysis_component//','// &
        '"mesh_id":{"type":"integer","minimum":1,"maximum":2147483647,"description":"Existing display mesh of this source."},'// &
        '"palette":{"type":"string","minLength":1},"lower":{"type":"number"},"upper":{"type":"number"},'// &
        '"deformation":{"type":"string"},"scale":{"type":"number"},"global_range":{"type":"boolean"},'// &
        '"action":{"type":"string","enum":["playback"]},"step":{"type":"integer","minimum":1,"maximum":2147483647},'// &
        '"time":{"type":"number"},"speed":{"type":"number","exclusiveMinimum":0},"playing":{"type":"boolean"},'// &
        '"loop":{"type":"boolean"},"interpolate":{"type":"boolean"},"follow":{"type":"boolean"}},'// &
        '"required":["target","name"],"additionalProperties":false},"annotations":{"openWorldHint":false}}'
    character(*), parameter :: tool_probe_field = &
        '{"name":"probe_field","description":"Read values at a single one-based result row in the field location, with units. '// &
        'Use offset and limit to page components, or history=true to page recorded times (seconds) and values for a single component.",'// &
        '"inputSchema":{"type":"object","properties":{'//mesh_target//',"name":{"type":"string","minLength":1},'// &
        '"history":{"type":"boolean"},'//analysis_component//','// &
        '"include_sets":{"type":"boolean","description":"Find matching named sets for this entity."},'// &
        '"row":{"type":"integer","minimum":1,"maximum":2147483647},'//analysis_page//'},"required":["target","name","row"]'//analysis_read

    character(*), parameter :: mesh_properties = mesh_target// &
        ',"cells":{"type":"array","items":{"oneOf":[{"type":"integer","minimum":1,'// &
        '"maximum":2147483646},{"type":"string","minLength":1,"maxLength":256}]},"minItems":1,"maxItems":3},"patch_cells":{"type":"array","minItems":1,'// &
        '"items":{"type":"object","properties":{"patch_id":{"type":"integer","minimum":1,"maximum":2147483647},'// &
        '"cells":{"type":"array","items":{"type":"integer","minimum":1,"maximum":2147483646},"minItems":1,'// &
        '"maxItems":3}},"required":["patch_id","cells"],"additionalProperties":false}},'// &
        '"target_size":{"oneOf":[{"type":"number","exclusiveMinimum":0},{"type":"string","minLength":1,"maxLength":256}]},'// &
        '"reuse":{"type":"boolean","const":true,"description":"Reuse one existing mesh sizing rule."},'// &
        '"synchronize":{"type":"boolean"},'// &
        '"conforming":{"type":"boolean"}'

    character(*), parameter :: mesh_sizing_choice = &
        '"oneOf":[{"required":["cells"]},{"required":["patch_cells"]},{"required":["target_size"]},{"required":["reuse"]}],"additionalProperties":false}'

    character(*), parameter :: tool_preview_mesh = &
        '{"name":"preview_mesh","description":"Preview mesh sizing without changing the model. Choose cells (uniform), patch_cells '// &
        '(per member), or target_size. Cells accept Number expressions and target_size accepts a Length expression referencing project parameters. Synchronization defaults on for target size and off for exact counts. Reports mapped '// &
        'interface conflicts, synchronized counts, final cells and apply eligibility. Use detail=changes or summary for large '// &
        'assemblies. Page rows with next_offset. Wait for this result before calling mesh. Copy its preview_revision exactly and repeat the same target and sizing.",'// &
        '"inputSchema":{"type":"object","properties":{'//mesh_properties//',"detail":{"type":"string","enum":["all","changes","summary"]},'// &
        '"offset":{"type":"integer","minimum":0},"limit":{"type":"integer","minimum":1,"maximum":128}},'//mesh_sizing_choice//','// &
        '"annotations":{"openWorldHint":false,"readOnlyHint":true}}'

    character(*), parameter :: tool_mesh = &
        '{"name":"mesh","description":"Generate or replace a structured mesh for a patch, assembly or existing mesh. Use uniform '// &
        'cells, per-member patch_cells or physical target_size. Link cells to whole Number expressions or target_size to a Length expression using project parameters. Set synchronize to match tangential counts across interfaces. '// &
        'Set conforming to share matching endpoint, edge or face nodes on explicit joins. Call directly for known sizing. Returns validity, conforming status, node and element counts. If sizing was previewed, pass its revision.",'// &
        '"inputSchema":{"type":"object","properties":{'//mesh_properties//',"preview_revision":{"type":"string","minLength":1}},'// &
        mesh_sizing_choice//',"annotations":{"openWorldHint":false}}'

    character(*), parameter :: lattice_axis='{"type":"string","enum":["u","v","w"]}', &
        lattice_xyz='{"type":"array","items":{"type":"number"},"minItems":3,"maxItems":3}'
    character(*), parameter :: lattice_coordinates = &
        '"frame":'//frame_schema//',"working_frame":{"type":"boolean","description":"Use the active working frame. '// &
        'Use frame:lattice for the frame captured at fit. Omit both frame fields for World."},'// &
        '"unit":{"type":"string","enum":["mm","cm","m","in","ft"],"description":"Length unit for positions, offsets and geometric tolerance. Defaults to model units."}'
    character(*), parameter :: lattice_rules = &
        '[{"if":{"required":["op"],"properties":{"op":{"enum":["insert","remove"]}}},"then":{"required":["axis","value"],'// &
        '"propertyNames":{"enum":["op","axis","value","tolerance"]},"description":"Use a lattice axis and knot value."}},'// &
        '{"if":{"required":["op"],"properties":{"op":{"enum":["move","domain"]}}},"then":{"required":["axis","value","to"],'// &
        '"propertyNames":{"enum":["op","axis","value","to"]},"description":"For move give the stored knot and destination. For domain give lower and upper bounds."}},'// &
        '{"if":{"required":["op"],"properties":{"op":{"enum":["elevate","reduce"]}}},"then":{"required":["axis"],'// &
        '"propertyNames":{"enum":["op","axis","tolerance"]},"description":"Change the degree by one on the lattice axis."}},'// &
        '{"if":{"required":["op"],"properties":{"op":{"enum":["pin","unpin"]}}},"then":{"required":["patch_id","control"],'// &
        '"propertyNames":{"enum":["op","patch_id","control"]},"description":"Use patch_id and the local control from inspect_lattice with control_offset."}},'// &
        '{"if":{"not":{"required":["op"]}},"then":{"required":["handle"],"anyOf":[{"required":["position"]},{"required":["offset"]},{"required":["weight"]}],'// &
        '"not":{"required":["offset","position"]},"propertyNames":{"enum":["handle","position","offset","weight","row"]},'// &
        '"description":"Use a current handle ID. Choose an absolute position or a relative offset, optionally with a positive weight."}}]'
    character(*), parameter :: lattice_edits_property = &
        '"edits":{"type":"array","minItems":1,"items":{"type":"object","properties":{'// &
        '"op":{"type":"string","enum":["insert","remove","move","elevate","reduce","domain","pin","unpin"]},'// &
        '"axis":'//lattice_axis//',"row":'//lattice_axis//','// &
        '"value":{"type":"number"},"to":{"type":"number"},"tolerance":{"type":"number","minimum":0},'// &
        '"patch_id":{"type":"integer","minimum":1},"control":{"type":"integer","minimum":1},'// &
        '"handle":{"type":"integer","minimum":1},"offset":'//lattice_xyz//',"position":'//lattice_xyz//','// &
        '"weight":{"type":"number","exclusiveMinimum":0}},'// &
        '"allOf":'//lattice_rules//','// &
        '"additionalProperties":false}}'

    character(*), parameter :: tool_inspect_lattice = &
        '{"name":"inspect_lattice","description":"Inspect free-form deformation handles, weights, degrees and knots '// &
        'of the open viewport lattice or current selection. Optional edits are a read-only trial. Handle IDs are '// &
        'one-based, U fastest. Read handles with handle_offset and handle_limit; continue with next_handle_offset. A control_offset or control_limit requests geometry controls and pins without handles unless both pages are requested. Continue '// &
        'with next_control_offset if present. Each position uses the returned frame and unit. world_position uses World and model_unit. '// &
        'Use frame=lattice to inspect in the fitted axes named by lattice_frame.","inputSchema":{"type":"object","properties":{'//lattice_coordinates//','//lattice_edits_property// &
        ',"control_offset":{"type":"integer","minimum":0},"control_limit":{"type":"integer","minimum":1,"maximum":128},'// &
        '"handle_offset":{"type":"integer","minimum":0},"handle_limit":{"type":"integer","minimum":1,"maximum":128}},'// &
        '"not":{"required":["frame","working_frame"]},"additionalProperties":false},"annotations":{"readOnlyHint":true}}'

    character(*),parameter :: linked_offset='{"oneOf":[{"type":"number"},{"type":"string","minLength":1,"maxLength":256}]}'
    character(*),parameter :: linked_lattice='"linked_copy":{"type":"object","properties":{'// &
        '"handle":{"type":"integer","minimum":1},"row":'//lattice_axis//','// &
        '"offset":{"type":"array","minItems":3,"maxItems":3,"items":'//linked_offset//'},'// &
        '"weight":{"oneOf":[{"type":"number","exclusiveMinimum":0},{"type":"string","minLength":1,"maxLength":256}]}},'// &
        '"required":["handle","offset"],"additionalProperties":false}'
    character(*), parameter :: tool_deform_selection = &
        '{"name":"deform_selection","description":"Free-form deformation of selected curves, surfaces, volumes or a multipatch. '// &
        'Preview opens or updates the live viewport lattice. Apply (default) commits the open draft or supplied edits in one Undo. '// &
        'Cancel discards an open draft. Handle position is a point and offset is a vector in frame and unit. Use frame=lattice for the fitted axes. The returned handle_position is a World cursor anchor in model units. '// &
        'handle_position_in_frame uses the returned frame and unit. Row translates the parametric row through the handle '// &
        'and weight sets its weights. Pin/unpin uses patch_id and local geometry control. Insert/remove use value; '// &
        'move takes a stored value and to; domain takes lower value and upper to. Elevate/reduce change one degree. '// &
        'Inspect after structural edits for current handle IDs. For one linked patch with no open draft, use linked_copy alone '// &
        'with optional unit to create a driven copy. Supply handle, XYZ offset in the active working frame and optional row and '// &
        'weight. Offset components and weight accept values or parameter expressions.","inputSchema":{"type":"object","properties":{'// &
        lattice_coordinates//','//lattice_edits_property//','//linked_lattice//',"mode":{"type":"string","enum":["preview","apply","cancel"]}},'// &
        '"not":{"required":["frame","working_frame"]},"allOf":[{"if":{"required":["linked_copy"]},"then":{"propertyNames":{"enum":["linked_copy","unit"]}}},'// &
        '{"if":{"required":["mode"],"properties":{"mode":{"enum":["cancel"]}}},"then":{"propertyNames":{"enum":["mode"]}}}],'// &
        '"additionalProperties":false},"annotations":{"openWorldHint":false}}'

    character(*), parameter :: pattern_common = '"op","targets","references","direction","frame","working_frame","unit","preview"'
    character(*), parameter :: pattern_sources = '{"type":"array","minItems":1,"items":{"type":"object","properties":{'// &
        '"kind":{"enum":["curve","surface","volume","assembly"],"type":"string"},"id":{"type":"integer","minimum":1}},'// &
        '"required":["kind","id"],"additionalProperties":false}}'
    character(*), parameter :: pattern_rules = &
        '[{"if":{"required":["op"],"properties":{"op":{"enum":["mirror"]}}},"then":{"propertyNames":{"enum":['//pattern_common//',"plane","origin"]},'// &
        '"description":"Use a plane, normal, planar face, or three points."}},'// &
        '{"if":{"required":["op"],"properties":{"op":{"enum":["linear"]}}},"then":{"required":["copies"],'// &
        '"propertyNames":{"enum":['//pattern_common//',"axis","distance","copies","spacing"]},"properties":{"spacing":{"enum":["step","extent"]}},'// &
        '"dependentRequired":{"axis":["distance"],"references":["distance"]},"description":"Use a displacement or a direction with a signed distance."}},'// &
        '{"if":{"required":["op","spacing"],"properties":{"op":{"enum":["circular"]},"spacing":{"enum":["full"]}}},"then":{"required":["copies"],'// &
        '"propertyNames":{"enum":['//pattern_common//',"axis","origin","copies","spacing","reverse"]},"description":"The original occupies the first position on the ring."}},'// &
        '{"if":{"required":["op"],"properties":{"op":{"enum":["circular"]},"spacing":{"enum":["step","extent"]}}},"then":{"required":["copies","angle"],'// &
        '"propertyNames":{"enum":['//pattern_common//',"axis","origin","copies","spacing","angle"]},"description":"Use a signed angle in degrees."}}]'
    character(*), parameter :: tool_pattern_selection = &
        '{"name":"pattern_selection","description":"Mirror or pattern whole patches and assemblies, preserving joins. Link distance or angle to a Length or Angle parameter by name on linked sources only. Omit targets for the current selection. '// &
        'Set preview:true to review placements and apply with build_model(preview_revision). One Apply creates all copies in one Undo.",'// &
        '"inputSchema":{"type":"object","properties":{"op":{"type":"string","enum":["mirror","linear","circular"]},'// &
        '"targets":'//pattern_sources//',"references":{"type":"array","items":'//construction_target//',"minItems":1,"maxItems":3,'// &
        '"description":"World-space plane from a planar surface or face or three points, or axis from a straight curve or edge or two points, in order."},'// &
        '"direction":'//lattice_xyz//',"origin":'//lattice_xyz//',"plane":{"type":"string","enum":["XY","YZ","ZX"]},"axis":{"type":"string","enum":["X","Y","Z"]},'// &
        '"frame":'//frame_schema//',"working_frame":{"type":"boolean","description":"Use the active frame. Omitting both frame fields uses World."},'// &
        '"distance":{"oneOf":[{"type":"number"},{"type":"string","minLength":1}]},"unit":{"type":"string","enum":["mm","cm","m","in","ft"]},'// &
        '"copies":{"type":"integer","minimum":1,"description":"Additional copies per source, excluding the original."},'// &
        '"spacing":{"type":"string","enum":["step","extent","full"],"default":"step","description":"Spacing per copy, total span to last copy, or a full ring."},'// &
        '"angle":{"oneOf":[{"type":"number"},{"type":"string","minLength":1}]},"reverse":{"type":"boolean","description":"Reverse full-circle winding."},"preview":{"type":"boolean"}},'// &
        '"required":["op"],"oneOf":[{"required":["direction"]},{"required":["references"]},{"required":["plane"]},{"required":["axis"]}],'// &
        '"not":{"required":["frame","working_frame"]},"allOf":'//pattern_rules//',"additionalProperties":false}}'

    character(*), parameter :: selection_transform_rules = &
        '[{"if":{"properties":{"op":{"enum":["align"]}}},"then":{"required":["destination"],"propertyNames":{"enum":["op","source","destination"]}}},'// &
        '{"if":{"required":["op"],"properties":{"op":{"enum":["move"]}}},"then":{"required":["offset"],"propertyNames":{"enum":["op","offset","unit","frame","working_frame"]},'// &
        '"description":"Supply offset as [dx,dy,dz] in model units or the explicit unit."}},'// &
        '{"if":{"required":["op"],"properties":{"op":{"enum":["rotate"]}}},"then":{"required":["angles"],"propertyNames":{"enum":["op","angles","pivot","unit","frame","working_frame"]},'// &
        '"description":"Supply angles in degrees about frame X, Y and Z, in that order. For an X rotation use [degrees,0,0]."}},'// &
        '{"if":{"required":["op"],"properties":{"op":{"enum":["scale"]}}},"then":{"required":["factors"],"propertyNames":{"enum":["op","factors","pivot","unit","frame","working_frame"]},'// &
        '"description":"Supply three nonzero XYZ scale factors. The pivot defaults to the frame origin."}},'// &
        '{"if":{"required":["op"],"properties":{"op":{"enum":["affine"]}}},"then":{"required":["matrix"],"propertyNames":{"enum":["op","matrix","offset","pivot","unit","frame","working_frame"]},'// &
        '"description":"Supply the 3 by 3 linear matrix by rows. Offset is an optional XYZ displacement."}}]'
    character(*), parameter :: tool_transform_selection = &
        '{"name":"transform_selection","description":"Apply an exact Move, Rotate, Scale or Affine transform to '// &
        'selected independent patches of one dimension or a validated multipatch. One Undo restores all. For move supply '// &
        'offset XYZ. For rotate supply angles in degrees applied about frame X, Y and Z in that order. For scale '// &
        'supply nonzero XYZ factors. For affine supply a 3×3 matrix by row and optionally an offset. Rotate, scale '// &
        'and affine accept selection_center, frame_origin (default) or a pivot point. Offset and pivot use project units unless an '// &
        'explicit unit is supplied. For align, map source (defaults to the active working frame) onto destination. '// &
        'Named frames and inline frame definitions are accepted. Inline origins use model units. Alignment maps the two origins directly.","inputSchema":{"type":"object","properties":{"op":{"type":"string",'// &
        '"enum":["move","rotate","scale","affine","align"]},"source":'//frame_schema//',"destination":'//frame_schema//',"working_frame":{"type":"boolean"},"frame":'//frame_schema//',"offset":{"type":"array","items":{"type":"number"},'// &
        '"minItems":3,"maxItems":3},"angles":{"type":"array","items":{"type":"number"},"minItems":3,"maxItems":3},'// &
        '"factors":{"type":"array","items":{"type":"number"},"minItems":3,"maxItems":3},"matrix":{"type":"array",'// &
        '"items":{"type":"array","items":{"type":"number"},"minItems":3,"maxItems":3},"minItems":3,"maxItems":3},'// &
        '"pivot":{"oneOf":[{"type":"string","enum":["frame_origin","selection_center"]},'//construct_xyz//']},"unit":{"type":"string",'// &
        '"enum":["mm","cm","m","in","ft"]}},"required":["op"],'//exclusive_frame//',"allOf":'//selection_transform_rules//',"additionalProperties":false},'// &
        '"annotations":{"openWorldHint":false}}'

    character(*), parameter :: existing_construction_rules = &
        '[{"if":{"required":["op"],"properties":{"op":{"enum":["extrude"]}}},"then":{"required":[],"propertyNames":{"enum":["op","name","kind","profiles","targets","preview","vector","distance","axis_targets","assembly","frame","profile_frame","design_revision"]},'// &
        '"properties":{"profiles":{"minItems":1,"maxItems":1},"targets":{"minItems":1,"maxItems":1}},'// &
        '"oneOf":[{"required":["vector"]},{"required":["distance"]}],'// &
        '"dependentRequired":{"axis_targets":["distance"],"assembly":["targets"]},'// &
        '"description":"Extrude one profile with an XYZ vector or a signed normal distance. With a picked axis supply distance."}},'// &
        '{"if":{"required":["op"],"properties":{"op":{"enum":["revolve"]}}},"then":{"required":["angle_degrees"],"propertyNames":{"enum":["op","name","kind","profiles","targets","preview","angle_degrees","axis_point","vector","axis_targets","frame","profile_frame","design_revision"]},'// &
        '"properties":{"profiles":{"minItems":1,"maxItems":1},"targets":{"minItems":1,"maxItems":1}},'// &
        '"oneOf":[{"required":["vector"]},{"required":["axis_targets"]}],'// &
        '"dependentRequired":{"vector":["axis_point"],"axis_point":["vector"]},'// &
        '"description":"Supply angle_degrees and either axis_point plus an XYZ direction vector, or a picked axis."}},'// &
        '{"if":{"required":["op"],"properties":{"op":{"enum":["sweep"]}}},"then":{"required":[],"propertyNames":{"enum":["op","name","kind","profiles","targets","preview","path","spine","attachment","reference","follow_tolerance","frame","profile_frame"]},'// &
        '"properties":{"profiles":{"minItems":1,"maxItems":1},"targets":{"minItems":1,"maxItems":1}},'// &
        '"oneOf":[{"required":["spine"]},{"required":["path"]}],'// &
        '"dependentRequired":{"reference":["follow_tolerance"]},'// &
        '"description":"Supply one spine curve ID or a picked path. Set follow_tolerance alone for minimum twist, or also set reference for a fixed direction."}},'// &
        '{"if":{"required":["op"],"properties":{"op":{"enum":["loft"]}}},"then":{"required":[],"propertyNames":{"enum":["op","name","kind","profiles","targets","preview","degree","match_sections","orientations","parameters","profile_frame"]},'// &
        '"properties":{"profiles":{"minItems":2},"targets":{"minItems":2}},'// &
        '"description":"Choose at least two ordered sections. Omit degree or use zero for automatic degree."}},'// &
        '{"if":{"required":["op"],"properties":{"op":{"enum":["fill_surface"]}}},"then":{"propertyNames":{"enum":["op","name","kind","profiles","targets","preview","auto_arrange","anchor"]},'// &
        '"properties":{"profiles":{"minItems":4,"maxItems":4},"targets":{"minItems":4,"maxItems":4},"kind":{"enum":["curve"]},"anchor":{"maximum":4}},'// &
        '"description":"Supply 4 boundary curves or edges. Use anchor to choose the U min input, or auto_arrange:false for explicit side order and orientation."}},'// &
        '{"if":{"required":["op"],"properties":{"op":{"enum":["fill_volume"]}}},"then":{"propertyNames":{"enum":["op","name","kind","profiles","targets","preview","auto_arrange","anchor"]},'// &
        '"properties":{"profiles":{"minItems":6,"maxItems":6},"targets":{"minItems":6,"maxItems":6},"kind":{"enum":["surface"]},"anchor":{"maximum":6}},'// &
        '"description":"Supply 6 boundary surfaces or faces. Use anchor to choose the U min input, or auto_arrange:false for explicit side order and orientation."}},'// &
        '{"if":{"required":["op"],"properties":{"op":{"enum":["fillet"]}}},"then":{"required":["size"],"propertyNames":{"enum":["op","name","kind","profiles","targets","preview","corner","corners","size"]},'// &
        '"properties":{"profiles":{"minItems":1,"maxItems":1},"targets":{"minItems":1,"maxItems":1},"kind":{"enum":["curve"]}},'//corner_choice//',"description":"'//corner_hint//'"}},'// &
        '{"if":{"required":["op"],"properties":{"op":{"enum":["chamfer"]}}},"then":{"required":["size"],"propertyNames":{"enum":["op","name","kind","profiles","targets","preview","corner","corners","size","second_distance"]},'// &
        '"properties":{"profiles":{"minItems":1,"maxItems":1},"targets":{"minItems":1,"maxItems":1},"kind":{"enum":["curve"]}},'//corner_choice//',"description":"'//corner_hint//' Use second_distance for unequal setbacks."}}]'
    character(*), parameter :: tool_construct_prefix = &
        '{"name":"construct","description":"Construct from whole profiles (kind and profiles) or ordered targets from picking (kind, id, feature, index). '// &
        'Preview any construct operation with preview:true, then apply its preview_revision with build_model. Extrude by vector, by signed distance along a planar normal, or along axis_targets (straight edge/two vertices). assembly extends a member face. Revolve '// &
        'uses axis_point and vector or axis_targets. On one linked profile, pass a dimension object for distance or angle_degrees plus design_revision to keep the result linked. '// &
        'Sweep accepts spine ID or a path target, optional attachment in model coordinates and follow_tolerance '// &
        'for minimum twist or add reference for fixed-reference following. profile_frame places XY profiles on its working plane. Loft accepts optional increasing parameters, degree and match_sections. Fill takes 4 curves/edges or 6 surfaces/faces and matches their orientation. Fillet/chamfer edits one or more corners between straight spans. One Undo removes the edit.",'// &
        '"inputSchema":{"type":"object","properties":{"preview":{"type":"boolean"},"op":{"type":"string","enum":["extrude","revolve","sweep","loft","fill_surface","fill_volume","fillet","chamfer"]},'// &
        '"name":{"type":"string","minLength":1},"kind":{"type":"string","enum":["curve","surface"]},'// &
        '"profiles":{"type":"array","items":{"type":"integer","minimum":1},"minItems":1},"targets":{"type":"array","items":'//construction_target//',"minItems":1},'// &
        '"frame":'//frame_schema//',"axis_targets":{"type":"array","items":'//construction_target//',"minItems":1,"maxItems":2},"vector":'//construct_xyz//',"axis_point":'//construct_xyz//','// &
        '"attachment":'//construct_xyz//',"reference":'//construct_xyz//',"path":'//construction_target//',"assembly":{"type":"integer","minimum":1},'// &
        boundary_options//','// &
        design_stamp//',"angle_degrees":{"oneOf":[{"type":"number","minimum":-360,"maximum":360},'//new_dimension//']},'// &
        '"distance":{"oneOf":[{"type":"number"},'//new_dimension//']},"follow_tolerance":{"type":"number","exclusiveMinimum":0},'// &
        '"spine":{"type":"integer","minimum":1},"degree":{"type":"integer","minimum":0},"match_sections":{"type":"boolean"},'//profile_options//','//loft_axes_schema//'},'// &
        '"required":["op","name"],"allOf":'
    character(*), parameter :: tool_construct_suffix = &
        ',"dependentRequired":{"kind":["profiles"],"profiles":["kind"]},"oneOf":[{"required":["kind","profiles"]},{"required":["targets"]}],"additionalProperties":false},"annotations":{"openWorldHint":false}}'

    character(*), parameter :: deletion_target_properties = &
        '"kind":{"type":"string","enum":["curve","surface","volume","assembly","mesh"]},'// &
        '"id":{"type":"integer","minimum":1,"maximum":2147483647}'

    character(*), parameter :: tool_delete = &
        '{"name":"delete","description":"Delete whole patches, assemblies or meshes. Use a kind and ID from inspect, '// &
        'an array of exact targets, or selection true to delete the current selection. Batch deletion removes affected meshes '// &
        'and is one Undo step. To delete an assembly with its geometry, get its member IDs from inspect_assembly and include '// &
        'both the assembly and those patches in targets. Include every assembly that contains a patch being deleted.",'// &
        '"inputSchema":{"type":"object","properties":{'//deletion_target_properties//',"selection":{"type":"boolean"},'// &
        '"targets":{"type":"array","minItems":1,"items":{"type":"object","properties":{'//deletion_target_properties// &
        '},"required":["kind","id"],"additionalProperties":false}}},"oneOf":[{"required":["kind","id"]},'// &
        '{"required":["targets"]},{"required":["selection"]}],"additionalProperties":false},'// &
        '"annotations":{"openWorldHint":false}}'

    character(*), parameter :: material_fields='"rgb","opacity","metallic","roughness"'
    character(*), parameter :: optical_fields='"specular","anisotropy","clearcoat","reflection","transmission",'// &
        '"ior","absorption_distance","tint_red","tint_green","tint_blue"'
    character(*), parameter :: scale_fields='"roughness_scale","metallic_scale","opacity_scale","emission_scale","height_scale","normal_scale"'
    character(*), parameter :: named_fields=material_fields//','//optical_fields//','//scale_fields//',"boundary","ray_depth","albedo",'// &
        '"roughness_channel","metallic_channel","opacity_channel","emission_channel","height_channel","normal_channel"'
    character(*), parameter :: detail_range='{"type":"number","minimum":0,"maximum":100}'
    character(*), parameter :: map_channels='"off","red","green","blue","luminance"'
    character(*), parameter :: scalar_map='{"type":"string","enum":['//map_channels//']}'
    character(*), parameter :: tool_set_material_prefix = &
        '{"name":"set_material","description":"Change a finish or project lighting in one Undo step. '// &
        'Use action lighting without a selection for exposure (stops), intensity (key multiplier) or direction '// &
        '(nonzero vector toward the key in camera coordinates: +X right, +Y down, +Z toward viewer). '// &
        'Set light_type to camera or point. A position (XYZ) or positive range switches to point. '// &
        'Range halves key intensity at that distance. Use frame or working_frame for position, unit for position or range. '// &
        'Direction switches back to camera. Enable hdr=true for white_balance (RGB gains, 1 neutral), '// &
        'compression (highlight roll-off) and transfer (srgb or linear). Use hdr=false for standard CAD shading. '// &
        'Reset lighting and output with reset=true alone. Inspect via inspect_view. '// &
        'Use action texture with name to map an existing project image. Read texture.id from inspect scope materials. '// &
        'Set texture_id to that ID, omit to adjust the current mapping or use 0 alone to clear it. No paths or image uploads. '// &
        'Or supply field instead of texture_id. Map u,v in [0,1] and Numbers to linear intensity [0,1], e.g. frac(Bands*u). '// &
        'Use projection uvw with a new or existing field for normalized u,v,w on all volume faces (w=0 on surfaces). '// &
        'Set field_resolution in pixels per side to generate or resize a field. '// &
        'UVW excludes texture_id, frame and tile settings. Reserve u, v, pi and also w in UVW. '// &
        'Read linked IDs in texture.parameters. Use arithmetic, frac(x), mix(a,b,t) and noise(x,y). '// &
        'Scale is tile size. UV uses normalized face coordinates. Planar (XY), box and triplanar use model lengths. '// &
        'Cylindrical and spherical U use turns from X toward Y. V uses local Z length or south-to-north fraction respectively. '// &
        'With a spatial projection, use frame or working_frame for one fixed placement across patches, '// &
        'or patch_local=true to follow each patch independently. Use patch_local=false for World. '// &
        'For a shared moving frame specify multipatch_id and optionally anchor_patch (a member patch ID from inspect_assembly, '// &
        'first member if omitted). All users of that named material follow the anchor. Omit frame, working_frame and patch_local. '// &
        'Offset in tiles, rotation in degrees CCW. Set repeat=false to clamp. '// &
        'Apply appearance to selected whole patches and multipatches together. Use set_selection for multiple targets. '// &
        'Overlapping members change once. Curves support local RGB, opacity and reset only. '// &
        'Use one volume for face overrides. Edit, bind, rename and remove use a project name without selection. '// &
        'Without action, edit unlinked appearance only. RGB and opacity are bytes (255 opaque). Metallic and roughness '// &
        'are whole percentages for surfaces and volumes. Omitted values are preserved. For surfaces and volumes, use create '// &
        'to copy the selection into a named project material and assign it, assign to link an existing name, or detach to keep local values. '// &
        'Use face (1–6) on a single volume to create, assign or reset an override. Using reset=true alone also clears face links. '// &
        'Use inspect scope materials to find case-sensitive names. Rename with name and new_name to preserve all links. '// &
        'Edit and bind affect every use. Setting a literal clears its binding. '// &
        'Create or edit with specular, anisotropy, clearcoat, reflection, transmission and tint channels in percent. '// &
        'Reflection traces the scene. Transmission uses the remainder. Thin sheets pass light straight through. '// &
        'Use closed only for a whole volume. Set ior for refraction and absorption_distance in model units for tint (0 off). '// &
        'Use ray_depth to limit scene hits. Maps share the assigned image or field and placement. '// &
        'Set albedo=false for data only. Choose a property channel (off disables it) and scale (multiplier, default 1). '// &
        'Mapped roughness and metallic replace the base values, opacity multiplies it. Height and normal affect shading only. '// &
        'Clearing the texture disables maps and restores albedo. Bind absorption_distance to a Length, ior to a Number (1–4), '// &
        'other finish values to Numbers (0–100, scales are multipliers, others percentages) by inspect_design ID. '// &
        'For a tile, bind tile_u and tile_v to positive Lengths on spatial length axes and Numbers elsewhere. '// &
        'Bind offset_u and offset_v to Numbers and rotation to an Angle. Changing projection drops incompatible links. '// &
        'Use parameter 0 to unlink. Remove unused names only.",'// &
        '"inputSchema":{"type":"object","minProperties":1,"properties":{'// &
        '"action":{"type":"string","enum":["create","assign","edit","detach","remove","bind","rename","lighting","texture"]},'// &
        '"name":{"type":"string","minLength":1,"maxLength":64},"new_name":{"type":"string","minLength":1,"maxLength":64},'// &
        '"direction":'//construct_xyz//','

    character(*), parameter :: spatial_maps='"planar","cylindrical","spherical","box","triplanar"'
    character(*), parameter :: ray_properties= &
        '"reflection":'//detail_range//',"transmission":'//detail_range//','// &
        '"tint_red":'//detail_range//',"tint_green":'//detail_range//',"tint_blue":'//detail_range//','// &
        '"ior":{"type":"number","minimum":1,"maximum":4},'// &
        '"absorption_distance":{"type":"number","minimum":0,"maximum":1e12},'// &
        '"boundary":{"type":"string","enum":["thin","closed"]},"ray_depth":{"type":"integer","minimum":1,"maximum":8},'
    character(*), parameter :: tool_set_material_properties = &
        '"hdr":{"type":"boolean"},"transfer":{"type":"string","enum":["srgb","linear"]},'// &
        '"white_balance":{"type":"array","items":{"type":"number","minimum":0,"maximum":8},"minItems":3,"maxItems":3},'// &
        '"compression":{"type":"number","minimum":0,"maximum":1},'// &
        '"light_type":{"type":"string","enum":["camera","point"]},"position":'//construct_xyz//','// &
        '"field_resolution":{"type":"integer","minimum":1,"maximum":1024,"description":'// &
        '"Field pixels per side. UVW requires a power of two from 2 to 1024 per face."},'// &
        '"range":{"type":"number","exclusiveMinimum":0},"field":{"type":"string","minLength":1,"maxLength":256},'// &
        '"texture_id":{"type":"integer","minimum":0,"maximum":2147483647},'// &
        '"projection":{"type":"string","enum":["uv","uvw",'//spatial_maps//']},'// &
        coordinate_fields//',"patch_local":{"type":"boolean"},"repeat":{"type":"boolean"},"rotation":{"type":"number"},'// &
        '"multipatch_id":{"type":"integer","minimum":1,"maximum":2147483647},'// &
        '"anchor_patch":{"type":"integer","minimum":1,"maximum":2147483647},'// &
        '"scale":{"type":"array","items":{"type":"number","exclusiveMinimum":0},"minItems":2,"maxItems":2},'// &
        '"offset":{"type":"array","items":{"type":"number"},"minItems":2,"maxItems":2},'// &
        '"face":{"type":"integer","minimum":1,"maximum":6},'// &
        '"channel":{"type":"string","enum":["opacity","metallic","roughness",'//optical_fields//','//scale_fields// &
        ',"tile_u","tile_v","offset_u","offset_v","rotation"]},'// &
        '"albedo":{"type":"boolean"},"specular":'//detail_range//',"anisotropy":'//detail_range//',"clearcoat":'//detail_range//','// &
        '"roughness_channel":'//scalar_map//',"metallic_channel":'//scalar_map//',"opacity_channel":'//scalar_map//','// &
        '"height_channel":'//scalar_map//',"emission_channel":{"type":"string","enum":['//map_channels//',"rgb"]},'// &
        '"normal_channel":{"type":"string","enum":["off","rgb"]},'// &
        '"roughness_scale":'//detail_range//',"metallic_scale":'//detail_range//',"opacity_scale":'//detail_range//','// &
        '"emission_scale":'//detail_range//',"height_scale":'//detail_range//',"normal_scale":'//detail_range//','// &
        '"parameter":{"type":"integer","minimum":0,"maximum":2147483647},'// &
        '"rgb":{"type":"array","items":{"type":"integer","minimum":0,"maximum":255},"minItems":3,"maxItems":3},'// &
        '"opacity":{"type":"integer","minimum":0,"maximum":255},'// &
        '"metallic":{"type":"integer","minimum":0,"maximum":100},"roughness":{"type":"integer","minimum":0,"maximum":100},'// &
        '"reset":{"type":"boolean","const":true}},"additionalProperties":false,"allOf":['
    character(*), parameter :: tool_set_material_rules = &
        '{"if":{"required":["reset"]},"then":{"propertyNames":{"enum":["reset","face","action"]},'// &
        '"properties":{"action":{"enum":["lighting"]}},"not":{"required":["action","face"]},'// &
        '"description":"Reset appearance, a face override, or lighting separately."}},'// &
        '{"if":{"required":["action"],"properties":{"action":{"enum":["texture"]}}},"then":{'// &
        '"required":["name"],"anyOf":[{"required":["field"]},{"required":["field_resolution"]},{"required":["texture_id"]},{"required":["projection"]},{"required":["scale"]},'// &
        '{"required":["offset"]},{"required":["rotation"]},{"required":["repeat"]}],'// &
        '"propertyNames":{"enum":["action","name","field","field_resolution","texture_id","projection",'// &
        '"scale","offset","rotation","repeat","frame","working_frame","patch_local","multipatch_id","anchor_patch"]},'//exclusive_frame//','// &
        '"dependentRequired":{"anchor_patch":["multipatch_id"]},'// &
        '"allOf":[{"not":{"required":["field","texture_id"]}},{"not":{"required":["field_resolution","texture_id"]}},'// &
        '{"not":{"required":["frame","patch_local"]}},{"not":{"required":["working_frame","patch_local"]}},'// &
        '{"not":{"required":["frame","multipatch_id"]}},{"not":{"required":["working_frame","multipatch_id"]}},'// &
        '{"not":{"required":["patch_local","multipatch_id"]}},'// &
        '{"if":{"required":["projection"],"properties":{"projection":{"type":"string","enum":["uvw"]}}},'// &
        '"then":{"propertyNames":{"enum":["action","name","projection","field","field_resolution"]}}},'// &
        '{"if":{"anyOf":[{"required":["frame"]},{"required":["working_frame"]},{"required":["patch_local"]},{"required":["multipatch_id"]}]},'// &
        '"then":{"required":["projection"],'// &
        '"properties":{"projection":{"type":"string","enum":['//spatial_maps//']}}}},'// &
        '{"if":{"required":["texture_id"],"properties":{"texture_id":{"type":"integer","maximum":0}}},'// &
        '"then":{"maxProperties":3,"description":"Clear a texture using only action, name and texture_id 0."}}]}},'// &
        '{"if":{"required":["action"],"properties":{"action":{"enum":["lighting"]}}},"then":{'// &
        '"propertyNames":{"enum":["action","light_type","position","range","direction","exposure","intensity","reset",'// &
        '"hdr","white_balance","compression","transfer",'// &
        '"frame","working_frame","unit"]},'//exclusive_frame//','// &
        '"anyOf":[{"required":["light_type"]},{"required":["position"]},{"required":["range"]},'// &
        '{"required":["direction"]},{"required":["exposure"]},{"required":["intensity"]},{"required":["reset"]},'// &
        '{"required":["hdr"]},{"required":["white_balance"]},{"required":["compression"]},{"required":["transfer"]}],'// &
        '"dependentRequired":{"frame":["position"],"working_frame":["position"]},'// &
        '"allOf":[{"if":{"required":["unit"]},"then":{"anyOf":[{"required":["position"]},{"required":["range"]}]}},'// &
        '{"if":{"anyOf":[{"required":["white_balance"]},{"required":["compression"]},{"required":["transfer"]}]},'// &
        '"then":{"properties":{"hdr":{"type":"boolean","const":true}}}},'// &
        '{"if":{"required":["direction"]},"then":{"properties":{"light_type":{"type":"string","enum":["camera"]}}}},'// &
        '{"if":{"anyOf":[{"required":["position"]},{"required":["range"]}]},'// &
        '"then":{"properties":{"light_type":{"type":"string","enum":["point"]}},"not":{"required":["direction"]}}}]}},'// &
        '{"if":{"not":{"required":["action"]}},"then":{"propertyNames":{"enum":['//material_fields//',"face","reset"]},'// &
        '"dependentRequired":{"face":["reset"]},"description":"Choose an action to work with named materials."}},'// &
        '{"if":{"required":["action"],"properties":{"action":{"enum":["create"]}}},"then":{"required":["name"],'// &
        '"propertyNames":{"enum":["action","name","face",'//named_fields//']}}},'// &
        '{"if":{"required":["action"],"properties":{"action":{"enum":["assign"]}}},"then":{"required":["name"],'// &
        '"propertyNames":{"enum":["action","name","face"]}}},'// &
        '{"if":{"required":["action"],"properties":{"action":{"enum":["edit"]}}},"then":{"required":["name"],'// &
        '"propertyNames":{"enum":["action","name",'//named_fields//']},"minProperties":3}},'// &
        '{"if":{"required":["action"],"properties":{"action":{"enum":["bind"]}}},"then":{"required":["name","channel","parameter"],'// &
        '"propertyNames":{"enum":["action","name","channel","parameter"]}}},'// &
        '{"if":{"required":["action"],"properties":{"action":{"enum":["detach"]}}},"then":{"maxProperties":1,"description":"Supply detach alone."}},'// &
        '{"if":{"required":["action"],"properties":{"action":{"enum":["rename"]}}},"then":{"required":["name","new_name"],'// &
        '"propertyNames":{"enum":["action","name","new_name"]}}},'// &
        '{"if":{"required":["action"],"properties":{"action":{"enum":["remove"]}}},"then":{"required":["name"],'// &
        '"propertyNames":{"enum":["action","name"]}}}]},"annotations":{"openWorldHint":false}}'

    character(*), parameter :: tool_set_visibility = &
        '{"name":"set_visibility","description":"Show or hide a patch, all members of an assembly, or a current '// &
        'mesh by kind and ID. Keeps the current selection.","inputSchema":{"type":"object",'// &
        '"properties":{"kind":{"type":"string","enum":["curve","surface","volume","assembly","mesh"]},'// &
        '"id":{"type":"integer","minimum":1,"maximum":2147483647},"visible":{"type":"boolean"}},"required":["kind",'// &
        '"id","visible"],"additionalProperties":false},"annotations":{"openWorldHint":false}}'

    character(*), parameter :: tool_copy_patch = &
        '{"name":"copy_patch","description":"Copy a native curve, surface or volume by ID, with a new name and an '// &
        'optional XYZ offset in model units. Selects the new patch and records one Undo.",'// &
        '"inputSchema":{"type":"object","properties":{"kind":{"type":"string","enum":["curve","surface","volume"]},'// &
        '"id":{"type":"integer","minimum":1,"maximum":2147483647},"name":{"type":"string","minLength":1},'// &
        '"offset":{"type":"array","items":{"type":"number"},"minItems":3,"maxItems":3}},"required":["kind","id",'// &
        '"name"],"additionalProperties":false},"annotations":{"openWorldHint":false}}'

    character(*), parameter :: tool_rename_patch = &
        '{"name":"rename_patch","description":"Rename a curve, surface or volume patch by ID. The name edit can be '// &
        'undone.","inputSchema":{"type":"object","properties":{"kind":{"type":"string","enum":["curve","surface",'// &
        '"volume"]},"id":{"type":"integer","minimum":1,"maximum":2147483647},"name":{"type":"string","minLength":1,'// &
        '"maxLength":96}},"required":["kind","id","name"],"additionalProperties":false},'// &
        '"annotations":{"openWorldHint":false}}'

    character(*), parameter :: tool_closest_point = &
        '{"name":"closest_point","description":"Project an XYZ point in the supplied frame (World by default) onto the curve or surface with the given ID. '// &
        'For a volume, search its exterior (default), include its interior, or specify face 1/2 = U min/max, 3/4 = V min/max, 5/6 = W min/max. '// &
        'Returns a numerical closest-point candidate, distance in the requested unit, and native patch parameters in U/V/W order. '// &
        'Displacement points from query to hit. Exterior volume results identify the boundary face. Selection and probe stay in place.",'// &
        '"inputSchema":{"type":"object","properties":{'//coordinate_fields//',"kind":{"type":"string","enum":["curve","surface","volume"]},'// &
        '"id":{"type":"integer","minimum":1,"maximum":2147483647},"point":{"type":"array","items":{"type":"number"},"minItems":3,"maxItems":3},'// &
        '"edge":{"type":"integer","minimum":1,"maximum":12,"description":"Explicit edge ID, without face or interior search."},'// &
        '"face":{"type":"integer","minimum":1,"maximum":6,"description":"Volume exterior only."},"search":{"type":"string","enum":["exterior","include_interior"]}},"required":["kind","id","point"],'// &
        exclusive_frame//',"additionalProperties":false},"annotations":{"openWorldHint":false,"readOnlyHint":true}}'

    character(*), parameter :: tool_set_probe = &
        '{"name":"set_probe","description":"Move the selected patch parameter probe and return the evaluated '// &
        'physical position and first XYZ derivatives per native U/V/W parameter, with knot spans, strongest basis support and any diagnostic. Supply one value per active direction in U, V, W order. Values are in patch parameter '// &
        'coordinates unless normalized is true. Frame and unit apply to physical output only.","inputSchema":{"type":"object","properties":{'//coordinate_fields//',"parameters":{"type":'// &
        '"array","items":{"type":"number"},"minItems":1,"maxItems":3},"normalized":{"type":"boolean"}},'// &
        '"required":["parameters"],'//exclusive_frame//',"additionalProperties":false},"annotations":{"openWorldHint":false}}'

    character(*), parameter :: tool_mesh_quality = &
        '{"name":"inspect_mesh_quality","description":"Optional diagnostic for suspected or requested cell distortion or inversion. Sample cell corners and centre. Returns inverted and near-degenerate '// &
        'cell counts for the inspected range and up to 16 findings with exact pick_mesh_cell IDs. Use next_offset for more cells and '// &
        'next_finding_offset only for omitted details. Set stop_on_full to end each page at 16 findings. Scan up to 8192 cells per call. Reuse mesh_revision across pages. '// &
        'Negative scaled Jacobian means inverted. Other cells at or below threshold in scaled Jacobian or edge ratio are near-degenerate (default 0.02).",'// &
        '"inputSchema":{"type":"object","properties":{"id":{"type":"integer","minimum":1},"offset":{"type":"integer","minimum":0},'// &
        '"limit":{"type":"integer","minimum":1},"threshold":{"type":"number","minimum":0,"maximum":1},'// &
        '"stop_on_full":{"type":"boolean"},"mesh_revision":{"type":"string"}},'// &
        '"required":["id"],"additionalProperties":false},"annotations":{"readOnlyHint":true,"openWorldHint":false}}'

    character(*), parameter :: tool_pick_mesh_cell = &
        '{"name":"pick_mesh_cell","description":"Highlight a cell of a current visible mesh by its one-based cell '// &
        'number. Returns the cell vertices in project units and native mesh order.","inputSchema":{"type":"object",'// &
        '"properties":{"id":{"type":"integer","minimum":1,"maximum":2147483647},"cell":{"type":"integer",'// &
        '"minimum":1,"maximum":2147483647},"face":{"type":"integer","minimum":0,"maximum":6},'// &
        '"mesh_revision":{"type":"string"}},"required":["id","cell"],"additionalProperties":false},'// &
        '"annotations":{"openWorldHint":false}}'

    character(*), parameter :: tool_import_file = &
        '{"name":"import_file","description":"Import IGES (.igs or .iges) or merge an .fcad project into the open '// &
        'document using a project-relative path. For IGES only, optionally supply source_unit or use keep to preserve '// &
        'numeric coordinates. One Undo removes the import.","inputSchema":{"type":"object",'// &
        '"properties":{"path":{"type":"string","minLength":1,"maxLength":1024},"source_unit":{"type":"string",'// &
        '"enum":["mm","cm","m","in","ft","keep"]}},"required":["path"],"additionalProperties":false},'// &
        '"annotations":{"openWorldHint":false}}'

    character(*), parameter :: tool_export_file = &
        '{"name":"export_file","description":"Export to a new project-relative file. Use .igs or .iges for a '// &
        'selected standalone curve or surface, .vtk for a selected geometry, assembly or mesh, .fcad for a '// &
        'project snapshot, .f90 for a standalone ForCAD rebuild program, or .forcad/screenshots/name.png '// &
        'to capture the 3D viewport without panels or chat. '// &
        'For a new .frames folder supply frames, fps and rotation_degrees. Poll inspect_view for completion. For VTK, set mesh=true to export a generated mesh from its source selection. Existing files are preserved.",'// &
        '"inputSchema":{"type":"object","properties":{"path":{"type":"string","minLength":1,"maxLength":1024},"mesh":{"type":"boolean"},'// &
        orbit_properties//',"filter":{"type":"string","enum":["raw","spatial","temporal"]}},'// &
        '"dependentRequired":{"frames":["fps","rotation_degrees"],'//orbit_requirements//',"filter":["frames"]},'// &
        '"required":["path"],"additionalProperties":false},"annotations":{"openWorldHint":false}}'

    character(*), parameter :: tool_new_project = &
        '{"name":"new_project","description":"Start a blank ForCAD Studio project in the assigned folder. Set new_tab true '// &
        'to keep the current project in its own tab. Save changes before replacing the current project.",'// &
        '"inputSchema":{"type":"object","properties":{"new_tab":{"type":"boolean"}},"required":[],'// &
        '"additionalProperties":false},"annotations":{"openWorldHint":false}}'

    character(*), parameter :: tool_save_project = &
        '{"name":"save_project","description":"Save the active ForCAD Studio project in its assigned folder. Omit path to '// &
        'save the current project file. Use a new relative .fcad path for Save As. Existing unrelated files are '// &
        'preserved.","inputSchema":{"type":"object","properties":{"path":{"type":"string","minLength":1,'// &
        '"maxLength":1024}},"required":[],"additionalProperties":false},"annotations":{"openWorldHint":false}}'

    character(*), parameter :: tool_open_project = &
        '{"name":"open_project","description":"Open an existing .fcad from the assigned folder using a relative path. '// &
        'Set new_tab true to keep the current project in its own tab. Save changes before replacing it. Inspect '// &
        'again for current object IDs.","inputSchema":{"type":"object","properties":{'// &
        '"path":{"type":"string","minLength":1,"maxLength":1024},"new_tab":{"type":"boolean"}},'// &
        '"required":["path"],"additionalProperties":false},"annotations":{"openWorldHint":false}}'

    character(*), parameter :: tool_list_project_tabs = &
        '{"name":"list_project_tabs","description":"List open ForCAD Studio tabs in the assigned project folder, '// &
        'including which is active and which has unsaved changes. Use the returned tab and revision to switch or close.",'// &
        '"inputSchema":{"type":"object","properties":{},"additionalProperties":false},'// &
        '"annotations":{"openWorldHint":false,"readOnlyHint":true}}'

    character(*), parameter :: tab_target_schema = &
        '"inputSchema":{"type":"object","properties":{"tab":{"type":"integer","minimum":1,"maximum":2147483647},'// &
        '"revision":{"type":"string","minLength":1}},"required":["tab","revision"],"additionalProperties":false}'

    character(*), parameter :: tool_switch_project_tab = &
        '{"name":"switch_project_tab","description":"Activate an open project tab within the assigned folder. '// &
        'Use the tab and revision from list_project_tabs. Existing edits stay in their tabs.",'// &
        tab_target_schema//',"annotations":{"openWorldHint":false}}'

    character(*), parameter :: tool_close_project_tab = &
        '{"name":"close_project_tab","description":"Close an inactive, saved project tab within the assigned folder. '// &
        'Use the tab and revision from list_project_tabs.",'// &
        tab_target_schema//',"annotations":{"openWorldHint":false}}'

    character(*), parameter :: tool_undo = &
        '{"name":"undo","description":"Undo the most recent geometry, assembly, mesh or appearance edit in '// &
        'ForCAD Studio.","inputSchema":{"type":"object","properties":{},"required":[],"additionalProperties":false},'// &
        '"annotations":{"openWorldHint":false}}'

    character(*), parameter :: tool_redo = &
        '{"name":"redo","description":"Restore the latest undone edit in ForCAD Studio.","inputSchema":{"type":"object",'// &
        '"properties":{},"required":[],"additionalProperties":false},"annotations":{"openWorldHint":false}}'

contains

    function light_source_schema() result(schema)
        use forcad_studio_lights,only: light_fields,shadow_masks,environment_fields
        character(:),allocatable :: schema,mask
        integer :: i

        mask='{"type":"string","enum":["'//trim(shadow_masks(1))//'"'
        do i=2,size(shadow_masks)
            mask=mask//',"'//trim(shadow_masks(i))//'"'
        end do
        mask=mask//']}'
        schema='{"name":"set_light_source","description":"Edit one project light or the environment in one Undo. '// &
            'Inspect IDs with inspect_view. Create needs name and kind. Edit and remove need id. Supply numbers or '// &
            'parameter expressions. Position x/y/z, width (disk diameter), height and cutoff use model units. '// &
            'Cutoff 0 keeps inverse-square falloff unbounded. dx/dy/dz is the emitted direction. up_x/up_y/up_z orient '// &
            'rectangles. Spot inner/outer are half angles in degrees. Use linear r/g/b or temperature in kelvin '// &
            '(1000 to 40000, 0 selects RGB). Intensity in lux for directional, cd for point and spot, cd/m² for area. '// &
            'Enable shadows per light. For area lights use samples for quality and size for softness. '// &
            'Select casters and receivers by object type. Tolerance is a model length (0 for automatic). '// &
            'Choose frame by name (World or a named frame) or camera_relative=true (right, down, toward viewer). '// &
            'For action environment omit id. Set enabled, background, diffuse and specular independently. '// &
            'Use intensity for gain and rotation in degrees around world Z. Choose image 0 for procedural sky or '// &
            'inspect_view lighting.environment.available_image for the imported panorama. For procedural sky set '// &
            'horizon_r/g/b, zenith_r/g/b, ground_r/g/b as linear radiance. Sun uses sun=true, dx/dy/dz toward '// &
            'the sun before rotation, diameter in degrees and sun_intensity. external_sun=true keeps the disc '// &
            'visible without lighting when a separate source represents it.",'// &
            '"inputSchema":{"type":"object","required":["action"],"additionalProperties":false,"properties":{'// &
            '"action":{"type":"string","enum":["create","edit","remove","environment"]},'// &
            '"enabled":{"type":"boolean"},"background":{"type":"boolean"},"diffuse":{"type":"boolean"},'// &
            '"specular":{"type":"boolean"},"sun":{"type":"boolean"},"external_sun":{"type":"boolean"},'// &
            '"image":{"type":"integer","minimum":0,"maximum":2147483647},'// &
            '"id":{"type":"integer","minimum":1,"maximum":2147483647},'// &
            '"name":{"type":"string","minLength":1,"maxLength":64},'// &
            '"kind":{"type":"string","enum":["directional","point","spot","rectangle","disk"]},'// &
            '"shadows":{"type":"boolean"},"samples":{"type":"integer","minimum":1,"maximum":256},'// &
            '"casters":'//mask//',"receivers":'//mask//','// &
            '"frame":{"type":"string","minLength":1},"camera_relative":{"type":"boolean"},"visible":{"type":"boolean"}'
        do i=1,size(light_fields)
            schema=schema//',"'//trim(light_fields(i))//'":{"oneOf":[{"type":"number"},'// &
                '{"type":"string","minLength":1,"maxLength":256}],"description":"Use a number or a parameter expression."}'
        end do
        do i=1,size(environment_fields)
            if(any(environment_fields(i)==light_fields))cycle
            schema=schema//',"'//trim(environment_fields(i))//'":{"oneOf":[{"type":"number"},'// &
                '{"type":"string","minLength":1,"maxLength":256}]}'
        end do
        schema=schema//'},"not":{"required":["frame","camera_relative"]},"allOf":['// &
            '{"if":{"properties":{"action":{"enum":["create"]}}},"then":{"required":["name","kind"],"not":{"required":["id"]}}},'// &
            '{"if":{"properties":{"action":{"enum":["edit","remove"]}}},"then":{"required":["id"]}}]},'// &
            '"annotations":{"openWorldHint":false}}'
    end function

    function view_options_schema() result(json)
        use forcad_studio_view_options, only: view_fields,positive_field,integer_field,color_field
        character(:),allocatable :: json
        integer :: i

        json='"view_options":{"type":"object","additionalProperties":false,"minProperties":1,"properties":{'
        do i=1,size(view_fields)
            if(i>1)json=json//','
            json=json//'"'//trim(view_fields(i)%key)//'":{'
            select case(view_fields(i)%kind)
            case(color_field)
                json=json//'"type":"string","pattern":"^'
                if(view_fields(i)%lower<0)json=json//'(auto|'
                json=json//'#[0-9a-fA-F]{6}'
                if(view_fields(i)%lower<0)json=json//')'
                json=json//'$"'
            case default
                if(view_fields(i)%kind==integer_field)then
                    json=json//'"type":"integer",'
                else
                    json=json//'"type":"number",'
                end if
                if(view_fields(i)%kind==positive_field)then
                    json=json//'"exclusiveMinimum":'
                else
                    json=json//'"minimum":'
                end if
                json=json//number_text(view_fields(i)%lower)
                if(view_fields(i)%upper<huge(1.0_c_double))json=json//',"maximum":'//number_text(view_fields(i)%upper)
            end select
            json=json//'}'
        end do
        json=json//'}},'
    end function view_options_schema

    function studio_mcp_catalog() result(catalog)
        use forcad_render, only: max_raster_exposure, max_raster_intensity
        type(QJsonArray) :: catalog
        type(QJsonArray),save :: template
        type(QJsonObject) :: precondition,retry

        ! Only static schemas are shared. Availability and references are checked
        ! against the active document on every call, including after approval.
        if(c_associated(template%ptr))then
            catalog=template%copy()
            return
        end if
        retry=QJsonObject()
        call retry%insert('type','integer')
        call retry%insert('minimum',1)
        call retry%insert('maximum',2147483647)
        call retry%insert('description','For a corrected edit only, echo retry_of from the failed call. Approval still applies.')
        precondition=QJsonObject()
        call precondition%insert('type','string')
        call precondition%insert('minLength',1)
        call precondition%insert('description','Require this exact design_revision from a previous result.')
        catalog=QJsonArray()
        call add_tool(tool_inspect)
        call add_tool(tool_inspect_design)
        call add_tool(tool_list_commands)
        call add_tool(tool_studio_skill)
        call add_tool(tool_execute)
        call add_tool(tool_select)
        call add_tool(tool_set_selection)
        call add_tool(tool_select_region)
        call add_tool(tool_inspect_patch)
        call add_tool(tool_inspect_assembly)
        call add_tool(tool_inspect_view)
        call add_tool(workspace_prefix//view_options_schema()//workspace_suffix)
        call add_tool(tool_working_frame)
        call add_tool(tool_set_project_units)
        call add_tool(tool_set_camera)
        call add_tool(tool_set_parameter_view)
        call add_tool(tool_set_mesh_view)
        call add_tool(tool_measure)
        call add_tool(tool_transform_scene)
        call add_construction_tool(tool_preview_model_prefix,tool_preview_model_suffix)
        call add_construction_tool(tool_build_model_prefix,tool_build_model_suffix)
        call add_tool(tool_build_curved_volume)
        call add_tool_with_rules(tool_edit_patch_prefix,patch_edit_rules,tool_edit_patch_suffix,tool_edit_patch_properties)
        call add_tool(tool_preview_controls)
        call add_tool(tool_preview_refinement)
        call add_tool(tool_preview_interfaces)
        call add_tool(tool_assemble)
        call add_tool(tool_preview_mesh)
        call add_tool(tool_mesh)
        call add_tool(tool_inspect_lattice)
        call add_tool(tool_deform_selection)
        call add_tool(tool_pattern_selection)
        call add_tool(tool_transform_selection)
        call add_tool_with_rules(tool_construct_prefix,existing_construction_rules,tool_construct_suffix)
        call add_tool(tool_delete)
        call add_tool_with_rules(tool_set_material_prefix, &
            '"exposure":{"type":"number","minimum":'//number_text(-max_raster_exposure)//',"maximum":'//number_text(max_raster_exposure)//'},'// &
            '"intensity":{"type":"number","minimum":0,"maximum":'//number_text(max_raster_intensity)//'},'// &
            ray_properties//tool_set_material_properties,tool_set_material_rules)
        call add_tool(light_source_schema())
        call add_tool(tool_set_visibility)
        call add_tool(tool_copy_patch)
        call add_tool(tool_rename_patch)
        call add_tool(tool_closest_point)
        call add_tool(tool_set_probe)
        call add_tool(tool_mesh_quality)
        call add_tool(tool_inspect_simulation)
        call add_tool(tool_set_simulation)
        call add_tool(tool_inspect_sets)
        call add_tool(tool_edit_set)
        call add_tool(tool_inspect_fields)
        call add_tool(tool_set_field_view)
        call add_tool(tool_probe_field)
        call add_tool(tool_pick_mesh_cell)
        call add_tool(tool_import_file)
        call add_tool(tool_export_file)
        call add_tool(tool_new_project)
        call add_tool(tool_save_project)
        call add_tool(tool_open_project)
        call add_tool(tool_list_project_tabs)
        call add_tool(tool_switch_project_tab)
        call add_tool(tool_close_project_tab)
        call add_tool(tool_undo)
        call add_tool(tool_redo)
        call precondition%delete()
        call retry%delete()
        template=catalog%copy()

    contains

        subroutine add_construction_tool(prefix,suffix)
            character(*), intent(in) :: prefix,suffix

            if(prefix==tool_build_model_prefix)then
                call add_tool_with_rules(prefix//construction_steps_prefix//linked_fields//step_references,linked_rules,construction_steps_suffix//suffix)
            else
                call add_tool_with_rules(prefix//construction_steps_prefix//step_references,construction_rules,construction_steps_suffix//suffix)
            end if
        end subroutine add_construction_tool

        subroutine add_tool_with_rules(prefix,rules,suffix,properties)
            character(*), intent(in) :: prefix,rules,suffix
            character(*), optional, intent(in) :: properties

            if(present(properties))then
                call add_tool(prefix//properties//rules//suffix)
            else
                call add_tool(prefix//rules//suffix)
            end if
        end subroutine add_tool_with_rules

        subroutine add_tool(schema_json)
            character(*), intent(in) :: schema_json
            type(QJsonDocument) :: document
            type(QJsonObject) :: tool,schema,fields
            character(:),allocatable :: route
            logical :: editable

            document=QJsonDocument_fromJson(schema_json)
            tool=document%object()
            schema=tool%objectValue('inputSchema')
            fields=schema%objectValue('properties')
            route=tool%stringValue('name')
            if(route=='studio_skill')then
                block
                    type(QJsonObject) :: field
                    type(QJsonArray) :: ids
                    integer :: i

                    field=fields%objectValue('id')
                    ids=QJsonArray()
                    do i=1,size(skill_ids)
                        call ids%append(trim(skill_ids(i)))
                    end do
                    call field%insert('enum',ids)
                    call fields%insert('id',field)
                    call ids%delete()
                    call field%delete()
                end block
            end if
            if(route=='inspect_view')then
                block
                    type(QJsonObject) :: comparison
                    comparison=precondition%copy()
                    call comparison%insert('description','On the first page a newer edit in this document returns revision_changed=true. '// &
                        'Later light pages require the exact design_revision from the first page.')
                    call fields%insert('if_revision',comparison)
                    call comparison%delete()
                end block
            else
                call fields%insert('if_revision',precondition)
            end if
            editable=route=='execute'.or.operation_records_edit(route)
            if(editable)call fields%insert('retry_of',retry)
            call schema%insert('properties',fields)
            call allow_metadata_in_rules(schema,editable)
            call tool%insert('inputSchema',schema)
            call fields%delete()
            call schema%delete()
            call catalog%append(tool)
            call tool%delete()
            call document%delete()
        end subroutine add_tool
    end function studio_mcp_catalog

    ! Extend only restrictions on the tool envelope, never a nested step or target.
    recursive subroutine allow_metadata_in_rules(schema,editable)
        logical,intent(in) :: editable
        type(QJsonObject),intent(inout) :: schema
        type(QJsonObject) :: rule,consequence,names
        type(QJsonArray) :: original,updated,keys
        integer :: i

        if(schema%contains('propertyNames'))then
            names=schema%objectValue('propertyNames')
            keys=names%arrayValue('enum')
            call keys%append('if_revision')
            if(editable)call keys%append('retry_of')
            call names%insert('enum',keys)
            call schema%insert('propertyNames',names)
            call keys%delete()
            call names%delete()
        end if
        if(.not.schema%contains('allOf'))return
        original=schema%arrayValue('allOf')
        updated=QJsonArray()
        do i=0,original%size()-1
            rule=original%objectAt(i)
            if(rule%contains('then'))then
                consequence=rule%objectValue('then')
                call allow_metadata_in_rules(consequence,editable)
                call rule%insert('then',consequence)
                call consequence%delete()
            end if
            call updated%append(rule)
            call rule%delete()
        end do
        call schema%insert('allOf',updated)
        call original%delete()
        call updated%delete()
    end subroutine allow_metadata_in_rules

    function studio_mcp_tool_schema(catalog,name) result(schema)
        type(QJsonArray), intent(in) :: catalog
        character(*), intent(in) :: name
        type(QJsonObject) :: schema,entry
        integer :: i

        do i=0,catalog%size()-1
            entry=catalog%objectAt(i)
            if(entry%stringValue('name')==name)then
                schema=entry%objectValue('inputSchema')
                call entry%delete()
                return
            end if
            call entry%delete()
        end do
        schema=QJsonObject()
    end function studio_mcp_tool_schema

    subroutine require_field(required,key)
        type(QJsonArray),intent(inout) :: required
        character(*),intent(in) :: key
        integer :: i

        if(len_trim(key)==0)return
        do i=0,required%size()-1
            if(required%stringAt(i)==key)return
        end do
        call required%append(trim(key))
    end subroutine require_field

    function command_input_schema(catalog,entry,require_target) result(schema)
        type(QJsonArray),intent(in) :: catalog
        logical,intent(in),optional :: require_target
        type(command_entry),intent(in) :: entry
        type(QJsonObject) :: schema,fields,property,steps
        type(QJsonArray) :: required
        type(qt_string),allocatable :: keys(:)
        integer :: i

        if(direct_command(entry).or.entry%switch.or.entry%id==project_remove_command.or.entry%id==remove_multipatch_command)then
            schema=QJsonObject()
            fields=QJsonObject()
            call schema%insert('type','object')
            call schema%insert('additionalProperties',.false.)
            if(entry%switch)then
                property=QJsonObject()
                call property%insert('type','boolean')
                call property%insert('description','Set the state explicitly. Omit to toggle.')
                call fields%insert('enabled',property)
                call property%delete()
            end if
            call schema%insert('properties',fields)
            call fields%delete()
            return
        end if
        schema=studio_mcp_tool_schema(catalog,trim(entry%route))
        if(schema%isEmpty())return
        if(entry%route=='build_model'.and.len_trim(entry%op)>0)then
            fields=schema%objectValue('properties')
            steps=fields%objectValue('steps')
            call schema%delete()
            schema=steps%objectValue('items')
            call steps%delete()
            call fields%delete()
        end if
        if(len_trim(entry%op)>0)call specialize_operation(schema,trim(entry%selector),trim(entry%op))
        required=schema%arrayValue('required')
        call require_field(required,entry%field)
        ! A measurement can also use a pair of vertices in place of id.
        if(present(require_target))then
            if(require_target.and.entry%route/='measure')call require_field(required,explicit_target_field(entry))
        end if
        call schema%insert('required',required)
        call required%delete()
        fields=schema%objectValue('properties')
        ! Keep request metadata beside command, outside its arguments.
        call fields%remove('if_revision')
        call fields%remove('retry_of')
        select case(entry%id)
        case(grid_spacing_command)
            keys=fields%keys()
            do i=1,size(keys)
                if(keys(i)%s/=entry%field)call fields%remove(keys(i)%s)
            end do
        case(sampling_command)
            keys=fields%keys()
            do i=1,size(keys)
                select case(keys(i)%s)
                case('spacing_px','tolerance_px','refinement_mib','samples_per_pixel','render_samples_per_pixel','adaptive','auto_fps','target_fps')
                    cycle
                case default
                    call fields%remove(keys(i)%s)
                end select
            end do
        case(frame_choice_command)
            call fields%remove('definition')
        case(new_multipatch_command)
            call fields%remove('id')
        case default
            continue
        end select
        if(entry%route=='export_file')then
            call fields%remove('mesh')
            call fields%remove('frames')
            call fields%remove('fps')
            call fields%remove('rotation_degrees')
            call fields%remove('fps_denominator')
            call fields%remove('axis')
            call fields%remove('pivot')
            call fields%remove('translation')
            call fields%remove('include_endpoint')
            call fields%remove('filter')
        end if
        if(entry%extension=='.fcad')call fields%remove('source_unit')
        if(len_trim(entry%extension)>0)then
            property=fields%objectValue('path')
            call property%insert('description','Project-relative path with extension '//trim(entry%extension))
            call fields%insert('path',property)
            call property%delete()
        end if
        call schema%insert('properties',fields)
        call fields%delete()
    end function command_input_schema

    subroutine specialize_operation(schema,key,op)
        type(QJsonObject),intent(inout) :: schema
        character(*),intent(in) :: key,op
        type(QJsonObject) :: selector,rule,names,fields,overrides,property,extra,condition
        type(QJsonArray) :: rules,required,old
        type(qt_string),allocatable :: keys(:)
        type(QJsonValue) :: value
        integer :: i

        rules=schema%arrayValue('allOf')
        selector=QJsonObject()
        call selector%insert(key,op)
        rule=operation_rule(rules,selector)
        call selector%delete()
        call rules%delete()
        call schema%remove('allOf')
        fields=schema%objectValue('properties')
        call fields%remove(key)
        names=rule%objectValue('propertyNames')
        overrides=rule%objectValue('properties')
        keys=fields%keys()
        do i=1,size(keys)
            associate(key=>keys(i)%s)
                if(names%contains('enum').and..not.valid_string(key,names))then
                    call fields%remove(key)
                else if(overrides%contains(key))then
                    property=fields%objectValue(key)
                    call add_property_constraints(property,overrides,key)
                    call fields%insert(key,property)
                    call property%delete()
                end if
            end associate
        end do
        call schema%insert('properties',fields)
        call fields%delete()
        call names%delete()
        call overrides%delete()
        required=QJsonArray()
        old=schema%arrayValue('required')
        do i=0,old%size()-1
            if(old%stringAt(i)/=key)call required%append(old%stringAt(i))
        end do
        call old%delete()
        old=rule%arrayValue('required')
        do i=0,old%size()-1
            call require_field(required,old%stringAt(i))
        end do
        call old%delete()
        call schema%insert('required',required)
        call required%delete()
        call rule%remove('properties')
        call rule%remove('propertyNames')
        call rule%remove('required')
        keys=rule%keys()
        do i=1,size(keys)
            if(schema%contains(keys(i)%s))cycle
            value=rule%value(keys(i)%s)
            call schema%insert(keys(i)%s,value)
            call value%delete()
            call rule%remove(keys(i)%s)
        end do
        if(.not.rule%isEmpty())then
            rules=QJsonArray()
            extra=QJsonObject()
            condition=QJsonObject()
            call extra%insert('if',condition)
            call extra%insert('then',rule)
            call rules%append(extra)
            call schema%insert('allOf',rules)
            call condition%delete()
            call extra%delete()
            call rules%delete()
        end if
        call rule%delete()
    end subroutine specialize_operation

    logical function studio_rpc_token(text,tool) result(valid)
        character(*), intent(in) :: text
        logical, intent(in) :: tool

        valid=.false.
        if(len(text)==0)return
        if(tool)then
            valid=len(text)<=32.and.verify(text,lowercase//'_')==0
        else
            valid=len(text)<=128.and.verify(text(:1),lowercase//uppercase)==0.and. &
                verify(text(2:),lowercase//uppercase//digits//'_/.-')==0
        end if
    end function studio_rpc_token

    logical function studio_mcp_valid_arguments(arguments,schema,problem) result(valid)
        type(QJsonValue), intent(in) :: arguments
        type(QJsonObject), intent(in) :: schema
        character(:), allocatable, optional, intent(out) :: problem
        character(:), allocatable :: detail

        valid=matches_schema(arguments,schema,detail)
        if(present(problem))then
            problem=''
            if(.not.valid)problem='arguments'//detail
        end if
    end function studio_mcp_valid_arguments

    recursive logical function matches_schema(value,schema,problem) result(valid)
        type(QJsonValue), intent(in) :: value
        type(QJsonObject), intent(in) :: schema
        character(:), allocatable, intent(out) :: problem
        type(QJsonObject) :: object,child_schema
        type(QJsonArray) :: array
        type(QJsonValue) :: child
        character(:), allocatable :: kind
        real(c_double) :: number
        integer :: i,n,lo,hi,matching
        character(:),allocatable :: detail

        valid=.false.
        kind=schema%stringValue('type')
        select case(kind)
        case('object')
            if(value%isObject())then
                object=value%toObject()
                valid=valid_object(object,schema,problem)
                call object%delete()
            end if
        case('array')
            if(value%isArray())then
                array=value%toArray()
                n=array%size()
                lo=schema%intValue('minItems',0)
                hi=schema%intValue('maxItems',huge(0))
                valid=n>=lo.and.n<=hi
                if(valid)then
                    child_schema=schema%objectValue('items')
                    do i=0,n-1
                        child=array%at(i)
                        valid=matches_schema(child,child_schema,problem)
                        call child%delete()
                        if(.not.valid)then
                            if(i>0.and.child_schema%stringValue('title')=='Construction step')call suggest_step_reference(array,i,problem)
                            problem='['//integer_text(i)//']'//problem
                            exit
                        end if
                    end do
                    call child_schema%delete()
                else
                    if(lo==hi)then
                        problem=': expected exactly '//integer_text(lo)
                    else if(n<lo)then
                        problem=': expected at least '//integer_text(lo)
                    else
                        problem=': expected at most '//integer_text(hi)
                    end if
                    problem=problem//' items, got '//integer_text(n)//'.'
                end if
                call array%delete()
            end if
        case('number','integer')
            if(value%isDouble())then
                number=value%toDouble()
                if(kind=='integer'.and.number/=aint(number))then
                    problem=': expected a whole number.'
                else if(number<schema%doubleValue('minimum',-huge(number)))then
                    problem=': minimum is '//number_text(schema%doubleValue('minimum'))//'.'
                else if(number>schema%doubleValue('maximum',huge(number)))then
                    problem=': maximum is '//number_text(schema%doubleValue('maximum'))//'.'
                else if(schema%contains('exclusiveMinimum').and.number<=schema%doubleValue('exclusiveMinimum'))then
                    problem=': expected a number greater than '//number_text(schema%doubleValue('exclusiveMinimum'))//'.'
                else
                    valid=.true.
                end if
            end if
        case('string')
            if(value%isString())then
                valid=valid_string(value%toString(),schema)
                if(.not.valid)then
                    if(schema%contains('enum'))then
                        problem=': choose one of '//schema_strings(schema,'enum')//'.'
                    else if(schema%contains('pattern'))then
                        problem=': use the format '//schema%stringValue('pattern')//'.'
                    else
                        problem=': expected text without control characters'
                        if(schema%contains('minLength'))problem=problem//', minimum length '//integer_text(schema%intValue('minLength'))
                        if(schema%contains('maxLength'))problem=problem//', maximum length '//integer_text(schema%intValue('maxLength'))
                        problem=problem//'.'
                    end if
                end if
            end if
        case('boolean')
            valid=value%isBool()
            if(valid.and.schema%contains('const'))then
                valid=value%toBool().eqv.schema%boolValue('const')
                if(.not.valid)problem=': expected '//trim(merge('true ','false',schema%boolValue('const')))//'.'
            end if
        case('')
            if(schema%contains('oneOf'))then
                array=schema%arrayValue('oneOf')
                matching=0
                do i=0,array%size()-1
                    child_schema=array%objectAt(i)
                    if(matches_schema(value,child_schema,detail))then
                        matching=matching+1
                    else if(value%isObject().and.child_schema%stringValue('type')=='object')then
                        problem=detail
                    end if
                    call child_schema%delete()
                end do
                call array%delete()
                valid=matching==1
                if(.not.valid.and..not.allocated(problem))problem=': '//schema%stringValue('description','Choose one permitted value type.')
            end if
        case default
            problem=': unsupported schema type.'
        end select
        if(.not.valid.and..not.allocated(problem))problem=': expected JSON type '//kind//'.'
    end function matches_schema

    subroutine suggest_step_reference(steps,position,problem)
        type(QJsonArray), intent(in) :: steps
        integer, intent(in) :: position
        character(:), allocatable, intent(inout) :: problem
        character(6), parameter :: fields(*)=[character(6) :: 'source','spine']
        type(QJsonObject) :: step,earlier
        character(:), allocatable :: field,label,step_number
        integer :: i,j,match

        step=steps%objectAt(position)
        do i=1,size(fields)
            field=trim(fields(i))
            if(step%valueType(field)/=QJsonValue_String)cycle
            label=step%stringValue(field)
            if(len_trim(label)==0)cycle
            match=0
            do j=1,position
                earlier=steps%objectAt(j-1)
                step_number=integer_text(j)
                if(label==earlier%stringValue('name').or.label==step_number)then
                    if(match==0)then
                        match=j
                    else
                        match=-1
                    end if
                end if
                call earlier%delete()
                if(match<0)exit
            end do
            if(match>0)problem=problem//' The reference matches step '//integer_text(match)//'. Use this JSON field: {"'//field//'":'//integer_text(match)//'}.'
        end do
        call step%delete()
    end subroutine suggest_step_reference

    function field_path(key) result(path)
        character(*), intent(in) :: key
        character(:), allocatable :: path

        path='[unknown field]'
        if(len(key)>0.and.len(key)<=64.and.verify(key,lowercase//uppercase//digits//'_-')==0)path='.'//key
    end function field_path

    function schema_strings(schema,key) result(text)
        type(QJsonObject), intent(in) :: schema
        character(*), intent(in) :: key
        character(:), allocatable :: text
        type(QJsonArray) :: fields

        fields=schema%arrayValue(key)
        text=fields%toJson(.true.)
        call fields%delete()
    end function schema_strings

    function operation_rule(rules,object) result(rule)
        type(QJsonArray), intent(in) :: rules
        type(QJsonObject), intent(in) :: object
        type(QJsonObject) :: rule,entry,condition,properties,selector
        type(qt_string),allocatable :: keys(:)
        integer :: i,j
        logical :: matches

        do i=0,rules%size()-1
            entry=rules%objectAt(i)
            condition=entry%objectValue('if')
            if(condition%contains('not'))then
                selector=condition%objectValue('not')
                matches=.not.has_required_keys(object,selector)
                call selector%delete()
            else
                properties=condition%objectValue('properties')
                keys=properties%keys()
                matches=has_required_keys(object,condition)
                do j=1,size(keys)
                    if(.not.matches)exit
                    if(.not.object%contains(keys(j)%s))cycle
                    selector=properties%objectValue(keys(j)%s)
                    matches=valid_string(object%stringValue(keys(j)%s),selector)
                    call selector%delete()
                end do
                call properties%delete()
            end if
            call condition%delete()
            if(matches)rule=entry%objectValue('then')
            call entry%delete()
            if(matches)return
        end do
        rule=QJsonObject()
    end function operation_rule

    function construction_step_hint(operation) result(hint)
        character(*), intent(in) :: operation
        character(:), allocatable :: hint
        type(QJsonDocument) :: document
        type(QJsonArray) :: rules
        type(QJsonObject) :: rule,step

        document=QJsonDocument_fromJson(construction_rules)
        rules=document%array()
        step=QJsonObject()
        call step%insert('op',operation)
        rule=operation_rule(rules,step)
        call step%delete()
        hint=rule%stringValue('description','Choose a supported op from the steps schema.')
        call rule%delete()
        call rules%delete()
        call document%delete()
    end function construction_step_hint

    ! Once an action is selected, all its nested constraints apply. Each
    ! fragment addresses a subset of the fields checked by the parent.
    recursive logical function valid_constraints(object,rule,problem) result(valid)
        type(QJsonObject),intent(in) :: object,rule
        character(:),allocatable,intent(out) :: problem
        type(QJsonArray) :: rules
        type(QJsonObject) :: entry,condition,consequence
        character(:),allocatable :: detail
        integer :: i

        valid=.true.
        rules=rule%arrayValue('allOf')
        do i=0,rules%size()-1
            entry=rules%objectAt(i)
            if(entry%contains('if'))then
                condition=entry%objectValue('if')
                if(valid_object(object,condition,detail,partial=.true.))then
                    consequence=entry%objectValue('then')
                    valid=valid_object(object,consequence,problem,partial=.true.)
                    call consequence%delete()
                end if
                call condition%delete()
            else
                valid=valid_object(object,entry,problem,partial=.true.)
            end if
            call entry%delete()
            if(.not.valid)exit
        end do
        call rules%delete()
    end function valid_constraints

    recursive logical function valid_object(object,schema,problem,partial) result(valid)
        logical,optional,intent(in) :: partial
        type(QJsonObject), intent(in) :: object,schema
        character(:), allocatable, intent(out) :: problem
        type(QJsonArray) :: rules
        type(QJsonObject) :: properties,child_schema,rule,names,overrides
        type(QJsonValue) :: child
        type(qt_string), allocatable :: keys(:)
        character(:), allocatable :: key
        integer :: i
        logical :: has_rules,restricted,has_overrides

        valid=.false.
        if(.not.schema%contains('properties').and.schema%boolValue('additionalProperties',.false.))then
            valid=.true.
            return
        end if
        if(.not.valid_field_groups(object,schema,problem))return
        has_rules=schema%contains('allOf')
        restricted=.false.
        has_overrides=.false.
        if(has_rules)then
            rules=schema%arrayValue('allOf')
            rule=operation_rule(rules,object)
            call rules%delete()
            restricted=rule%contains('propertyNames')
            if(restricted)names=rule%objectValue('propertyNames')
            has_overrides=rule%contains('properties')
            if(has_overrides)overrides=rule%objectValue('properties')
            valid=valid_field_groups(object,rule,problem)
        else
            ! A nested condition can narrow the permitted keys without
            ! repeating the parent schema's property types.
            restricted=schema%contains('propertyNames')
            if(restricted)names=schema%objectValue('propertyNames')
            valid=.true.
        end if
        if(valid)then
            keys=object%keys()
            properties=schema%objectValue('properties')
            do i=1,size(keys)
                key=keys(i)%s
                if(restricted)valid=valid_string(key,names)
                if(valid.and..not.properties%contains(key))then
                    valid=.false.
                    if(present(partial))valid=partial
                    if(valid)cycle
                end if
                if(.not.valid)then
                    problem=field_path(key)//': unrecognized field.'
                    exit
                end if
                child=object%value(key)
                child_schema=properties%objectValue(key)
                if(has_overrides)then
                    if(overrides%contains(key))call add_property_constraints(child_schema,overrides,key)
                end if
                valid=matches_schema(child,child_schema,problem)
                if(.not.valid.and.restricted.and.child_schema%contains('description'))then
                    problem=problem//' '//child_schema%stringValue('description')
                end if
                call child%delete()
                call child_schema%delete()
                if(.not.valid)then
                    problem=field_path(key)//problem
                    exit
                end if
            end do
            call properties%delete()
        end if
        if(restricted)then
            if(.not.valid)then
                if(.not.allocated(keys))keys=object%keys()
                do i=1,size(keys)
                    key=keys(i)%s
                    if(valid_string(key,names))cycle
                    if(index(problem,field_path(key)//': unrecognized field.')/=1)problem=problem//' Remove the unsupported field '//field_path(key)//'.'
                    exit
                end do
                problem=problem//' Allowed fields for '//object%stringValue('op',object%stringValue('action','this operation'))// &
                    ': '//schema_strings(names,'enum')//'.'
                if(has_rules)problem=problem//' '//rule%stringValue('description')
            end if
            call names%delete()
        end if
        if(has_overrides)call overrides%delete()
        if(has_rules)then
            ! Validate nested choices last so their more specific field list
            ! is not overwritten by the general action's diagnostic.
            if(valid.and.rule%contains('allOf'))valid=valid_constraints(object,rule,problem)
            call rule%delete()
        end if
    end function valid_object

    subroutine add_property_constraints(schema,overrides,key)
        type(QJsonObject), intent(inout) :: schema
        type(QJsonObject), intent(in) :: overrides
        character(*), intent(in) :: key
        type(QJsonObject) :: constraints
        type(QJsonValue) :: value
        type(qt_string), allocatable :: keywords(:)
        integer :: i

        constraints=overrides%objectValue(key)
        keywords=constraints%keys()
        do i=1,size(keywords)
            value=constraints%value(keywords(i)%s)
            call schema%insert(keywords(i)%s,value)
            call value%delete()
        end do
        call constraints%delete()
    end subroutine add_property_constraints

    logical function valid_field_groups(object,schema,problem) result(valid)
        type(QJsonObject), intent(in) :: object,schema
        character(:), allocatable, intent(out) :: problem
        type(QJsonObject) :: dependencies
        type(QJsonArray) :: fields
        type(qt_string), allocatable :: keys(:)
        character(:), allocatable :: field
        integer :: i,j

        valid=has_required_keys(object,schema,problem)
        if(.not.valid)return
        if(object%size()<schema%intValue('minProperties',0))then
            valid=.false.
            problem=': supply at least '//integer_text(schema%intValue('minProperties'))//' fields.'
            return
        end if
        if(object%size()>schema%intValue('maxProperties',huge(0)))then
            valid=.false.
            problem=': '//schema%stringValue('description','Too many fields.')
            return
        end if
        if(schema%contains('not'))then
            dependencies=schema%objectValue('not')
            valid=.not.has_required_keys(object,dependencies)
            if(.not.valid)then
                fields=dependencies%arrayValue('required')
                if(fields%size()==1)then
                    problem=field_path(fields%stringAt(0))//': omit this field for this operation.'
                else
                    problem=field_path(fields%stringAt(fields%size()-1))//': these fields cannot be combined: '//fields%toJson(.true.)//'.'
                end if
                call fields%delete()
            end if
            call dependencies%delete()
            if(.not.valid)return
        end if
        if(schema%contains('dependentRequired'))then
            dependencies=schema%objectValue('dependentRequired')
            keys=dependencies%keys()
            do i=1,size(keys)
                if(.not.object%contains(keys(i)%s))cycle
                fields=dependencies%arrayValue(keys(i)%s)
                do j=0,fields%size()-1
                    field=fields%stringAt(j)
                    if(object%contains(field))cycle
                    problem=field_path(field)//': required with '//keys(i)%s//'.'
                    valid=.false.
                    exit
                end do
                call fields%delete()
                if(.not.valid)exit
            end do
            call dependencies%delete()
            if(.not.valid)return
        end if
        if(schema%contains('oneOf'))valid=valid_alternatives(object,schema,'oneOf',problem)
        if(.not.valid)return
        if(schema%contains('anyOf'))valid=valid_alternatives(object,schema,'anyOf',problem)
    end function valid_field_groups

    logical function valid_alternatives(object,schema,keyword,problem) result(valid)
        type(QJsonObject), intent(in) :: object,schema
        character(*), intent(in) :: keyword
        character(:), allocatable, intent(out) :: problem
        type(QJsonArray) :: alternatives
        type(QJsonObject) :: candidate
        integer :: i,matching

        alternatives=schema%arrayValue(keyword)
        matching=0
        do i=0,alternatives%size()-1
            candidate=alternatives%objectAt(i)
            if(has_required_keys(object,candidate))matching=matching+1
            call candidate%delete()
        end do
        valid=matching>=1
        if(keyword=='oneOf')valid=matching==1
        if(.not.valid)then
            problem=': supply at least one of these field groups: '
            if(keyword=='oneOf')problem=': supply exactly one of these field groups: '
            do i=0,alternatives%size()-1
                candidate=alternatives%objectAt(i)
                if(i>0)problem=problem//' or '
                problem=problem//schema_strings(candidate,'required')
                call candidate%delete()
            end do
            problem=problem//'.'
        end if
        call alternatives%delete()
    end function valid_alternatives

    logical function has_required_keys(object,schema,problem) result(valid)
        type(QJsonObject), intent(in) :: object,schema
        character(:), allocatable, optional, intent(out) :: problem
        type(QJsonArray) :: fields
        integer :: i

        fields=schema%arrayValue('required')
        valid=.true.
        do i=0,fields%size()-1
            if(object%contains(fields%stringAt(i)))cycle
            if(present(problem))problem=field_path(fields%stringAt(i))//': required field is missing.'
            valid=.false.
            exit
        end do
        call fields%delete()
    end function has_required_keys

    logical function valid_string(text,schema) result(valid)
        character(*), intent(in) :: text
        type(QJsonObject), intent(in) :: schema
        type(QJsonArray) :: choices
        integer :: i,b,n

        valid=.false.
        n=0
        do i=1,len(text)
            b=iachar(text(i:i))
            if(b<32.or.b==127)return
            if(iand(b,192)/=128)n=n+1
        end do
        if(schema%contains('pattern'))then
            if(schema%stringValue('pattern')/='^[a-z][a-z0-9_.-]{0,63}$')return
            if(n<1.or.n>64)return
            valid=verify(text(:1),lowercase)==0.and.verify(text(2:),lowercase//digits//'_.-')==0
        else if(schema%contains('enum'))then
            choices=schema%arrayValue('enum')
            do i=0,choices%size()-1
                if(text/=choices%stringAt(i))cycle
                valid=.true.
                exit
            end do
            call choices%delete()
        else
            valid=n>=schema%intValue('minLength',0).and.n<=schema%intValue('maxLength',huge(0))
        end if
    end function valid_string

end module forcad_studio_mcp_schema
