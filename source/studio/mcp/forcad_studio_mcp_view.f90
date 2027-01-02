module forcad_studio_mcp_view
    use forcad_studio_view_controls, only: set_view_options
    use forcad_studio_view_options, only: view_options_t,view_fields,option_valid,parse_view_color,view_hex,color_field
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use qt, only: QJsonArray, QJsonObject, QJsonValue_Array, QJsonValue_Bool, QJsonValue_Double, &
        QJsonValue_Object, QJsonValue_String, QTabWidget, qt_string
    use forcad_core, only: frame_t => frame, world_frame
    use forcad_render, only: camera_t => camera, &
        max_area_samples, transfer_srgb, transfer_linear, raster_sample_counts, default_mapping
    use forcad_studio_mesh_section, only: section_fixed
    use forcad_studio_viewport_mesh, only: mesh_section_position
    use forcad_studio_units, only: radians_per_degree, model_length,display_length
    use forcad_studio_state, only: studio_t, dp, mesh_exterior, mesh_layer, mesh_modes, section_axes, area_click, area_box, area_lasso
    use forcad_studio_progressive, only: output_active,output_state,set_output_settings,start_output,stop_output, &
        set_output_paused, output_filter, output_motion
    use forcad_studio_camera_controls, only: sync_camera_bar
    use forcad_studio_quality_controls, only: set_viewport_quality
    use forcad_studio_sampling_policy, only: quality_settings_t
    use forcad_studio_commands, only: shaded_edges_display_command, geometry_edges_command, toggle_assistant_command, &
        canvas_command, toggle_panel_command_base, toggle_inspector_command, knots_u_command, viewport_layer_base, &
        viewport_layer_count, viewport_style_names, viewport_style_commands, physical_knots_command, world_grid_command, &
        basis_functions_command, basis_derivative_command, basis_legend_command, basis_probe_command, project_ribbon_tab, &
        create_ribbon_tab, model_ribbon_tab, patch_ribbon_tab, multipatch_ribbon_tab, mesh_ribbon_tab, view_ribbon_tab, &
        mesh_pick_command, mesh_shaded_command, geometry_display_command, meshes_display_command, render_display_command, &
        select_tool_command, orbit_tool_command, box_selection_command, lasso_selection_command, pick_mode_base, &
        pick_controls_command, pick_multipatch_command, snap_modes, snap_commands, &
        control_drag_base, show_knots_command, domain_probe_command, domain_select_command
    use forcad_studio_ai, only: studio_assistant_is_visible
    use forcad_studio_inspector, only: update_inspector_section
    use forcad_studio_canvas_input, only: min_domain_zoom,max_domain_zoom,domain_pitch_limit
    use forcad_studio_domain_projection, only: cube_yaw,cube_pitch
    use forcad_studio_materials, only: material_id,material_channels,material_detail_edit,set_detail_value,has_detail_edit
    use forcad_studio_lights, only: environment_definition, environment_fields, environment_values, set_environment_values, &
        light_definition, light_fields, shadow_masks, light_id, light_count, light_slots, light_values, set_light_values
    use forcad_studio_scene, only: project_patch_exists
    use forcad_studio_patch_groups, only: count_multipatches
    use forcad_studio_ui, only: active_length_unit,select_patch, select_project_mesh, select_multipatch_group, set_workspace_material, select_workspace_mesh_cell, &
        set_patch_visibility, set_mesh_visibility, set_parameter_probe, set_workspace_mesh_view, set_workspace_mesh_section, &
        has_visible_meshes, selected_mesh_section_frame, invoke_command,set_workspace_grid_spacing
    use forcad_studio_mcp_arguments, only: insert_numbers,only_fields,bounded_integer,optional_boolean,number_arg, &
        axis_number,constraint_keys,unit_name
    use forcad_studio_mcp_inspection, only: material_identity, describe_selection, describe_probe, patch_identity, assembly_identity, mesh_identity, &
        active_rank, patch_kind
    use forcad_studio_viewport_camera, only: workspace_view_bounds, prepare_camera, &
        live_yaw_offset, live_pitch_offset, wrap_view_angle, viewport_zoom_range,world_camera_angles,camera_projection, &
        viewport_orientation,camera_keys,grid_plane_names,set_camera_reference,set_viewport_orientation,set_grid_plane, &
        look_normal_to_frame,sync_viewport_orientation,set_viewport_lens,get_viewport_lens
    use forcad_studio_project_tree, only: scene_filter_all,scene_filter_geometry,scene_filter_multipatches,scene_filter_meshes, &
        scene_filter_hidden,scene_filter_stale,scene_filter_curves,scene_filter_surfaces,scene_filter_volumes

    implicit none(type, external)
    private

    public :: select_object, set_material, set_visibility, set_probe, select_mesh_cell
    character(*),parameter :: source_kinds(*)=[character(11)::'directional','point','spot','rectangle','disk']
    character(*),parameter :: intensity_units(*)=[character(6)::'lx','cd','cd','cd/m²','cd/m²']
    public :: set_light_source
    public :: inspect_view, set_camera, set_parameter_view, set_mesh_view, set_workspace
    character(*), parameter :: axes='UVW'
    character(10), parameter :: tab_names(*)=[character(10)::'project','create','model','patch','multipatch','mesh','view']
    integer, parameter :: tab_ids(*)=[project_ribbon_tab,create_ribbon_tab,model_ribbon_tab,patch_ribbon_tab, &
        multipatch_ribbon_tab,mesh_ribbon_tab,view_ribbon_tab]
    character(15), parameter :: panel_names(*)=[character(15)::'scene','inspector','parameter_space','basis_plot','assistant']
    integer, parameter :: panel_ids(*)=[1,8,5,6]
    character(15), parameter :: inspector_names(*)=[character(15)::'selection_probe','diagnostics']
    character(15), parameter :: display_names(*)=[character(15)::'shaded','wireframe','control_net','control_points', &
        'parameter_lines','knot_boundaries','ground_grid','mesh_shading','geometry','mesh_picking','edges','meshes','render']
    character(12), parameter :: display_styles(*)=[character(12)::'shaded','wireframe','shaded_edges']
    integer, parameter :: display_commands(*)=[viewport_style_commands,shaded_edges_display_command]
    character(6), parameter :: viewport_tools(*)=[character(6)::'select','orbit']
    character(5), parameter :: selection_tools(area_click:area_lasso)=[character(5)::'click','box','lasso']
    character(10), parameter :: pick_modes(0:5)=[character(10)::'automatic','face','edge','vertex','control','multipatch']
    character(11), parameter :: domain_tools(*)=[character(11)::'probe','select_knot','insert_knot','remove_knot','split']
    integer, parameter :: viewport_commands(*)=[select_tool_command,orbit_tool_command]
    integer, parameter :: selection_commands(*)=[select_tool_command,box_selection_command,lasso_selection_command]
    integer, parameter :: pick_commands(*)=[pick_mode_base,pick_mode_base+1,pick_mode_base+2,pick_mode_base+3, &
        pick_controls_command,pick_multipatch_command]
    integer, parameter :: display_mesh_shading=8,display_geometry=9,display_mesh_picking=10,display_edges=11, &
        display_meshes=12,display_render=13
    character(16), parameter :: domain_names(*)=[character(16)::'grid','knots','elements','basis_support','selected_element']
    character(10), parameter :: basis_names(*)=[character(10)::'derivative','legend','probe']
    character(12), parameter :: scene_filters(*)=[character(12)::'all','geometry','multipatches','meshes','hidden', &
        'needs_update','curves','surfaces','volumes']
    integer, parameter :: scene_filter_ids(*)=[scene_filter_all,scene_filter_geometry,scene_filter_multipatches, &
        scene_filter_meshes,scene_filter_hidden,scene_filter_stale,scene_filter_curves,scene_filter_surfaces,scene_filter_volumes]

    type :: workspace_toggle
        logical :: specified=.false., value=.false.
    end type workspace_toggle

contains

    subroutine select_object(s,args,result,error)
        type(studio_t),intent(inout),target :: s
        type(QJsonObject),intent(in) :: args
        type(QJsonObject),intent(inout) :: result
        character(:),allocatable,intent(out) :: error
        character(:),allocatable :: kind_name
        integer :: kind,id

        error='Select requires an object kind and a positive ID from inspect.'
        if(.not.only_fields(args,'|kind|id|'))return
        kind_name=args%stringValue('kind')
        id=bounded_integer(args,'id',1,huge(1))
        if(id<1)return
        select case(kind_name)
        case('mesh')
            error='That mesh is unavailable.'
            if(id>s%document%mesh_count())return
            call select_project_mesh(s,id)
        case('assembly')
            error='That assembly is unavailable.'
            if(id>count_multipatches(s%document%multipatches))return
            call select_multipatch_group(s,id,reveal=.false.)
        case default
            kind=patch_kind(kind_name)
            if(kind==0)return
            error='That patch is unavailable.'
            if(.not.project_patch_exists(s%document%show_templates,kind,id,patches=s%document%patches))return
            call select_patch(s,kind,id,reveal=.false.)
        end select
        call describe_selection(s,result)
        error=''
    end subroutine select_object

    subroutine set_material(s,args,result,error)
        use fordebug, only: debug,debug_error
        use forcad_studio_mcp_inspection, only: describe_diagnostic
        type(studio_t),intent(inout),target :: s
        type(QJsonObject),intent(in) :: args
        type(QJsonObject),intent(inout) :: result
        character(:),allocatable,intent(out) :: error
        type(QJsonArray) :: channels
        type(QJsonObject) :: material
        type(material_detail_edit),allocatable :: detail
        integer,allocatable :: rgb(:),opacity,metallic,roughness,face,parameter
        character(:),allocatable :: action,label,channel,new_name
        type(debug) :: issue
        integer :: id,patch_count
        logical :: changed

        ! Both direct and named operations validate the tool schema before dispatch.
        if(args%stringValue('action')=='lighting')then
            call set_lighting(s,args,result,error)
            return
        end if
        patch_count=0
        if(args%contains('face'))face=args%intValue('face')
        if(args%stringValue('action')=='texture')then
            label=args%stringValue('name')
            call set_texture_mapping(s,args,label,changed,error)
        else if(args%boolValue('reset'))then
            call set_workspace_material(s,changed,error,reset=.true.,face=face,patch_count=patch_count)
        else
            if(args%contains('rgb'))then
                channels=args%arrayValue('rgb')
                rgb=channels%toInts()
                call channels%delete()
            end if
            if(args%contains('opacity'))opacity=args%intValue('opacity')
            if(args%contains('metallic'))metallic=args%intValue('metallic')
            if(args%contains('roughness'))roughness=args%intValue('roughness')
            if(args%contains('action'))action=args%stringValue('action')
            if(args%contains('name'))label=args%stringValue('name')
            if(args%contains('new_name'))new_name=args%stringValue('new_name')
            if(args%contains('channel'))channel=args%stringValue('channel')
            if(args%contains('parameter'))parameter=args%intValue('parameter')
            if(allocated(action))then
                if(action=='edit'.or.action=='create')call read_material_detail(args,detail)
            end if
            call set_workspace_material(s,changed,error,rgb,opacity,metallic,roughness, &
                action=action,name=label,face=face,channel=channel,parameter=parameter,new_name=new_name,detail=detail,patch_count=patch_count)
        end if
        if(len(error)>0)then
            call issue%set(code=2104,category='assistant',location='set_material',severity=debug_error, &
                message=error,suggestion='Inspect the selection and material links. Keep the requested scope when correcting the edit.')
            call describe_diagnostic(result,issue)
            call result%insert('selection_count',s%selection%count())
            return
        end if
        if(patch_count>0)call result%insert('patch_count',patch_count)
        call result%insert('changed',changed)
        if(allocated(new_name))label=new_name
        if(allocated(label))then
            id=material_id(s%document%scene%library,label)
            if(id>0)then
                material=material_identity(s,id)
                call result%insert('material',material)
                call material%delete()
            end if
        end if
        call describe_selection(s,result)
    end subroutine set_material

    subroutine read_material_detail(args,detail)
        use forcad_render, only: detail_fields, channel_names
        type(QJsonObject),intent(in) :: args
        type(material_detail_edit),allocatable,intent(out) :: detail
        type(material_detail_edit) :: edit
        character(:),allocatable :: key,channel
        integer :: i

        if(args%contains('albedo'))edit%albedo=merge(1,0,args%boolValue('albedo'))
        if(args%contains('boundary'))edit%boundary=merge(1,0,args%stringValue('boundary')=='closed')
        if(args%contains('ray_depth'))edit%ray_depth=args%intValue('ray_depth')
        do i=1,size(detail_fields)
            key=trim(detail_fields(i))//'_channel'
            if(.not.args%contains(key))cycle
            channel=args%stringValue(key)
            edit%channel(i)=findloc(channel_names,channel,dim=1)-1
        end do
        do i=4,size(material_channels)
            key=trim(material_channels(i))
            if(args%contains(key))call set_detail_value(edit,i-3,args%doubleValue(key))
        end do
        if(has_detail_edit(edit))detail=edit
    end subroutine

    subroutine set_texture_mapping(s,args,label,changed,error)
        use forcad_studio_ui, only: set_workspace_texture
        use forcad_render, only: texture_mapping_t => texture_mapping, projection_uv, projection_uvw
        use forcad_studio_mcp_arguments, only: mcp_coordinates,read_coordinates,real_array_arg
        type(studio_t),intent(inout),target :: s
        type(QJsonObject),intent(in) :: args
        character(*),intent(in) :: label
        logical,intent(out) :: changed
        character(:),allocatable,intent(out) :: error
        type(mcp_coordinates) :: coordinates
        type(texture_mapping_t) :: mapping
        real(dp),allocatable :: pair(:)
        integer :: slot
        integer,allocatable :: id,group_id,anchor,pixels

        changed=.false.
        error='Choose a named material from inspect scope materials.'
        slot=material_id(s%document%scene%library,label)
        if(slot==0)return
        if(args%contains('field_resolution'))then
            error='Give a field resolution of 1 to 1024 pixels per side, without an image ID.'
            pixels=bounded_integer(args,'field_resolution',1,1024)
            if(pixels<1.or.pixels>1024.or.args%contains('texture_id'))return
        end if
        if(args%contains('texture_id'))then
            id=args%intValue('texture_id')
            if(id==0)then
                error='Supply texture_id 0 with just the material name and action to clear the image.'
                if(args%size()/=3)return
                call set_workspace_texture(s,changed,error,label,texture=0)
                return
            end if
            ! Do not expose images retained only for history through guessed IDs.
            error='Choose a texture.id from inspect scope materials. Import new images in the Material bar.'
            if(.not.any(s%document%scene%library%items%texture==id))return
        end if
        ! Reusing an image without placement settings follows the editor's
        ! own path. In particular, reapplying a UVW ID must not rebind W.
        if(allocated(id).and.args%size()==3)then
            call set_workspace_texture(s,changed,error,label,texture=id)
            return
        end if
        mapping=s%document%scene%library%items(slot)%mapping
        if(mapping%projection==projection_uvw)then
            if(args%contains('projection'))mapping=texture_mapping_t()
            if(allocated(id))then
                if(id/=s%document%scene%library%items(slot)%texture)mapping=texture_mapping_t()
            end if
        end if
        if(args%contains('projection'))then
            mapping%projection=default_mapping%projection_code(args%stringValue('projection'))
            error='Choose uv, uvw, planar, cylindrical, spherical, box or triplanar.'
            if(mapping%projection<0)return
        end if
        if(mapping%projection==projection_uvw)then
            ! A field edit can inherit UVW without naming it in the request.
            error='Volume UVW takes only a field. Choose a tile projection to use an image, frame or tile settings.'
            if(args%size()>2+merge(1,0,args%contains('field'))+merge(1,0,args%contains('projection'))+merge(1,0,allocated(pixels)))return
            mapping=texture_mapping_t(projection=projection_uvw,repeat=.false.)
        end if
        ! Spatial projections share the current placement. Only an explicit change
        ! or switching to or from parametric UV resets it.
        if(args%contains('multipatch_id'))then
            group_id=args%intValue('multipatch_id')
            if(args%contains('anchor_patch'))anchor=args%intValue('anchor_patch')
        else if(args%contains('patch_local'))then
            group_id=0
        end if
        if(args%contains('frame').or.args%contains('working_frame').or.allocated(group_id).or. &
            (args%contains('projection').and.(mapping%projection==projection_uv.or. &
            s%document%scene%library%items(slot)%mapping%projection==projection_uv)))then
            call read_coordinates(args,s%document%frames,s%document%model_unit,coordinates,error)
            if(len(error)>0)return
            mapping%patch_local=args%boolValue('patch_local',.false.).or.args%contains('multipatch_id')
            mapping%origin=coordinates%frame%origin
            mapping%x=coordinates%frame%axes(:,1)
            mapping%y=coordinates%frame%axes(:,2)
        end if
        if(args%contains('scale'))then
            error='Give two positive tile sizes for the selected projection.'
            if(.not.real_array_arg(args,'scale',pair,2))return
            mapping%scale=pair
        end if
        if(args%contains('offset'))then
            error='Give two offsets in tiles.'
            if(.not.real_array_arg(args,'offset',pair,2))return
            mapping%offset=pair
        end if
        if(args%contains('rotation'))mapping%angle=args%doubleValue('rotation')*radians_per_degree
        if(args%contains('repeat'))mapping%repeat=args%boolValue('repeat')
        if(args%contains('field'))then
            call set_workspace_texture(s,changed,error,label,mapping=mapping,field=args%stringValue('field'), &
                multipatch_id=group_id,anchor_patch=anchor,pixels=pixels)
        else
            call set_workspace_texture(s,changed,error,label,texture=id,mapping=mapping, &
                multipatch_id=group_id,anchor_patch=anchor,pixels=pixels)
        end if
    end subroutine set_texture_mapping

    subroutine set_lighting(s,args,result,error)
        use forcad_studio_ui, only: set_workspace_lighting
        use forcad_studio_mcp_arguments, only: vector_arg,mcp_coordinates,read_coordinates
        type(studio_t),intent(inout),target :: s
        type(QJsonObject),intent(in) :: args
        type(QJsonObject),intent(inout) :: result
        character(:),allocatable,intent(out) :: error
        type(mcp_coordinates) :: coordinates
        real(dp),allocatable :: exposure,intensity,direction(:),position(:),range,white_balance(:),compression
        integer,allocatable :: transfer
        logical,allocatable :: point,hdr
        logical :: changed

        if(args%contains('hdr'))hdr=args%boolValue('hdr')
        if(args%contains('compression'))compression=args%doubleValue('compression')
        if(args%contains('white_balance'))then
            allocate(white_balance(3))
            error='Give three RGB white balance gains from 0 to 8.'
            if(.not.vector_arg(args,'white_balance',white_balance))return
        end if
        if(args%contains('transfer'))transfer=merge(transfer_linear,transfer_srgb,args%stringValue('transfer')=='linear')
        if(args%contains('exposure'))exposure=args%doubleValue('exposure')
        if(args%contains('intensity'))intensity=args%doubleValue('intensity')
        if(args%contains('direction'))then
            allocate(direction(3))
            error='Give the light direction as three finite camera coordinates.'
            if(.not.vector_arg(args,'direction',direction))return
        end if
        if(args%contains('light_type'))point=args%stringValue('light_type')=='point'
        if(args%contains('position').or.args%contains('range'))then
            call read_coordinates(args,s%document%frames,s%document%model_unit,coordinates,error)
            if(len(error)>0)return
            if(args%contains('position'))then
                allocate(position(3))
                error='Give the light position as three finite coordinates.'
                if(.not.vector_arg(args,'position',position))return
                position=coordinates%frame%point_to_world(model_length(position,s%document%model_unit,coordinates%unit))
            end if
            if(args%contains('range'))range=model_length(args%doubleValue('range'),s%document%model_unit,coordinates%unit)
        end if
        call set_workspace_lighting(s,changed,error,exposure=exposure,intensity=intensity,direction=direction, &
            reset=args%boolValue('reset'),point=point,position=position,range=range, &
            hdr=hdr,white_balance=white_balance,compression=compression,transfer=transfer)
        if(len(error)>0)return
        call result%insert('changed',changed)
        call describe_lighting(s,result)
    end subroutine set_lighting

    subroutine describe_source(s,id,description)
        type(studio_t),intent(in) :: s
        integer,intent(in) :: id
        type(QJsonObject),intent(out) :: description
        type(QJsonObject) :: expressions
        real(dp) :: values(size(light_fields))
        integer :: i

        description=QJsonObject()
        expressions=QJsonObject()
        associate(item=>s%document%scene%lights%items(id))
            call description%insert('id',id)
            call description%insert('name',trim(item%name))
            call description%insert('kind',trim(source_kinds(item%value%kind)))
            call description%insert('intensity_unit',trim(intensity_units(item%value%kind)))
            call description%insert('visible',item%value%visible)
            call description%insert('shadows',item%value%shadows)
            call description%insert('samples',item%value%samples)
            call description%insert('casters',trim(shadow_masks(1+item%value%casters)))
            call description%insert('receivers',trim(shadow_masks(1+item%value%receivers)))
            if(item%frame<0)then
                call description%insert('camera_relative',.true.)
            else
                call description%insert('frame',s%document%frames%name_at(item%frame))
            end if
            values=light_values(item)
            do i=1,size(values)
                call description%insert(trim(light_fields(i)),values(i))
                if(item%expression(i)/='')call expressions%insert(trim(light_fields(i)),trim(item%expression(i)))
            end do
        end associate
        if(.not.expressions%isEmpty())call description%insert('expressions',expressions)
        call expressions%delete()
    end subroutine

    subroutine describe_environment(s,result)
        type(studio_t),intent(in) :: s
        type(QJsonObject),intent(inout) :: result
        type(QJsonObject) :: sky,expressions
        real(dp) :: values(size(environment_fields))
        integer :: i

        sky=QJsonObject()
        expressions=QJsonObject()
        associate(item=>s%document%scene%lights%environment)
            call sky%insert('enabled',item%value%enabled)
            call sky%insert('background',item%value%background)
            call sky%insert('diffuse',item%value%diffuse)
            call sky%insert('specular',item%value%specular)
            call sky%insert('sun',item%value%sun)
            call sky%insert('external_sun',item%value%external_sun)
            call sky%insert('image',item%image)
            call sky%insert('available_image',s%document%scene%lights%asset)
            values=environment_values(item)
            do i=1,size(values)
                call sky%insert(trim(environment_fields(i)),values(i))
                if(item%expression(i)/='')call expressions%insert(trim(environment_fields(i)),trim(item%expression(i)))
            end do
        end associate
        if(.not.expressions%isEmpty())call sky%insert('expressions',expressions)
        call expressions%delete()
        call result%insert('environment',sky)
        call sky%delete()
    end subroutine

    subroutine read_lighting_fields(args,fields,values,expressions,error)
        type(QJsonObject),intent(in) :: args
        character(*),intent(in) :: fields(:)
        real(dp),intent(inout) :: values(:)
        character(256),intent(inout) :: expressions(:)
        character(:),allocatable,intent(out) :: error
        character(:),allocatable :: key,text
        integer :: i

        do i=1,size(fields)
            key=trim(fields(i))
            if(.not.args%contains(key))cycle
            if(args%valueType(key)==QJsonValue_String)then
                text=args%stringValue(key)
                error='Supply a nonempty expression up to 256 characters for '//key//'.'
                if(len_trim(text)==0.or.len(text)>len(expressions(i)))return
                expressions(i)=text
            else
                expressions(i)=''
                values(i)=args%doubleValue(key)
            end if
        end do
        error=''
    end subroutine

    subroutine set_environment(s,args,error,result)
        use forcad_studio_ui,only: set_workspace_environment
        use forcad_studio_edit_history,only: document_undo_stamp
        use, intrinsic :: iso_fortran_env,only: int64
        type(studio_t),intent(inout) :: s
        type(QJsonObject),intent(in) :: args
        character(:),allocatable,intent(out) :: error
        type(QJsonObject),optional,intent(inout) :: result
        type(environment_definition) :: item
        character(:),allocatable :: allowed
        integer(int64) :: before
        real(dp) :: values(size(environment_fields))
        integer :: i

        allowed='|action|enabled|background|diffuse|specular|sun|external_sun|image|'
        do i=1,size(environment_fields)
            allowed=allowed//trim(environment_fields(i))//'|'
        end do
        error='Specify one or more environment properties without individual light fields.'
        if(only_fields(args,'|action|').or..not.only_fields(args,allowed))return
        item=s%document%scene%lights%environment
        if(args%contains('image'))then
            item%image=bounded_integer(args,'image',0,huge(0))
            error='Use image 0 for a procedural sky or the available_image ID from inspect_view.'
            if(item%image<0.or.(item%image/=0.and.item%image/=s%document%scene%lights%asset))return
        end if
        if(args%contains('enabled'))item%value%enabled=args%boolValue('enabled')
        if(args%contains('background'))item%value%background=args%boolValue('background')
        if(args%contains('diffuse'))item%value%diffuse=args%boolValue('diffuse')
        if(args%contains('specular'))item%value%specular=args%boolValue('specular')
        if(args%contains('sun'))item%value%sun=args%boolValue('sun')
        if(args%contains('external_sun'))item%value%external_sun=args%boolValue('external_sun')
        values=environment_values(item)
        call read_lighting_fields(args,environment_fields,values,item%expression,error)
        if(len(error)>0)return
        call set_environment_values(item,values)
        before=document_undo_stamp(s%document)
        call set_workspace_environment(s,item,error,validate_only=.not.present(result))
        if(.not.present(result).or.len(error)>0)return
        call result%insert('changed',before/=document_undo_stamp(s%document))
        call describe_environment(s,result)
    end subroutine

    subroutine set_light_source(s,args,error,result)
        use forcad_studio_ui,only: set_workspace_source
        use forcad_studio_edit_history,only: document_undo_stamp
        use, intrinsic :: iso_fortran_env,only: int64
        type(studio_t),intent(inout) :: s
        type(QJsonObject),intent(in) :: args
        character(:),allocatable,intent(out) :: error
        type(QJsonObject),optional,intent(inout) :: result
        type(QJsonObject) :: source
        type(light_definition) :: item
        character(:),allocatable :: action,allowed,text
        integer(int64) :: before
        real(dp) :: values(size(light_fields))
        integer :: id,i
        logical :: remove

        error='Open a project before editing a light.'
        if(s%home_active)return
        action=args%stringValue('action')
        if(action=='environment')then
            call set_environment(s,args,error,result)
            return
        end if
        allowed='|action|id|name|kind|visible|shadows|samples|casters|receivers|camera_relative|frame|'
        do i=1,size(light_fields)
            allowed=allowed//trim(light_fields(i))//'|'
        end do
        error='Use action environment to change the sky separately from individual lights.'
        if(.not.only_fields(args,allowed))return
        remove=action=='remove'
        id=0
        if(action=='create')then
            error='Create a light with a unique name and kind. Omit id.'
            if(args%contains('id').or..not.args%contains('name').or..not.args%contains('kind'))return
        else
            error='Choose an existing light id from inspect_view.'
            id=bounded_integer(args,'id',1,light_slots(s%document%scene%lights))
            if(id<1)return
            item=s%document%scene%lights%items(id)
            if(item%name=='')return
            error='Use only action and id to remove a light.'
            if(remove.and..not.only_fields(args,'|action|id|'))return
            error='Specify at least one light property to edit.'
            if(.not.remove.and.only_fields(args,'|action|id|'))return
        end if
        if(args%contains('name'))then
            text=args%stringValue('name')
            error='Choose a light name with 1 to 64 characters.'
            if(len_trim(text)==0.or.len(text)>len(item%name))return
            item%name=text
        end if
        if(args%contains('kind'))then
            item%value%kind=findloc(source_kinds,args%stringValue('kind'),dim=1)
        end if
        if(args%contains('visible'))item%value%visible=args%boolValue('visible')
        if(args%contains('shadows'))item%value%shadows=args%boolValue('shadows')
        if(args%contains('samples'))item%value%samples=bounded_integer(args,'samples',1,max_area_samples)
        if(args%contains('casters'))item%value%casters=findloc(shadow_masks,args%stringValue('casters'),dim=1)-1
        if(args%contains('receivers'))item%value%receivers=findloc(shadow_masks,args%stringValue('receivers'),dim=1)-1
        if(args%contains('camera_relative'))item%frame=merge(-1,0,args%boolValue('camera_relative'))
        if(args%contains('frame'))then
            error='Use either frame or camera_relative.'
            if(args%contains('camera_relative'))return
            error='Use World or a named frame returned by inspect.'
            item%frame=s%document%frames%index_of(args%stringValue('frame'))
            if(item%frame<0)return
        end if
        values=light_values(item)
        if(args%contains('r').or.args%contains('g').or.args%contains('b'))then
            error='Use linear RGB or temperature in a single edit.'
            if(args%contains('temperature'))return
            values(13)=0
            item%expression(13)=''
        end if
        call read_lighting_fields(args,light_fields,values,item%expression,error)
        if(len(error)>0)return
        call set_light_values(item,values)
        before=document_undo_stamp(s%document)
        call set_workspace_source(s,id,item,remove,error,validate_only=.not.present(result))
        if(.not.present(result).or.len(error)>0)return
        call result%insert('changed',before/=document_undo_stamp(s%document))
        if(id==0)id=light_id(s%document%scene%lights,item%name)
        call result%insert('id',id)
        call result%insert('name',trim(item%name))
        if(remove.or.id<=0)return
        call describe_source(s,id,source)
        call result%insert('source',source)
        call source%delete()
    end subroutine

    subroutine describe_lighting(s,result,offset,limit)
        type(studio_t),intent(in) :: s
        type(QJsonObject),intent(inout) :: result
        integer,optional,intent(in) :: offset,limit
        type(QJsonObject) :: lighting,source
        type(QJsonArray) :: page
        integer :: i,skip,n,first,maximum

        first=0
        maximum=16
        if(present(offset))first=offset
        if(present(limit))maximum=limit
        lighting=QJsonObject()
        call describe_environment(s,lighting)
        page=QJsonArray()
        associate(lights=>s%document%scene%lights)
            n=light_count(lights)
            skip=first
            do i=1,light_slots(lights)
                if(page%size()>=maximum)exit
                if(lights%items(i)%name=='')cycle
                if(skip>0)then
                    skip=skip-1
                    cycle
                end if
                call describe_source(s,i,source)
                call page%append(source)
                call source%delete()
            end do
            call lighting%insert('source_count',n)
            call lighting%insert('sources',page)
            if(first<n-page%size())call lighting%insert('next_offset',first+page%size())
        end associate
        call page%delete()
        associate(light=>s%document%scene%light)
            call lighting%insert('hdr',light%hdr)
            call insert_numbers(lighting,'white_balance',light%white_balance)
            call lighting%insert('compression',light%compression)
            call lighting%insert('transfer',trim(merge('linear','srgb  ',light%transfer==transfer_linear)))
            call lighting%insert('exposure',light%exposure)
            call lighting%insert('intensity',light%intensity)
            call lighting%insert('light_type',trim(merge('point ','camera',light%point)))
            call insert_numbers(lighting,'direction',light%direction)
            call insert_numbers(lighting,'position',light%position)
            call lighting%insert('range',light%range)
            call lighting%insert('frame','World')
            call lighting%insert('unit',unit_name(s%document%model_unit))
        end associate
        call result%insert('lighting',lighting)
        call lighting%delete()
    end subroutine describe_lighting

    subroutine set_visibility(s,args,result,error)
        type(studio_t),intent(inout) :: s
        type(QJsonObject),intent(in) :: args
        type(QJsonObject),intent(inout) :: result
        character(:),allocatable,intent(out) :: error
        type(QJsonObject) :: item
        character(:),allocatable :: kind_name
        logical :: visible,changed
        integer :: kind,id

        error='Set visibility with an object kind, its ID and a Boolean visible value.'
        if(.not.only_fields(args,'|kind|id|visible|'))return
        if(args%valueType('visible')/=QJsonValue_Bool)return
        id=bounded_integer(args,'id',1,huge(1))
        if(id<1)return
        visible=args%boolValue('visible')
        kind_name=args%stringValue('kind')
        select case(kind_name)
        case('assembly')
            error='That assembly is unavailable.'
            if(id>count_multipatches(s%document%multipatches))return
            associate(definition=>s%document%multipatches%groups(id)%definition)
                call set_patch_visibility(s,definition%kind,definition%members,visible,changed,error)
            end associate
            if(len(error)>0)return
            item=assembly_identity(s,id)
        case('mesh')
            error='That mesh is unavailable or stale. Regenerate a stale mesh before showing it.'
            if(.not.s%document%mesh_valid(id))return
            call set_mesh_visibility(s,id,visible,changed,error)
            if(len(error)>0)return
            item=mesh_identity(s,id)
        case default
            error='That patch is unavailable in this project.'
            kind=patch_kind(kind_name)
            if(.not.project_patch_exists(s%document%show_templates,kind,id,patches=s%document%patches))return
            call set_patch_visibility(s,kind,[id],visible,changed,error)
            if(len(error)>0)return
            item=patch_identity(s,kind,id)
        end select
        call result%insert('changed',changed)
        call result%insert('target',item)
        call item%delete()
        error=''
    end subroutine set_visibility

    subroutine set_probe(s,args,result,error)
        use forcad_studio_mcp_arguments, only: mcp_coordinates,read_coordinates
        type(mcp_coordinates) :: coordinates
        type(studio_t),intent(inout) :: s
        type(QJsonObject),intent(in) :: args
        type(QJsonObject),intent(inout) :: result
        character(:),allocatable,intent(out) :: error
        type(QJsonArray) :: values
        real(dp) :: normalized(3),parameters(3),low(3),high(3)
        integer :: i,kind
        logical :: valid

        kind=active_rank(s)
        error='Select a patch before setting the parameter probe.'
        if(kind<1)return
        error='Supply one parameter per active direction in U, V, W order.'
        if(.not.only_fields(args,'|parameters|normalized|frame|working_frame|unit|').or..not.optional_boolean(args,'normalized'))return
        if(args%valueType('parameters')/=QJsonValue_Array)return
        values=args%arrayValue('parameters')
        valid=values%size()==kind
        if(valid)then
            do i=1,kind
                if(values%typeAt(i-1)/=QJsonValue_Double)valid=.false.
                parameters(i)=values%doubleAt(i-1)
                if(.not.ieee_is_finite(parameters(i)))valid=.false.
            end do
        end if
        call values%delete()
        if(.not.valid)return
        normalized=[s%u,s%v,s%w]
        if(args%boolValue('normalized'))then
            low=0.0_dp; high=1.0_dp
        else
            low=s%live_scene%bounds(1,:); high=s%live_scene%bounds(2,:)
        end if
        error='Every probe parameter must lie within its patch interval.'
        if(any(parameters(:kind)<low(:kind)).or.any(parameters(:kind)>high(:kind)))return
        normalized(:kind)=(parameters(:kind)-low(:kind))/(high(:kind)-low(:kind))
        call read_coordinates(args,s%document%frames,s%document%model_unit,coordinates,error)
        if(len(error)>0)return
        call set_parameter_probe(s,normalized)
        call describe_probe(s,kind,result,args,coordinates)
        error=''
    end subroutine set_probe

    subroutine select_mesh_cell(s,args,result,error)
        use forcad_studio_mcp_inspection, only: revision_text
        type(studio_t),intent(inout),target :: s
        type(QJsonObject),intent(in) :: args
        type(QJsonObject),intent(inout) :: result
        character(:),allocatable,intent(out) :: error
        type(QJsonArray) :: vertices,point
        integer :: id,number,part,cell,i,node,face

        error='Supply a mesh ID and one-based cell number.'
        if(.not.only_fields(args,'|id|cell|face|mesh_revision|'))return
        id=bounded_integer(args,'id',1,huge(1))
        number=bounded_integer(args,'cell',1,huge(1))
        face=bounded_integer(args,'face',0,6,fallback=0)
        if(min(id,number)<1.or.face<0)return
        if(args%contains('mesh_revision'))then
            error='This mesh has changed. Inspect the mesh before selecting a cell.'
            if(id>s%document%mesh_count())return
            if(args%stringValue('mesh_revision')/=revision_text(s%document%meshes(id)%content_revision))return
        end if
        call select_workspace_mesh_cell(s,id,number,part,cell,error,face)
        if(len(error)>0)return
        call result%insert('mesh_id',id)
        call result%insert('cell',number)
        call result%insert('part',part)
        call result%insert('part_cell',cell)
        call result%insert('mesh_revision',revision_text(s%document%meshes(id)%content_revision))
        call result%insert('patch_id',s%document%meshes(id)%parts(part)%variant)
        if(face>0)call result%insert('face',face)
        vertices=QJsonArray()
        associate(data=>s%document%meshes(id)%parts(part))
            do i=1,size(data%cells,2)
                node=data%cells(cell,i)
                point=QJsonArray()
                call point%appendDoubles(real(data%points(node,:),dp))
                call vertices%append(point)
                call point%delete()
            end do
        end associate
        call result%insert('vertices',vertices)
        call vertices%delete()
    end subroutine select_mesh_cell

    subroutine inspect_view(s,args,result,error)
        use forcad_studio_mcp_inspection, only: design_revision,revision_text
        type(studio_t),intent(in) :: s
        type(QJsonObject),intent(in) :: args
        type(QJsonObject),intent(inout) :: result
        character(:),allocatable,intent(out) :: error

        type(QJsonObject) :: pivot,warnings
        character(:),allocatable :: expected,actual
        character(16),parameter :: modes(0:2)=[character(16)::'selection_center','frame_origin','custom']
        integer :: unit,offset,limit

        error='Use a nonnegative light_offset and a light_limit from 1 to 128.'
        offset=bounded_integer(args,'light_offset',0,huge(0),fallback=0)
        limit=bounded_integer(args,'light_limit',1,128,fallback=16)
        if(offset<0.or.limit<1.or..not.only_fields(args,'|light_offset|light_limit|if_revision|pick|'))return
        error='Open a ForCAD Studio project before inspecting its view.'
        if(s%home_active.or.s%surface%isNull())return
        if(args%contains('if_revision'))then
            expected=args%stringValue('if_revision')
            actual=design_revision(s)
            if(len(expected)/=len(actual).or.expected/=actual)then
                error='The view revision changed. Restart inspect_view with {} before paging through lights.'
                if(offset/=0.or.index(expected,revision_text(s%document%document_revision)//'/')/=1)return
                call result%insert('revision_changed',.true.)
            end if
            call result%insert('design_revision',actual)
        end if
        if(args%contains('pick'))then
            call inspect_pixel(s,args,result,error)
            if(len(error)/=0)return
        end if
        call describe_parameter_view(s,result)
        call describe_view(s,result)
        call describe_workspace(s,result)
        call describe_lighting(s,result,offset,limit)
        ! Inspection must not trigger a render or attribute a previous frame to a pending edit.
        if(allocated(s%display_cache%lights))then
            associate(last=>s%display_cache%lights)
                if(last%unsupported_boundary.or.allocated(last%visibility_warning).or.last%sky_failed)then
                    warnings=QJsonObject()
                    if(last%unsupported_boundary)call warnings%insert('boundary', &
                        'No unique volume exit. Check overlapping volumes or use a thin sheet.')
                    if(allocated(last%visibility_warning))call warnings%insert('visibility',last%visibility_warning)
                    if(last%sky_failed)call warnings%insert('environment','Could not display the environment. Check the HDR image.')
                    call result%insert('last_frame_warnings',warnings)
                    call warnings%delete()
                end if
            end associate
        end if
        unit=active_length_unit(s)
        pivot=QJsonObject()
        call pivot%insert('mode',trim(modes(s%transform_pivot_mode)))
        call pivot%insert('frame',s%document%frames%name_at(s%document%frames%active))
        call pivot%insert('unit',unit_name(unit))
        if(s%transform_pivot_mode==2)call insert_numbers(pivot,'custom_point',display_length(s%transform_custom_pivot,s%document%model_unit,unit))
        call result%insert('transform_pivot',pivot)
        call pivot%delete()
        error=''
    end subroutine inspect_view

    subroutine inspect_pixel(s,args,result,error)
        use forcad_render, only: ray_hit
        use forcad_studio_mcp_arguments, only: real_array_arg
        use forcad_studio_viewport_scene, only: pick_scene_patch
        type(studio_t),intent(in) :: s
        type(QJsonObject),intent(in) :: args
        type(QJsonObject),intent(inout) :: result
        character(:),allocatable,intent(out) :: error
        type(QJsonObject) :: item
        type(ray_hit) :: details
        real(dp),allocatable :: xy(:)
        integer :: kind,id,feature,number,unit

        error='Give pick as two finite canvas coordinates [x,y].'
        if(.not.real_array_arg(args,'pick',xy,2))return
        call pick_scene_patch(s,xy(1),xy(2),kind,id,feature,number,details=details)
        error='The CAD hit is unresolved. Wait for scene preparation or check the visibility warnings.'
        if(details%unresolved)return
        error=''
        if(id==0)then
            call result%insertNull('pick')
            return
        end if
        item=patch_identity(s,kind,id)
        if(feature>0)then
            call item%insert('feature',trim(pick_modes(feature)))
            call item%insert('index',number)
        end if
        call item%insert('direct',details%direct)
        if(details%direct)then
            unit=active_length_unit(s)
            call item%insert('unit',unit_name(unit))
            call insert_numbers(item,'world_point',display_length(details%point,s%document%model_unit,unit))
            call insert_numbers(item,'parameters',details%uvw(:kind))
            if(details%part>0)call item%insert('member',details%part)
        end if
        call result%insert('pick',item)
        call item%delete()
    end subroutine

    subroutine trace_camera(s,args,error)
        use forcad_render, only: render_settings, frame_plan
        use forcad_studio_mcp_arguments, only: read_orbit, orbit_fields
        type(studio_t),intent(inout),target :: s
        type(QJsonObject),intent(in) :: args
        character(:),allocatable,intent(out) :: error
        type(render_settings) :: settings
        type(frame_plan) :: motion
        integer :: mode
        logical :: relative

        if(only_fields(args,'|'//orbit_fields//'|'))then
            call read_orbit(args,motion,relative,error)
            if(len(error)>0)return
            call set_output_settings(s,s%output_settings,error,motion,relative=relative)
            if(len(error)>0)return
            call sync_camera_bar(s,.true.)
            error=''
            return
        end if
        error='Send trace actions separately from camera settings.'
        if(args%size()==1)then
            if(any(args%stringValue('trace')==[character(6)::'pause','resume']))then
                call set_output_paused(s,args%stringValue('trace')=='pause',error)
                return
            end if
        end if
        if(args%stringValue('trace')=='stop'.and.args%size()==1)then
            call stop_output(s)
            error=''
            return
        end if
        if(args%contains('trace').and.args%stringValue('trace')/='start')return
        mode=workspace_choice(args,'filter',[character(7)::'raw','spatial'])
        if(mode<0.or.(mode>0.and..not.args%contains('trace')))then
            error='Set filter to raw or spatial with trace=start.'
            return
        end if
        if(.not.only_fields(args,'|trace|filter|samples|bounces|output_scale|seed|seconds|tolerance|aperture|focus|'// &
            'occlusion_radius|area_budget|pilot|stratified|'))return
        settings=s%output_settings
        settings%samples=bounded_integer(args,'samples',1,1000000,settings%samples)
        settings%bounces=bounded_integer(args,'bounces',0,8,settings%bounces)
        settings%scale=bounded_integer(args,'output_scale',1,8,settings%scale)
        settings%seed=bounded_integer(args,'seed',0,huge(0),settings%seed)
        settings%area_budget=bounded_integer(args,'area_budget',0,max_area_samples,settings%area_budget)
        settings%pilot=bounded_integer(args,'pilot',0,settings%samples,settings%pilot)
        settings%stratified=args%boolValue('stratified',settings%stratified)
        error='Use finite values for time, error, aperture, focus and occlusion radius.'
        if(args%contains('seconds'))then
            if(.not.number_arg(args,'seconds',settings%seconds))return
        end if
        if(args%contains('tolerance'))then
            if(.not.number_arg(args,'tolerance',settings%tolerance))return
        end if
        if(args%contains('aperture'))then
            if(.not.number_arg(args,'aperture',settings%aperture))return
        end if
        if(args%contains('focus'))then
            if(.not.number_arg(args,'focus',settings%focus))return
        end if
        if(args%contains('occlusion_radius'))then
            if(.not.number_arg(args,'occlusion_radius',settings%occlusion))return
        end if
        if(args%contains('trace'))then
            call start_output(s,settings,error,filter=max(0,mode-1))
        else
            call set_output_settings(s,settings,error)
        end if
        if(len(error)==0)call sync_camera_bar(s)
    end subroutine

    subroutine set_camera(s,args,result,error)
        use forcad_studio_mcp_arguments, only: vector_arg
        type(studio_t),intent(inout),target :: s
        type(QJsonObject),intent(in) :: args
        type(QJsonObject),intent(inout) :: result
        character(:),allocatable,intent(out) :: error
        real(dp) :: yaw,pitch,zoom,pan(2),degrees,limits(2)
        logical :: angles,pose
        logical,allocatable :: perspective
        real(dp),allocatable :: sensor,focal,fov,eye(:),target(:),up(:)
        integer :: reference,preset,projection
        character(14),parameter :: presets(*)=[character(14)::camera_keys,'normal_to_grid']

        error='Use inspect_view to read the camera. Supply camera fields or still image settings to change it.'
        if(args%isEmpty())return
        if(.not.only_fields(args,'|preset|reference|yaw_degrees|pitch_degrees|zoom|pan_x|pan_y|'// &
            'projection|sensor_width_mm|focal_length_mm|fov_degrees|eye|target|up|'))then
            call trace_camera(s,args,error)
            if(len(error)==0)call describe_view(s,result)
            return
        end if
        projection=workspace_choice(args,'projection',[character(12)::'orthographic','perspective'])
        error='Choose orthographic or perspective projection.'
        if(projection<0)return
        if(projection>0)perspective=projection==2
        reference=workspace_choice(args,'reference',[character(7)::'world','working'])
        preset=workspace_choice(args,'preset',presets)
        error='Choose a listed camera preset and a world or working reference.'
        if(min(reference,preset)<0)return
        angles=args%contains('yaw_degrees').or.args%contains('pitch_degrees')
        error='Numeric angles use World. Supply a preset separately.'
        if(angles.and.(preset/=0.or.reference==2))return
        error='Normal to grid uses the working grid.'
        if(preset==size(presets).and.reference==1)return
        pose=args%contains('eye').or.args%contains('target').or.args%contains('up')
        if(pose)then
            error='Give eye, target and up as three World vectors without a preset, reference or angles.'
            if(angles.or.reference/=0.or.preset/=0)return
            allocate(eye(3),target(3),up(3))
            if(.not.vector_arg(args,'eye',eye))return
            if(.not.vector_arg(args,'target',target))return
            if(.not.vector_arg(args,'up',up))return
        end if
        error='Give finite numeric lens settings.'
        if(args%contains('sensor_width_mm'))then
            allocate(sensor)
            if(.not.number_arg(args,'sensor_width_mm',sensor))return
        end if
        if(args%contains('focal_length_mm'))then
            allocate(focal)
            if(.not.number_arg(args,'focal_length_mm',focal))return
        end if
        if(args%contains('fov_degrees'))then
            if(.not.number_arg(args,'fov_degrees',degrees))return
            fov=degrees*radians_per_degree
        end if
        call world_camera_angles(s,yaw,pitch)
        if(args%contains('yaw_degrees'))then
            error='Camera yaw must be a finite angle in degrees.'
            if(.not.number_arg(args,'yaw_degrees',degrees))return
            yaw=modulo(degrees,360.0_dp)*radians_per_degree
        end if
        if(args%contains('pitch_degrees'))then
            error='Camera pitch must be a finite angle in degrees.'
            if(.not.number_arg(args,'pitch_degrees',degrees))return
            pitch=wrap_view_angle(modulo(degrees,360.0_dp)*radians_per_degree)
        end if
        if(args%contains('zoom'))then
            error='Camera zoom must be positive and within the viewport precision range reported by inspect_view.'
            if(.not.number_arg(args,'zoom',zoom))return
            limits=viewport_zoom_range(s)
            if(zoom<limits(1).or.zoom>limits(2))return
        end if
        error='Camera pan must use finite viewport pixel offsets.'
        if(args%contains('pan_x'))then
            if(.not.number_arg(args,'pan_x',pan(1)))return
        end if
        if(args%contains('pan_y'))then
            if(.not.number_arg(args,'pan_y',pan(2)))return
        end if
        if(projection/=0.or.pose.or.allocated(sensor).or.allocated(focal).or.allocated(fov))then
            call set_viewport_lens(s,error,perspective,sensor,focal,fov,eye,target,up)
            if(len(error)>0)return
        end if
        if(reference/=0)call set_camera_reference(s,reference==2)
        if(angles)then
            s%camera_frame=world_frame
            s%yaw=yaw-live_yaw_offset
            s%pitch=pitch-live_pitch_offset
            call sync_viewport_orientation(s)
        else if(preset==size(presets))then
            call look_normal_to_frame(s)
        else if(preset>0)then
            call set_viewport_orientation(s,preset)
        end if
        if(args%contains('zoom'))s%zoom=zoom
        if(args%contains('pan_x'))s%pan_x=pan(1)
        if(args%contains('pan_y'))s%pan_y=pan(2)
        call s%surface%update()
        call describe_view(s,result)
        error=''
    end subroutine set_camera

    subroutine set_parameter_view(s,args,result,error)
        type(studio_t),intent(inout) :: s
        type(QJsonObject),intent(in) :: args
        type(QJsonObject),intent(inout) :: result
        character(:),allocatable,intent(out) :: error
        real(dp) :: yaw,pitch,zoom,pan(2),degrees
        integer :: kind,fixed

        kind=active_rank(s)
        error='Select a single patch to set the Parameter Space view.'
        if(kind<1.or.s%selected_multipatch>0.or.s%selected_mesh>0.or.s%selection%count()>1)return
        error='Supply zoom, pan_x, pan_y, yaw_degrees or pitch_degrees for Parameter Space.'
        if(.not.only_fields(args,'|zoom|pan_x|pan_y|yaw_degrees|pitch_degrees|fixed_axis|').or.args%isEmpty())return
        if(kind/=3.and.(args%contains('yaw_degrees').or.args%contains('pitch_degrees')))then
            error='Parameter Space orbit requires a volume.'
            return
        end if
        fixed=s%fixed_axis
        if(args%contains('fixed_axis'))then
            error='Choose a volume and a fixed axis U, V or W.'
            fixed=axis_number(args%stringValue('fixed_axis'),axes)
            if(kind/=3.or.fixed<1.or.fixed>3)return
        end if
        yaw=s%domain_yaw; pitch=s%domain_pitch; zoom=s%domain_zoom
        pan=[s%domain_pan_x,s%domain_pan_y]
        error='Parameter Space camera fields must be finite numbers within the ranges from inspect_view.'
        if(args%contains('yaw_degrees'))then
            if(.not.number_arg(args,'yaw_degrees',degrees))return
            yaw=modulo(degrees,360.0_dp)*radians_per_degree-cube_yaw
        end if
        if(args%contains('pitch_degrees'))then
            if(.not.number_arg(args,'pitch_degrees',degrees))return
            if(abs(degrees)>domain_pitch_limit/radians_per_degree)return
            pitch=degrees*radians_per_degree-cube_pitch
        end if
        if(args%contains('zoom'))then
            if(.not.number_arg(args,'zoom',zoom))return
            if(zoom<min_domain_zoom.or.zoom>max_domain_zoom)return
        end if
        if(args%contains('pan_x'))then
            if(.not.number_arg(args,'pan_x',pan(1)))return
        end if
        if(args%contains('pan_y'))then
            if(.not.number_arg(args,'pan_y',pan(2)))return
        end if
        s%domain_yaw=yaw; s%domain_pitch=pitch; s%domain_zoom=zoom
        s%domain_pan_x=pan(1); s%domain_pan_y=pan(2)
        if(fixed/=s%fixed_axis)call set_parameter_probe(s,[s%u,s%v,s%w],fixed)
        call s%domain%update()
        call describe_parameter_view(s,result)
        error=''
    end subroutine set_parameter_view

    subroutine describe_parameter_view(s,result)
        type(studio_t),intent(in) :: s
        type(QJsonObject),intent(inout) :: result
        type(QJsonObject) :: camera
        type(QJsonArray) :: limits
        integer :: kind

        kind=active_rank(s)
        if(kind<1.or.s%selected_mesh>0.or.s%selected_multipatch>0.or.s%selection%count()>1)return
        camera=QJsonObject()
        call camera%insert('dimensions',kind)
        if(kind==3)call camera%insert('fixed_axis',axes(s%fixed_axis:s%fixed_axis))
        call camera%insert('zoom',s%domain_zoom)
        call camera%insert('pan_x',s%domain_pan_x)
        call camera%insert('pan_y',s%domain_pan_y)
        limits=QJsonArray()
        call limits%appendDoubles([min_domain_zoom,max_domain_zoom])
        call camera%insert('zoom_range',limits)
        call limits%delete()
        if(kind==3)then
            call camera%insert('yaw_degrees',modulo((cube_yaw+s%domain_yaw)/radians_per_degree,360.0_dp))
            call camera%insert('pitch_degrees',(cube_pitch+s%domain_pitch)/radians_per_degree)
            limits=QJsonArray()
            call limits%appendDoubles([-domain_pitch_limit,domain_pitch_limit]/radians_per_degree)
            call camera%insert('pitch_range',limits)
            call limits%delete()
        end if
        call result%insert('parameter_camera',camera)
        call camera%delete()
    end subroutine describe_parameter_view

    subroutine set_mesh_view(s,args,result,error)
        type(studio_t),intent(inout) :: s
        type(QJsonObject),intent(in) :: args
        type(QJsonObject),intent(inout) :: result
        character(:),allocatable,intent(out) :: error
        integer,allocatable :: axis,layer
        real(dp),allocatable :: distance
        integer :: mode,section,percent,side
        type(frame_t),allocatable :: fixed
        type(QJsonObject) :: plane
        logical :: set_presentation,set_section,positive
        character(4),parameter :: choices(0:5)=[character(4)::'off','X','Y','Z','grid','face']

        error='Supply a mesh presentation or section settings.'
        if(.not.only_fields(args,'|mode|axis|layer|section_axis|section_plane|section_percent|section_offset|keep_side|').or.args%isEmpty())return
        section=workspace_choice(args,'section_axis',choices)
        percent=bounded_integer(args,'section_percent',0,100,fallback=nint(100.0_dp*s%section%fraction))
        error='Choose off, X, Y, Z, grid or face and a whole percentage from 0 to 100.'
        if(section<0.or.percent<0)return
        side=workspace_choice(args,'keep_side',[character(8)::'negative','positive'])
        error='keep_side accepts negative or positive relative to the plane normal.'
        if(side<0)return
        positive=s%section%positive
        if(side>0)positive=side==2
        set_section=section>0.or.side>0.or.args%contains('section_plane').or.args%contains('section_percent').or.args%contains('section_offset')
        if(args%contains('section_plane'))then
            error='Supply either section_axis or a section_plane object with point and normal.'
            if(section/=0.or.args%valueType('section_plane')/=QJsonValue_Object)return
            allocate(fixed)
            plane=args%objectValue('section_plane')
            call read_mesh_plane(s,plane,fixed,error)
            call plane%delete()
            if(len(error)>0)return
            section=section_fixed+1
        else if(section==section_fixed+1)then
            allocate(fixed)
            call selected_mesh_section_frame(s,fixed,error)
            if(len(error)>0)return
        end if
        if(section==0)section=s%section%mode+1
        error='Choose a plane before setting its position or retained side.'
        if(section==1.and.(side>0.or.args%contains('section_offset').or.args%contains('section_percent')))return
        if(args%contains('section_offset'))then
            error='Use a finite section_offset in model units or a section_percent, one at a time.'
            if(args%contains('section_percent'))return
            allocate(distance)
            if(.not.number_arg(args,'section_offset',distance))return
        else if(allocated(fixed).and..not.args%contains('section_percent'))then
            distance=0.0_dp
        else if(section>1.and.s%section%exact.and..not.args%contains('section_percent'))then
            distance=s%section%distance
        end if
        if(set_section.and.section>1)then
            error='Show a current volume mesh before changing its section.'
            if(.not.has_visible_meshes(s,3))return
        end if

        set_presentation=args%contains('mode').or.args%contains('axis').or.args%contains('layer')
        mode=s%mesh_view
        error='Choose exterior, lattice, or layer. For layer mode, optionally supply axis U, V, or W and a positive layer.'
        if(args%contains('mode'))mode=findloc(mesh_modes,args%stringValue('mode'),dim=1)-1
        if(mode<mesh_exterior)return
        if(mode/=mesh_layer.and.(args%contains('axis').or.args%contains('layer')))return
        if(args%contains('axis'))then
            axis=axis_number(args%stringValue('axis'),axes)
            if(axis<1)return
        end if
        if(args%contains('layer'))then
            layer=bounded_integer(args,'layer',1,huge(1))
            if(layer<1)return
        end if
        if(set_presentation.and.set_section)then
            call set_workspace_mesh_view(s,mode,axis,layer,error,section-1,percent,distance,fixed,positive)
            if(len(error)>0)return
        else if(set_presentation)then
            call set_workspace_mesh_view(s,mode,axis,layer,error)
            if(len(error)>0)return
        else if(set_section)then
            call set_workspace_mesh_section(s,section-1,percent,error,distance,fixed,positive)
            if(len(error)>0)return
        end if
        call describe_view(s,result)
        error=''
    end subroutine set_mesh_view

    subroutine read_mesh_plane(s,plane,fixed,error)
        use forcad_studio_mcp_arguments, only: vector_arg,mcp_coordinates,read_coordinates
        type(studio_t),intent(in) :: s
        type(QJsonObject),intent(in) :: plane
        type(frame_t),intent(out) :: fixed
        character(:),allocatable,intent(out) :: error
        type(mcp_coordinates) :: coordinates
        real(dp) :: point(3),normal(3)
        logical :: ok
        error='section_plane requires a finite point and a nonzero normal, each with three components.'
        if(.not.only_fields(plane,'|point|normal|frame|working_frame|unit|'))return
        if(.not.vector_arg(plane,'point',point))return
        if(.not.vector_arg(plane,'normal',normal))return
        call read_coordinates(plane,s%document%frames,s%document%model_unit,coordinates,error)
        if(len(error)>0)return
        point=coordinates%frame%point_to_world(model_length(point,s%document%model_unit,coordinates%unit))
        call fixed%from_normal(point,coordinates%frame%vector_to_world(normal),ok)
        if(.not.ok)error='Supply a finite section_plane point and nonzero normal.'
    end subroutine

    subroutine read_view_options(args,options,error)
        type(QJsonObject),intent(in) :: args
        type(view_options_t),intent(inout) :: options
        character(:),allocatable,intent(out) :: error
        type(QJsonObject) :: values
        type(qt_string),allocatable :: keys(:)
        integer :: i,j

        error='arguments.view_options: supply viewport settings by name.'
        if(args%valueType('view_options')/=QJsonValue_Object)return
        values=args%objectValue('view_options')
        keys=values%keys()
        do j=1,size(keys)
            associate(key=>keys(j)%s)
                i=findloc(view_fields%key,key,dim=1)
                error='Unknown viewport setting '//key//'.'
                if(i==0.or.len_trim(key)/=len(key))exit
                error='arguments.view_options.'//key//': '
                if(view_fields(i)%kind==color_field)then
                    error=error//'use #RRGGBB.'
                    if(view_fields(i)%lower<0)error=error//' Use auto for automatic contrast.'
                    if(values%valueType(key)/=QJsonValue_String)exit
                    if(.not.parse_view_color(values%stringValue(key),options%value(i)))exit
                else
                    error=error//'check the range for '//trim(view_fields(i)%label)//'.'
                    if(.not.number_arg(values,key,options%value(i)))exit
                end if
                if(.not.option_valid(i,options%value(i)))exit
                error=''
            end associate
        end do
        call values%delete()
    end subroutine read_view_options

    subroutine set_workspace(s,args,result,error)
        type(studio_t),intent(inout),target :: s
        type(QJsonObject),intent(in) :: args
        type(QJsonObject),intent(inout) :: result
        character(:),allocatable,intent(out) :: error
        type(workspace_toggle) :: panels(size(panel_names)), display(size(display_names)), domain(size(domain_names)), &
            basis(size(basis_names)), inspector(size(inspector_names))
        type(QTabWidget) :: tabs
        logical :: canvas, show_panels, geometry, meshes, customize
        type(view_options_t) :: appearance
        type(quality_settings_t) :: options
        integer :: i, tab, filter, axis, style, viewport, selection, pick, snap, parameter_tool,constraint
        integer :: plane
        real(dp) :: grid_step
        character(:),allocatable :: option

        error='Open a ForCAD Studio project before changing its workspace.'
        if(s%home_active.or.s%surface%isNull())return
        error='Supply workspace options for the ribbon, panels, canvas, Scene, display, selection, snap, or parameter tools.'
        if(.not.only_fields(args, '|tab|panels|canvas_only|scene_search|scene_filter|display|domain|basis|parameter_axis|inspector|'// &
            'view_options|spacing_px|tolerance_px|refinement_mib|samples_per_pixel|adaptive|auto_fps|target_fps|render_samples_per_pixel|'// &
            'display_style|viewport_tool|selection_tool|pick_mode|snap|grid_step|grid_plane|constraint|domain_tool|').or.args%isEmpty())return

        if(args%contains('view_options'))then
            appearance=s%options
            call read_view_options(args,appearance,error)
            if(len(error)>0)return
        end if
        style=workspace_choice(args,'display_style',display_styles)
        viewport=workspace_choice(args,'viewport_tool',viewport_tools)
        selection=workspace_choice(args,'selection_tool',selection_tools)
        pick=workspace_choice(args,'pick_mode',pick_modes)
        snap=workspace_choice(args,'snap',snap_modes)
        plane=workspace_choice(args,'grid_plane',grid_plane_names)
        error='arguments.grid_plane: use XY, XZ or YZ in the working frame.'
        if(plane<0)return
        grid_step=s%grid_spacing
        if(args%contains('grid_step'))then
            error='arguments.grid_step: enter a positive grid spacing in model units.'
            if(.not.number_arg(args,'grid_step',grid_step))return
            if(grid_step<=0.0_dp)return
        end if
        constraint=workspace_choice(args,'constraint',constraint_keys)
        parameter_tool=workspace_choice(args,'domain_tool',domain_tools)
        error='Choose display, viewport, selection, pick, snap and domain options from the values in the tool description.'
        if(min(style,viewport,selection,pick,snap,parameter_tool,constraint)<0)return
        customize=args%contains('spacing_px').or.args%contains('tolerance_px').or.args%contains('samples_per_pixel').or.args%contains('adaptive').or. &
            args%contains('refinement_mib').or.args%contains('render_samples_per_pixel').or.args%contains('auto_fps').or.args%contains('target_fps')
        if(customize)then
            options=s%viewport_quality
            error='arguments.refinement_mib: enter a nonnegative whole number of MiB or 0 for automatic sizing.'
            options%refinement_mib=bounded_integer(args,'refinement_mib',0,huge(1),fallback=options%refinement_mib)
            if(options%refinement_mib<0)return
            error='arguments.auto_fps: use true or false.'
            if(.not.optional_boolean(args,'auto_fps'))return
            if(args%contains('auto_fps'))options%auto_fps=args%boolValue('auto_fps')
            error='arguments.target_fps: enter a positive frame rate.'
            if(args%contains('target_fps'))then
                if(.not.number_arg(args,'target_fps',options%target_fps))return
                if(options%target_fps<=0)return
            end if
            error='arguments.spacing_px: enter a positive display spacing in pixels.'
            if(args%contains('spacing_px'))then
                if(.not.number_arg(args,'spacing_px',options%spacing))return
                if(options%spacing<=0)return
            end if
            error='arguments.tolerance_px: enter a positive display tolerance in pixels.'
            if(args%contains('tolerance_px'))then
                if(.not.number_arg(args,'tolerance_px',options%tolerance))return
                if(options%tolerance<=0)return
            end if
            error='arguments.adaptive: use true or false.'
            if(.not.optional_boolean(args,'adaptive'))return
            if(args%contains('adaptive'))options%adaptive=args%boolValue('adaptive')
            error='arguments.samples_per_pixel: choose 1, 2, 4, 8, 16, 32 or 64.'
            options%samples=bounded_integer(args,'samples_per_pixel',1,maxval(raster_sample_counts),fallback=options%samples)
            if(.not.options%valid())return
            error='arguments.render_samples_per_pixel: choose 1, 2, 4, 8, 16, 32 or 64.'
            options%render_samples=bounded_integer(args,'render_samples_per_pixel',1,maxval(raster_sample_counts),fallback=options%render_samples)
            if(.not.options%valid())return
        end if
        error='Use Select mode for box or lasso selection.'
        if(viewport==2.and.selection>1)return

        tab=0
        if(args%contains('tab'))then
            error='Unknown ribbon tab. Choose project, create, model, patch, multipatch, mesh, or view.'
            option=args%stringValue('tab')
            if(len(option)/=len_trim(option))return
            tab=findloc(tab_names,option,dim=1)
            if(tab==0)return
            error='The ribbon tabs are unavailable.'
            call s%workspace%findChild('studioRibbonTabs',tabs)
            if(tabs%isNull())return
        end if
        error='Canvas-only mode requires a Boolean value.'
        if(.not.optional_boolean(args,'canvas_only'))return
        if(args%contains('scene_search'))then
            error='Scene search requires a string.'
            if(args%valueType('scene_search')/=QJsonValue_String)return
        end if
        filter=0
        if(args%contains('scene_filter'))then
            error='Choose a Scene filter from all, geometry, multipatches, meshes, hidden, needs_update, curves, surfaces or volumes.'
            option=args%stringValue('scene_filter')
            if(len(option)/=len_trim(option))return
            filter=findloc(scene_filters,option,dim=1)
            if(filter==0)return
        end if
        axis=0
        if(args%contains('parameter_axis'))then
            error='Select a patch and choose an available parameter axis (U, V or W).'
            axis=axis_number(args%stringValue('parameter_axis'),axes)
            if(axis<1.or.axis>active_rank(s).or.s%selected_multipatch>0.or.s%selected_mesh>0)return
        end if
        call read_workspace_toggles(args,'panels',panel_names,panels,error)
        if(len(error)>0)return
        call read_workspace_toggles(args,'display',display_names,display,error)
        if(len(error)>0)return
        call read_workspace_toggles(args,'domain',domain_names,domain,error)
        if(len(error)>0)return
        call read_workspace_toggles(args,'basis',basis_names,basis,error)
        if(len(error)>0)return
        call read_workspace_toggles(args,'inspector',inspector_names,inspector,error)
        if(len(error)>0)return

        show_panels=any(panels%specified.and.panels%value)
        canvas=s%canvas_only.and..not.show_panels
        if(args%contains('canvas_only'))canvas=args%boolValue('canvas_only')
        error='Turn off Canvas only to open a workspace panel.'
        if(canvas.and.show_panels)return
        if(s%selected_multipatch>0)then
            error='Select a member patch to open or change its parameter space and basis plot.'
            if(any(panels(3:4)%specified.and.panels(3:4)%value).or.any(domain%specified).or.any(basis%specified))return
        end if
        if(parameter_tool>0)then
            error='Open Parameter Space for a single patch before changing its tools.'
            if(canvas.or.s%selected_multipatch>0.or.s%selected_mesh>0.or.s%selection%count()>1.or.active_rank(s)<1)return
            if(parameter_tool==4)then
                error='Choose an axis with an interior knot before activating the removal tool.'
                if(.not.has_interior_knots(s,merge(axis,s%knot_axis,axis>0)))return
            end if
        end if
        geometry=s%display%geometry
        meshes=s%display%meshes
        if(display(display_geometry)%specified)geometry=display(display_geometry)%value
        if(display(display_meshes)%specified)meshes=display(display_meshes)%value
        error='Show geometry before changing knot boundaries.'
        if(.not.geometry.and.needs_toggle(display(6),s%physical_knots))return
        if(display(display_mesh_picking)%specified.and.display(display_mesh_picking)%value)then
            error='Show a mesh before enabling cell picking.'
            if(.not.has_visible_meshes(s,meshes=meshes))return
            error='Mesh cell picking uses Select and Click mode.'
            if(viewport==2.or.selection>1)return
        end if
        if(needs_toggle(display(display_mesh_shading),s%mesh_shaded))then
            error='Show a current surface or volume mesh before changing its shading.'
            if(.not.has_visible_meshes(s,2,meshes))return
        end if

        if(canvas.neqv.s%canvas_only)call invoke_command(s,canvas_command)
        if(tab/=0)call tabs%setCurrentIndex(tab_ids(tab))
        do i=1,size(inspector)
            if(.not.needs_toggle(inspector(i),s%inspector%headers(i)%isChecked()))cycle
            call s%inspector%headers(i)%setChecked(inspector(i)%value)
            call update_inspector_section(s%inspector,i)
        end do
        if(args%contains('scene_search'))call s%widgets%project_browser%search%setText(args%stringValue('scene_search'))
        if(filter>0)then
            if(s%widgets%project_browser%filter_mode/=scene_filter_ids(filter))then
                call s%widgets%project_browser%filters(scene_filter_ids(filter)+1)%trigger()
            end if
        end if
        if(axis>0.and.axis/=s%knot_axis)call invoke_command(s,knots_u_command+axis-1)
        if(style>0.and.style/=s%viewport_style)call invoke_command(s,display_commands(style))
        if(needs_toggle(display(display_edges),s%geometry_edges))call invoke_command(s,geometry_edges_command)
        if(args%contains('view_options'))call set_view_options(s,appearance)
        if(customize)call set_viewport_quality(s,options)
        if(geometry.neqv.s%display%geometry)call invoke_command(s,geometry_display_command)
        if(meshes.neqv.s%display%meshes)call invoke_command(s,meshes_display_command)
        if(needs_toggle(display(display_render),s%display%render))call invoke_command(s,render_display_command)
        if(pick>0)then
            if(pick-1/=s%feature_pick_mode.or.s%mesh_pick.or.s%surface_tool/=1)call invoke_command(s,pick_commands(pick))
        end if
        if(viewport>0.and.viewport/=s%surface_tool)call invoke_command(s,viewport_commands(viewport))
        if(selection>0.and.viewport/=2)then
            if(selection-1/=s%area_selection_tool.or.s%surface_tool/=1)call invoke_command(s,selection_commands(selection))
        end if
        if(plane>0)call set_grid_plane(s,plane)
        if(grid_step/=s%grid_spacing)call set_workspace_grid_spacing(s,grid_step)
        if(constraint>0.and.constraint-1/=s%control_constraint)call invoke_command(s,control_drag_base+constraint-1)
        if(snap>0.and.snap/=current_snap_mode(s))call invoke_command(s,snap_commands(snap))
        if(needs_toggle(display(display_mesh_shading),s%mesh_shaded))call invoke_command(s,mesh_shaded_command)
        if(needs_toggle(display(display_mesh_picking),s%mesh_pick))call invoke_command(s,mesh_pick_command)
        if(parameter_tool>0.and.parameter_tool/=current_domain_tool(s))then
            if(parameter_tool==1)then
                call invoke_command(s,domain_probe_command)
            else
                if(.not.s%domain_edit_knots)call invoke_command(s,show_knots_command)
                call invoke_command(s,domain_select_command+parameter_tool-2)
            end if
        end if
        do i=1,viewport_layer_count
            if(needs_toggle(display(i),s%layers(i)))call invoke_command(s,viewport_layer_base+i-1)
        end do
        if(needs_toggle(display(6),s%physical_knots))call invoke_command(s,physical_knots_command)
        if(needs_toggle(display(7),s%world_grid))call invoke_command(s,world_grid_command)
        do i=1,size(domain)
            if(needs_toggle(domain(i),s%domain_layers(i)))call s%domain_overlays(i)%setChecked(domain(i)%value)
        end do
        if(needs_toggle(basis(1),s%basis_derivative)) then
          call invoke_command(s,merge(basis_derivative_command,basis_functions_command,basis(1)%value))
        end if
        if(needs_toggle(basis(2),s%basis_legend))call invoke_command(s,basis_legend_command)
        if(needs_toggle(basis(3),s%basis_probe_guide))call invoke_command(s,basis_probe_command)
        do i=1,size(panel_ids)
            if(.not.needs_toggle(panels(i),s%panels(panel_ids(i))%isVisible()))cycle
            call invoke_command(s,merge(toggle_inspector_command,toggle_panel_command_base+panel_ids(i),panel_ids(i)==8))
        end do
        if(needs_toggle(panels(size(panels)),studio_assistant_is_visible(s)))call invoke_command(s,toggle_assistant_command)
        call describe_workspace(s,result)
        error=''
    end subroutine set_workspace

    logical function has_interior_knots(s,axis) result(available)
        type(studio_t), intent(in) :: s
        integer, intent(in) :: axis

        available=.false.
        if(.not.allocated(s%live_scene%axes(axis)%knots))return
        associate(knots=>s%live_scene%axes(axis)%knots,bounds=>s%live_scene%bounds(:,axis))
            available=any(knots>bounds(1).and.knots<bounds(2))
        end associate
    end function has_interior_knots

    integer function workspace_choice(args,key,names) result(choice)
        type(QJsonObject), intent(in) :: args
        character(*), intent(in) :: key,names(:)
        character(:), allocatable :: value

        choice=0
        if(.not.args%contains(key))return
        choice=-1
        if(args%valueType(key)/=QJsonValue_String)return
        value=args%stringValue(key)
        if(len(value)/=len_trim(value))return
        choice=findloc(names,value,dim=1)
        if(choice==0)choice=-1
    end function workspace_choice

    integer function current_snap_mode(s) result(mode)
        type(studio_t), intent(in) :: s

        mode=merge(s%snap_target,1,s%snap_enabled)
    end function current_snap_mode

    integer function current_domain_tool(s) result(tool)
        type(studio_t), intent(in) :: s

        tool=1
        if(s%domain_edit_knots)tool=2+s%domain_knot_tool
    end function current_domain_tool

    subroutine read_workspace_toggles(args,group,names,toggles,error)
        type(QJsonObject),intent(in) :: args
        character(*),intent(in) :: group,names(:)
        type(workspace_toggle),intent(out) :: toggles(:)
        character(:),allocatable,intent(out) :: error
        type(QJsonObject) :: values
        type(qt_string),allocatable :: keys(:)
        integer :: i, index

        error=''
        if(.not.args%contains(group))return
        if(args%valueType(group)/=QJsonValue_Object)then
            error=group//' options require an object of Boolean values.'
            return
        end if
        values=args%objectValue(group)
        keys=values%keys()
        do i=1,size(keys)
            index=findloc(names,keys(i)%s,dim=1)
            if(index==0.or.len(keys(i)%s)/=len_trim(keys(i)%s))then
                error='Unknown '//group//' option '//keys(i)%s//'.'
                exit
            end if
            if(values%valueType(keys(i)%s)/=QJsonValue_Bool)then
                error=group//' option '//keys(i)%s//' requires a Boolean value.'
                exit
            end if
            toggles(index)=workspace_toggle(.true.,values%boolValue(keys(i)%s))
        end do
        call values%delete()
    end subroutine read_workspace_toggles

    logical function needs_toggle(toggle,current)
        type(workspace_toggle),intent(in) :: toggle
        logical,intent(in) :: current

        needs_toggle=toggle%specified.and.(toggle%value.neqv.current)
    end function needs_toggle

    subroutine describe_quality(s,result)
        use forcad_studio_viewport_scene, only: cad_pick_state
        type(studio_t),intent(in) :: s
        type(QJsonObject),intent(inout) :: result
        type(quality_settings_t) :: options

        type(QJsonObject) :: settings
        integer :: i

        settings=QJsonObject()
        do i=1,size(view_fields)
            if(view_fields(i)%kind==color_field)then
                call settings%insert(trim(view_fields(i)%key),view_hex(s%options%value(i)))
            else
                call settings%insert(trim(view_fields(i)%key),s%options%value(i))
            end if
        end do
        call result%insert('view_options',settings)
        call settings%delete()
        options=s%viewport_quality
        call result%insert('spacing_px',options%spacing)
        call result%insert('tolerance_px',options%tolerance)
        call result%insert('samples_per_pixel',options%samples)
        call result%insert('adaptive',options%adaptive)
        call result%insert('render_samples_per_pixel',options%render_samples)
        call result%insert('auto_fps',options%auto_fps)
        call result%insert('target_fps',options%target_fps)
        call result%insert('rendered_samples_per_pixel',s%frame_workload%samples)
        call result%insert('raster_step',s%frame_workload%pixel_step)
        call result%insert('refinement_mib',options%refinement_mib)
        call result%insert('refinement_point_limit',s%display_cache%view%point_limit)
        call result%insert('nurbs',s%options%nurbs())
        call result%insert('nurbs_state',trim(cad_pick_state(s)))
    end subroutine describe_quality

    subroutine describe_workspace(s,result)
        type(studio_t),intent(in) :: s
        type(QJsonObject),intent(inout) :: result
        type(QJsonObject) :: workspace
        type(QTabWidget) :: tabs
        integer :: i, tab, filter, axis

        workspace=QJsonObject()
        call s%workspace%findChild('studioRibbonTabs',tabs)
        if(.not.tabs%isNull())then
            tab=findloc(tab_ids,tabs%currentIndex(),dim=1)
            if(tab>0)call workspace%insert('tab',trim(tab_names(tab)))
        end if
        call workspace%insert('canvas_only',s%canvas_only)
        call describe_quality(s,workspace)
        call workspace%insert('display_style',trim(display_styles(s%viewport_style)))
        call workspace%insert('viewport_tool',trim(viewport_tools(s%surface_tool)))
        call workspace%insert('selection_tool',trim(selection_tools(s%area_selection_tool)))
        call workspace%insert('pick_mode',trim(pick_modes(s%feature_pick_mode)))
        call workspace%insert('snap',trim(snap_modes(current_snap_mode(s))))
        call workspace%insert('grid_plane',grid_plane_names(s%grid_plane))
        call workspace%insert('grid_step',s%grid_spacing)
        call workspace%insert('grid_unit',unit_name(s%document%model_unit))
        call workspace%insert('grid_frame',s%document%frames%name_at(s%document%frames%active))
        call workspace%insert('constraint',trim(constraint_keys(s%control_constraint+1)))
        call workspace%insert('domain_tool',trim(domain_tools(current_domain_tool(s))))
        call workspace%insert('knot_groups',s%domain_edit_knots.and.s%domain_knot_details.and.s%panels(5)%isVisible())
        call workspace%insert('scene_search',s%widgets%project_browser%search%text())
        filter=findloc(scene_filter_ids,s%widgets%project_browser%filter_mode,dim=1)
        if(filter>0)call workspace%insert('scene_filter',trim(scene_filters(filter)))
        axis=s%knot_axis
        if(axis>=1.and.axis<=active_rank(s).and.s%selected_multipatch==0.and.s%selected_mesh==0)then
            call workspace%insert('parameter_axis',axes(axis:axis))
        end if
        call insert_workspace_toggles(workspace,'panels',panel_names, &
            [(s%panels(panel_ids(i))%isVisible(),i=1,size(panel_ids)),studio_assistant_is_visible(s)])
        call insert_workspace_toggles(workspace,'inspector',inspector_names, &
            [(s%inspector%headers(i)%isChecked(),i=1,size(inspector_names))])
        call insert_workspace_toggles(workspace,'display',display_names, &
            [s%layers,s%physical_knots,s%world_grid,s%mesh_shaded,s%display%geometry,s%mesh_pick, &
             s%geometry_edges,s%display%meshes,s%display%render])
        call insert_workspace_toggles(workspace,'domain',domain_names,s%domain_layers)
        call insert_workspace_toggles(workspace,'basis',basis_names,[s%basis_derivative,s%basis_legend,s%basis_probe_guide])
        call result%insert('workspace',workspace)
        call workspace%delete()
    end subroutine describe_workspace

    subroutine insert_workspace_toggles(workspace,group,names,enabled)
        type(QJsonObject),intent(inout) :: workspace
        character(*),intent(in) :: group,names(:)
        logical,intent(in) :: enabled(:)
        type(QJsonObject) :: values
        integer :: i

        values=QJsonObject()
        do i=1,size(names)
            call values%insert(trim(names(i)),enabled(i))
        end do
        call workspace%insert(group,values)
        call values%delete()
    end subroutine insert_workspace_toggles

    subroutine describe_view(s,result)
        use forcad_render, only: frame_plan
        type(studio_t),intent(in) :: s
        type(QJsonObject),intent(inout) :: result
        type(QJsonObject) :: view
        type(QJsonArray) :: values
        type(camera_t) :: camera

        type(frame_t) :: section_frame
        type(frame_plan) :: motion
        logical :: relative
        real(dp) :: yaw,pitch,basis(3,3),offset
        integer :: preset,section
        logical :: perspective
        real(dp) :: sensor,focal,fov,eye(3),target(3),up(3)

        view=QJsonObject()
        call get_viewport_lens(s,perspective,sensor,focal,fov,eye,target,up)
        call view%insert('projection',trim(merge('perspective ','orthographic',perspective)))
        call view%insert('sensor_width_mm',sensor)
        call view%insert('focal_length_mm',focal)
        call view%insert('fov_degrees',fov/radians_per_degree)
        motion=output_motion(s,relative,up,target)
        call view%insert('frames',motion%frames)
        call view%insert('fps',motion%numerator)
        call view%insert('effective_fps',real(motion%numerator,dp)/motion%denominator)
        call view%insert('fps_denominator',motion%denominator)
        call view%insert('rotation_degrees',motion%rotation/radians_per_degree)
        call view%insert('include_endpoint',motion%include_endpoint)
        call view%insert('camera_relative',relative)
        call insert_numbers(view,'axis',motion%axis)
        call insert_numbers(view,'pivot',motion%pivot)
        call insert_numbers(view,'translation',motion%translation)
        call view%insert('trace_state',output_state(s))
        call view%insert('trace_filter',output_filter(s))
        call view%insert('applied_filter',output_filter(s,applied=.true.))
        associate(o=>s%output_settings)
            call view%insert('samples',o%samples)
            call view%insert('bounces',o%bounces)
            call view%insert('output_scale',o%scale)
            call view%insert('seed',o%seed)
            call view%insert('seconds',o%seconds)
            call view%insert('tolerance',o%tolerance)
            call view%insert('aperture',o%aperture)
            call view%insert('focus',o%focus)
            call view%insert('occlusion_radius',o%occlusion)
            call view%insert('area_budget',o%area_budget)
            call view%insert('pilot',o%pilot)
            call view%insert('stratified',o%stratified)
        end associate
        if(output_active(s))then
            associate(image=>s%display_cache%lights%output%image)
                call view%insert('samples_done',image%passes)
                call view%insert('unsupported_boundary',image%unsupported)
                call view%insert('unresolved_rays',real(image%unresolved,dp))
            end associate
        end if
        call insert_numbers(view,'eye',eye)
        call insert_numbers(view,'target',target)
        call insert_numbers(view,'up',up)
        call world_camera_angles(s,yaw,pitch)
        call view%insert('yaw_degrees',modulo(yaw/radians_per_degree,360.0_dp))
        call view%insert('pitch_degrees',pitch/radians_per_degree)
        call view%insert('reference',trim(merge('working','world  ',s%working_views)))
        call view%insert('reference_frame',s%document%frames%name_at(merge(s%document%frames%active,0,s%working_views)))
        call view%insert('grid_plane',grid_plane_names(s%grid_plane))
        call view%insert('grid_frame',s%document%frames%name_at(s%document%frames%active))
        preset=viewport_orientation(s)
        if(preset==0)then
            call view%insert('preset','free')
        else
            call view%insert('preset',trim(camera_keys(preset)))
        end if
        basis=camera_projection(s)
        call insert_numbers(view,'screen_right',basis(1,:))
        call insert_numbers(view,'screen_up',-basis(2,:))
        call insert_numbers(view,'toward_camera',basis(3,:))
        call view%insert('zoom',s%zoom)
        call describe_quality(s,view)
        call view%insert('geometry_edges',s%geometry_edges)
        call view%insert('display_style',trim(viewport_style_names(s%viewport_style)))
        call view%insert('pan_x',s%pan_x)
        call view%insert('pan_y',s%pan_y)
        call view%insert('width',s%surface%width())
        call view%insert('height',s%surface%height())
        call view%insert('canvas_only',s%canvas_only)
        call view%insert('geometry',s%display%geometry)
        call view%insert('meshes',s%display%meshes)
        call view%insert('render',s%display%render)
        call view%insert('mesh_view',trim(mesh_modes(s%mesh_view)))
        call view%insert('mesh_layer_axis',axes(s%mesh_layer_axis:s%mesh_layer_axis))
        call view%insert('mesh_layer_index',s%mesh_layer_index)
        call view%insert('mesh_section_axis',trim(section_axes(s%section%mode)))
        if(s%section%mode>0)then
            if(s%section%mode==section_fixed)then
                call view%insert('mesh_section_frame','World')
            else
                call view%insert('mesh_section_frame',s%document%frames%name_at(s%document%frames%active))
            end if
            call view%insert('mesh_section_keep_side',trim(merge('positive','negative',s%section%positive)))
            call mesh_section_position(s,section_frame,section,offset)
            if(section>0)then
                call insert_numbers(view,'mesh_section_point',section_frame%origin+offset*section_frame%axes(:,3))
                call insert_numbers(view,'mesh_section_normal',section_frame%axes(:,3))
                call view%insert('mesh_section_unit',unit_name(s%document%model_unit))
            end if
        end if
        if(s%section%exact)then
            call view%insert('mesh_section_offset',s%section%distance)
        else
            call view%insert('mesh_section_percent',nint(100.0_dp*s%section%fraction))
        end if
        values=QJsonArray()
        call values%appendDoubles(viewport_zoom_range(s))
        call view%insert('zoom_range',values)
        call values%delete()
        values=QJsonArray()
        call values%appendDoubles(workspace_view_bounds(s))
        call view%insert('bounds',values)
        call values%delete()
        if(prepare_camera(s,camera))then
            values=QJsonArray()
            call values%appendDoubles(camera%center)
            call view%insert('model_center',values)
            call values%delete()
            call view%insert('pixels_per_model_unit',camera%scale)
        end if
        call result%insert('camera',view)
        call view%delete()
    end subroutine describe_view

end module forcad_studio_mcp_view
