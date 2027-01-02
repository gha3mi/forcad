submodule(forcad_studio_ui) forcad_studio_ui_model_tools
    use forcad_studio_status_bar, only: progress_texture,progress_mesh,progress_updates
    use forcad_studio_view_options, only: opt_rotate,opt_scale
    use forcad_studio_mesh,only: mesh_rule_t,resolve_mesh_rule,set_mesh_expression,same_mesh_rule
    use forcad_core, only: frame_t => frame, cad_topology => topology
    use forcad_render, only: max_ray_depth, texture_mapping_t => texture_mapping, projection_uv, projection_uvw, &
        default_mapping
    use forcad_studio_textures, only: load_texture,texture_count,texture_dimensions,stage_texture_match, &
        verify_texture_match,backup_pending,compress_import
    use forcad_studio_construction, only: profile_dimension,selected_coordinate_frame
    use forcad_studio_viewport_deform, only: close_deformation_controls
    use forcad_studio_mesh_section, only: section_grid,section_fixed
    use forcad_studio_document, only: texture_placement_warning
    use forcad_studio_scene, only: scene_patch_appearance,commit_studio_texture,release_unused_textures,project_material_action
    use forcad_studio_workspace_select, only: selection_mesh_records
    use forcad_studio_property_stream, only: appearance_fields
    use forcad_studio_materials, only: field_resolution,material_channels,linked_channels,material_quantity,material_slots,material_parameter,material_id, &
        material_detail_edit,detail_values,set_detail_value,has_detail_edit
    use forcad_studio_boundary_ops, only: boundary_side_label
    use forcad_studio_edit_history, only: mesh_update_stamp
    use forcad_studio_viewport_camera, only: viewport_zoom_active
    use qt, only: Qt_NoButton, QThread_create, QTimer, QCheckBox, QShortcut, Qt_WidgetWithChildrenShortcut, QButtonGroup
    use forcad_studio_mesh_updates, only: mesh_update_batch,mesh_manual,mesh_automatic,mesh_deferred,mesh_update_revisions, &
        stale_mesh_ids,prepare_mesh_updates,run_mesh_updates,publish_mesh_updates
    use forcad_studio_commands, only: mesh_ribbon_tab,lighting_output_command,simulation_manual_command
    use forcad_studio_simulation_controls, only: simulation_context,sync_simulation_controls
    use forcad_studio_state, only: sync_tool_row,scene_mesh_drawn,scene_patch_drawn,scene_drawn_patch_count,texture_import_job
    use forcad_studio_icons,only: icon_mesh_coarser,icon_mesh_finer
    use fordebug, only: debug,debug_error
    use forcad_studio_diagnostics, only: show_studio_diagnostic
    use forcad_studio_signals,only: connect_notification
    use forcad_studio_mesh_ops, only: request_document_mesh_cells,resolve_document_mesh_cells,mesh_source_revisions, &
        document_mesh_job,mesh_target_fits_memory,missing_mesh_source,stale_mesh_source,require_mesh_joins, &
        prepare_document_mesh,sample_document_mesh,publish_document_mesh
    use forcad_studio_patch_groups, only: publish_constructed_assembly
    use forcad_studio_workspace_widgets, only: set_menu_heading

    implicit none(type, external)
    character(*),parameter :: volume_label='Volume UVW',patch_label='Patch local',shared_label='Shared #'
    character(15),parameter :: property_labels(size(linked_channels))=[character(15):: &
        'Opacity','Metallic','Roughness','Specular','Anisotropy','Clearcoat','Roughness scale','Metallic scale', &
        'Opacity scale','Emission scale','Height scale','Normal scale','Reflection','Transmission','IOR', &
        'Absorption','Tint red','Tint green','Tint blue','Tile U','Tile V','Offset U','Offset V','Rotation']
    integer,parameter :: numeric_properties=size(material_channels)-3
    integer,parameter :: boundary_property=numeric_properties+1,depth_property=numeric_properties+2
    character(9),parameter :: channel_labels(0:5)=[character(9)::'Off','Red','Green','Blue','Luminance','RGB']
    character(80),parameter :: projection_hints(projection_uv:projection_uvw)=[character(80):: &
        'Surface UV starts a new tile on each face.', &
        'Planar uses the XY plane of the selected frame.', &
        'Cylindrical wraps around Z and measures height along Z.', &
        'Spherical wraps around Z and spans the south and north poles.', &
        'Box uses the YZ, XZ or XY plane closest to the surface orientation.', &
        'Triplanar blends the YZ, XZ and XY projections using the surface normal.', &
        'UVW uses normalized volume coordinates. Edit the expression on the Field page.']
    character(len=6),parameter :: transform_captions(3)=[character(len=6)::'Move','Rotate','Scale']
contains
    module procedure sync_interface_display
        integer :: id,selected,hover
        logical :: active
        selected=s%join_view%selected
        hover=s%join_view%hover
        id=s%selected_multipatch
        active=enabled.and.id>0.and.id<=count_multipatches(s%document%multipatches)
        associate(view=>s%join_view,tools=>s%widgets%ribbon)
            call tools%patch_colors_action%setEnabled(active)
            call tools%interface_guides_action%setEnabled(active)
            call tools%interface_issues_action%setEnabled(active)
            call tools%patch_colors_action%setChecked(active.and.view%colors)
            call tools%interface_guides_action%setChecked(active.and.view%mode==show_continuity)
            call tools%interface_issues_action%setChecked(active.and.view%mode==show_issues)
            if(active.and.(view%colors.or.view%mode/=0))then
                associate(group=>s%document%multipatches%groups(id))
                    call prepare_interfaces(view,id,document_undo_stamp(s%document),s%document%document_revision, &
                        group%definition,group%validation,s%document%patches)
                end associate
            else
                view%group=0
                view%selected=0
                view%hover=0
            end if
        end associate
        if(selected/=s%join_view%selected)call sync_tool_row(s)
        if(hover/=0.and.s%join_view%hover==0)call s%status%setActivity('')
    end procedure

    module procedure update_assembly_ribbon
        integer::i
        logical::can_connect,can_refine

        can_connect=any(eligible_assembly_ranks(s))
        call s%widgets%ribbon%assembly_connect_action%setEnabled(can_connect)
        can_refine=.false.
        if(has_group)can_refine=allocated(s%document%multipatches%groups(s%selected_multipatch)%native)
        call sync_interface_display(s,has_group.and.s%display%geometry)
        do i=1,size(s%widgets%ribbon%assembly_refine_actions)
            call s%widgets%ribbon%assembly_refine_actions(i)%setEnabled(can_refine)
        end do
        do i=1,size(s%widgets%multipatch_actions)
            call s%widgets%multipatch_actions(i)%setEnabled(has_group)
        end do
        if(can_connect)then
            call set_status_hint(s%widgets%ribbon%assembly_connect_action,studio_tooltip('New multipatch', &
                'Group patches of one type and define interfaces where their boundaries meet.','Ctrl+Shift+M'))
        else
            call set_status_hint(s%widgets%ribbon%assembly_connect_action,studio_tooltip('New multipatch', &
                'The project needs at least two patches of the same type.'))
        end if
    end procedure update_assembly_ribbon

    function eligible_assembly_ranks(s) result(eligible)
        type(studio_t), intent(in) :: s
        logical :: eligible(3)
        integer :: rank,i

        do rank=1,3
            eligible(rank)=count([(document_patch(s,rank,i),i=1,s%document%patches%patch_count(rank))])>=2
        end do
    end function eligible_assembly_ranks

    function initial_assembly_members(s,rank) result(members)
        type(studio_t), intent(in) :: s
        integer, intent(in) :: rank
        integer, allocatable :: members(:)
        logical :: selected(s%document%patches%patch_count(rank))
        type(selection_target_t) :: target
        integer :: i

        selected=.false.
        if(s%selection%is_set())then
            do i=1,s%selection%count()
                target=s%selection%at(i)
                if(target%category/=selection_patch.or.target%rank/=rank)cycle
                if(document_patch(s,rank,target%id))selected(target%id)=.true.
            end do
        else
            target=primary_workspace_target(s)
            if(target%category==selection_patch.and.target%rank==rank)then
                if(document_patch(s,rank,target%id))selected(target%id)=.true.
            end if
        end if
        members=pack([(i,i=1,size(selected))],selected)
    end function initial_assembly_members

    module procedure update_mesh_ribbon
        integer :: id
        integer, allocatable :: mesh_ids(:)
        type(mesh_source_t) :: source
        character(:),allocatable :: detail,build_caption,pick_hint,visibility_hint
        logical :: available,current,shown,can_pick,one_selected

        call sync_mesh_updates(s)
        source=mesh_source_selection(s)
        id=source%mesh_id
        one_selected=.true.
        if(s%selection%is_set())one_selected=s%selection%count()==1
        available=one_selected.and.mesh_source_available(s,source)
        current=one_selected.and.s%document%mesh_valid(id)
        mesh_ids=selection_mesh_records(s)
        shown=.false.
        visibility_hint='Select a mesh, cell, or its source geometry.'
        if(size(mesh_ids)>0)then
            shown=all(s%document%meshes(mesh_ids)%visible)
            visibility_hint='Show the meshes of the selection.'
            if(shown)visibility_hint='Hide the meshes of the selection.'
        end if
        can_pick=has_visible_meshes(s)
        call s%widgets%ribbon%mesh_generate_action%setEnabled(available)
        if(id>0)then
            build_caption='Remesh'
            detail='Edit the sizing to update the mesh automatically.'
        else
            build_caption='Generate mesh'
            detail='Generate a structured mesh and adjust the sizing live.'
        end if
        if(.not.available)detail='Select one patch, valid multipatch, or mesh with an available source.'
        call s%widgets%ribbon%mesh_generate_action%setIconText(build_caption)
        call s%widgets%ribbon%mesh_generate_action%setText(build_caption)
        call set_status_hint(s%widgets%ribbon%mesh_generate_action,studio_tooltip(build_caption,detail))
        call set_status_hint(s%widgets%ribbon%mesh_edges_action,studio_tooltip('Selected meshes',visibility_hint))
        call s%widgets%ribbon%mesh_edges_action%setEnabled(size(mesh_ids)>0)
        call s%widgets%ribbon%mesh_edges_action%setChecked(shown)
        call s%widgets%ribbon%mesh_export_action%setEnabled(current)
        call s%widgets%ribbon%mesh_pick_action%setEnabled(can_pick)
        pick_hint='Show a mesh to enable cell picking.'
        if(can_pick)pick_hint='Click a visible cell to inspect it in the viewport.'
        if(s%mesh_pick)pick_hint='Click a cell to inspect it. Turn off Pick cells to select whole objects.'
        call set_status_hint(s%widgets%ribbon%mesh_pick_action,studio_tooltip('Pick cells',pick_hint))
        call sync_selection_filter(s)
        if(.not.s%widgets%viewport_switch(1)%isNull())then
            call s%widgets%viewport_switch(1)%setChecked(s%display%geometry)
            call s%widgets%viewport_switch(2)%setChecked(s%display%meshes)
            call s%widgets%viewport_switch(3)%setChecked(s%display%render)
        end if
        call s%widgets%ribbon%mesh_shaded_action%setEnabled(has_visible_meshes(s,2))
        call s%widgets%ribbon%mesh_shaded_action%setChecked(s%mesh_shaded)
        call s%widgets%ribbon%physical_knot_action%setEnabled(s%display%geometry)
        call s%widgets%ribbon%physical_knot_action%setChecked(s%physical_knots)
        call sync_volume_mesh_controls(s)
        if(s%mesh_tool%active)call update_mesh_handle_patch(s)
    end procedure update_mesh_ribbon

    subroutine update_mesh_handle_patch(s)
        type(studio_t),intent(inout) :: s
        integer :: id
        associate(t=>s%mesh_tool)
            t%handle_patch=0
            if(.not.t%active.or..not.allocated(t%source%members))return
            if(size(t%source%members)==0)return
            id=t%source%members(1)
            if(t%member_index>0)id=t%source%members(t%member_index)
            if(scene_patch_drawn(s,t%source%kind,id))then
                t%handle_patch=id
            else if(scene_mesh_drawn(s,t%source%mesh_id))then
                t%handle_patch=id
            end if
        end associate
    end subroutine

    logical function mesh_preview_current(s,source,recorded) result(current)
        type(studio_t), intent(in) :: s
        type(mesh_source_t), intent(in) :: source
        integer(int64), intent(in) :: recorded(:)
        integer(int64), allocatable :: revisions(:)

        current=.false.
        if(.not.mesh_source_available(s,source))return
        revisions=mesh_source_revisions(s%document,source)
        if(size(revisions)/=size(recorded))return
        current=all(revisions==recorded)
    end function mesh_preview_current

    logical function mesh_source_available(s,source) result(available)
        type(studio_t), intent(in) :: s
        type(mesh_source_t), intent(in) :: source

        available=.false.
        if(source%kind<1.or.source%kind>3.or..not.allocated(source%members))return
        if(size(source%members)==0)return
        if(source%assembly_id>0)then
            if(source%assembly_id>count_multipatches(s%document%multipatches))return
            available=allocated(s%document%multipatches%groups(source%assembly_id)%native)
        else
            available=.true.
        end if
    end function mesh_source_available

    function mesh_sizing(s,source) result(settings)
        type(studio_t), intent(in) :: s
        type(mesh_source_t), intent(in) :: source
        type(mesh_sizing_t) :: settings
        integer :: rank,part,i,limit,uniform(3)
        character(:),allocatable :: error

        rank=source%kind
        if(rank<1.or.rank>3.or.size(source%members)==0)then
            allocate(settings%cells(0,0))
            return
        end if
        settings%rank=rank
        settings%assembly_id=source%assembly_id
        settings%document_revision=s%document%document_revision
        settings%members=source%members
        settings%synchronize=source%match_counts(s%document,.false.)
        limit=max(1,cad_topology%axis_cell_limit(rank,size(source%members)))
        settings%cells=spread(min(s%widgets%mesh_divisions(:rank,rank),limit),2,size(source%members))
        if(source%mesh_id==0)return
        associate(mesh=>s%document%meshes(source%mesh_id))
            settings%conforming=allocated(mesh%connected_cells)
            settings%per_patch=mesh%per_patch_sizing
            settings%target_size=real(mesh%target_size,dp)
            settings%synchronize=mesh%synchronize
            if(.not.allocated(mesh%parts))return
            do i=1,size(source%members)
                part=0
                if(i<=size(mesh%parts))then
                    if(mesh%parts(i)%variant==source%members(i))part=i
                end if
                if(part==0)part=findloc(mesh%parts%variant,source%members(i),dim=1)
                if(part==0)cycle
                settings%cells(:,i)=mesh%parts(part)%samples(:rank)-1
                if(allocated(mesh%requested))settings%cells(:,i)=mesh%requested(:,part)
            end do
            if(allocated(mesh%rule))then
                settings%rule=mesh%rule
                call resolve_mesh_rule(settings%rule,s%document%patches%design,s%document%model_unit, &
                    mesh%target_size>0,uniform(:rank),settings%target_size,error)
                if(len(error)==0.and.mesh%target_size<=0)settings%cells=spread(uniform(:rank),2,size(source%members))
            end if
        end associate
        settings%per_patch=settings%per_patch.or.any(settings%cells/=spread(settings%cells(:,1),2,size(source%members)))
    end function mesh_sizing

    subroutine sync_volume_mesh_controls(s)
        type(studio_t),intent(inout)::s
        integer::extent

        extent=volume_mesh_extent(s,s%mesh_layer_axis)
        s%widgets%syncing_volume_mesh_controls=.true.
        call s%widgets%ribbon%volume_mesh_controls%setEnabled(extent>0)
        call s%widgets%ribbon%volume_mesh_modes(s%mesh_view+1)%setChecked(.true.)
        call sync_canvas_mesh_controls(s,extent)
        s%widgets%syncing_volume_mesh_controls=.false.
    end subroutine sync_volume_mesh_controls

    subroutine sync_canvas_mesh_controls(s,extent)
        type(studio_t), intent(inout) :: s
        integer, intent(in) :: extent
        integer :: layer,offset,unit

        associate(hud=>s%widgets%canvas_mesh)
            if(hud%panel%isNull())return
            call hud%panel%setEnabled(extent>0.or.s%section%mode/=0)
            layer=max(1,min(s%mesh_layer_index,extent))
            offset=nint(100.0_dp*s%section%fraction)
            call hud%layer_controls%setVisible(extent>0.and.s%mesh_view==mesh_layer)
            call hud%layer_axis%setCurrentIndex(s%mesh_layer_axis-1)
            call hud%layer_number%setRange(1,max(1,extent))
            call hud%layer_number%setValue(layer)
            call hud%layer_index%setRange(1,max(1,extent))
            call hud%layer_index%setValue(layer)
            call hud%layer_count%setText('/ '//integer_text(extent))
            if(s%section%mode==section_fixed)then
                if(hud%section_axis%count()==section_fixed+1)call hud%section_axis%addItem('Fixed plane')
                call hud%section_axis%setCurrentIndex(section_fixed+1)
            else
                call hud%section_axis%setCurrentIndex(s%section%mode)
                if(hud%section_axis%count()>section_fixed+1)call hud%section_axis%removeItem(section_fixed+1)
            end if
            call hud%section_flip%setChecked(s%section%positive)
            call hud%section_position%setVisible(s%section%mode>0)
            call hud%section_offset%setValue(offset)
            unit=active_length_unit(s)
            call hud%section_unit%setText(trim(unit_symbol(unit)))
            call hud%section_unit%setVisible(unit_symbol(unit)/='')
            if(s%section%exact)then
                call hud%section_value%setText('Exact')
                call hud%section_distance%setText(number_text(display_length(s%section%distance,s%document%model_unit,unit)))
            else
                call hud%section_value%setText(integer_text(offset)//'%')
                call hud%section_distance%setText('')
            end if
        end associate
    end subroutine sync_canvas_mesh_controls

    integer function volume_mesh_extent(s,axis) result(extent)
        type(studio_t),intent(in)::s
        integer,intent(in)::axis
        integer::id,part

        extent=0
        do id=1,s%document%mesh_count()
            if(s%document%meshes(id)%kind/=3.or..not.scene_mesh_drawn(s,id))cycle
            associate(mesh=>s%document%meshes(id))
                do part=1,size(mesh%parts)
                    extent=max(extent,mesh%parts(part)%samples(axis)-1)
                end do
            end associate
        end do
    end function volume_mesh_extent

    module procedure volume_mesh_style_changed

        select type(s=>data)
        type is(studio_t)
            if(s%widgets%syncing_volume_mesh_controls.or.index<mesh_exterior.or.index>mesh_layer)return
            if(index==s%mesh_view)return
            s%mesh_view=index
            call refresh_volume_mesh_view(s)
        end select
    end procedure volume_mesh_style_changed

    module procedure volume_mesh_axis_changed

        select type(s=>data)
        type is(studio_t)
            if(s%widgets%syncing_volume_mesh_controls.or.index<0.or.index>2)return
            s%mesh_layer_axis=index+1
            s%mesh_layer_index=min(s%mesh_layer_index,max(1,volume_mesh_extent(s,index+1)))
            call refresh_volume_mesh_view(s)
        end select
    end procedure volume_mesh_axis_changed

    module procedure volume_mesh_layer_changed

        select type(s=>data)
        type is(studio_t)
            if(s%widgets%syncing_volume_mesh_controls.or.index<1)return
            s%mesh_layer_index=index
            call refresh_volume_mesh_view(s)
        end select
    end procedure volume_mesh_layer_changed

    module procedure mesh_section_axis_changed
        real(dp),allocatable :: distance
        type(frame_t),allocatable :: fixed
        character(:), allocatable :: error
        integer :: mode

        select type(s=>data)
        type is(studio_t)
            if(s%widgets%syncing_volume_mesh_controls)return
            mode=index
            if(index>section_fixed)return
            if(index==section_fixed)then
                allocate(fixed)
                call selected_mesh_section_frame(s,fixed,error)
                if(len(error)>0)then
                    call sync_volume_mesh_controls(s)
                    call s%status%showMessage(error,3500,warning=.true.)
                    return
                end if
                mode=section_fixed
                distance=0.0_dp
            else if(index>0.and.s%section%exact)then
                distance=s%section%distance
            end if
            call set_workspace_mesh_section(s,mode,nint(100*s%section%fraction),error,distance,fixed)
            if(len(error)>0)then
                call sync_volume_mesh_controls(s)
                call s%status%showMessage(error,3500,warning=.true.)
            end if
        end select
    end procedure mesh_section_axis_changed

    module procedure selected_mesh_section_frame
        type(selection_target_t) :: target
        logical :: ok
        error='Select one planar surface or volume face for the cut.'
        if(s%selection%count()/=1)return
        target=primary_workspace_target(s)
        if(profile_dimension(target)/=2)return
        call selected_coordinate_frame([target],frame,ok,s%document%patches)
        if(ok)error=''
    end procedure

    module procedure mesh_section_flip_clicked
        character(:),allocatable :: error
        real(dp),allocatable :: distance
        select type(s=>data)
        type is(studio_t)
            if(s%section%exact)distance=s%section%distance
            call set_workspace_mesh_section(s,s%section%mode,nint(100*s%section%fraction),error,distance,positive=.not.s%section%positive)
            if(len(error)>0)then
                call sync_volume_mesh_controls(s)
                call s%status%showMessage(error,3500,warning=.true.)
            end if
        end select
    end procedure

    module procedure mesh_section_offset_changed
        character(:), allocatable :: error

        select type(s=>data)
        type is(studio_t)
            if(s%widgets%syncing_volume_mesh_controls)return
            call set_workspace_mesh_section(s,s%section%mode,index,error)
        end select
    end procedure mesh_section_offset_changed

    module procedure mesh_section_distance_entered
        real(dp) :: value
        character(:),allocatable :: error

        select type(s=>data)
        type is(studio_t)
            if(.not.parse_parameter_number(s%widgets%interval_validator,s%widgets%canvas_mesh%section_distance%text(),value))then
                call s%status%showMessage('Enter a finite cut offset in display units.',3500,warning=.true.)
                return
            end if
            value=model_length(value,s%document%model_unit,active_length_unit(s))
            call set_workspace_mesh_section(s,s%section%mode,nint(100*s%section%fraction),error,value)
            if(len(error)>0)call s%status%showMessage(error,3500,warning=.true.)
        end select
    end procedure mesh_section_distance_entered

    module procedure set_workspace_mesh_section
        call apply_section(s,axis,percent,error,distance,fixed_frame,positive)
        if(len(error)==0)call refresh_volume_mesh_view(s,preserve_cell=.true.)
    end procedure set_workspace_mesh_section

    subroutine apply_section(s,axis,percent,error,distance,fixed_frame,positive)
        use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
        use forcad_core, only: frame_t => frame
        type(studio_t), intent(inout) :: s
        integer, intent(in) :: axis,percent
        character(:),allocatable,intent(out) :: error
        real(dp),optional,intent(in) :: distance
        type(frame_t),optional,intent(in) :: fixed_frame
        logical,optional,intent(in) :: positive

        error='Show a current volume mesh before changing its section.'
        if(axis/=0.and..not.has_visible_meshes(s,3))return
        error='Choose a section plane and a percentage from 0 to 100.'
        if(axis<0.or.axis>section_fixed.or.percent<0.or.percent>100)return
        error='Choose From face or supply a point and normal to define the fixed plane.'
        if(present(fixed_frame))then
            if(axis/=section_fixed.or..not.fixed_frame%is_valid())return
        else if(axis==section_fixed.and.s%section%mode/=section_fixed)then
            return
        end if
        if(present(distance))then
            error='An exact cut needs an active plane and a finite offset.'
            if(axis==0.or..not.ieee_is_finite(distance))return
            s%section%distance=distance
        end if
        if(present(fixed_frame))s%section%fixed=fixed_frame
        if(present(positive))s%section%positive=positive
        if(axis==0)s%section%positive=.false.
        s%section%exact=present(distance)
        s%section%mode=axis
        s%section%fraction=real(percent,dp)/100.0_dp
        error=''
    end subroutine apply_section

    module procedure set_workspace_mesh_view
        integer :: direction,extent,index

        error='Choose the exterior, lattice, or layer volume mesh view.'
        if(mode<mesh_exterior.or.mode>mesh_layer)return
        direction=s%mesh_layer_axis
        if(present(axis))direction=axis
        error='Choose a valid volume mesh direction U, V, or W.'
        if(direction<1.or.direction>3)return
        extent=volume_mesh_extent(s,direction)
        error='Show a current volume mesh before changing its presentation.'
        if(extent<1)return
        index=min(s%mesh_layer_index,extent)
        if(present(layer))then
            error='Choose a volume mesh layer between 1 and '//integer_text(extent)//'.'
            if(layer<1.or.layer>extent)return
            index=layer
        end if
        ! All presentation checks must succeed before changing either part of a combined request.
        if(present(section))then
            error='Choose a section position.'
            if(.not.present(percent))return
            call apply_section(s,section,percent,error,distance,fixed_frame,positive)
            if(len(error)>0)return
        end if
        s%mesh_view=mode
        s%mesh_layer_axis=direction
        s%mesh_layer_index=index
        call refresh_volume_mesh_view(s)
        error=''
    end procedure set_workspace_mesh_view

    subroutine refresh_volume_mesh_view(s,preserve_cell)
        type(studio_t),intent(inout)::s
        logical,intent(in),optional :: preserve_cell
        character(:),allocatable::description
        integer::axis
        logical :: clear_cell
        character(*),parameter :: world_axes='XYZ'

        clear_cell=.true.
        if(present(preserve_cell))clear_cell=.not.preserve_cell
        if(clear_cell.and.s%selected_mesh>0)then
            if(s%document%meshes(s%selected_mesh)%kind==3)s%mesh_cell=0
        end if
        if(clear_cell)then
            call update_mesh_ribbon(s)
        else
            call sync_volume_mesh_controls(s)
        end if
        description=trim(mesh_presentation_names(s%mesh_view))
        if(s%mesh_view==mesh_layer)then
            axis=s%mesh_layer_axis
            description=parameter_directions(axis:axis)//' layer '//integer_text(s%widgets%canvas_mesh%layer_number%value())
        end if
        axis=s%section%mode
        if(axis>0)then
            select case(axis)
            case(1:3)
                description=description//' · Cut '//world_axes(axis:axis)//' · '//s%document%frames%name_at(s%document%frames%active)
            case(section_grid)
                description=description//' · Grid plane'
            case default
                description=description//' · Fixed plane'
            end select
            if(s%section%exact)then
                description=description//' · '//number_text(display_length(s%section%distance,s%document%model_unit,active_length_unit(s)))//' '//unit_symbol(active_length_unit(s))
            else
                description=description//' · '//integer_text(nint(100.0_dp*s%section%fraction))//'%'
            end if
        end if
        call s%status%showMessage('Volume mesh · '//description,3500)
        call s%surface%update()
    end subroutine refresh_volume_mesh_view

    module procedure has_visible_meshes
        integer::id,rank
        shown=.false.
        rank=1
        if(present(minimum_rank))rank=minimum_rank
        do id=1,s%document%mesh_count()
            if(s%document%meshes(id)%kind<rank)cycle
            if(.not.scene_mesh_drawn(s,id,meshes))cycle
            shown=.true.
            return
        end do
    end procedure has_visible_meshes

    function grid_spacing_text(s) result(spacing)
        type(studio_t),intent(in) :: s
        character(:),allocatable :: spacing
        integer :: unit

        unit=active_length_unit(s)
        spacing=number_text(display_length(s%grid_spacing,s%document%model_unit,unit))
        if(unit/=unitless)spacing=spacing//' '//trim(unit_symbol(unit))
    end function grid_spacing_text

    module procedure sync_snap_controls
        integer::active,i
        character(:),allocatable :: frame,spacing,hint

        active=1
        if(s%snap_enabled)active=s%snap_target
        frame=s%document%frames%name_at(s%document%frames%active)
        call set_menu_heading(s%widgets%viewport_control_heading,s%widgets%viewport_snap,'Control drag · '//frame)
        do i=0,4
            call s%widgets%control_drag_actions(i)%setChecked(i==s%control_constraint)
        end do
        spacing=grid_spacing_text(s)
        call s%widgets%grid_step_action%setText('Grid spacing ('//spacing//')')
        do i=1,size(s%widgets%snap_mode_actions)
            call s%widgets%snap_mode_actions(i)%setChecked(i==active)
        end do
        call s%widgets%viewport_snap_action%setChecked(s%snap_enabled)
        if(s%snap_enabled)then
            hint='Snap on · '//s%widgets%snap_mode_actions(active)%text()
            if(active==grid_snap)hint=hint//' · '//spacing
            hint=hint//' · Click to turn off'
        else
            hint='Snap off · Click to turn on · Hold Shift to snap temporarily'
        end if
        if(s%control_constraint/=0)hint=hint//' · Drag '//trim(control_drag_names(s%control_constraint))//' · '//frame
        call set_status_hint(s%widgets%viewport_snap,hint)
        call s%widgets%viewport_snap%setAccessibleName(hint)
    end procedure sync_snap_controls

    function transform_input_unit(s) result(unit)
        type(studio_t),intent(in) :: s
        character(:),allocatable :: unit
        select case(s%transform_mode)
        case(2); unit='Degrees'
        case(3); unit='Scale factor'
        case default; unit=project_unit_status(s)
        end select
    end function

    module procedure sync_transform_controls
        integer::i
        logical::visible
        character(:),allocatable :: caption

        visible=s%transform_mode>0.and.transform_gizmo_available(s,numeric=.true.)
        if(visible)then
            caption=trim(transform_captions(s%transform_mode))
            if(s%transform_mode==1)caption=length_caption(caption,active_length_unit(s))
            if(s%transform_mode==2)caption=caption//' (°)'
            caption=caption//' · '//s%document%frames%name_at(s%document%frames%active)
            call s%widgets%transform_caption%setAccessibleName(caption)
            call set_status_hint(s%widgets%transform_caption,caption)
        end if
        s%transform_visible=visible
        call sync_tool_row(s)
        if(visible)call resize_tool_labels(s)
        call s%widgets%transform_pivot%setVisible(s%transform_mode>1)
        call s%widgets%transform_pivot_row%setVisible(s%transform_mode>1.and.s%transform_pivot_mode==2)
        do i=1,3
            call s%widgets%ribbon%transform_tools(i)%setChecked(visible.and.s%transform_mode==i)
        end do
    end procedure sync_transform_controls

    module procedure reset_transform_values
        integer::i
        real(dp)::steps(3)
        character(:),allocatable :: caption

        if(s%transform_mode<1.or.s%transform_mode>3)return
        steps=[display_length(s%grid_spacing,s%document%model_unit,active_length_unit(s)), &
            s%options%value(opt_rotate),s%options%value(opt_scale)]
        caption=transform_input_unit(s)
        call sync_transform_controls(s)
        s%updating_transform_pivot=.true.
        call s%widgets%transform_pivot%setCurrentIndex(s%transform_pivot_mode)
        do i=1,3
            call s%widgets%transform_pivot_inputs(i)%setValue(display_length(s%transform_custom_pivot(i), &
                s%document%model_unit,active_length_unit(s)))
        end do
        if(s%transform_drag%numeric)call cancel_transform_drag(s)
        do i=1,3
            call s%widgets%transform_inputs(i)%setRange(-huge(1.0_dp),huge(1.0_dp))
            call s%widgets%transform_inputs(i)%setSingleStep(steps(s%transform_mode))
            call s%widgets%transform_inputs(i)%setValue(merge(1.0_dp,0.0_dp,s%transform_mode==3))
            call set_status_hint(s%widgets%transform_inputs(i),caption)
        end do
        s%updating_transform_pivot=.false.
    end procedure reset_transform_values

    module procedure activate_transform
        real(dp)::bounds(4),x,y,center(2)

        if(s%transform_mode==mode)then
            call on_transform_exit(s)
            return
        end if
        if(.not.transform_gizmo_available(s,numeric=.true.))then
            call on_transform_exit(s)
            return
        end if
        if(s%mesh_tool%active)call close_mesh_sizing(s)
        call close_deformation_controls(s)
        call cancel_area_drag(s)
        s%area_selection_tool=area_click
        s%surface_tool=1
        s%mesh_pick=.false.
        s%transform_mode=mode
        call reset_transform_values(s)
        call sync_selection_filter(s)
        call s%surface%setFocus()
        if(.not.transform_gizmo_available(s))then
            call s%widgets%transform_inputs(1)%setFocus()
            call s%status%showMessage('Enter exact values. Show the geometry to use the handles.',4000)
            return
        end if
        call live_viewport_point(s,transform_gizmo_pivot(s),x,y)
        bounds=workspace_view_bounds(s)
        if(.not.workspace_view_hit(s,x,y).or.x<bounds(1)+55.0_dp.or.x>bounds(3)-55.0_dp.or. &
            y<bounds(2)+230.0_dp.or.y>bounds(4)-55.0_dp)then
            if(min(x,y)<0.0_dp)then
                call fit_around_panels(s)
            else
                center=0.5_dp*(bounds(:2)+bounds(3:))
                center(2)=max(center(2),bounds(2)+min(234.0_dp,0.77_dp*(bounds(4)-bounds(2))))
                s%pan_x=s%pan_x+center(1)-x
                s%pan_y=s%pan_y+center(2)-y
            end if
        end if
        call s%surface%update()
        call s%status%showMessage(trim(transform_captions(mode))//' · Drag a handle or enter exact values',4000)
    end procedure activate_transform

    module procedure on_transform_exit

        call cancel_transform_drag(s)
        s%transform_mode=0
        call sync_transform_controls(s)
        call sync_selection_filter(s)
        call s%surface%setFocus()
        call s%surface%update()
    end procedure on_transform_exit

    module procedure apply_transform_values
        use forcad_studio_viewport_transform,only: transform_drag_matches,update_numeric_transform
        type(transform_t) :: transform

        if(s%transform_mode==0.or.s%transform_drag%axis>0)return
        if(.not.s%transform_drag%numeric)call update_numeric_transform(s)
        if(.not.transform_drag_matches(s))return
        associate(d=>s%transform_drag)
            transform=transform_t(d%linear,d%offset,d%pivot)
        end associate
        call cancel_transform_drag(s)
        call apply_geometry_transform(s,transform,fit_after=.false.)
    end procedure apply_transform_values

    module procedure on_transform_drag
        type(transform_t)::transform

        transform=transform_t(linear,offset,pivot)
        call apply_geometry_transform(s,transform,fit_after=.false.)
    end procedure on_transform_drag

    module procedure on_assistant_geometry_changed

        if(kind==s%entity_kind.and.variant==s%document%patches%active_id(kind))then
            s%live_scene%valid=.false.
            call refresh_inspector(s)
            call refresh_knot_table(s)
            call repaint_all(s)
        else
            call refresh_studio_scene(s%document%scene,catalog=s%document%patches)
            call sync_project_meshes(s)
            call sync_patch_visibility_button(s)
            call refresh_multipatch_card(s)
            call refresh_shared_controls(s)
            call refresh_edit_actions(s)
            if(s%selected_multipatch>0)call on_control_selection(s)
            call sync_project_title(s)
            call s%surface%update()
        end if
    end procedure on_assistant_geometry_changed

    module procedure on_assistant_model_created
        type(QTabWidget) :: tabs

        call cancel_transform_drag(s)
        s%transform_mode=0
        s%mesh_pick=.false.
        if(mesh_id>0)then
            call rebuild_project_tree(s)
            s%display%meshes=.true.
            call select_project_mesh(s,mesh_id)
            call s%workspace%findChild('studioRibbonTabs',tabs)
            call tabs%setCurrentIndex(mesh_ribbon_tab)
        else if(group>0)then
            call show_scene_multipatch(s,group)
        else
            call rebuild_project_tree(s)
            if(present(source_patch))call copy_studio_material(s%document%scene,kind,source_patch,variant)
            call select_entity(s,kind,variant)
        end if
        call fit_around_panels(s)
        call repaint_all(s)
    end procedure on_assistant_model_created

    logical function has_measurable_selection(s) result(available)
        use forcad_studio_measurements, only: vertex_pair
        use forcad_studio_selection, only: pick_vertex
        type(studio_t), intent(in) :: s
        type(selection_target_t) :: target
        integer :: i

        if(.not.s%selection%is_set())then
            target=primary_workspace_target(s)
            available=measurable(target)
            return
        end if
        available=.false.
        if(s%selection%count()==2)available=vertex_pair([s%selection%at(1),s%selection%at(2)])
        if(available)return
        do i=1,s%selection%count()
            available=measurable(s%selection%at(i))
            if(available)return
        end do
    contains
        logical function measurable(target) result(matches)
            type(selection_target_t),intent(in) :: target

            matches=target%category==selection_patch.and.target%feature/=pick_vertex
            if(target%category/=selection_assembly)return
            if(target%id<1.or.target%id>count_multipatches(s%document%multipatches))return
            matches=size(s%document%multipatches%groups(target%id)%definition%members)>0
        end function measurable
    end function has_measurable_selection

    module procedure workspace_command_context
        use forcad_studio_selection, only: pick_edge
        use forcad_studio_viewport_scene, only: selected_controls_available
        use forcad_studio_boundary_ops, only: boundary_input_count
        type(mesh_source_t) :: source
        integer :: objects(3),profiles(2),kind,i
        integer, allocatable :: mesh_ids(:)
        logical :: one_selected
        type(selection_target_t) :: focused

        do kind=1,3
            objects(kind)=count([(document_patch(s,kind,i),i=1,s%document%patches%patch_count(kind))])
        end do
        context%has_curve=objects(1)>0
        context%has_surface=objects(2)>0
        context%has_volume=objects(3)>0
        ! Fill also accepts selected edges and faces. Count without building the picker lists.
        profiles=objects(:2)
        do i=1,s%selection%count()
            if(all(profiles>=boundary_input_count(:2)))exit
            associate(t=>s%selection%at(i))
                if(t%feature==0)cycle
                kind=profile_dimension(t)
                if(kind<1.or.kind>2)cycle
                if(document_patch(s,t%rank,t%id))profiles(kind)=profiles(kind)+1
            end associate
        end do
        context%can_fill=profiles>=boundary_input_count(:2)
        context%has_profile=any(profiles>0)
        context%has_assemblies=count_multipatches(s%document%multipatches)>0
        context%has_visible_geometry=scene_drawn_patch_count(s)>0
        context%can_create_multipatch=any(objects>=2)
        focused=primary_workspace_target(s)
        one_selected=.not.s%selection%is_set().or.s%selection%count()==1
        context%has_project=s%document%document_started
        call simulation_context(s,context)
        context%has_multipatch=one_selected.and.s%selected_multipatch>0.and. &
            s%selected_multipatch<=count_multipatches(s%document%multipatches)
        context%has_shape=one_selected.and.s%selected_mesh==0.and.(context%has_multipatch.or.s%live_scene%valid)
        if(context%has_shape.and..not.context%has_multipatch)context%entity_kind=s%entity_kind
        context%has_guides=selected_controls_available(s)
        context%can_measure=has_measurable_selection(s)
        context%can_pattern=context%has_shape.and.(focused%category==selection_patch.or.focused%category==selection_assembly)
        context%can_style=context%has_shape
        context%can_deform=context%has_shape
        if(s%selection%count()>0)then
            context%can_pattern=.true.
            context%can_style=.true.
            context%can_deform=.true.
            do i=1,s%selection%count()
                associate(t=>s%selection%at(i))
                    if(t%category/=selection_patch.and.t%category/=selection_assembly)context%can_pattern=.false.
                    if(.not.(t%is_patch().or.t%is_multipatch()))context%can_style=.false.
                    if(.not.(t%is_patch().or.t%is_control().or.(one_selected.and.t%is_multipatch())))context%can_deform=.false.
                    if(t%category/=focused%category.or.t%rank/=focused%rank)context%can_deform=.false.
                end associate
            end do
        end if
        source=mesh_source_selection(s)
        context%can_mesh=one_selected.and.mesh_source_available(s,source)
        context%can_export_mesh=one_selected.and.s%document%mesh_valid(source%mesh_id)
        context%has_selection=focused%category>0.and.(.not.s%selection%is_set().or.s%selection%count()>0)
        context%can_copy=context%has_selection.and.allocated(s%document%project_directory)
        context%can_paste=project_clipboard_in_scope(s)
        context%has_isolation=s%isolation%count()>0
        mesh_ids=selection_mesh_records(s)
        context%has_mesh=s%document%mesh_count()>0
        associate(item=>field_target(s))
            context%has_field_owner=item%is_whole()
            if(context%has_field_owner)then
                i=s%document%field_index(item)
                if(i>0)context%can_probe_field=s%document%fields%entries(i)%data%field_count()>0
                context%can_view_field=context%can_probe_field.and.context%has_mesh
            end if
        end associate
        context%has_mesh_targets=size(mesh_ids)>0
        context%has_selected_mesh=s%document%mesh_valid(s%selected_mesh)
        context%has_visible_mesh=has_visible_meshes(s)
        context%has_shaded_mesh=has_visible_meshes(s,2)
        context%show_geometry=s%display%geometry
        context%can_edit=context%has_shape.and..not.context%has_multipatch
        if(context%has_multipatch)then
            context%can_edit_assembly_controls=allocated(s%document%multipatches%groups(s%selected_multipatch)%native)
        end if
        context%can_transform_gizmo=transform_gizmo_available(s)
        context%can_transform=context%can_transform_gizmo
        if(.not.context%can_transform)context%can_transform=transform_gizmo_available(s,numeric=.true.)
        context%transform_active=s%transform_mode>0
        do i=1,size(workspace_panels)
            kind=workspace_panels(i)
            if(kind/=4)context%panel_open(kind)=s%panels(kind)%isVisible()
        end do
        context%domain_knots_active=context%panel_open(5).and.s%domain_edit_knots
        context%can_remove_active_knot=context%can_edit.and.context%domain_knots_active.and.can_remove_knot(s)
        context%can_remove_knot=context%can_edit.and.can_remove_knot(s,any_direction=.true.)
        context%can_reduce_degree=context%can_edit.and.can_reduce_degree(s)
        ! Read the compact design links. Constructing a feature here would copy its
        ! solver inputs on every refresh, including large unrelated curve sets.
        if(context%has_curve.and.allocated(s%document%patches%design))then
            associate(c=>s%document%patches)
                if(context%can_edit.and.context%entity_kind==1)then
                    i=c%linked_feature(1,s%live_scene%variant)
                    if(i>0)context%can_link_segment=c%design%links(i)%sketch
                end if
                context%has_sketch=context%can_link_segment
                if(.not.context%has_sketch)then
                    do i=1,c%design%model%feature_count()
                        associate(link=>c%design%links(i))
                            if(.not.link%sketch.or.link%kind/=1.or.link%variant<1)cycle
                            if(c%linked_feature(1,link%variant)/=i)cycle
                            context%has_sketch=.true.
                            exit
                        end associate
                    end do
                end if
            end associate
        end if
        context%can_extract_edge=context%can_edit.and.focused%feature==pick_edge.and.focused%rank>=2.and.focused%is_patch_feature()
        context%can_restructure_patch=context%can_edit.and.can_restructure_patch(s)
        context%can_undo=document_undo_stamp(s%document)>0
        context%can_redo=document_can_redo(s%document)
        context%can_sweep=profiles(1)>0.and.sum(profiles)>1
        context%can_loft=any(profiles>=2)
        if(.not.s%widgets%ribbon%view_fit_action%isNull())then
            context%can_fit_selection=s%widgets%ribbon%view_fit_action%isEnabled()
        end if
    end procedure workspace_command_context

    module procedure refresh_rotated_scene
        integer :: group

        call cancel_transform_drag(s)
        s%transform_mode=0
        s%control_dragging=.false.
        s%control_snapped=.false.
        s%viewport_feature=0
        s%live_scene%valid=.false.
        s%mesh_cell=0
        do group=1,count_multipatches(s%document%multipatches)
            call refresh_multipatch(s%document%multipatches,group,.false.,catalog=s%document%patches)
        end do
        call refresh_studio_scene(s%document%scene,catalog=s%document%patches)
        if(.not.has_visible_meshes(s))then
            s%mesh_pick=.false.
        end if
        call refresh_inspector(s)
        call refresh_knot_table(s)
        call sync_controls(s)
        call fit_around_panels(s)
        call repaint_all(s)
    end procedure refresh_rotated_scene

    module procedure run_multipatch_editor
        type(multipatch_draft)::draft
        character(:),allocatable::error
        character(96),allocatable::reserved_names(:)
        integer,allocatable :: members(:)
        integer :: current,kind,i,member,first_variant,rank,selected_counts(3)
        logical :: eligible(3)

        if(id<0.or.id>count_multipatches(s%document%multipatches))return
        current=id
        kind=s%entity_kind
        members=[integer::]
        allocate(reserved_names(count_multipatches(s%document%multipatches)))
        reserved_names=''
        do i=1,size(reserved_names)
            if(i/=id)reserved_names(i)=s%document%multipatches%groups(i)%definition%name
        end do
        if(id>0)then
            draft=s%document%multipatches%groups(id)%definition
            kind=draft%kind
        else
            eligible=eligible_assembly_ranks(s)
            if(.not.any(eligible))then
                call s%status%showMessage('Add two patches of the same type to create a multipatch.',4500)
                return
            end if
            do rank=1,3
                members=initial_assembly_members(s,rank)
                selected_counts(rank)=size(members)
            end do
            rank=maxloc(selected_counts,dim=1,mask=eligible)
            if(.not.eligible(kind).or.(selected_counts(rank)>=2.and.selected_counts(rank)>selected_counts(kind)))kind=rank
            members=initial_assembly_members(s,kind)
        end if
        member=0
        if(size(members)>0)member=members(1)
        first_variant=merge(1,3,s%document%show_templates)
        if(.not.edit_studio_multipatch(s%window,kind,member,draft,reserved_names,first_variant, &
            catalog=s%document%patches,initial_members=members))return
        call save_multipatch(s%document%multipatches,current,draft,error,catalog=s%document%patches,meshes=s%document%meshes)
        if(len(error)>0)then
            call s%status%showMessage(error,5000,warning=.true.)
            return
        end if
        call rebuild_project_tree(s)
        call select_multipatch_group(s,current,reveal=.false.)
        call invoke_command(s,fit_selection_command)
        call s%status%showMessage('Multipatch saved · '//draft%name,3500)
    end procedure run_multipatch_editor

    module procedure prepare_workspace_deformation
        use forcad_studio_deform_edit, only: begin_deformation_edit,deformation_error
        integer :: kind,id,i,n,j,member
        type(multipatch_controls_t) :: shared
        integer, allocatable :: ids(:),controls(:,:),shared_ids(:)

        id=s%selected_multipatch
        call selected_geometry(s,kind,ids,name)
        if(s%selection%count()>0)then
            associate(items=>s%selection%items())
                if(all(items%is_control()).or.all(items%is_patch()))then
                    id=0
                    kind=items(1)%rank
                    if(any(items%rank/=kind))then
                        call deformation_error(2029,'One lattice cannot combine different patch kinds.', &
                            'Select only curves, only surfaces or only volumes.',error,diagnostic)
                        return
                    end if
                    deallocate(ids)
                    allocate(ids(0))
                    do i=1,s%selection%count()
                        if(.not.any(ids==items(i)%id))ids=[ids,items(i)%id]
                    end do
                    if(size(ids)>1)name='Selected patches'
                    if(items(1)%category==selection_control)then
                        n=s%selection%count()
                        allocate(controls(2,n))
                        controls(1,:)=items%id
                        controls(2,:)=items%item
                        name='Selected geometry controls'
                    end if
                else if(size(items)/=1.or..not.items(1)%is_multipatch())then
                    call deformation_error(2030,'The selected items cannot share a lattice.', &
                        'Select geometry, geometry controls or one multipatch.',error,diagnostic)
                    return
                end if
            end associate
        end if
        if(id>0.and.s%shared_controls_assembly==id)then
            if(allocated(s%selected_shared_controls))then
                shared_ids=s%selected_shared_controls
            else if(s%selected_control>0)then
                shared_ids=[s%selected_control]
            end if
            if(allocated(shared_ids))then
                if(size(shared_ids)>0)then
                    call read_document_multipatch_controls(s%document,id,shared)
                    if(shared%valid)shared%valid=all(shared_ids>=1.and.shared_ids<=size(shared%weights))
                    if(.not.shared%valid)then
                        call deformation_error(2031,'The shared controls changed.', &
                            'Select the controls again on the current multipatch.',error,diagnostic)
                        return
                    end if
                    allocate(controls(2,sum(shared%copies(shared_ids))))
                    n=0
                    do member=1,size(shared%members)
                        do j=shared%offsets(member)+1,shared%offsets(member+1)
                            if(.not.any(shared_ids==shared%map(j)))cycle
                            n=n+1
                            controls(:,n)=[shared%members(member),j-shared%offsets(member)]
                        end do
                    end do
                    name=name//' · selected shared controls'
                end if
            end if
        end if
        call begin_deformation_edit(s%document,kind,ids,id,edit,error,controls,diagnostic)
    end procedure

    module procedure run_deformation_editor
        use forcad_studio_viewport_deform, only: open_deformation_controls
        character(:),allocatable :: name,error
        type(debug) :: issue
        if(allocated(s%deformation%draft))then
            call close_deformation_controls(s)
            call s%surface%setFocus()
            return
        end if
        allocate(s%deformation%draft)
        call prepare_workspace_deformation(s,s%deformation%draft,name,error,issue)
        call show_studio_diagnostic(s,issue,5000,'deform')
        if(len(error)>0)then
            deallocate(s%deformation%draft)
            if(issue%ok)call s%status%showMessage(error,5000,warning=.true.)
            return
        end if
        call open_deformation_controls(s,name,active_length_unit(s))
    end procedure

    module procedure finish_workspace_deformation
        use forcad_studio_viewport_deform, only: cancel_lattice_drag
        use forcad_studio_deform_edit, only: apply_deformation_edit,create_deformed_copy
        use forcad_studio_viewport_deform, only: linked_lattice_page
        type :: lattice_field
            character(:),allocatable :: text
        end type
        type(lattice_field) :: fields(4)
        character(:),allocatable :: error,inputs(:)
        integer :: assembly,kind,id,i,n
        type(debug) :: issue
        logical :: changed
        type(studio_t),pointer :: s

        s=>callback_workspace(data)
        if(.not.associated(s))return
        if(.not.allocated(s%deformation%draft))return
        if(s%deformation%page%currentIndex()==linked_lattice_page)then
            associate(e=>s%deformation)
                kind=e%draft%kind
                n=0
                do i=1,size(fields)
                    fields(i)%text=e%field(i)%text()
                    n=max(n,len(fields(i)%text))
                end do
                allocate(character(n)::inputs(size(fields)))
                do i=1,size(fields)
                    inputs(i)=fields(i)%text
                end do
                call create_deformed_copy(s%document,e%draft,e%active,e%mode%currentIndex(),inputs,e%unit,id,error,issue)
            end associate
            call show_studio_diagnostic(s,issue,6000,'deform')
            if(len(error)>0)then
                if(issue%ok)call s%status%showMessage(error,6000,warning=.true.)
                return
            end if
            call close_deformation_controls(s)
            call show_workspace_copies(s,[selection_target_t(selection_patch,id,rank=kind)])
            return
        end if
        associate(edit=>s%deformation%draft)
            assembly=edit%assembly
            kind=edit%kind
            id=edit%ids(1)
            call apply_deformation_edit(s%document,edit,changed,error,evaluated=s%deformation%evaluated, &
                continue_edit=.true.,diagnostic=issue)
        end associate
        if(len(error)>0)call cancel_lattice_drag(s)
        call show_studio_diagnostic(s,issue,6000,'deform')
        if(len(error)>0)then
            if(issue%ok)call s%status%showMessage(error,6000,warning=.true.)
            return
        end if
        if(.not.changed)return
        s%live_scene%valid=.false.
        if(assembly>0)then
            call select_multipatch_group(s,assembly,reveal=.false.)
        else
            call select_patch(s,kind,id,reveal=.false.)
        end if
        call s%status%showMessage('Applied free-form deformation',3500)
    end procedure

    module procedure build_alignment_strip
        use forcad_studio_tool_style, only: tool_row,tool_shortcuts,exit_align
        use forcad_studio_theme, only: studio_style_primary
        use qt, only: QSizePolicy_Fixed
        type(QHBoxLayout) :: row
        type(QPushButton) :: dismiss

        associate(a=>s%alignment)
            a%bar=QWidget(parent)
            call a%bar%setObjectName('studioAlignmentBar')
            call a%bar%setProperty('liveTool',.true.)
            row=QHBoxLayout(a%bar)
            call tool_row(row)
            a%caption=QLabel('',a%bar)
            call a%caption%setObjectName('studioToolCaption')
            call a%caption%setTextFormat(Qt_PlainText)
            call row%addWidget(a%caption)
            call selector(a%source,'From','Source frame')
            call selector(a%destination,'To','Destination frame')
            a%align=QPushButton('Align',a%bar)
            call a%align%setObjectName('studioAlignAction')
            call studio_style_primary(a%align)
            call set_status_hint(a%align,'Align the selection between frames · Enter')
            call a%align%clicked%connect(align_selection,s)
            call row%addWidget(a%align)
            call row%addStretch()
            dismiss=QPushButton('')
            call dismiss%setAccessibleName('Exit alignment')
            call set_status_hint(dismiss,'Exit alignment · Esc')
            call dismiss%clicked%connect(dismiss_alignment,s)
            call s%strip%add_exit(dismiss,exit_align)
            call tool_shortcuts(a%bar,s,dismiss_alignment,align_selection)
            call stack%addWidget(a%bar)
        end associate
    contains
        subroutine selector(field,label,description)
            type(QComboBox),intent(out) :: field
            character(*),intent(in) :: label,description
            call row%addWidget(QLabel(label))
            field=QComboBox(s%alignment%bar)
            call field%setObjectName('studioAlign'//label)
            call field%setAccessibleName(description)
            call set_status_hint(field,description)
            call field%setSizePolicy(QSizePolicy_Ignored,QSizePolicy_Fixed)
            call field%setMinimumWidth(94)
            call field%setMaximumWidth(234)
            call row%addWidget(field,1)
        end subroutine
    end procedure build_alignment_strip

    module procedure open_alignment
        use qt, only: QFontMetrics,Qt_ElideMiddle
        type(QFontMetrics) :: metrics
        integer :: i,kind
        integer,allocatable :: variants(:)
        character(:),allocatable :: name

        if(.not.alignment_available(s).or.s%document%frames%count()==0)then
            call s%status%showMessage('Select one independent patch or validated multipatch and define a working frame.',5000)
            return
        end if
        call selected_geometry(s,kind,variants,name)
        if(size(variants)==0)return
        associate(a=>s%alignment)
            a%target=primary_workspace_target(s)
            a%document=s%document%document_revision
            a%stamp=document_undo_stamp(s%document)
            a%frames=s%document%frames
            metrics=QFontMetrics(a%caption%font())
            call a%caption%setText(metrics%elidedText(name,Qt_ElideMiddle,min(200,max(72,s%window%width()/5))))
            call metrics%delete()
            call set_status_hint(a%caption,'Align · '//name)
            call a%source%clear()
            call a%destination%clear()
            do i=0,a%frames%count()
                call a%source%addItem(a%frames%name_at(i))
                call a%destination%addItem(a%frames%name_at(i))
            end do
            call a%source%setCurrentIndex(a%frames%active)
            call a%destination%setCurrentIndex(merge(1,0,a%frames%active==0))
            a%active=.true.
            call sync_tool_row(s)
            call a%destination%setFocus()
        end associate
    end procedure

    module procedure close_alignment
        if(.not.s%alignment%active)return
        s%alignment%active=.false.
        if(allocated(s%alignment%frames%entries))deallocate(s%alignment%frames%entries)
        call sync_tool_row(s)
    end procedure

    subroutine dismiss_alignment(data)
        class(*),optional,intent(inout) :: data
        select type(s=>data)
        type is(studio_t)
            call close_alignment(s)
            call s%surface%setFocus()
        end select
    end subroutine

    subroutine align_selection(data)
        class(*),optional,intent(inout) :: data
        type(studio_t),pointer :: s
        type(transform_t) :: transform
        integer :: from,to

        s=>callback_workspace(data)
        if(.not.associated(s))return
        associate(a=>s%alignment)
            if(.not.a%active)return
            from=a%source%currentIndex()
            to=a%destination%currentIndex()
            if(.not.alignment_available(s).or..not.alignment_current(s).or. &
                .not.a%frames%matches_placement(s%document%frames,from).or..not.a%frames%matches_placement(s%document%frames,to))then
                call close_alignment(s)
                call s%status%showMessage('The selection or frames changed. Choose Align frames again.',5000,warning=.true.)
                return
            end if
            call transform%align(a%frames%placement_at(from),a%frames%placement_at(to))
        end associate
        call close_alignment(s)
        call apply_geometry_transform(s,transform,fit_after=.false.)
        call s%surface%setFocus()
    end subroutine

    module procedure apply_geometry_transform
        integer::kind,id
        integer,allocatable::variants(:)
        character(:),allocatable::name,error
        logical::changed,show_target,applying
        type(debug) :: issue

        call selected_geometry(s,kind,variants,name)
        id=s%selected_multipatch
        if(.not.transform_gizmo_available(s,numeric=.true.))then
            if(present(changed_out))changed_out=.false.
            if(present(error_out))error_out='Choose independent patches of one dimension or one validated multipatch.'
            return
        end if
        call commit_document_transform(s%document,kind,variants,id,transform,changed,error,issue)
        if(present(diagnostic))diagnostic=issue
        if(present(changed_out))changed_out=changed
        if(present(error_out))error_out=error
        if(.not.issue%ok)then
            call show_studio_diagnostic(s,issue,5000,'transform')
            return
        end if
        call clear_studio_diagnostic(s,'transform')
        if(len(error)>0)then
            if(size(variants)>0)call s%status%showMessage(error,5000,warning=.true.)
            return
        end if
        if(.not.changed)return
        s%live_scene%valid=.false.
        s%viewport_feature=0
        show_target=.false.
        if(present(reveal))show_target=reveal
        if(id>0)then
            call select_multipatch_group(s,id,reveal=show_target)
        else if(size(variants)>1)then
            applying=s%applying_selection
            s%applying_selection=.true.
            call select_patch(s,kind,variants(size(variants)),reveal=show_target)
            s%applying_selection=applying
            call sync_selection_rows(s)
            call refresh_edit_actions(s)
        else
            call select_patch(s,kind,variants(1),reveal=show_target)
        end if
        if(fit_after)call invoke_command(s,fit_selection_command)
        call reset_transform_values(s)
        call s%status%showMessage('Transformed '//name,3500)
    end procedure apply_geometry_transform

    subroutine material_selection(s,targets,label)
        type(studio_t),intent(in) :: s
        integer,allocatable,intent(out) :: targets(:,:)
        character(:),allocatable,intent(out) :: label
        integer,allocatable :: variants(:)
        integer :: kind

        if(s%selection%count()>1)then
            call s%document%selection_patch_list(s%selection%items(),targets)
            if(allocated(targets))label=integer_text(size(targets,2))//' patches'
            return
        end if
        associate(item=>primary_workspace_target(s))
            if(.not.(item%is_patch().or.item%is_multipatch()))return
            if(.not.s%document%exists(item))return
            call read_geometry_target(s%document,item%rank,item%id,merge(item%id,0,item%is_multipatch()),kind,variants,label)
        end associate
        if(size(variants)==0)return
        allocate(targets(2,size(variants)))
        targets(1,:)=kind
        targets(2,:)=variants
    end subroutine

    module procedure set_workspace_material
        integer,allocatable :: targets(:,:)
        character(:),allocatable :: label
        logical :: saved,shared

        changed=.false.
        if(present(patch_count))patch_count=0
        error='Open a project to edit materials.'
        if(s%home_active)return
        shared=.false.
        if(present(action))shared=project_material_action(action)
        if(shared)then
            allocate(targets(2,0))
            label='Project material'
            if(present(name))label=name
        else
            error='Select whole patches or multipatches for this finish. Exclude controls, subfeatures and meshes.'
            call material_selection(s,targets,label)
            if(.not.allocated(targets))return
            if(present(face))then
                error='Select one volume for a face override, or omit face to edit whole objects.'
                if(s%selected_multipatch>0.or.s%selection%count()>1)return
            end if
        end if
        changed=commit_studio_material(s%document%scene,targets,rgb,opacity,s%document%patches,saved, &
            metallic,roughness,reset,action,name,face,channel,parameter,error,new_name,detail,model_unit=s%document%model_unit)
        if(.not.saved)then
            call s%status%showMessage(error,5000,warning=.true.)
            return
        end if
        if(present(patch_count))patch_count=size(targets,2)
        if(changed)then
            call refresh_edit_actions(s)
            call sync_project_title(s)
            if(present(new_name))then
                call s%status%showMessage('Renamed material · '//trim(new_name),3500)
            else
                call s%surface%update()
                call s%status%showMessage('Updated appearance · '//label,3500)
            end if
        end if
        error=''
    end procedure set_workspace_material

    module procedure set_workspace_texture
        character(:),allocatable :: warning
        integer,allocatable :: anchor(:)
        integer :: slot
        changed=.false.
        error='Open a project to edit a texture.'
        if(s%home_active)return
        if(present(multipatch_id))then
            allocate(anchor(2),source=0)
            if(multipatch_id/=0)then
                error='Choose an existing, validated surface or volume multipatch.'
                if(multipatch_id<1.or.multipatch_id>count_multipatches(s%document%multipatches))return
                associate(group=>s%document%multipatches%groups(multipatch_id))
                    if(group%definition%kind<2.or..not.group%validation%valid)return
                    anchor=[group%definition%kind,group%definition%members(1)]
                    if(present(anchor_patch))anchor(2)=anchor_patch
                    error='Choose an anchor_patch ID from the selected multipatch members.'
                    if(.not.any(group%definition%members==anchor(2)))return
                end associate
            end if
        end if
        changed=commit_studio_texture(s%document%scene,s%document%patches,name,error,texture,mapping,image,field,anchor,pixels)
        if(.not.changed)return
        call refresh_edit_actions(s)
        call sync_project_title(s)
        call s%surface%update()
        slot=material_id(s%document%scene%library,name)
        warning=texture_placement_warning(s%document,slot)
        if(len(warning)>0)then
            call s%status%showMessage(warning,5000,warning=.true.)
        else
            call s%status%showMessage('Updated texture · '//trim(name),3500)
        end if
    end procedure set_workspace_texture

    module procedure select_workspace_mesh_cell
        integer :: i,count,counts(3),stride(3),corner(3),axis,j,node
        type(selection_target_t) :: target

        part=0
        cell=number
        error='Select a current, visible mesh to pick its cells.'
        if(.not.s%document%mesh_valid(id))return
        if(.not.scene_mesh_drawn(s,id))return
        if(present(face))then
            error='Only a hex cell has a face from 1 to 6.'
            if(face<0.or.face>6.or.(face>0.and.s%document%meshes(id)%kind/=3))return
        end if
        error='That cell number is outside the mesh.'
        if(number<1.or.number>s%document%meshes(id)%elements)return
        do i=1,size(s%document%meshes(id)%parts)
            count=size(s%document%meshes(id)%parts(i)%cells,1)
            if(cell<=count)then
                part=i
                if(s%document%meshes(id)%kind==3)then
                    counts=s%document%meshes(id)%parts(part)%samples
                    stride=[1,counts(1),product(counts(:2))]
                    node=s%document%meshes(id)%parts(part)%cells(cell,1)-1
                    corner=[(mod(node/stride(j),counts(j))+1,j=1,3)]
                    axis=s%mesh_layer_axis
                    if(s%mesh_view==mesh_layer.or.all(corner>1.and.corner<counts-1))then
                        s%mesh_view=mesh_layer
                        s%mesh_layer_index=corner(axis)
                    end if
                end if
                s%mesh_pick=.true.
                call target%cell(id,part,cell,face)
                call apply_workspace_selection(s,target,selection_replace)
                error=''
                return
            end if
            cell=cell-count
        end do
    end procedure select_workspace_mesh_cell

    module procedure build_material_strip
        use forcad_studio_icons, only: icon_edit
        use forcad_studio_tool_style, only: tool_row,tool_field,tool_shortcuts,exit_material
        type(QHBoxLayout) :: row,outer
        type(QPushButton) :: dismiss
        character(*),parameter :: names(*)=[character(9)::'Color','Opacity','Metallic','Roughness']
        character(*),parameter :: hints(*)=[character(84)::'Base color · Enter #RRGGBB or choose a color.', &
            'Opacity · 0% is transparent, 100% is opaque.', &
            'Metallic · 0% is nonmetallic, 100% is fully metallic.', &
            'Roughness · 0% gives sharp highlights, 100% gives broad highlights.']
        integer :: i

        associate(m=>s%material)
            m%bar=QWidget(parent)
            call m%bar%setObjectName('studioMaterialBar')
            call m%bar%setProperty('liveTool',.true.)
            outer=QHBoxLayout(m%bar)
            call tool_row(outer)
            m%mode=QComboBox()
            call m%mode%currentIndexChanged%connect(material_page_changed,s)
            call outer%addWidget(m%mode)
            do i=1,size(m%pages)
                m%pages(i)=QWidget(m%bar)
                call outer%addWidget(m%pages(i))
                call m%pages(i)%setVisible(i==1)
            end do
            row=material_row(m%pages(1))
            m%swatch=QPushButton('',m%bar)
            call m%swatch%setAccessibleName('Choose base color')
            call m%swatch%setFixedSize(26,26)
            call set_status_hint(m%swatch,'Choose a base color')
            call m%swatch%clicked%connect(choose_material_color,s)
            call row%addWidget(m%swatch)
            do i=1,size(m%field)
                associate(field=>m%field(i))
                    if(i>1)call row%addWidget(QLabel(trim(names(i))//' %'))
                    field=QLineEdit(parent=m%bar)
                    call field%setObjectName('studioMaterial'//trim(names(i)))
                    call field%setAccessibleName(trim(names(i)))
                    call set_status_hint(field,trim(hints(i)))
                    call tool_field(field)
                    call field%setFixedWidth(merge(90,54,i==1))
                    call field%editingFinished%connect(finish_material_field,s)
                    call row%addWidget(field)
                end associate
            end do
            m%reset=QPushButton('Reset',m%bar)
            call m%reset%setAccessibleName('Reset appearance')
            call set_status_hint(m%reset,'Clear color, opacity and surface finish overrides.')
            call m%reset%clicked%connect(reset_material,s)
            call row%addWidget(m%reset)
            row=material_row(m%pages(2))
            m%face=QComboBox()
            call m%face%setAccessibleName('Material target')
            call m%face%setFixedWidth(86)
            call m%face%addItem('Whole')
            call m%face%addItems(boundary_side_label)
            call m%face%currentIndexChanged%connect(material_page_changed,s)
            call row%addWidget(m%face)
            m%choice=QComboBox()
            call m%choice%setAccessibleName('Project material')
            call m%choice%setFixedWidth(124)
            call row%addWidget(m%choice)
            m%attach=QPushButton('Assign')
            call set_status_hint(m%attach,'Use the selected project material. Future edits affect every user of this material.')
            call m%attach%clicked%connect(assign_material,s)
            call row%addWidget(m%attach)
            m%detach=QPushButton('Detach')
            call m%detach%clicked%connect(detach_material,s)
            call row%addWidget(m%detach)
            m%remove=QPushButton('')
            call m%remove%setIcon(line_icon(icon_delete))
            call m%remove%setAccessibleName('Remove unused material')
            call m%remove%setFixedWidth(30)
            call set_status_hint(m%remove,'Remove the selected material if no patch or face uses it.')
            call m%remove%clicked%connect(remove_material,s)
            call row%addWidget(m%remove)
            m%name=QLineEdit()
            call m%name%setAccessibleName('New material name')
            call m%name%setPlaceholderText('New name')
            call tool_field(m%name)
            call m%name%setFixedWidth(115)
            call row%addWidget(m%name)
            m%create=QPushButton('New')
            call set_status_hint(m%create,'Create and assign an independent copy of the current values.')
            call m%create%clicked%connect(create_material,s)
            call row%addWidget(m%create)
            m%rename=QPushButton('')
            call m%rename%setIcon(line_icon(icon_edit))
            call m%rename%setAccessibleName('Rename material')
            call m%rename%setFixedWidth(30)
            call set_status_hint(m%rename,'Rename the selected project material. All assignments and parameter links are preserved.')
            call m%rename%clicked%connect(rename_material,s)
            call row%addWidget(m%rename)

            call build_light_controls(s)
            row=material_row(m%pages(3))
            call row%addWidget(QLabel('Property'))
            m%channel=QComboBox()
            call m%channel%setAccessibleName('Material property')
            call m%channel%addItems(property_labels)
            call m%channel%currentIndexChanged%connect(material_page_changed,s)
            call row%addWidget(m%channel)
            call row%addWidget(QLabel('Link'))
            m%parameter=QComboBox()
            call m%parameter%setFixedWidth(180)
            call row%addWidget(m%parameter)
            m%link=QPushButton('Set link')
            call m%link%clicked%connect(link_material,s)
            call row%addWidget(m%link)
            call build_texture_controls(s)
            call build_detail_controls(s)
            row=material_row(m%pages(6))
            m%field_space=QComboBox()
            call m%field_space%setAccessibleName('Field coordinates')
            call m%field_space%setFixedWidth(126)
            call m%field_space%addItem('Tile UV')
            call m%field_space%addItem(volume_label)
            call set_status_hint(m%field_space,'Tile UV maps an image. Volume UVW follows the patch and uses w = 0 on surfaces.')
            call m%field_space%currentIndexChanged%connect(field_space_changed,s)
            call row%addWidget(m%field_space)
            m%formula=QLineEdit(parent=m%pages(6))
            call m%formula%setAccessibleName('Grayscale texture expression')
            call m%formula%setPlaceholderText('Grayscale · 0 to 1')
            call set_status_hint(m%formula,'Use u, v and project Numbers. Volume UVW adds w. Clear to remove the field.')
            call tool_field(m%formula)
            call m%formula%setFixedWidth(210)
            call m%formula%editingFinished%connect(finish_texture_formula,s)
            call row%addWidget(m%formula)
            m%field_pixels=QLineEdit(parent=m%pages(6))
            call m%field_pixels%setAccessibleName('Field pixels per side')
            call set_status_hint(m%field_pixels,'Pixels per side · 1 to 1024 for tiles · Power of two from 2 to 1024 for UVW faces')
            call tool_field(m%field_pixels)
            call m%field_pixels%setFixedWidth(65)
            call m%field_pixels%editingFinished%connect(finish_texture_formula,s)
            call row%addWidget(m%field_pixels)
            call row%addWidget(QLabel('px / side'))
            call outer%addStretch()
            dismiss=QPushButton('')
            call dismiss%setAccessibleName('Close appearance editor')
            call set_status_hint(dismiss,'Close appearance editor · Esc')
            call dismiss%clicked%connect(dismiss_material,s)
            call s%strip%add_exit(dismiss,exit_material)
            call tool_shortcuts(m%bar,s,dismiss_material)
            call stack%addWidget(m%bar)
        end associate
    end procedure build_material_strip

    module procedure material_row
        row=QHBoxLayout(page)
        call row%setContentsMargins(0,0,0,0)
        call row%setSpacing(5)
    end procedure material_row

    subroutine build_detail_controls(s)
        use forcad_studio_tool_style, only: tool_field
        type(studio_t),intent(inout),target :: s
        type(QHBoxLayout) :: row

        associate(m=>s%material)
            row=material_row(m%pages(11))
            m%detail_property=QComboBox()
            call m%detail_property%setAccessibleName('Surface detail')
            call m%detail_property%addItems(property_labels(4:6))
            call m%detail_property%addItems([character(13)::'Roughness map','Metallic map','Opacity map', &
                'Emission map','Height map','Normal map'])
            call m%detail_property%addItems(property_labels(13:size(material_channels)))
            call m%detail_property%addItems([character(9)::'Boundary','Ray depth'])
            call m%detail_property%setFixedWidth(148)
            call m%detail_property%currentIndexChanged%connect(material_page_changed,s)
            call row%addWidget(m%detail_property)
            m%detail_channel=QComboBox()
            call m%detail_channel%currentIndexChanged%connect(detail_channel_changed,s)
            call row%addWidget(m%detail_channel)
            m%detail_label=QLabel('')
            call row%addWidget(m%detail_label)
            m%detail_value=QLineEdit(parent=m%pages(11))
            call tool_field(m%detail_value)
            call m%detail_value%setFixedWidth(76)
            call m%detail_value%editingFinished%connect(finish_material_detail,s)
            call row%addWidget(m%detail_value)
            m%albedo=QCheckBox('Texture color',m%pages(11))
            call set_status_hint(m%albedo,'Turn off to keep the shared base color and use only numeric texture channels.')
            call m%albedo%clicked%connect(finish_material_detail,s)
            call row%addWidget(m%albedo)
        end associate
    end subroutine

    subroutine sync_detail_controls(s)
        type(studio_t),intent(inout) :: s
        character(*),parameter :: hints(depth_property)=[character(88):: &
            'Specular · 0 to 100% controls dielectric highlights.', &
            'Anisotropy · Increase from 0 to elongate highlights along the texture tangent.', &
            'Clearcoat · Increase from 0 for a glossy outer layer.', &
            'Roughness map · Channel times scale replaces roughness.', &
            'Metallic map · Channel times scale replaces metallic.', &
            'Opacity map · Multiply opacity by the scaled channel, capped at 1.', &
            'Emission map · Add linear radiance. Use RGB for colored emission.', &
            'Height map · Scale the bump effect without displacing geometry.', &
            'Normal map · Scale the tangent-space RGB normal effect without displacing geometry.', &
            'Reflection · Mix in a mirror view of the scene.', &
            'Transmission · Pass a share of the remaining light through the sheet or volume.', &
            'Index of refraction · Enter 1 to 4. A larger value bends light more in a closed volume.', &
            'Absorption distance · Enter 0 to 1e12 in model units. Zero disables tint.', &
            'Tint red · Red light left after one absorption distance in a closed volume.', &
            'Tint green · Green light left after one absorption distance in a closed volume.', &
            'Tint blue · Blue light left after one absorption distance in a closed volume.', &
            'Thin sheets pass light straight through. Refraction requires one whole closed volume.', &
            'Ray depth · Limit scene hits after the visible surface. Higher values take longer.']
        real(dp) :: values(numeric_properties)
        integer :: i,map,depth
        character(:),allocatable :: text
        logical :: linked

        associate(m=>s%material,item=>s%document%scene%library%items(s%material%linked))
            i=m%detail_property%currentIndex()+1
            map=i-3
            if(map>size(item%detail%channel))map=0
            call m%albedo%setChecked(item%detail%albedo)
            call m%albedo%setEnabled(item%texture>0)
            call m%albedo%setVisible(i<=9)
            call m%detail_channel%setVisible(map>0.or.i>=boundary_property)
            call m%detail_channel%setEnabled(item%texture>0.or.i>=boundary_property)
            call m%detail_label%setVisible(i<boundary_property)
            call m%detail_value%setVisible(i<boundary_property)
            if(i/=m%detail_index)then
                call set_status_hint(m%detail_property,trim(hints(i)))
                call m%detail_channel%clear()
                select case(i)
                case(boundary_property,depth_property)
                    call m%detail_channel%setFixedWidth(148)
                    call m%detail_channel%setAccessibleName(m%detail_property%currentText())
                    call set_status_hint(m%detail_channel,trim(hints(i)))
                    if(i==boundary_property)then
                        call m%detail_channel%addItems([character(13)::'Thin sheet','Closed volume'])
                    else
                        do depth=1,max_ray_depth
                            call m%detail_channel%addItem(integer_text(depth))
                        end do
                    end if
                case(4:9)
                    call m%detail_label%setText('Scale')
                    call m%detail_channel%setFixedWidth(118)
                    call m%detail_channel%setAccessibleName('Map channel')
                    call set_status_hint(m%detail_channel,'Use a channel from the shared image or field. Off disables this map.')
                    call m%detail_channel%addItem('Off')
                    if(map/=6)call m%detail_channel%addItems(channel_labels(1:4))
                    if(map==4.or.map==6)call m%detail_channel%addItem('RGB')
                case(12)
                    call m%detail_label%setText('Index')
                case(13)
                    call m%detail_label%setText(length_caption('Distance',s%document%model_unit))
                case default
                    call m%detail_label%setText('Amount %')
                end select
            end if
            if(i>=boundary_property)then
                call m%detail_channel%setCurrentIndex(merge(item%detail%boundary,item%detail%ray_depth-1,i==boundary_property))
                m%detail_index=i
                return
            end if
            call m%detail_value%setAccessibleName(trim(property_labels(i+3))//' '//m%detail_label%text())
            if(map>0)call m%detail_channel%setCurrentText(trim(channel_labels(item%detail%channel(map))))
            linked=item%bindings(i+3)>0
            if(linked)then
                call set_status_hint(m%detail_value,'Linked to a project parameter. Choose Literal in Links to edit it here.')
            else if(i==12.or.i==13)then
                call set_status_hint(m%detail_value,trim(hints(i)))
            else
                call set_status_hint(m%detail_value,trim(hints(i))//' Enter 0 to 100.')
            end if
            call m%detail_value%setEnabled(.not.linked)
            values=detail_values(item%detail)
            text=number_text(values(i))
            if(i/=m%detail_index.or.text/=m%detail_text)call show_material_value(m%detail_value,text)
            m%detail_text=text
            m%detail_index=i
        end associate
    end subroutine

    subroutine detail_channel_changed(index,data)
        integer,intent(in) :: index
        class(*),intent(inout),optional :: data
        if(index>=0)call finish_material_detail(data)
    end subroutine

    subroutine finish_material_detail(data)
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s
        type(material_detail_edit) :: edit
        character(:),allocatable :: text,error
        real(dp) :: value
        integer :: i,map,channel
        logical :: changed

        s=>callback_workspace(data)
        if(.not.associated(s))return
        associate(m=>s%material)
            if(m%syncing.or..not.material_target_current(s).or.m%linked<=0)return
            if(m%mode%currentText()/='Detail')return
            i=m%detail_index
            if(i<=0.or.i/=m%detail_property%currentIndex()+1)return
            map=i-3
            associate(detail=>s%document%scene%library%items(m%linked)%detail)
                if(m%albedo%isChecked().neqv.detail%albedo)edit%albedo=merge(1,0,m%albedo%isChecked())
                if(i==boundary_property)then
                    channel=m%detail_channel%currentIndex()
                    if(channel/=detail%boundary)edit%boundary=channel
                else if(i==depth_property)then
                    channel=m%detail_channel%currentIndex()+1
                    if(channel/=detail%ray_depth)edit%ray_depth=channel
                else if(map>0.and.map<=size(detail%channel))then
                    text=m%detail_channel%currentText()
                    channel=findloc(channel_labels,text,dim=1)-1
                    if(channel/=detail%channel(map))edit%channel(map)=channel
                end if
            end associate
            text=trim(adjustl(m%detail_value%text()))
            if(.not.has_detail_edit(edit))then
                if(i>=boundary_property.or..not.m%detail_value%isEnabled().or.text==m%detail_text)return
                if(.not.parse_parameter_number(s%widgets%interval_validator,text,value))then
                    call s%status%showMessage('Enter a finite number for '//m%detail_property%currentText()//'.',4000,warning=.true.)
                    call show_material_value(m%detail_value,trim(m%detail_text))
                    return
                end if
                call set_detail_value(edit,i,value)
            end if
            call edit_material_value(s,changed,error,detail=edit)
            if(.not.changed)then
                m%detail_index=0
                call sync_material_strip(s)
            end if
        end associate
    end subroutine

    subroutine build_texture_controls(s)
        use forcad_studio_tool_style, only: tool_field
        type(studio_t),intent(inout),target :: s
        character(*),parameter :: labels(*)=[character(10)::'Tile U','Tile V','Offset U','Offset V','Turn °']
        type(QHBoxLayout) :: row
        integer :: i

        associate(m=>s%material)
            row=material_row(m%pages(4))
            m%texture=QComboBox()
            call m%texture%setFixedWidth(156)
            call m%texture%setAccessibleName('Project image')
            call set_status_hint(m%texture,'Reuse an image by ID. None removes it from this material.')
            call m%texture%currentIndexChanged%connect(texture_option_changed,s)
            call row%addWidget(m%texture)
            m%import_image=QPushButton('Import…')
            call m%import_image%setFixedWidth(84)
            call m%import_image%setAccessibleName('Import texture image')
            call set_status_hint(m%import_image,'Embed a local PNG or JPEG in the project. Only share images you have rights to use.')
            call m%import_image%clicked%connect(choose_texture_image,s)
            call row%addWidget(m%import_image)
            m%projection=QComboBox()
            call m%projection%setAccessibleName('Texture projection')
            call m%projection%setFixedWidth(116)
            call m%projection%addItems([character(11)::'Surface UV','Planar','Cylindrical','Spherical','Box','Triplanar'])
            call m%projection%currentIndexChanged%connect(texture_option_changed,s)
            call row%addWidget(m%projection)
            m%texture_frame=QComboBox()
            call m%texture_frame%setAccessibleName('Texture frame')
            call m%texture_frame%setFixedWidth(112)
            call set_status_hint(m%texture_frame,'Patch local follows each patch. World and named frames stay fixed.')
            call m%texture_frame%currentIndexChanged%connect(texture_option_changed,s)
            call row%addWidget(m%texture_frame)
            m%wrap=QComboBox()
            call m%wrap%setFixedWidth(94)
            call m%wrap%setAccessibleName('Texture wrapping')
            call m%wrap%addItems([character(6)::'Repeat','Clamp'])
            call set_status_hint(m%wrap,'Repeat the image or extend its edge colors beyond the tile.')
            call m%wrap%currentIndexChanged%connect(texture_option_changed,s)
            call row%addWidget(m%wrap)
            m%collect=QTimer(m%bar)
            call m%collect%timeout%connect(collect_texture,s)

            row=material_row(m%pages(5))
            call row%setSpacing(4)
            do i=1,size(m%mapping)
                m%mapping_label(i)=QLabel(trim(labels(i)))
                call row%addWidget(m%mapping_label(i))
                m%mapping(i)=QLineEdit(parent=m%pages(5))
                call m%mapping(i)%setAccessibleName('Texture · '//trim(labels(i)))
                call tool_field(m%mapping(i))
                call m%mapping(i)%setFixedWidth(60)
                call m%mapping(i)%editingFinished%connect(finish_mapping_field,s)
                call row%addWidget(m%mapping(i))
            end do
            call set_status_hint(m%mapping(3),'U offset · fraction of a tile.')
            call set_status_hint(m%mapping(4),'V offset · fraction of a tile.')
            call set_status_hint(m%mapping(5),'Rotation in degrees.')
        end associate
    end subroutine

    subroutine sync_tile_units(s,projection)
        type(studio_t),intent(inout) :: s
        integer,intent(in) :: projection
        character(1),parameter :: axis(2)=['U','V']
        character(:),allocatable :: caption,hint
        logical :: lengths(2)
        integer :: i

        lengths=default_mapping%projection_lengths(projection)
        associate(m=>s%material,unit=>s%document%model_unit)
            do i=1,2
                caption='Tile '//axis(i)
                if(lengths(i))then
                    if(unit/=unitless)caption=length_caption(axis(i),unit)
                    hint=length_caption('positive length in model units',unit)
                else if(projection==projection_uv)then
                    hint='positive fraction of the face parameter range'
                else if(i==1)then
                    caption='U turns'
                    hint='positive number of turns around Z from X towards Y'
                else
                    caption='V span'
                    hint='positive fraction of the span from pole to pole, south to north'
                end if
                call m%mapping_label(i)%setText(caption)
                call set_status_hint(m%mapping(i),'Tile '//axis(i)//' · '//hint//'.')
            end do
        end associate
    end subroutine

    ! A narrow editor must show the sign and leading digits after refresh.
    module procedure show_material_value
        call editor%setText(text)
        call editor%setProperty('cursorPosition',0)
    end procedure show_material_value

    subroutine sync_texture_controls(s,page)
        type(studio_t),intent(inout) :: s
        integer,intent(in) :: page
        type(frame_t) :: frame
        real(dp) :: values(5)
        character(:),allocatable :: text
        integer :: i,frame_id,dimensions(2),group_id,member
        logical :: valid

        associate(m=>s%material,images=>s%document%scene%textures,frames=>s%document%frames)
            associate(item=>s%document%scene%library%items(m%linked))
                if(page==4)then
                    call sync_tile_units(s,item%mapping%projection)
                    values=[item%mapping%scale,item%mapping%offset,display_degrees(item%mapping%angle)]
                    do i=1,size(values)
                        call m%mapping(i)%setEnabled(item%bindings(size(material_channels)+i)==0)
                        text=number_text(values(i))
                        if(text/=m%mapping_text(i))call show_material_value(m%mapping(i),text)
                        m%mapping_text(i)=text
                    end do
                    return
                end if
                ! IDs are stable during a document session. Append only new images on refresh.
                if(m%texture%count()>texture_count(images)+1)call m%texture%clear()
                if(m%texture%count()==0)call m%texture%addItem('None')
                do i=m%texture%count(),texture_count(images)
                    dimensions=texture_dimensions(images,i)
                    text='#'//integer_text(i)//' · '//integer_text(dimensions(1))//' × '//integer_text(dimensions(2))
                    call m%texture%addItem(text)
                end do
                call m%texture%setCurrentIndex(item%texture)
                ! Volume coordinates are selected on Field. Never offer them for a regular image.
                call set_status_hint(m%projection,trim(projection_hints(item%mapping%projection)))
                if(item%mapping%projection==projection_uvw)then
                    if(m%projection%count()==projection_uvw)call m%projection%addItem(volume_label)
                    call m%projection%setCurrentIndex(projection_uvw)
                    call m%projection%setEnabled(.false.)
                    call m%texture_frame%hide()
                    call m%wrap%hide()
                    return
                end if
                if(m%projection%count()>projection_uvw)call m%projection%removeItem(projection_uvw)
                call m%projection%setCurrentIndex(item%mapping%projection)
                call m%projection%setEnabled(item%texture>0)
                call m%texture_frame%show()
                call m%wrap%show()
                call m%texture_frame%clear()
                frame_id=merge(0,-1,item%mapping%projection==projection_uv)
                if(item%mapping%patch_local)frame_id=frames%count()+1
                text=texture_placement_warning(s%document,m%linked,valid)
                if(text=='')text='Shared follows one anchor patch across all uses. Patch local follows each patch separately.'
                call set_status_hint(m%texture_frame,text)
                do i=0,frames%count()
                    ! Preserve frame indices and disambiguate names that coincide with placement choices.
                    text=frames%name_at(i)
                    if(text==patch_label.or.text=='Stored'.or.index(text,'Frame · ')==1.or. &
                        index(text,shared_label)==1.or.index(text,'Lost #')==1)text='Frame · '//text
                    call m%texture_frame%addItem(text)
                    if(frame_id>=0)cycle
                    frame=frames%placement_at(i)
                    if(all(item%mapping%origin==frame%origin).and.all(item%mapping%x==frame%axes(:,1)).and. &
                        all(item%mapping%y==frame%axes(:,2)))frame_id=i
                end do
                call m%texture_frame%addItem(patch_label)
                group_id=s%selected_multipatch
                if(group_id>0.and.group_id<=count_multipatches(s%document%multipatches))then
                    associate(group=>s%document%multipatches%groups(group_id))
                        if(group%validation%valid.and.item%mapping%projection/=projection_uv)then
                            do i=1,size(group%definition%members)
                                member=group%definition%members(i)
                                if(all(item%anchor==[group%definition%kind,member]))frame_id=m%texture_frame%count()
                                call m%texture_frame%addItem(shared_label//integer_text(member))
                            end do
                        end if
                    end associate
                end if
                if(item%anchor(1)>0.and.frame_id==frames%count()+1)then
                    frame_id=m%texture_frame%count()
                    text=shared_label//integer_text(item%anchor(2))
                    if(.not.valid)text='Lost #'//integer_text(item%anchor(2))
                    call m%texture_frame%addItem(text)
                end if
                ! A captured frame remains usable after the named frame is edited or removed.
                if(frame_id<0)then
                    frame_id=m%texture_frame%count()
                    call m%texture_frame%addItem('Stored')
                end if
                call m%texture_frame%setCurrentIndex(frame_id)
                call m%texture_frame%setEnabled(item%texture>0.and.item%mapping%projection/=projection_uv)
                call m%wrap%setCurrentIndex(merge(0,1,item%mapping%repeat))
                call m%wrap%setEnabled(item%texture>0)
            end associate
        end associate
    end subroutine

    subroutine texture_option_changed(index,data)
        integer,intent(in) :: index
        class(*),intent(inout),optional :: data
        type(texture_mapping_t) :: mapping
        type(frame_t) :: frame
        character(:),allocatable :: error,name
        logical :: changed
        integer :: frame_id,texture,member
        integer,allocatable :: group_id,anchor
        type(studio_t),pointer :: s

        s=>callback_workspace(data)
        if(.not.associated(s))return
        associate(m=>s%material)
            if(index<0.or.m%syncing.or.m%linked<=0.or.m%mode%currentIndex()/=3)return
            if(.not.material_target_current(s))return
            associate(item=>s%document%scene%library%items(m%linked))
                name=trim(item%name)
                mapping=item%mapping
                texture=item%texture
            end associate
            if(texture/=m%texture%currentIndex())then
                call set_workspace_texture(s,changed,error,name,texture=m%texture%currentIndex())
            else
                ! Only a frame choice may recapture a placement. UV always starts in World.
                frame_id=-1
                if(mapping%projection/=m%projection%currentIndex())then
                    if(mapping%projection==projection_uv.or.m%projection%currentIndex()==projection_uv)frame_id=0
                    mapping%projection=m%projection%currentIndex()
                else if(mapping%repeat.neqv.(m%wrap%currentIndex()==0))then
                    mapping%repeat=m%wrap%currentIndex()==0
                else
                    frame_id=m%texture_frame%currentIndex()
                end if
                if(frame_id>=0)then
                    member=frame_id-s%document%frames%count()-1
                    if(member>0)then
                        group_id=s%selected_multipatch
                        if(group_id<1.or.group_id>count_multipatches(s%document%multipatches))return
                        associate(members=>s%document%multipatches%groups(group_id)%definition%members)
                            if(member>size(members))return
                            anchor=members(member)
                        end associate
                    else
                        group_id=0
                    end if
                    mapping%patch_local=member>=0
                    frame=s%document%frames%placement_at(merge(0,frame_id,mapping%patch_local))
                    mapping%origin=frame%origin
                    mapping%x=frame%axes(:,1)
                    mapping%y=frame%axes(:,2)
                end if
                call set_workspace_texture(s,changed,error,name,mapping=mapping,multipatch_id=group_id,anchor_patch=anchor)
            end if
            if(len(error)>0)then
                call sync_material_strip(s)
                call s%status%showMessage(error,4000,warning=.true.)
            end if
        end associate
    end subroutine

    subroutine field_space_changed(index,data)
        integer,intent(in) :: index
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s

        s=>callback_workspace(data)
        if(.not.associated(s))return
        if(index<0.or.s%material%syncing.or.s%material%formula_text=='')return
        call finish_texture_formula(data)
    end subroutine

    subroutine finish_texture_formula(data)
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s
        character(:),allocatable :: text,name,error
        type(texture_mapping_t) :: mapping
        logical :: changed,volume
        integer :: count,status
        character(:),allocatable :: pixels

        s=>callback_workspace(data)
        if(.not.associated(s))return
        if(.not.material_target_current(s))return
        associate(m=>s%material)
            if(m%syncing.or.m%linked<=0.or.m%mode%currentText()/='Field')return
            text=trim(adjustl(m%formula%text()))
            mapping=s%document%scene%library%items(m%linked)%mapping
            volume=m%field_space%currentIndex()==1
            if(text==''.and.m%formula_text=='')return
            pixels=trim(adjustl(m%field_pixels%text()))
            status=1
            if(verify(pixels,'0123456789')==0)read(pixels,*,iostat=status)count
            name=trim(s%document%scene%library%items(m%linked)%name)
            if(len(text)==0)then
                call set_workspace_texture(s,changed,error,name,texture=0)
            else if(status/=0)then
                error='Enter the number of pixels per side as a positive integer.'
            else
                if(mapping%projection==projection_uvw)mapping=texture_mapping_t()
                if(volume)mapping=texture_mapping_t(projection=projection_uvw,repeat=.false.)
                call set_workspace_texture(s,changed,error,name,mapping=mapping,field=text,pixels=count)
            end if
            if(len(error)>0)then
                call sync_material_strip(s)
                call s%status%showMessage(error,5000,warning=.true.)
            end if
            call show_material_value(m%field_pixels,integer_text(field_resolution( &
                s%document%scene%library%items(m%linked),s%document%scene%textures)))
            call show_material_value(m%formula,trim(m%formula_text))
        end associate
    end subroutine

    subroutine finish_mapping_field(data)
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s
        type(texture_mapping_t) :: mapping
        character(:),allocatable :: text,error,name
        real(dp) :: value
        integer :: i
        logical :: changed

        s=>callback_workspace(data)
        if(.not.associated(s))return
        associate(m=>s%material)
            if(.not.material_target_current(s).or.m%syncing.or.m%linked<=0)return
            do i=1,size(m%mapping)
                text=trim(adjustl(m%mapping(i)%text()))
                if(text/=m%mapping_text(i))exit
            end do
            if(i>size(m%mapping))return
            error='Enter a finite number.'
            if(parse_parameter_number(s%widgets%interval_validator,text,value))then
                name=trim(s%document%scene%library%items(m%linked)%name)
                mapping=s%document%scene%library%items(m%linked)%mapping
                select case(i)
                case(1,2)
                    mapping%scale(i)=value
                case(3,4)
                    mapping%offset(i-2)=value
                case default
                    mapping%angle=value*radians_per_degree
                end select
                call set_workspace_texture(s,changed,error,name,mapping=mapping)
            end if
            call show_material_value(m%mapping(i),trim(m%mapping_text(i)))
            if(len(error)>0)call s%status%showMessage(error,4000,warning=.true.)
        end associate
    end subroutine

    subroutine choose_texture_image(data)
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s

        s=>callback_workspace(data)
        if(.not.associated(s))return
        if(associated(s%material%job))then
            s%material%cancelled=.true.
            call s%status%endProgress(s%material%progress)
            call s%status%showMessage('Texture import cancelled',3000)
        else
            call import_workspace_texture(s)
        end if
    end subroutine

    logical function texture_target_current(s,job) result(current)
        type(studio_t),intent(in) :: s
        type(texture_import_job),intent(in) :: job

        current=.false.
        if(.not.material_target_current(s).or.s%material%cancelled)return
        if(s%document%document_revision/=job%document.or.any(s%material%target/=job%target))return
        if(s%material%linked/=job%slot.or.s%material%face%currentIndex()/=job%face)return
        if(document_undo_stamp(s%document)/=job%stamp)return
        if(job%slot>material_slots(s%document%scene%library))return
        current=s%document%scene%library%items(job%slot)%name==job%name
    end function

    module procedure import_workspace_texture
        type(texture_import_job),pointer :: job

        associate(m=>s%material)
            if(.not.material_target_current(s).or.m%linked<=0.or.associated(m%job))return
            allocate(job)
            job%document=s%document%document_revision
            job%stamp=document_undo_stamp(s%document)
            job%slot=m%linked
            job%target=m%target
            job%face=m%face%currentIndex()
            job%name=trim(s%document%scene%library%items(m%linked)%name)
            m%cancelled=.false.
            if(present(path))then
                job%path=path
            else
                job%path=QFileDialog_getOpenFileName('Import texture',filter='Images (*.png *.jpg *.jpeg *.PNG *.JPG *.JPEG)',parent=s%window)
            end if
            if(len_trim(job%path)==0.or..not.texture_target_current(s,job))then
                deallocate(job)
                return
            end if
            if(.not.start_texture_worker(s,job))then
                deallocate(job)
                call s%status%showMessage('Unable to start texture import.',4000,warning=.true.)
                return
            end if
            call m%import_image%setText('Cancel')
            call m%import_image%setAccessibleName('Cancel texture import')
            call s%status%beginProgress(progress_texture,'Reading texture',m%progress,cancellable=.true.)
        end associate
    end procedure import_workspace_texture

    logical function start_texture_worker(s,job) result(started)
        type(studio_t),intent(inout) :: s
        type(texture_import_job),pointer,intent(inout) :: job

        associate(m=>s%material)
            m%worker=QThread_create(decode_texture,job)
            started=.not.m%worker%isNull()
            if(.not.started)return
            m%job=>job
            call m%worker%start()
            call m%collect%start(30)
        end associate
    end function

    subroutine decode_texture(data)
        class(*),intent(inout),optional :: data
        select type(job=>data)
        type is(texture_import_job)
            if(job%compressing)then
                call compress_import(job%image)
            else if(job%verifying)then
                call verify_texture_match(job%image)
            else
                call load_texture(job%path,job%image,job%error)
            end if
        end select
    end subroutine

    subroutine collect_texture(data)
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s

        s=>callback_workspace(data)
        if(.not.associated(s))return
        if(.not.associated(s%material%job))return
        if(s%project_io_busy.or.s%project_tabs%changing)return
        if(s%material%worker%isRunning())return
        call finish_texture_import(s,shutdown=.false.)
    end subroutine

    subroutine publish_texture_backup(s,job)
        type(studio_t),intent(inout) :: s
        type(texture_import_job),intent(inout) :: job
        integer :: i

        ! A tab switch advances the document revision, including on return.
        ! Only the store that accepted this single in-flight job has a pending slot.
        call release_unused_textures(s%document%scene,job%image)
        if(.not.backup_pending(job%image))return
        if(.not.allocated(s%project_tabs%items))return
        do i=1,size(s%project_tabs%items)
            if(.not.allocated(s%project_tabs%items(i)%document))cycle
            associate(doc=>s%project_tabs%items(i)%document)
                call release_unused_textures(doc%scene,job%image)
                if(.not.backup_pending(job%image))return
            end associate
        end do
    end subroutine

    module procedure finish_texture_import
        type(texture_import_job),pointer :: job
        character(:),allocatable :: error
        logical :: changed

        associate(m=>s%material)
            if(.not.associated(m%job))return
            call m%collect%stop()
            call m%worker%wait()
            call m%worker%delete()
            job=>m%job
            nullify(m%job)
            if(job%compressing)then
                if(.not.shutdown)then
                    call publish_texture_backup(s,job)
                    call m%import_image%setEnabled(.true.)
                end if
            else if(.not.shutdown)then
                if(texture_target_current(s,job))then
                    error='Unable to start texture import.'
                    if(allocated(job%error))error=job%error
                    if(len(error)==0.and..not.job%verifying)then
                        job%verifying=stage_texture_match(s%document%scene%textures,job%image)
                        if(job%verifying)then
                            if(start_texture_worker(s,job))return
                            error='Unable to verify the cached texture.'
                        end if
                    end if
                    changed=.false.
                    if(len(error)==0)call set_workspace_texture(s,changed,error,job%name,image=job%image)
                    if(changed.and.backup_pending(job%image))then
                        job%compressing=.true.
                        if(start_texture_worker(s,job))then
                            call s%status%updateProgress(m%progress,label='Compressing texture',cancellable=.false.)
                            call m%import_image%setEnabled(.false.)
                        else
                            call publish_texture_backup(s,job)
                        end if
                    end if
                    if(len(error)>0)call s%status%showMessage(error,5000,warning=.true.)
                end if
                call m%import_image%setText('Import…')
                call m%import_image%setAccessibleName('Import texture image')
                if(associated(m%job))return
            end if
            call s%status%endProgress(m%progress)
            deallocate(job)
        end associate
    end procedure finish_texture_import

    subroutine material_page_changed(index,data)
        integer,intent(in) :: index
        class(*),intent(inout),optional :: data
        select type(s=>data)
        type is(studio_t)
            if(index<0.or.s%material%syncing)return
            call sync_material_strip(s)
            if(.not.s%material%active)return
            if(s%material%lighting)then
                select case(index)
                case(0)
                    call s%status%showMessage('Add a light or edit its properties using numbers and project parameters.',4500)
                case(1)
                    call s%status%showMessage('Adjust the key and exposure. Reset keeps the other lights.',4500)
                case(2)
                    call s%status%showMessage('Select HDR for white balance and highlight compression. Adjust EV in Key light.',5000)
                case(3)
                    call s%status%showMessage('Set sky colors or import an HDR map. Enable the environment and select its contributions.',5000)
                case default
                    return
                end select
                return
            end if
            if(s%material%mode%currentText()=='Detail')then
                if(s%document%scene%library%items(s%material%linked)%texture==0)then
                    call s%status%showMessage('Choose an image in Texture or enter a Field to enable map channels.',5000)
                else
                    call s%status%showMessage('All maps share one texture. Scale multiplies the channel. Use Links for parameters.',5000)
                end if
                return
            end if
            if(s%material%mode%currentText()=='Field')then
                call s%status%showMessage('Enter grayscale from 0 to 1 in UV or UVW. A field replaces the current image.',5000)
                return
            end if
            select case(s%material%mode%currentIndex())
            case(1)
                if(s%material%linked<=0)call s%status%showMessage('Create or assign a project material to edit textures and parameter links.',4500)
            case(3)
                if(s%material%projection%currentIndex()==projection_uvw)then
                    call s%status%showMessage(trim(projection_hints(projection_uvw)),4500)
                else
                    call s%status%showMessage('Import or select an image. Adjust size, offset and rotation in Mapping.',4500)
                end if
            case(4)
                call s%status%showMessage('Enter positive tile sizes. Offsets are fractions of a tile.',4500)
            case default
                return
            end select
        end select
    end subroutine

    logical function material_target_current(s) result(current)
        type(studio_t),intent(in) :: s
        current=.false.
        if(.not.s%material%active.or.s%material%lighting.or.s%home_active.or.s%selected_mesh>0)return
        if(s%selection%count()>1.or.s%material%batch%count()>1)then
            if(.not.s%material%batch%matches(s%selection))return
        else if(s%selection%is_set().and.s%selection%count()==0)then
            return
        end if
        if(s%material%document/=s%document%document_revision)return
        current=all(s%material%target==[s%entity_kind,selected_patch_id(s),s%selected_multipatch])
    end function

    subroutine sync_material_pages(s,kind,side)
        type(studio_t),intent(inout) :: s
        integer,intent(in) :: kind,side
        character(:),allocatable :: title
        integer :: i,page,id

        associate(m=>s%material,library=>s%document%scene%library)
            id=m%linked
            page=m%mode%currentIndex()
            ! Mapping appears only for a tile. Preserve the logical pages
            ! that follow it when an image or field is added or cleared.
            if(m%mode%currentText()=='Field')page=5
            if(m%mode%currentText()=='Detail')page=10
            title='Local values'
            if(id<0)title='Mixed links'
            if(side>0)title=trim(boundary_side_label(side))//' · Inherit'
            if(id>0)then
                title='Shared · '//trim(library%items(id)%name)
                if(side>0)title=trim(boundary_side_label(side))//' · '//title
            end if
            if(m%mode%itemText(0)/=title)then
                call m%mode%removeItem(0)
                call m%mode%insertItem(0,title)
                call set_status_hint(m%mode,title//' · Shared edits affect every assigned patch and face.')
            end if
            if(id>0)then
                if(m%mode%count()==2)then
                    call m%mode%addItems([character(7)::'Links','Texture','Field','Detail'])
                end if
                if(library%items(id)%texture>0.and.library%items(id)%mapping%projection/=projection_uvw)then
                    if(m%mode%itemText(4)/='Mapping')call m%mode%insertItem(4,'Mapping')
                else if(m%mode%itemText(4)=='Mapping')then
                    call m%mode%removeItem(4)
                    if(page==4)page=3
                end if
            else
                do while(m%mode%count()>2)
                    call m%mode%removeItem(2)
                end do
            end if
            if(kind==1.or.(id<=0.and.page>=2))page=0
            if(page/=4)m%mapping_text=''
            if(page/=10)m%detail_index=0
            call m%mode%setFixedWidth(merge(106,126,page>=3))
            call m%mode%setVisible(kind>1)
            if(page==10)then
                call m%mode%setCurrentText('Detail')
            else if(page==5)then
                call m%mode%setCurrentText('Field')
            else
                call m%mode%setCurrentIndex(page)
            end if
            if(page==5)then
                if(.not.m%field_pixels%hasFocus())then
                    call show_material_value(m%field_pixels,integer_text(field_resolution(library%items(id),s%document%scene%textures)))
                end if
                ! An empty field may already have a coordinate choice waiting for the first formula.
                if(library%items(id)%field/=''.or.m%formula_text/=''.or..not.m%pages(6)%isVisible())then
                    call m%field_space%setCurrentIndex(merge(1,0,library%items(id)%mapping%projection==projection_uvw))
                end if
                if(m%formula_text/=library%items(id)%field.or..not.m%pages(6)%isVisible())then
                    m%formula_text=library%items(id)%field
                    call show_material_value(m%formula,trim(m%formula_text))
                end if
            else if(page==10)then
                call sync_detail_controls(s)
            else if(page>=3)then
                call sync_texture_controls(s,page)
            end if
            do i=1,size(m%pages)
                call m%pages(i)%setVisible(i==page+1)
            end do
            if(page==1)then
                call m%face%setVisible(kind==3.and.s%selected_multipatch==0.and.s%selection%count()<=1)
                call m%choice%clear()
                do i=1,material_slots(library)
                    if(library%items(i)%name/='')call m%choice%addItem(trim(library%items(i)%name))
                end do
                if(id>0)call m%choice%setCurrentText(trim(library%items(id)%name))
                call set_status_hint(m%choice,'Assign or create a material to edit its texture and parameter links.')
                call m%attach%setEnabled(m%choice%count()>0)
                call m%remove%setEnabled(m%choice%count()>0)
                call m%rename%setEnabled(m%choice%count()>0)
                call m%detach%setEnabled(id/=0)
                call m%create%setEnabled(id>=0)
                if(side>0)then
                    call m%detach%setText('Clear')
                    call set_status_hint(m%detach,'Clear the face override to inherit the volume appearance.')
                else
                    call m%detach%setText('Detach')
                    call set_status_hint(m%detach,'Keep local color and finish. Detaching removes texture, maps and optics.')
                end if
            else if(page==2)then
                call sync_material_parameters(s,library%items(id)%bindings(m%channel%currentIndex()+1))
            end if
        end associate
    end subroutine

    subroutine sync_material_parameters(s,binding)
        type(studio_t),intent(inout) :: s
        integer,intent(in) :: binding
        integer :: i,n,j,channel
        character(:),allocatable :: quantity,hint
        logical :: unavailable
        associate(m=>s%material,c=>s%document%patches,item=>s%document%scene%library%items(s%material%linked))
            channel=m%channel%currentIndex()+1
            quantity=trim(material_quantity(channel,item%mapping%projection))
            select case(linked_channels(channel))
            case('tile_u','tile_v')
                hint='Use a positive '//quantity//' for this projection’s tile size.'
            case('offset_u','offset_v')
                hint='Use a Number for offset in tiles.'
            case('rotation')
                hint='Use an Angle for texture rotation.'
            case('absorption_distance')
                hint='Use a Length for absorption distance. Zero disables tint.'
            case('ior')
                hint='Use a Number from 1 to 4 for index of refraction.'
            case default
                hint='Use a Number from 0 to 100. Scales are multipliers. Other properties use percent.'
            end select
            call m%parameter%setAccessibleName('Project '//quantity//' parameter')
            call set_status_hint(m%link,hint//' Literal unlinks.')
            n=0
            if(allocated(c%design))n=c%design%model%feature_count()
            unavailable=channel>size(material_channels).and.(item%texture==0.or.item%mapping%projection==projection_uvw)
            if(unavailable)then
                hint='Assign a texture and choose a tile projection to link its mapping.'
                n=0
                call s%status%showMessage(hint,4500)
            end if
            if(allocated(m%parameter_ids))deallocate(m%parameter_ids)
            allocate(m%parameter_ids(0:n),source=0)
            call m%parameter%clear()
            call m%parameter%addItem('Literal')
            j=0
            do i=1,n
                if(.not.material_parameter(c%design,i,channel,item%mapping%projection))cycle
                j=j+1
                m%parameter_ids(j)=c%design%persistent_id(i)
                call m%parameter%addItem(c%design%model%name(i))
                if(m%parameter_ids(j)==binding)call m%parameter%setCurrentIndex(j)
            end do
            call m%link%setEnabled(j>0)
            if(j==0.and..not.unavailable)then
                call s%status%showMessage('Create a '//quantity//' in Model → Parameters to link a property.',4500)
            end if
        end associate
    end subroutine

    module procedure sync_material_strip
        integer,allocatable :: targets(:,:)
        character(:),allocatable :: name
        integer :: kind,first(6),item(6),i,side,fields(appearance_fields)
        logical :: mixed(4),editable(4)
        character(7) :: display(4)

        associate(m=>s%material)
            if(.not.m%active.or.m%syncing)return
            ! Invalidate permanently even if Redo or a later selection restores the same target.
            if(associated(m%job))then
                if(.not.texture_target_current(s,m%job))m%cancelled=.true.
            end if
            if(m%lighting)then
                m%active=.not.s%home_active.and.m%document==s%document%document_revision
                if(m%active)then
                    m%syncing=.true.
                    call sync_lighting_page(s)
                    m%syncing=.false.
                else
                    call sync_tool_row(s)
                end if
                return
            end if
            m%active=material_target_current(s)
            if(m%active)then
                call material_selection(s,targets,name)
                m%active=allocated(targets)
            end if
            if(.not.m%active)then
                call sync_tool_row(s)
                return
            end if
            ! Leave mixed and inherited properties blank. Only the edited field is committed.
            mixed=.false.
            side=m%face%currentIndex()
            do i=1,size(targets,2)
                call get_studio_material(s%document%scene,targets(1,i),targets(2,i),item(:3),item(4),item(5),item(6),side)
                fields=scene_patch_appearance(s%document%scene,targets(1,i),targets(2,i))
                if(i==1)then
                    first=item
                    m%linked=fields(8+side)
                end if
                if(m%linked/=fields(8+side))m%linked=-1
                mixed(1)=mixed(1).or.any(item(:3)/=first(:3))
                mixed(2:)=mixed(2:).or.item(4:)/=first(4:)
                if(all(mixed).and.m%linked<0)exit
            end do
            display=''
            if(.not.mixed(1))write(display(1),'("#",3z2.2)')first(:3)
            first(4)=nint(first(4)*100.0_dp/255)
            do i=2,size(display)
                if(.not.mixed(i).and.first(i+2)>=0)display(i)=integer_text(first(i+2))
            end do

            ! A refresh from another command must not erase a field being typed.
            m%syncing=.true.
            kind=minval(targets(1,:))
            call sync_material_pages(s,kind,side)
            editable=m%linked>=0.and.(side==0.or.m%linked>0)
            if(m%linked>0)editable(2:)=s%document%scene%library%items(m%linked)%bindings(:3)==0
            call m%swatch%setEnabled(editable(1))
            if(display(1)/=m%displayed(1))then
                if(mixed(1))then
                    call m%swatch%setStyleSheet('')
                else
                    call m%swatch%setStyleSheet('background-color:'//display(1)//';')
                end if
            end if
            do i=1,size(m%field)
                call m%field(i)%setPlaceholderText(merge('Mixed','Auto ',mixed(i)))
                call m%field(i)%setEnabled(editable(i).and.(i<=2.or.kind>1))
                if(display(i)/=m%displayed(i))call m%field(i)%setText(trim(display(i)))
            end do
            m%displayed=display
            m%syncing=.false.
        end associate
    end procedure sync_material_strip

    module procedure change_material
        integer :: opacity
        logical :: changed

        if(command/=translucent_command)then
            error=''
            s%material%syncing=.true.
            associate(m=>s%material)
                m%lighting=command==lighting_command.or.command==lighting_output_command
                call m%mode%clear()
                if(m%lighting)then
                    call m%mode%setAccessibleName('Lighting page')
                    call m%mode%addItems([character(11)::'Sources','Key light','Output','Environment'])
                    if(command==lighting_output_command)call m%mode%setCurrentIndex(2)
                    call m%mode%setFixedWidth(132)
                    call m%mode%show()
                    call set_status_hint(m%mode,'Manage project lights, the key light, output and environment.')
                    m%source_id=0
                else
                    call m%mode%setAccessibleName('Material editor page')
                    call m%mode%addItems([character(7)::'Values','Library'])
                end if
            end associate
            call s%material%face%setCurrentIndex(0)
            call s%material%name%clear()
            call s%material%texture%clear()
            s%material%mapping_text=''
            s%material%syncing=.false.
            if(associated(s%material%job))s%material%cancelled=.true.
            s%material%displayed='?'
            s%material%document=s%document%document_revision
            s%material%target=[s%entity_kind,selected_patch_id(s),s%selected_multipatch]
            call s%material%batch%reset()
            if(.not.s%material%lighting.and.s%selection%count()>1)s%material%batch=s%selection
            s%material%active=.true.
            call sync_material_strip(s)
            call sync_tool_row(s)
        else
            opacity=focused_opacity(s)
            call set_workspace_material(s,changed,error,opacity=merge(255,112,opacity<255))
            if(len(error)>0)call refresh_edit_actions(s)
        end if
    end procedure change_material

    subroutine dismiss_material(data)
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s
        s=>callback_workspace(data)
        if(.not.associated(s))return
        s%material%active=.false.
        if(associated(s%material%job))s%material%cancelled=.true.
        call sync_tool_row(s)
        call s%surface%setFocus()
    end subroutine

    subroutine create_material(data)
        class(*),intent(inout),optional :: data
        call change_library(data,'create')
    end subroutine

    subroutine assign_material(data)
        class(*),intent(inout),optional :: data
        call change_library(data,'assign')
    end subroutine

    subroutine rename_material(data)
        class(*),intent(inout),optional :: data
        call change_library(data,'rename')
    end subroutine

    subroutine remove_material(data)
        class(*),intent(inout),optional :: data
        call change_library(data,'remove')
    end subroutine

    subroutine detach_material(data)
        class(*),intent(inout),optional :: data
        call change_library(data,'detach')
    end subroutine

    subroutine link_material(data)
        class(*),intent(inout),optional :: data
        call change_library(data,'bind')
    end subroutine

    subroutine change_library(data,operation)
        class(*),intent(inout),optional :: data
        character(*),intent(in) :: operation
        type(studio_t),pointer :: s
        integer,allocatable :: face,parameter
        integer :: side,index
        logical :: changed
        character(:),allocatable :: error,name,action,channel,new_name

        s=>callback_workspace(data)
        if(.not.associated(s))return
        if(.not.material_target_current(s))return
        associate(m=>s%material)
            side=m%face%currentIndex()
            action=operation
            select case(operation)
            case('create')
                name=trim(adjustl(m%name%text()))
                if(side>0)face=side
            case('assign','remove','rename')
                name=m%choice%currentText()
                if(operation=='rename')new_name=trim(adjustl(m%name%text()))
                if(side>0.and.operation=='assign')face=side
            case('detach','reset')
                if(side>0)then
                    action='reset'
                    face=side
                end if
            case('bind')
                if(m%linked<=0.or..not.allocated(m%parameter_ids))return
                index=m%parameter%currentIndex()
                if(index<0.or.index>ubound(m%parameter_ids,1))return
                name=trim(s%document%scene%library%items(m%linked)%name)
                parameter=m%parameter_ids(index)
                channel=trim(linked_channels(m%channel%currentIndex()+1))
            case default
                return
            end select
            call set_workspace_material(s,changed,error,action=action,name=name,face=face,channel=channel, &
                parameter=parameter,new_name=new_name)
            if(.not.changed)return
            if(operation=='create'.or.operation=='rename')call m%name%clear()
            if(operation=='rename')then
                call m%choice%setCurrentText(new_name)
            else if(operation/='remove')then
                call m%mode%setCurrentIndex(0)
            end if
        end associate
    end subroutine

    subroutine edit_material_value(s,changed,error,rgb,opacity,metallic,roughness,detail)
        type(studio_t),target,intent(inout) :: s
        logical,intent(out) :: changed
        character(:),allocatable,intent(out) :: error
        integer,intent(in),optional :: rgb(3),opacity,metallic,roughness
        type(material_detail_edit),intent(in),optional :: detail
        character(:),allocatable :: name,action

        if(s%material%linked>0)then
            action='edit'
            name=trim(s%document%scene%library%items(s%material%linked)%name)
        end if
        call set_workspace_material(s,changed,error,rgb,opacity,metallic,roughness,action=action,name=name,detail=detail)
    end subroutine

    subroutine reset_material(data)
        class(*),intent(inout),optional :: data
        call change_library(data,'reset')
    end subroutine

    subroutine choose_material_color(data)
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s
        type(QColor) :: color
        logical :: changed
        character(:),allocatable :: error

        s=>callback_workspace(data)
        if(.not.associated(s))return
        if(.not.material_target_current(s))return
        color=QColorDialog_getColor(QColor(trim(s%material%displayed(1))),title='Base color',parent=s%window)
        if(.not.color%isValid().or..not.material_target_current(s))return
        call edit_material_value(s,changed,error,rgb=[color%r,color%g,color%b])
    end subroutine

    subroutine finish_material_field(data)
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s
        type(QColor) :: color
        integer :: i,value,status
        logical :: changed
        character(:),allocatable :: text,error

        s=>callback_workspace(data)
        if(.not.associated(s))return
        if(.not.material_target_current(s).or.s%material%syncing)return
        associate(m=>s%material)
            do i=1,size(m%field)
                text=trim(adjustl(m%field(i)%text()))
                if(text/=m%displayed(i))exit
            end do
            if(i>size(m%field))return
            changed=.false.
            if(i==1)then
                color=QColor(text)
                error='Enter a color as #RRGGBB.'
                if(len(text)==7.and.index(text,'#')==1.and.color%isValid())then
                    call edit_material_value(s,changed,error,rgb=[color%r,color%g,color%b])
                end if
            else
                error='Enter a whole percentage from 0 to 100.'
                if(len(text)>0.and.len(text)<=3.and.verify(text,'0123456789')==0)then
                    read(text,*,iostat=status)value
                    if(status==0.and.value<=100)then
                        select case(i)
                        case(2)
                            call edit_material_value(s,changed,error,opacity=nint(value*255.0_dp/100))
                        case(3)
                            call edit_material_value(s,changed,error,metallic=value)
                        case default
                            call edit_material_value(s,changed,error,roughness=value)
                        end select
                    end if
                end if
            end if
            if(.not.changed)call m%field(i)%setText(trim(m%displayed(i)))
            if(len(error)>0)call s%status%showMessage(error,4000,warning=.true.)
        end associate
    end subroutine

    module procedure generate_workspace_mesh
        type(document_mesh_job),target :: job
        type(debug) :: diagnostic
        type(mesh_source_t) :: source
        type(mesh_publication_t) :: published
        character(:),allocatable :: error
        type(mesh_sizing_t) :: sizing
        integer,allocatable :: cells(:),member_counts(:,:)
        logical :: connected,default_sizing

        if(present(mesh_id))mesh_id=0
        if(present(failure))failure=''
        if(present(source_override))then
            source=source_override
        else
            source=mesh_source_selection(s)
        end if
        if(source%assembly_id>0)then
            call refresh_multipatch(s%document%multipatches,source%assembly_id,.false.,catalog=s%document%patches)
        end if
        connected=.false.
        if(source%mesh_id>0.and.source%mesh_id<=s%document%mesh_count())then
            connected=allocated(s%document%meshes(source%mesh_id)%connected_cells)
        end if
        default_sizing=.not.(present(requested_cells).or.present(patch_cells).or.present(target_size))
        if(present(prepared_sizing))then
            sizing=prepared_sizing
            connected=sizing%conforming
        else if(default_sizing)then
            if(s%selection%is_set())then
                if(s%selection%count()/=1)then
                    call missing_mesh_source(diagnostic)
                    error=trim(diagnostic%get_message())
                    if(present(failure))failure=error
                    if(present(issue))issue=diagnostic
                    call show_mesh_diagnostic(s,error,diagnostic)
                    return
                end if
            end if
            sizing=mesh_sizing(s,source)
            connected=sizing%conforming
        else
            sizing%synchronize=source%match_counts(s%document,present(target_size))
        end if
        if(present(conforming))connected=conforming
        if(present(target_size))sizing%target_size=target_size
        if(present(synchronize))sizing%synchronize=synchronize
        if(present(target_size).or.sizing%target_size>0.0_dp)then
            error=''
            if(.not.allocated(sizing%preview_revisions))then
                call request_document_mesh_cells(s%document,source,sizing%target_size,sizing%cells,error,diagnostic)
            else if(.not.mesh_preview_current(s,source,sizing%preview_revisions))then
                call stale_mesh_source(diagnostic)
                error=trim(diagnostic%get_message())
            end if
            if(len(error)>0)then
                if(present(failure))failure=error
                if(present(issue))issue=diagnostic
                call show_mesh_diagnostic(s,error,diagnostic)
                return
            end if
            sizing%per_patch=source%assembly_id>0
        end if
        if(present(requested_cells))then
            cells=requested_cells
        else if(present(patch_cells))then
            allocate(cells(0))
        else if(allocated(sizing%cells))then
            if(size(sizing%cells,2)>0)cells=sizing%cells(:,1)
            if(sizing%per_patch)member_counts=sizing%cells
        end if
        if(.not.allocated(cells))allocate(cells(0))
        if(present(patch_cells))member_counts=patch_cells
        call prepare_document_mesh(s%document,source,cells,connected,job,error,member_counts, &
            sizing%target_size,sizing%synchronize,sizing%rule)
        if(len(error)==0)then
            call run_workspace_worker(s,'Generating mesh',build_mesh_offscreen,job)
            error=job%error
        end if
        if(len(error)==0)call publish_document_mesh(s%document,source,job%sample%mesh,s%selected_mesh,published,error,job%diagnostic)
        diagnostic=job%diagnostic
        if(len(error)>0)then
            if(present(failure))failure=error
            if(present(issue))issue=diagnostic
            call show_mesh_diagnostic(s,error,diagnostic)
            return
        end if

        if(present(mesh_id))mesh_id=published%id
        if(.not.allocated(member_counts).and.sizing%target_size<=0.0_dp)s%widgets%mesh_divisions(:source%kind,source%kind)=cells
        call show_generated_mesh(s,source,published)
    end procedure generate_workspace_mesh

    subroutine show_generated_mesh(s,source,published)
        type(studio_t),intent(inout) :: s
        type(mesh_source_t),intent(in) :: source
        type(mesh_publication_t),intent(in) :: published
        integer :: i
        character(:),allocatable :: caption
        s%display%meshes=.true.
        caption='Generated '
        if(published%remeshed)then
            caption='Remeshed · '
            s%mesh_cell=0
            call reconcile_remeshed_selection(s,source%mesh_id,published)
            do i=size(published%removed_ids),1,-1
                call adjust_mesh_selection_after_removal(s,published%removed_ids(i))
            end do
            if(size(published%removed_ids)>0)call rebuild_project_tree(s)
        end if
        call clear_studio_diagnostic(s,'mesh')
        call refresh_studio_diagnostics(s)
        call clamp_mesh_layer(s)
        call sync_project_meshes(s)
        call s%widgets%project_browser%mesh_branch%setExpanded(.true.)
        call sync_patch_visibility_button(s)
        call update_mesh_ribbon(s)
        call refresh_edit_actions(s)
        call sync_project_title(s)
        call refresh_workspace_status(s)
        call s%status%showMessage(caption//integer_text(published%cells)//' cells · Scene → Meshes',6000)
        call repaint_all(s)
    end subroutine show_generated_mesh

    subroutine reconcile_remeshed_selection(s,previous_id,published)
        use forcad_studio_selection, only: move_unique_targets
        type(studio_t), intent(inout) :: s
        integer, intent(in) :: previous_id
        type(mesh_publication_t), intent(in) :: published
        logical, allocatable :: keep(:)
        type(selection_target_t), allocatable :: items(:)
        integer :: i,latest

        if(s%selection%count()==0)return
        latest=0
        call s%selection%move_to(items)
        allocate(keep(size(items)),source=.true.)
        do i=1,size(items)
            if(items(i)%category/=selection_mesh)cycle
            if(items(i)%id==previous_id.or.any(published%removed_ids==items(i)%id))then
                items(i)=selection_target_t(selection_mesh,published%id)
                if(latest>0)keep(latest)=.false.
                latest=i
            else
                items(i)%id=items(i)%id-count(published%removed_ids<items(i)%id)
            end if
        end do
        if(.not.all(keep))items=pack(items,keep)
        call move_unique_targets(items,s%selection)
    end subroutine reconcile_remeshed_selection

    module procedure begin_mesh_sizing
        type(debug) :: issue
        type(mesh_source_t) :: source
        type(mesh_sizing_t) :: settings
        logical :: can_join,start_with_target

        source=mesh_source_selection(s)
        if(source%assembly_id>0)then
            call refresh_multipatch(s%document%multipatches,source%assembly_id,.false.,catalog=s%document%patches)
        end if
        if(.not.mesh_source_available(s,source))return
        if(s%selection%is_set())then
            if(s%selection%count()/=1)then
                call missing_mesh_source(issue)
                call show_mesh_diagnostic(s,trim(issue%get_message()),issue)
                return
            end if
        end if
        settings=mesh_sizing(s,source)
        start_with_target=by_target_size
        if(present(generate))start_with_target=by_target_size.or.(generate.and.settings%target_size>0.0_dp)
        call require_mesh_joins(s%document,source,issue)
        can_join=issue%ok
        if(s%transform_mode>0)call on_transform_exit(s)
        call close_deformation_controls(s)
        call open_mesh_sizing(s,source,settings,can_join,start_with_target)
    end procedure begin_mesh_sizing

    ! Check validity only when the document changes. Camera motion, hovering
    ! and selection changes must not rescan the mesh parts or reset the delay.
    subroutine sync_mesh_updates(s)
        type(studio_t),intent(inout) :: s
        integer(int64) :: revisions(3)
        integer :: mode
        integer,allocatable :: stale(:)

        associate(q=>s%mesh_updates,r=>s%widgets%ribbon)
            if(q%idle%isNull())return
            revisions=mesh_update_revisions(s%document)
            if(all(q%observed==revisions))return
            q%observed=revisions
            call q%idle%stop()
            q%requested=.false.
            if(associated(q%job))q%cancelled=.true.
            stale=stale_mesh_ids(s%document)
            call r%update_meshes%setEnabled(size(stale)>0.and..not.associated(q%job))
            if(size(stale)==0)return
            mode=r%mesh_updates%currentIndex()
            if(mode==mesh_manual.or.mesh_update_stamp(s%document)==0)return
            call q%idle%start(merge(500,0,mode==mesh_deferred))
        end associate
    end subroutine

    subroutine change_simulation_updates(index,data)
        integer,intent(in) :: index
        class(*),optional,intent(inout) :: data
        type(studio_t),pointer :: s

        s=>callback_workspace(data)
        if(.not.associated(s))return
        if(index<mesh_manual.or.index>mesh_deferred)return
        if(.not.s%simulation%connected.or.index==s%simulation%policy)return
        call invoke_command(s,simulation_manual_command+index)
        if(index/=s%simulation%policy)call sync_simulation_controls(s)
    end subroutine

    subroutine change_mesh_updates(index,data)
        integer,intent(in) :: index
        class(*),optional,intent(inout) :: data
        select type(s=>data)
        type is(studio_t)
            if(index<mesh_manual.or.index>mesh_deferred)return
            s%mesh_updates%observed=-1
            call sync_mesh_updates(s)
            select case(index)
            case(mesh_automatic)
                call s%status%showMessage('Meshes update after each geometry edit',3500)
            case(mesh_deferred)
                call s%status%showMessage('Meshes update after a pause in editing',3500)
            case default
                call s%status%showMessage('Use Update stale to rebuild meshes after editing',3500)
            end select
        end select
    end subroutine

    subroutine request_mesh_updates(data)
        class(*),optional,intent(inout) :: data
        select type(s=>data)
        type is(studio_t)
            if(associated(s%mesh_updates%job))return
            if(s%mesh_tool%active)call close_mesh_sizing(s)
            s%mesh_updates%requested=.true.
            call s%mesh_updates%idle%start(0)
        end select
    end subroutine

    logical function mesh_updates_paused(s) result(paused)
        type(studio_t),intent(in) :: s
        paused=s%updating.or.s%project_io_busy.or.s%dragging.or.s%control_dragging.or.s%deformation%drag.or. &
            s%canvas_gesture%pointer_button/=Qt_NoButton.or.viewport_zoom_active(s)
    end function

    subroutine start_mesh_updates(data)
        class(*),optional,intent(inout) :: data
        select type(s=>data)
        type is(studio_t)
            associate(q=>s%mesh_updates,r=>s%widgets%ribbon)
                if(s%home_active.or.s%mesh_tool%active)return
                if(any(q%observed/=mesh_update_revisions(s%document)))then
                    call sync_mesh_updates(s)
                    return
                end if
                if(.not.q%requested.and.r%mesh_updates%currentIndex()==mesh_manual)return
                if(mesh_updates_paused(s).or.associated(s%mesh_tool%job).or.associated(q%job))then
                    call q%idle%start(80)
                    return
                end if
                allocate(q%job)
                call prepare_mesh_updates(s%document,.not.q%requested,q%job)
                q%requested=.false.
                q%cancelled=.false.
                if(size(q%job%ids)==0)then
                    deallocate(q%job)
                    return
                end if
                q%worker=QThread_create(rebuild_meshes_offscreen,q%job)
                if(q%worker%isNull())then
                    deallocate(q%job)
                    call report_mesh_worker_failure(s)
                    return
                end if
                call r%update_meshes%setEnabled(.false.)
                call q%worker%start()
                call q%collect%start(40)
                call s%status%beginProgress(progress_updates,'Updating meshes',q%progress)
            end associate
        end select
    end subroutine

    subroutine rebuild_meshes_offscreen(data)
        class(*),optional,intent(inout) :: data
        select type(job=>data)
        type is(mesh_update_batch)
            call run_mesh_updates(job)
        end select
    end subroutine

    subroutine collect_mesh_updates(data)
        type(debug) :: diagnostic
        class(*),optional,intent(inout) :: data
        type(mesh_publication_t) :: published
        integer,allocatable :: updated(:)
        character(:),allocatable :: error
        integer :: i
        logical :: discard

        select type(s=>data)
        type is(studio_t)
            associate(q=>s%mesh_updates,r=>s%widgets%ribbon)
                if(.not.associated(q%job))return
                if(q%worker%isRunning())then
                    if(size(q%job%ids)>1)then
                        !$omp atomic read
                        i=q%job%completed
                        call s%status%updateProgress(q%progress,int(100.0_dp*i/size(q%job%ids)))
                    end if
                    return
                end if
                call s%status%endProgress(q%progress)
                if(mesh_updates_paused(s))return
                call q%worker%wait()
                call q%worker%delete()
                call q%collect%stop()
                discard=q%cancelled.or.s%home_active.or.s%mesh_tool%active.or. &
                    any(q%job%revisions/=mesh_update_revisions(s%document))
                if(.not.discard)call publish_mesh_updates(s%document,q%job,s%selected_mesh,updated,error,diagnostic)
                deallocate(q%job)
                if(discard)then
                    call r%update_meshes%setEnabled(size(stale_mesh_ids(s%document))>0)
                    call sync_mesh_updates(s)
                    return
                end if
                if(size(updated)>0)then
                    ! A cell index is local to the old discretization.
                    if(any(updated==s%selected_mesh))s%mesh_cell=0
                    allocate(published%removed_ids(0))
                    do i=1,size(updated)
                        published%id=updated(i)
                        call reconcile_remeshed_selection(s,updated(i),published)
                    end do
                    call clamp_mesh_layer(s)
                    call clear_studio_diagnostic(s,'mesh')
                    call refresh_studio_diagnostics(s)
                    if(s%selected_mesh>0)then
                        call refresh_inspector(s)
                    else
                        call sync_project_meshes(s)
                        call sync_patch_visibility_button(s)
                        call refresh_edit_actions(s)
                        call sync_project_title(s)
                    end if
                    call refresh_workspace_status(s)
                    call repaint_all(s)
                    call s%status%showMessage('Meshes updated · '//integer_text(size(updated)),3500)
                else
                    call r%update_meshes%setEnabled(.true.)
                end if
                if(len(error)>0)call show_mesh_diagnostic(s,error,diagnostic)
            end associate
        end select
    end subroutine

    module procedure build_mesh_sizing_strip
        use qt, only: QSizePolicy_Fixed
        use forcad_studio_tool_style, only: tool_row,tool_field,exit_mesh
        type(QHBoxLayout) :: row,members
        type(QPushButton) :: dismiss
        type(QShortcut) :: shortcut
        type(QButtonGroup) :: method
        integer :: i
        character(3),parameter :: uvw='UVW'
        character(6),parameter :: keys(2)=[character(6)::'Return','Enter']
        associate(t=>s%mesh_tool)
            t%bar=QWidget(parent)
            associate(q=>s%mesh_updates,r=>s%widgets%ribbon)
                q%idle=QTimer(t%bar)
                call q%idle%setSingleShot(.true.)
                call q%idle%timeout%connect(start_mesh_updates,s)
                q%collect=QTimer(t%bar)
                call q%collect%timeout%connect(collect_mesh_updates,s)
                call r%mesh_updates%currentIndexChanged%connect(change_mesh_updates,s)
                call r%simulation_updates%currentIndexChanged%connect(change_simulation_updates,s)
                call sync_simulation_controls(s)
                call r%update_meshes%clicked%connect(request_mesh_updates,s)
            end associate
            call t%bar%setProperty('liveTool',.true.)
            call t%bar%setObjectName('studioMeshSizingStrip')
            row=QHBoxLayout(t%bar)
            call tool_row(row)

            method=QButtonGroup(t%bar)
            call method%setExclusive(.true.)
            t%by_cells=QPushButton('Cells',t%bar)
            call t%by_cells%setObjectName('studioMeshByCells')
            call t%by_cells%setCheckable(.true.)
            call method%addButton(t%by_cells,0)
            call row%addWidget(t%by_cells)
            t%physical=QPushButton('Size',t%bar)
            call t%physical%setObjectName('studioMeshBySize')
            call t%physical%setAccessibleName('Target cell size')
            call t%physical%setCheckable(.true.)
            call set_status_hint(t%physical,'Estimate cell counts from a physical length.')
            call method%addButton(t%physical,1)
            call row%addWidget(t%physical)
            t%member=QComboBox(t%bar)
            call t%member%setObjectName('studioMeshScope')
            call t%member%setAccessibleName('Mesh sizing scope')
            call t%member%setSizePolicy(QSizePolicy_Ignored,QSizePolicy_Fixed)
            call t%member%setMinimumWidth(108)
            call t%member%setMaximumWidth(200)
            call row%addWidget(t%member,2)
            call t%member%currentIndexChanged%connect(change_mesh_member,s)
            t%size=QLineEdit(parent=t%bar)
            t%validator=QRegularExpressionValidator(parameter_number_pattern,t%bar)
            t%linked=QPushButton('ƒx',t%bar)
            call t%linked%setObjectName('studioMeshLinked')
            call t%linked%setAccessibleName('Use parameter expressions for all patches')
            call t%linked%setCheckable(.true.)
            call t%linked%setFixedWidth(32)
            call set_status_hint(t%linked,'Link U, V and W divisions to project parameters across all patches.')
            call row%addWidget(t%linked)
            call connect_notification(t%linked%toggled,mesh_input_changed,s)
            call t%size%setObjectName('studioMeshTargetSize')
            call t%size%setAccessibleName('Target cell size')
            call t%size%setPlaceholderText('Length')
            call tool_field(t%size)
            call set_status_hint(t%size,'Enter a positive length in displayed units or a Length expression such as =Width/40.')
            call row%addWidget(t%size,1)
            t%caption=QLabel('',t%bar)
            call t%caption%setObjectName('studioToolCaption')
            call row%addWidget(t%caption)
            do i=1,3
                t%axes(i)=QLabel(uvw(i:i))
                call t%axes(i)%setProperty('probeAxis',uvw(i:i))
                t%counts(i)=QSpinBox(t%bar)
                call t%counts(i)%setAccessibleName(uvw(i:i)//' cells')
                call t%counts(i)%setObjectName('studioLiveCells'//uvw(i:i))
                call t%counts(i)%setSizePolicy(QSizePolicy_Ignored,QSizePolicy_Fixed)
                call t%counts(i)%setMinimumWidth(68)
                call t%counts(i)%setMaximumWidth(96)
                call t%counts(i)%setFixedHeight(26)
                call set_status_hint(t%counts(i),'Change '//uvw(i:i)//' cells for the active sizing scope.')
                call row%addWidget(t%axes(i))
                call row%addWidget(t%counts(i),1)
                t%formulas(i)=QLineEdit(parent=t%bar)
                call t%formulas(i)%setObjectName('studioMeshFormula'//uvw(i:i))
                call t%formulas(i)%setAccessibleName(uvw(i:i)//' cells expression')
                call tool_field(t%formulas(i))
                call set_status_hint(t%formulas(i),'Enter a whole number or a Number expression such as =Divisions*2.')
                call row%addWidget(t%formulas(i),1)
                call connect_notification(t%formulas(i)%textChanged,mesh_input_changed,s)
                call connect_notification(t%counts(i)%valueChanged,mesh_input_changed,s)
            end do
            t%coarser=QPushButton('',t%bar)
            call t%coarser%setIcon(line_icon(icon_mesh_coarser))
            call t%coarser%setAccessibleName('Coarser mesh')
            call t%coarser%setFixedWidth(30)
            call t%coarser%clicked%connect(coarsen_mesh,s)
            call row%addWidget(t%coarser)
            t%finer=QPushButton('',t%bar)
            call t%finer%setIcon(line_icon(icon_mesh_finer))
            call t%finer%setAccessibleName('Finer mesh')
            call t%finer%setFixedWidth(30)
            call t%finer%clicked%connect(refine_mesh,s)
            call row%addWidget(t%finer)
            t%assembly_row=QWidget(t%bar)
            members=QHBoxLayout(t%assembly_row)
            call members%setContentsMargins(0,0,0,0)
            call members%setSpacing(5)
            t%match_joins=QCheckBox('Match counts',t%assembly_row)
            call t%match_joins%setObjectName('studioMeshMatchCounts')
            call t%match_joins%setAccessibleName('Match counts')
            call set_status_hint(t%match_joins,'Match cell counts along connected patch directions.')
            call members%addWidget(t%match_joins)
            t%conforming=QCheckBox('Share nodes',t%assembly_row)
            call t%conforming%setObjectName('studioMeshShareNodes')
            call set_status_hint(t%conforming,'Give matching nodes on joined endpoints, edges or faces a common ID.')
            call members%addWidget(t%conforming)
            call row%addWidget(t%assembly_row)
            t%counts_label=QLabel('')
            call t%counts_label%setObjectName('studioMeshTotal')
            call row%addWidget(t%counts_label)
            call row%addStretch()
            dismiss=QPushButton('',t%bar)
            call dismiss%setObjectName('studioMeshSizingClose')
            call dismiss%setAccessibleName('Close mesh sizing')
            call set_status_hint(dismiss,'Exit mesh sizing · Esc')
            call s%strip%add_exit(dismiss,exit_mesh)
            call connect_notification(t%physical%toggled,mesh_method_changed,s)
            call connect_notification(t%size%textChanged,mesh_input_changed,s)
            call connect_notification(t%match_joins%toggled,mesh_input_changed,s)
            call connect_notification(t%conforming%toggled,mesh_input_changed,s)
            t%leave=>dismiss_mesh
            call dismiss%clicked%connect(dismiss_mesh,s)
            shortcut=QShortcut('Esc',t%bar)
            call shortcut%setContext(Qt_WidgetWithChildrenShortcut)
            call shortcut%activated%connect(dismiss_mesh,s)
            do i=1,size(keys)
                shortcut=QShortcut(trim(keys(i)),t%bar)
                call shortcut%setContext(Qt_WidgetWithChildrenShortcut)
                call shortcut%activated%connect(request_mesh,s)
            end do
            t%idle=QTimer(t%bar)
            call t%idle%setSingleShot(.true.)
            call t%idle%timeout%connect(request_mesh,s)
            t%collect=QTimer(t%bar)
            call t%collect%timeout%connect(collect_mesh,s)
            call layout%addWidget(t%bar)
            call t%bar%hide()
        end associate
    end procedure build_mesh_sizing_strip

    subroutine open_mesh_sizing(s,source,settings,can_join,physical)
        type(studio_t),intent(inout) :: s
        type(mesh_source_t),intent(in) :: source
        type(mesh_sizing_t),intent(in) :: settings
        logical,intent(in) :: can_join,physical
        integer :: j
        call close_mesh_sizing(s)
        call s%mesh_updates%idle%stop()
        s%mesh_updates%cancelled=.true.
        associate(t=>s%mesh_tool)
            t%sync=.true.
            t%active=.true.
            t%source=source
            t%cells=settings%cells
            t%unit=active_length_unit(s)
            t%stamp=document_undo_stamp(s%document)
            t%document=s%document%document_revision
            t%generation=s%document%mesh_generation
            t%synchronize=source%match_counts(s%document,physical)
            call t%match_joins%setVisible(can_join.and.source%kind>1)
            call t%match_joins%setChecked(t%synchronize)
            t%member_index=0
            call t%member%clear()
            call t%assembly_row%setVisible(source%assembly_id>0)
            if(source%assembly_id>0)then
                call t%member%addItem('All patches')
                call set_status_hint(t%member,'Choose all '//integer_text(size(source%members))//' patches or set counts for a single member.')
                do j=1,size(source%members)
                    call t%member%addItem(integer_text(j)//' · '//s%document%patches%patch_name(source%kind,source%members(j)))
                end do
            end if
            call set_mesh_counts(s,settings%cells)
            call t%conforming%setVisible(can_join)
            call t%conforming%setChecked(can_join.and.settings%conforming)
            call t%caption%setText(trim(unit_symbol(t%unit)))
            if(physical)then
                call t%physical%setChecked(.true.)
            else
                call t%by_cells%setChecked(.true.)
            end if
            call t%size%clear()
            if(settings%target_size>0)call t%size%setText(number_text(display_length(settings%target_size,s%document%model_unit,t%unit)))
            call t%linked%setChecked(allocated(settings%rule).and.settings%target_size<=0)
            do j=1,source%kind
                if(t%linked%isChecked())then
                    call t%formulas(j)%setText(trim(settings%rule%text(j)))
                else
                    call t%formulas(j)%setText(integer_text(settings%cells(j,1)))
                end if
            end do
            if(allocated(settings%rule).and.settings%target_size>0)call t%size%setText('='//trim(settings%rule%text(1)))
            if(physical.and.settings%target_size>0.and.s%document%mesh_valid(source%mesh_id))t%target_cells=t%cells
            call sync_tool_row(s)
            call s%surface%setFocus()
            call update_mesh_handle_patch(s)
            call mesh_strip_labels(s)
            t%sync=.false.
            if(.not.s%document%mesh_valid(source%mesh_id).and.t%finer%isEnabled())call t%idle%start(350)
            call s%surface%update()
        end associate
    end subroutine

    subroutine set_mesh_counts(s,counts)
        type(studio_t),intent(inout) :: s
        integer,intent(in) :: counts(:,:)
        integer :: i,limit
        logical :: mixed
        associate(t=>s%mesh_tool)
            limit=cad_topology%axis_cell_limit(t%source%kind,size(t%source%members))
            do i=1,t%source%kind
                mixed=t%member_index==0.and.any(counts(i,:)/=counts(i,1))
                call t%counts(i)%setProperty('specialValueText',trim(merge('Mixed','     ',mixed)))
                call t%counts(i)%setRange(merge(0,1,mixed),limit)
                call t%counts(i)%setValue(merge(0,counts(i,max(1,t%member_index)),mixed))
            end do
        end associate
    end subroutine

    subroutine read_mesh_sizing(s,counts,length,error,total,diagnostic,rule)
        use,intrinsic :: ieee_arithmetic,only: ieee_is_finite
        type(studio_t),intent(in) :: s
        integer,allocatable,intent(out) :: counts(:,:)
        real(dp),intent(out) :: length
        character(:),allocatable,intent(out) :: error
        integer,optional,intent(out) :: total
        type(debug),optional,intent(out) :: diagnostic
        integer,allocatable :: resolved(:,:)
        type(mesh_rule_t),allocatable,optional,intent(out) :: rule
        type(mesh_rule_t) :: candidate
        integer :: i,rank,n,cells,uniform(3)
        associate(t=>s%mesh_tool)
            length=0
            rank=t%source%kind
            n=size(t%source%members)
            if(t%physical%isChecked())then
                if(index(adjustl(t%size%text()),'=')==1)then
                    error='Enter a Length expression of up to 256 characters.'
                    if(.not.set_mesh_expression(candidate,1,t%size%text()))return
                    call resolve_mesh_rule(candidate,s%document%patches%design,s%document%model_unit,.true.,uniform(:rank),length,error)
                    if(len(error)>0)return
                    if(present(rule))rule=candidate
                else
                    error='Enter a positive target cell size.'
                    if(.not.parse_parameter_number(t%validator,t%size%text(),length))return
                    if(length<=0)return
                    length=model_length(length,s%document%model_unit,t%unit)
                    if(.not.ieee_is_finite(length).or.length<=0)return
                end if
                if(allocated(t%target_cells))then
                    counts=t%target_cells
                else
                    allocate(counts(rank,n),source=1)
                end if
            else if(t%linked%isChecked())then
                error='Enter a Number expression of up to 256 characters for each axis.'
                do i=1,rank
                    if(.not.set_mesh_expression(candidate,i,t%formulas(i)%text()))return
                end do
                call resolve_mesh_rule(candidate,s%document%patches%design,s%document%model_unit,.false.,uniform(:rank),length,error)
                if(len(error)>0)return
                counts=spread(uniform(:rank),2,n)
                if(present(rule))rule=candidate
            else
                if(allocated(t%edited_cells))then
                    counts=t%edited_cells
                else
                    counts=t%cells
                end if
                do i=1,rank
                    cells=t%counts(i)%value()
                    if(cells<=0)cycle
                    if(t%member_index>0)then
                        counts(i,t%member_index)=cells
                    else
                        counts(i,:)=cells
                    end if
                end do
            end if
            call resolve_document_mesh_cells(s%document,t%source,counts,resolved,t%synchronize,error,diagnostic,total=total)
            ! The publisher resolves the original counts and records both sets.
            if(len(error)==0.and.present(total))call move_alloc(resolved,counts)
        end associate
    end subroutine

    subroutine mesh_strip_labels(s)
        type(studio_t),intent(inout) :: s
        integer :: i,cell_total
        integer,allocatable :: counts(:,:)
        real(dp) :: length
        logical :: physical,linked
        character(:),allocatable :: error,total
        associate(t=>s%mesh_tool)
            physical=t%physical%isChecked()
            linked=t%linked%isChecked()
            if(physical)linked=index(adjustl(t%size%text()),'=')==1
            call t%linked%setVisible(.not.physical)
            call t%coarser%setVisible(.not.linked)
            call t%finer%setVisible(.not.linked)
            if(t%sync.or.(t%size%isVisible().neqv.physical))call resize_tool_labels(s)
            call t%size%setVisible(physical)
            call t%caption%setVisible(physical.and.unit_symbol(t%unit)/='')
            call t%member%setVisible(.not.physical.and..not.linked.and.t%source%assembly_id>0)
            do i=1,3
                call t%axes(i)%setVisible(.not.physical.and.i<=t%source%kind)
                call t%counts(i)%setVisible(.not.physical.and..not.linked.and.i<=t%source%kind)
                call t%formulas(i)%setVisible(.not.physical.and.linked.and.i<=t%source%kind)
            end do
            call read_mesh_sizing(s,counts,length,error,cell_total)
            call t%finer%setEnabled(len(error)==0)
            if(physical)then
                call set_status_hint(t%coarser,'Coarser mesh · Double the target cell size.')
                call set_status_hint(t%finer,'Finer mesh · Halve the target cell size.')
                call t%coarser%setEnabled(len(error)==0)
            else
                call set_status_hint(t%coarser,'Coarser mesh · Halve each patch count, rounding up.')
                call set_status_hint(t%finer,'Finer mesh · Double each patch count in every direction.')
                call t%coarser%setEnabled(.false.)
                if(len(error)==0)call t%coarser%setEnabled(any(counts>1))
                if(len(error)==0)then
                    t%count_range(1,:t%source%kind)=minval(counts,dim=2)
                    t%count_range(2,:t%source%kind)=maxval(counts,dim=2)
                end if
            end if
            total=''
            if(len(error)==0)then
                if(physical.and..not.allocated(t%target_cells))then
                    total='Sizing…'
                else
                    total=integer_text(cell_total)
                    total=total//trim(merge(' cell ',' cells',total=='1'))
                end if
            end if
            call t%counts_label%setText(total)
            if(physical)total=''
            if(len(total)>0)total=total//' · '
            call set_status_hint(t%by_cells,total//'Set counts by direction. Mixed preserves individual patch counts.')
            call s%surface%QtfWidget%update()
            if(len(error)>0.and.(.not.physical.or.linked))call s%status%showMessage(error,3000)
        end associate
    end subroutine

    module procedure mesh_sizing_current
        type(mesh_source_t) :: now
        current=.false.
        associate(t=>s%mesh_tool)
            if(.not.t%active.or.s%home_active)return
            if(t%document/=s%document%document_revision.or.t%generation/=s%document%mesh_generation)return
            if(t%stamp/=document_undo_stamp(s%document).or.t%unit/=active_length_unit(s))return
            now=mesh_source_selection(s)
            if(now%kind/=t%source%kind.or.now%assembly_id/=t%source%assembly_id.or.now%mesh_id/=t%source%mesh_id)return
            if(.not.allocated(now%members))return
            if(size(now%members)/=size(t%source%members))return
            current=all(now%members==t%source%members)
        end associate
    end procedure mesh_sizing_current

    subroutine coarsen_mesh(data)
        class(*),optional,intent(inout) :: data
        select type(s=>data)
        type is(studio_t)
            call change_mesh_density(s,finer=.false.)
        end select
    end subroutine

    subroutine refine_mesh(data)
        class(*),optional,intent(inout) :: data
        select type(s=>data)
        type is(studio_t)
            call change_mesh_density(s,finer=.true.)
        end select
    end subroutine

    subroutine change_mesh_density(s,finer)
        type(studio_t),intent(inout) :: s
        logical,intent(in) :: finer
        integer,allocatable :: counts(:,:),samples(:,:)
        integer :: rank,n
        real(dp) :: length
        character(:),allocatable :: error

        if(.not.mesh_sizing_current(s))then
            call close_mesh_sizing(s)
            return
        end if
        associate(t=>s%mesh_tool)
            if(t%physical%isChecked())then
                if(.not.parse_parameter_number(t%validator,t%size%text(),length))return
                if(length<=0.or.(.not.finer.and.length>huge(length)/2))return
                length=length*merge(0.5_dp,2.0_dp,finer)
                if(length>0)call t%size%setText(number_text(length))
                return
            end if
            call read_mesh_sizing(s,counts,length,error)
            if(len(error)>0)return
            if(finer)then
                rank=t%source%kind
                n=size(counts,2)
                if(any(counts>cad_topology%axis_cell_limit(rank,n)/2))then
                    call s%status%showMessage('Doubling the cell counts would exceed the mesh index range.',4000)
                    return
                end if
                if(t%member_index==0)then
                    counts=counts*2
                else
                    counts(:,t%member_index)=counts(:,t%member_index)*2
                end if
                allocate(samples(3,n),source=1)
                samples(:rank,:)=counts+1
                if(.not.mesh_target_fits_memory(rank,samples))then
                    call s%status%showMessage('This refinement exceeds the available memory or mesh index range.',4000)
                    return
                end if
            else
                if(t%member_index==0)then
                    counts=(counts+1)/2
                else
                    counts(:,t%member_index)=(counts(:,t%member_index)+1)/2
                end if
            end if
            t%sync=.true.
            call set_mesh_counts(s,counts)
            call move_alloc(counts,t%edited_cells)
            t%sync=.false.
            call mesh_input_changed(s)
        end associate
    end subroutine

    subroutine mesh_method_changed(data)
        class(*),optional,intent(inout) :: data
        select type(s=>data)
        type is(studio_t)
            associate(t=>s%mesh_tool)
                if(t%sync.or..not.t%active)return
                t%sync=.true.
                call t%match_joins%setChecked(t%source%match_counts(s%document,t%physical%isChecked()))
                t%sync=.false.
                call mesh_input_changed(s)
            end associate
        end select
    end subroutine

    subroutine mesh_input_changed(data)
        class(*),optional,intent(inout) :: data
        select type(s=>data)
        type is(studio_t)
            associate(t=>s%mesh_tool)
                if(t%sync.or..not.t%active)return
                call t%idle%stop()
                t%synchronize=t%match_joins%isChecked()
                t%serial=t%serial+1
                t%pending=.false.
                if(allocated(t%target_cells))deallocate(t%target_cells)
                call mesh_strip_labels(s)
                if(t%finer%isEnabled())call t%idle%start(350)
            end associate
        end select
    end subroutine

    subroutine dismiss_mesh(data)
        class(*),optional,intent(inout) :: data
        select type(s=>data)
        type is(studio_t)
            call close_mesh_sizing(s)
        end select
    end subroutine

    subroutine change_mesh_member(index,data)
        integer,intent(in) :: index
        class(*),optional,intent(inout) :: data
        integer,allocatable :: counts(:,:)
        real(dp) :: length
        character(:),allocatable :: error

        select type(s=>data)
        type is(studio_t)
            associate(t=>s%mesh_tool)
                if(t%sync.or..not.t%active.or.index<0)return
                if(.not.mesh_sizing_current(s))then
                    call close_mesh_sizing(s)
                    return
                end if
                if(index>size(t%source%members))return
                call read_mesh_sizing(s,counts,length,error)
                t%sync=.true.
                if(len(error)>0)then
                    call t%member%setCurrentIndex(t%member_index)
                    call s%status%showMessage(error,3000)
                else
                    t%member_index=index
                    call set_mesh_counts(s,counts)
                    call move_alloc(counts,t%edited_cells)
                    call update_mesh_handle_patch(s)
                    call mesh_strip_labels(s)
                end if
                t%sync=.false.
            end associate
        end select
    end subroutine

    module procedure close_mesh_sizing
        associate(t=>s%mesh_tool)
            call s%status%endProgress(t%progress)
            if(t%active.and..not.present(shutdown))call s%surface%update()
            t%active=.false.
            t%handle_patch=0
            if(allocated(t%edited_cells))deallocate(t%edited_cells)
            t%pending=.false.
            if(allocated(t%target_cells))deallocate(t%target_cells)
            t%serial=t%serial+1
            if(.not.t%bar%isNull())then
                call t%idle%stop()
                if(.not.present(shutdown))call sync_tool_row(s)
            end if
            if(present(shutdown))then
                if(shutdown)then
                    associate(q=>s%mesh_updates)
                        call s%status%endProgress(q%progress)
                        if(.not.q%idle%isNull())call q%idle%stop()
                        if(associated(q%job))then
                            call q%collect%stop()
                            call q%worker%wait()
                            call q%worker%delete()
                            deallocate(q%job)
                        end if
                    end associate
                end if
                if(shutdown.and.associated(t%job))then
                    call t%collect%stop()
                    call t%worker%wait()
                    call t%worker%delete()
                    deallocate(t%job)
                end if
            end if
        end associate
    end procedure

    subroutine request_mesh(data)
        class(*),optional,intent(inout) :: data
        select type(s=>data)
        type is(studio_t)
            associate(t=>s%mesh_tool)
                call t%idle%stop()
                if(associated(t%job))then
                    t%pending=t%running/=t%serial
                    return
                end if
                call start_mesh(s)
            end associate
        end select
    end subroutine

    subroutine start_mesh(s)
        type(mesh_rule_t),allocatable :: rule
        type(debug) :: diagnostic
        type(studio_t),intent(inout) :: s
        real(dp) :: length
        logical :: joined
        integer,allocatable :: counts(:,:),member_counts(:,:)
        character(:),allocatable :: error

        if(.not.mesh_sizing_current(s))then
            call close_mesh_sizing(s)
            return
        end if
        associate(t=>s%mesh_tool)
            call read_mesh_sizing(s,counts,length,error,diagnostic=diagnostic,rule=rule)
            if(len(error)>0)then
                call show_mesh_diagnostic(s,error,diagnostic)
                return
            end if
            joined=t%conforming%isChecked()
            if(s%document%mesh_valid(t%source%mesh_id))then
                associate(mesh=>s%document%meshes(t%source%mesh_id))
                    if(same_mesh_rule(rule,mesh%rule).and.(joined.eqv.allocated(mesh%connected_cells)).and. &
                        length==mesh%target_size.and.(t%synchronize.eqv.mesh%synchronize))then
                        if(length>0)then
                            t%target_cells=t%cells
                            call mesh_strip_labels(s)
                            return
                        end if
                        if(all(counts==t%cells))return
                    end if
                end associate
            end if
            if(t%source%assembly_id>0)then
                if(length>0.or.any(counts/=spread(counts(:,1),2,size(counts,2))))member_counts=counts
            end if
            allocate(t%job)
            call prepare_document_mesh(s%document,t%source,counts(:,1),joined,t%job,error,member_counts,length,t%synchronize,rule)
            if(len(error)>0)then
                call t%counts_label%setText('')
                call show_mesh_diagnostic(s,error,t%job%diagnostic)
                deallocate(t%job)
                return
            end if
            t%running=t%serial
            t%pending=.false.
            t%job%estimate_target=length>0.and..not.allocated(t%target_cells)
            t%worker=QThread_create(build_mesh_offscreen,t%job)
            if(t%worker%isNull())then
                deallocate(t%job)
                call report_mesh_worker_failure(s)
                return
            end if
            call t%worker%start()
            call t%collect%start(40)
            call s%status%beginProgress(progress_mesh,'Generating mesh',t%progress,cancellable=.true.)
        end associate
    end subroutine

    subroutine build_mesh_offscreen(data)
        class(*),optional,intent(inout) :: data
        select type(job=>data)
        type is(document_mesh_job)
            call sample_document_mesh(job)
        end select
    end subroutine

    subroutine collect_mesh(data)
        class(*),optional,intent(inout) :: data
        type(mesh_publication_t) :: published
        type(mesh_source_t) :: source
        character(:),allocatable :: error
        logical :: retry
        select type(s=>data)
        type is(studio_t)
            associate(t=>s%mesh_tool)
                if(s%project_io_busy.or..not.associated(t%job))return
                if(t%worker%isRunning())return
                call s%status%endProgress(t%progress)
                call t%worker%wait()
                call t%worker%delete()
                call t%collect%stop()
                if(t%running==t%serial.and.mesh_sizing_current(s))then
                    error=t%job%error
                    source=t%source
                    if(len(error)==0)then
                        call publish_document_mesh(s%document,source,t%job%sample%mesh,s%selected_mesh,published,error,t%job%diagnostic)
                        if(len(error)==0)then
                            t%source%mesh_id=published%id
                            t%stamp=document_undo_stamp(s%document)
                            t%generation=s%document%mesh_generation
                            associate(mesh=>s%document%meshes(published%id))
                                if(allocated(mesh%requested))then
                                    t%cells=mesh%requested
                                else
                                    t%cells=t%job%sample%resolution(:source%kind,:)-1
                                end if
                            end associate
                            if(t%physical%isChecked())t%target_cells=t%cells
                            t%sync=.true.
                            if(allocated(t%edited_cells))deallocate(t%edited_cells)
                            call set_mesh_counts(s,t%cells)
                            t%sync=.false.
                            call show_generated_mesh(s,source,published)
                        end if
                    end if
                    if(len(error)>0)then
                        t%pending=.false.
                        call t%counts_label%setText('')
                        call show_mesh_diagnostic(s,error,t%job%diagnostic)
                    else if(t%active)then
                        call mesh_strip_labels(s)
                    end if
                end if
                deallocate(t%job)
                retry=t%pending.and.t%active
                t%pending=.false.
                if(retry)call start_mesh(s)
            end associate
        end select
    end subroutine

    subroutine report_mesh_worker_failure(s)
        type(studio_t),intent(inout) :: s
        type(debug) :: issue

        call issue%set(code=2040,category='workspace',location='mesh',severity=debug_error, &
            message='The mesh worker could not start.',suggestion='Close unused projects and retry meshing.')
        call show_mesh_diagnostic(s,trim(issue%get_message()),issue)
    end subroutine

    subroutine show_mesh_diagnostic(s,message,diagnostic)
        type(studio_t),intent(inout) :: s
        character(*),intent(in) :: message
        type(debug),intent(in) :: diagnostic
        type(debug) :: issue

        issue=diagnostic
        if(issue%ok)then
            call issue%set(code=2007,category='workspace',location='mesh',severity=debug_error, &
                message='The mesh settings are incomplete.',suggestion='Review the selected source and sizing values.')
        end if
        call show_studio_diagnostic(s,issue,7000,'mesh',message)
        call refresh_studio_diagnostics(s)
    end subroutine show_mesh_diagnostic

    module procedure clamp_mesh_layer

        s%mesh_layer_index=min(s%mesh_layer_index,max(1,volume_mesh_extent(s,s%mesh_layer_axis)))
    end procedure clamp_mesh_layer

    module procedure save_selected_mesh
        character(:),allocatable::path,error
        type(debug) :: issue
        integer::id
        integer(int64)::tree_stamp

        id=mesh_context_record(s)
        if(.not.s%document%mesh_valid(id))return
        tree_stamp=s%widgets%project_browser%stamp
        path=choose_export_path(s,'Save generated mesh','mesh','VTK mesh (*.vtk)','.vtk')
        if(len(path)==0)return
        if(tree_stamp/=s%widgets%project_browser%stamp.or..not.s%document%mesh_valid(id))then
            call stale_mesh_source(issue)
            call show_studio_diagnostic(s,issue,6000,'export_mesh')
            call refresh_studio_diagnostics(s)
            return
        end if
        call export_workspace_file(s,path,error,issue,id)
        call show_studio_diagnostic(s,issue,7000,'export_mesh')
        call refresh_studio_diagnostics(s)
        if(len(error)==0)call s%status%showMessage('Exported mesh',6000)
    end procedure save_selected_mesh

    module procedure toggle_selected_mesh_visibility
        integer, allocatable :: ids(:)
        logical :: visible,changed

        ids=selection_mesh_records(s)
        if(size(ids)==0)then
            error='Choose a mesh or its source.'
            call s%status%showMessage(error,3500)
            return
        end if
        visible=.not.all(s%document%meshes(ids)%visible)
        call set_meshes_visibility(s,ids,visible,changed,error)
    end procedure toggle_selected_mesh_visibility

    module procedure set_mesh_visibility

        call set_meshes_visibility(s,[id],visible,changed,error)
    end procedure set_mesh_visibility

    subroutine set_meshes_visibility(s,ids,visible,changed,error)
        type(studio_t), intent(inout) :: s
        integer, intent(in) :: ids(:)
        logical, intent(in) :: visible
        logical, intent(out) :: changed
        character(:), allocatable, intent(out), optional :: error
        character(:), allocatable :: message

        call commit_workspace_visibility(s,visible,changed,message,meshes=ids)
        if(present(error))error=message
        if(len(message)>0)call s%status%showMessage(message,5000,warning=.true.)
        if(.not.changed)return
        call sync_project_meshes(s)
        if(.not.has_visible_meshes(s))s%mesh_pick=.false.
        call sync_patch_visibility_button(s)
        call update_mesh_ribbon(s)
        call refresh_edit_actions(s)
        call sync_project_title(s)
        call repaint_all(s)
    end subroutine set_meshes_visibility

    module procedure on_mesh_cell_selected

        call forget_workspace_selection(s)
        if(id==0)then
            s%mesh_cell=0
            if(s%mesh_pick)call s%status%showMessage('Click a visible mesh cell',3500)
        else
            if(.not.s%document%mesh_valid(id))return
            if(.not.s%document%meshes(id)%visible)return
            if(id/=s%selected_mesh)call select_project_mesh(s,id)
            s%mesh_cell=[part,cell,face]
        end if
        call update_mesh_ribbon(s)
        call refresh_workspace_status(s)
        call repaint_interaction(s)
    end procedure on_mesh_cell_selected

    module procedure show_created_patch

        call on_transform_exit(s)
        call rebuild_project_tree(s)
        call select_entity(s,kind)
        call fit_around_panels(s)
        call s%surface%update()
        call s%status%showMessage('Created '//s%document%patches%patch_name(kind,s%document%patches%active_id(kind)),5000)
    end procedure show_created_patch

    module procedure set_workspace_grid_spacing
        use, intrinsic :: ieee_arithmetic,only: ieee_is_finite
        integer :: i
        if(.not.ieee_is_finite(spacing).or.spacing<=0.0_dp)return
        s%grid_spacing=spacing
        if(s%transform_mode==1)then
            do i=1,3
                call s%widgets%transform_inputs(i)%setSingleStep(display_length(spacing,s%document%model_unit,active_length_unit(s)))
            end do
        end if
        if(.not.s%widgets%viewport_snap%isNull())call sync_snap_controls(s)
        if(.not.s%surface%isNull())call s%surface%update()
    end procedure

    module procedure change_snap_mode
        use forcad_studio_parameter_editor, only: focus_exact_input
        integer :: unit
        character(:),allocatable::message

        select case(command)
        case(snap_command)
            s%snap_enabled=.not.s%snap_enabled
        case(snap_off_command)
            s%snap_enabled=.false.
        case(snap_vertex_command,snap_closest_command,snap_grid_command)
            s%snap_enabled=.true.
            select case(command)
            case(snap_vertex_command)
                s%snap_target=vertex_snap
            case(snap_closest_command)
                s%snap_target=closest_snap
            case default
                s%snap_target=grid_snap
            end select
        case(control_drag_base:control_drag_base+4)
            s%control_constraint=command-control_drag_base
            call sync_snap_controls(s)
            call s%status%showMessage('Control drag · '//trim(control_drag_names(s%control_constraint))//' · '// &
                s%document%frames%name_at(s%document%frames%active),4500)
            call s%surface%update()
            return
        case(grid_spacing_command)
            unit=active_length_unit(s)
            associate(field=>s%widgets%grid_input,label=>s%widgets%grid_label)
                call label%setText(length_caption('Grid spacing',unit))
                call field%setText(number_text(display_length(s%grid_spacing,s%document%model_unit,unit)))
                call label%show()
                call field%show()
                call focus_exact_input(field)
            end associate
            return
        case default
            return
        end select
        if(.not.s%snap_enabled)then
            message='Snap off · Hold Shift to snap temporarily'
        else if(s%transform_mode>0.and.command==snap_command)then
            message='Snap on · Move '//grid_spacing_text(s)//' · Rotate '//number_text(s%options%value(opt_rotate))// &
                '° · Scale '//number_text(s%options%value(opt_scale))//'×'
        else if(s%snap_target==grid_snap)then
            message='Working grid snap · Free snaps both grid axes · Constrained drags snap along the chosen axes'
        else if(s%snap_target==closest_snap)then
            message='Closest-point snap · Drag a control point near another visible patch'
        else
            message='Vertex snap · Drag a control point near a vertex'
        end if
        call sync_controls(s)
        call s%status%showMessage(message,5000)
        call s%surface%update()
    end procedure change_snap_mode
end submodule forcad_studio_ui_model_tools
