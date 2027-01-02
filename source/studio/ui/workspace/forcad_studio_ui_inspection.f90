submodule(forcad_studio_ui) forcad_studio_ui_inspection
    use qt, only: QHeaderView, Qt_NoButton
    use forcad_studio_knot_interaction, only: edit_exact_knot,cancel_knot_edit
    use forcad_studio_viewport_scene, only: show_volume_slice
    use forcad_studio_state, only: scene_mesh_drawn
    use forcad_studio_selection_status, only: probe_status_text,knot_status_text
    implicit none(type, external)
contains
    function probe_row(key,values) result(text)
        character(*),intent(in) :: key
        real(dp),intent(in) :: values(3)
        character(:),allocatable :: text,cell
        character(16) :: buffer
        integer :: i
        character(*),parameter :: border='border-bottom:1px solid #33414d;'

        text='<tr><td style="'//border//'color:#cce3f2;">'//key//'</td>'
        do i=1,3
            cell=compact_scalar(values(i))
            if(len(cell)>9)then
                write(buffer,'(es13.3e3)')values(i)
                cell=trim(adjustl(buffer))
            end if
            text=text//'<td align="right" style="'//border//'font-size:13px;">'//cell//'</td>'
        end do
        text=text//'</tr>'
    end function probe_row

    function coordinates_text(values,precise) result(text)
        real(dp),intent(in)::values(3)
        logical,intent(in)::precise
        character(len=:),allocatable::text
        character(len=26)::buffer
        real(dp)::value
        integer::i
        text='('
        do i=1,3
            if(i>1)text=text//', '
            value=values(i)
            if(precise)then
                write(buffer,'(es26.17e3)')value
                text=text//trim(adjustl(buffer))
            else
                if(abs(value)<4.0_dp*epsilon(1.0_dp))value=0.0_dp
                text=text//compact_scalar(value)
            end if
        end do
        text=text//')'
    end function coordinates_text

    module procedure select_entity

        call select_patch(s,kind,variant,reveal=.true.)
    end procedure select_entity

    module procedure select_patch
        logical::was_updating,new_target

        if(kind<1.or.kind>3)return
        if(present(variant))then
            if(.not.document_patch(s,kind,variant))return
            call s%document%patches%set_active(kind,variant)
            if(reveal)then
                call studio_scene_set_visible(s%document%scene,kind,variant,.true.,catalog=s%document%patches)
                call sync_scene_visibility_icons(s%widgets%project_browser,s,kind,variant)
            end if
        end if
        call forget_workspace_selection(s)
        new_target=s%selected_mesh>0.or.s%selected_multipatch>0.or.kind/=s%entity_kind.or. &
            s%document%patches%active_id(kind)/=s%live_scene%variant
        call clear_mesh_selection(s)
        s%selected_multipatch=0
        s%viewport_feature=0
        s%entity_kind=kind
        if(s%knot_axis>kind)s%knot_axis=1
        was_updating=s%updating
        s%updating=.true.
        call select_project_patch(s,kind)
        s%updating=was_updating
        call refresh_inspector(s)
        call refresh_knot_table(s)
        if(new_target)call reset_transform_values(s)
        call sync_controls(s)
        call show_ready(s)
        if(reveal)then
            call repaint_all(s)
        else
            call repaint_interaction(s,panels=.true.)
        end if
    end procedure select_patch

    subroutine refresh_dimensions(s)
        type(studio_t),intent(inout) :: s
        integer :: id

        associate(v=>s%inspector,c=>s%document%patches)
            id=0
            if(s%live_scene%valid.and.s%selected_mesh==0.and.s%selected_multipatch==0)then
                id=c%linked_feature(s%entity_kind,s%live_scene%variant)
                if(id>0)then
                    if(c%design%unit/=s%document%model_unit)id=0
                end if
            end if
            call v%dimension_card%setVisible(id>0)
            if(id==0)return
            v%dimension_stamp=c%patch_revision(s%entity_kind,s%live_scene%variant)
            v%design_revision=c%design%model%revision()
        end associate
    end subroutine

    module procedure detach_feature
        character(:),allocatable :: error
        select type(s=>data)
        type is(studio_t)
            associate(v=>s%inspector,c=>s%document%patches)
                if(.not.s%live_scene%valid.or..not.allocated(c%design))return
                if(c%patch_revision(s%entity_kind,s%live_scene%variant)/=v%dimension_stamp.or. &
                    c%design%model%revision()/=v%design_revision)then
                    call refresh_dimensions(s)
                    return
                end if
                call c%detach_feature(s%entity_kind,s%live_scene%variant,error)
                if(len(error)>0)then
                    call s%status%showMessage(error,5000,warning=.true.)
                    return
                end if
            end associate
            call rebuild_project_tree(s)
            call refresh_inspector(s)
            call sync_controls(s)
            call s%status%showMessage('Feature detached. Undo restores its dimensions.',4000)
        end select
    end procedure

    module procedure refresh_inspector
        integer::i,variant
        call refresh_parameters(s)
        select case(s%entity_kind)
        case(1)
            call s%domain%setAccessibleName('Curve parameter domain U')
        case(3)
            call s%domain%setAccessibleName('Three-dimensional volume parameter domain U, V and W')
        case default
            call s%domain%setAccessibleName('Surface parameter domain U and V')
        end select
        call s%probe_v%setEnabled(s%entity_kind>=2)
        call s%probe_w%setEnabled(s%entity_kind==3)
        call s%inspector%probe_v_label%setEnabled(s%entity_kind>=2)
        call s%probe_v%setVisible(s%entity_kind>=2); call s%inspector%probe_v_label%setVisible(s%entity_kind>=2)
        call s%probe_w%setVisible(s%entity_kind==3); call s%inspector%probe_w_label%setVisible(s%entity_kind==3)
        do i=1,3
            call s%knot_buttons(i)%setEnabled(i<=s%entity_kind)
            call s%knot_buttons(i)%setVisible(i<=s%entity_kind)
            do variant=1,s%document%patches%patch_count(i)
                if(document_patch(s,i,variant))exit
            end do
            call s%widgets%entity_menu_actions(i)%setEnabled(variant<=s%document%patches%patch_count(i))
        end do
        call refresh_live_data(s)
        call refresh_inline_interval(s)
        call refresh_inspector_context(s)
        call refresh_dimensions(s)
        call refresh_multipatch_card(s)
        call refresh_shared_controls(s)
        call update_control_inspector(s)
        call sync_project_meshes(s)
        call sync_patch_visibility_button(s)
        call refresh_edit_actions(s)
        if(s%entity_kind==1)then
            call s%domain_overlays(3)%setText('Span')
            call s%domain_overlays(5)%setText('Selected span')
        else
            call s%domain_overlays(3)%setText('Element')
            call s%domain_overlays(5)%setText('Selected element')
        end if
        call refresh_probe_widgets(s)
        call refresh_workspace_status(s)
        call sync_studio_assistant(s)
        call sync_project_title(s)
    end procedure refresh_inspector

    subroutine refresh_basis_readout(s)
        type(studio_t),intent(in)::s
        character(len=:),allocatable::title,hint,fixed
        character::axis
        integer::i

        axis=parameter_directions(s%knot_axis:s%knot_axis)
        title='Basis Functions ('//axis//')'
        if(s%basis_derivative)title='Basis Derivative ('//axis//')'
        call s%basis_title%setText(title)
        call s%basis%setAccessibleName(title)
        hint=axis//' follows Parameter Space'
        if(s%live_probe%valid)then
            fixed=''
            do i=1,s%entity_kind
                if(i==s%knot_axis)cycle
                if(len(fixed)>0)fixed=fixed//' · '
                fixed=fixed//parameter_directions(i:i)//' '//compact_scalar(s%live_probe%parameters(i))
            end do
            if(len(fixed)>0)hint='Probe slice · '//fixed
        end if
        call set_status_hint(s%basis,hint)
    end subroutine refresh_basis_readout

    subroutine refresh_live_data(s,context_changed)
        type(studio_t),intent(inout)::s
        logical, optional, intent(out) :: context_changed
        real(dp)::normalized(3)
        integer::axis,patch_id,previous_counts(3)
        logical::moved,same_patch,slice_moved

        if(present(context_changed))context_changed=.true.
        patch_id=s%document%patches%active_id(s%entity_kind)
        if((s%selection%is_set().and.s%selection%count()==0).or. &
            s%selected_mesh>0.or..not.document_patch(s,s%entity_kind,patch_id))then
            s%live_scene%valid=.false.
            s%live_probe%valid=.false.
            s%live_plot%valid=.false.
            return
        end if
        same_patch=s%live_scene%dimension==s%entity_kind.and.s%live_scene%variant==patch_id
        if(present(context_changed))context_changed=.not.same_patch.or..not.s%live_scene%valid
        if(.not.same_patch.or..not.s%live_scene%valid)then
            ! A selection may use an existing sampled patch. Only an outdated
            ! catalog needs a scene-wide refresh, including texture placement.
            if(.not.s%applying_selection.or..not.allocated(s%document%scene%catalog(s%entity_kind)%entries))then
                call refresh_studio_scene(s%document%scene,catalog=s%document%patches)
            else if(patch_id>size(s%document%scene%catalog(s%entity_kind)%entries))then
                call refresh_studio_scene(s%document%scene,catalog=s%document%patches)
            end if
            previous_counts=s%live_scene%control_counts
            associate(entry=>s%document%scene%catalog(s%entity_kind)%entries(patch_id))
                if(entry%patch%valid.and.entry%revision==s%document%patches%patch_revision(s%entity_kind,patch_id))then
                    s%live_scene=entry%patch
                else
                    call s%document%patches%read_scene(s%entity_kind,s%live_scene,patch_id)
                end if
            end associate
            if(.not.same_patch.or.any(previous_counts/=s%live_scene%control_counts))then
                s%selected_control=0
                s%control_dragging=.false.
            end if
            s%live_normalized=-1.0_dp
            s%live_plot_axis=0
            s%live_slice_axis=0
            if(allocated(s%live_slice))deallocate(s%live_slice)
        end if
        if(.not.s%live_scene%valid)then
            s%live_probe%valid=.false.
            if(allocated(s%live_probe%diagnostic))deallocate(s%live_probe%diagnostic)
            s%live_plot%valid=.false.
            return
        end if

        normalized=[s%u,s%v,s%w]
        moved=any(normalized(:s%entity_kind)/=s%live_normalized(:s%entity_kind))
        if(moved.or.s%live_probe_axis/=s%knot_axis)then
            call s%document%patches%read_info(s%entity_kind,normalized,s%knot_axis,s%live_probe,patch_id)
            s%live_probe_axis=s%knot_axis
        end if
        axis=s%knot_axis
        ! A change along the sampled direction moves the guide only.
        slice_moved=any(normalized(:axis-1)/=s%live_normalized(:axis-1)).or. &
            any(normalized(axis+1:s%entity_kind)/=s%live_normalized(axis+1:s%entity_kind))
        if(s%live_plot_axis/=axis.or.(s%live_plot_derivative.neqv.s%basis_derivative).or.slice_moved)then
            call s%document%patches%read_plot(s%entity_kind,normalized,axis,s%basis_derivative,s%live_plot,patch_id)
            s%live_plot_axis=axis
            s%live_plot_derivative=s%basis_derivative
        end if
        if(s%entity_kind==3.and.(s%fixed_axis/=s%live_slice_axis.or. &
            normalized(s%fixed_axis)/=s%live_normalized(s%fixed_axis)))then
            call s%document%patches%read_slice(normalized,s%live_scene,s%live_slice,s%fixed_axis)
            s%live_slice_axis=s%fixed_axis
        end if
        s%live_normalized=normalized
    end subroutine refresh_live_data

    module procedure refresh_shared_controls
        integer :: id,previous
        integer,allocatable :: members(:),map(:)
        integer(int64),allocatable :: revisions(:)
        logical :: same_controls,unchanged

        id=s%selected_multipatch
        previous=s%shared_controls_assembly
        if(s%shared_controls%valid.and.id==previous)then
            members=s%shared_controls%members
            map=s%shared_controls%map
            revisions=s%shared_controls%revisions
        end if
        if(id>0.and.s%display%geometry.and.(s%layers(4).or.s%feature_pick_mode==pick_control_points))then
            call read_document_multipatch_controls(s%document,id,s%shared_controls)
        else
            s%shared_controls=multipatch_controls_t()
        end if
        s%shared_controls_assembly=id

        same_controls=.false.
        unchanged=.false.
        if(allocated(map).and.s%shared_controls%valid)then
            if(size(members)==size(s%shared_controls%members).and.size(map)==size(s%shared_controls%map))then
                same_controls=all(members==s%shared_controls%members).and.all(map==s%shared_controls%map)
                if(same_controls)unchanged=all(revisions==s%shared_controls%revisions)
            end if
        end if
        if(.not.unchanged)then
            s%canvas_gesture%viewport_shared_hover=0
            if(previous>0.and.s%control_dragging)then
                s%control_dragging=.false.
                s%control_snapped=.false.
                s%dragging=.false.
                s%canvas_gesture%pointer_button=Qt_NoButton
                call s%status%setActivity('')
            end if
        end if
        if(same_controls)return
        if(allocated(s%selected_shared_controls))deallocate(s%selected_shared_controls)
        if(id>0)s%selected_control=0
    end procedure refresh_shared_controls

    module procedure on_control_selection
        call update_control_inspector(s)
        if(s%basis%isVisible())call s%basis%update()
    end procedure on_control_selection

    subroutine update_control_inspector(s)
        use forcad_studio_canvas_controls, only: display_control_fields,hide_control_fields
        use forcad_studio_patch, only: patch_inspection
        use forcad_core, only: frame_t => frame
        type(studio_t), intent(inout) :: s
        type(patch_inspection) :: control
        integer::point
        character(:),allocatable::name

        point=s%selected_control
        if(.not.s%updating.and..not.s%applying_selection)call refresh_workspace_status(s)
        if(s%selected_multipatch>0)then
            if(s%shared_controls%valid.and.point>0)then
                if(point<=size(s%shared_controls%weights))then
                    name='Control '//integer_text(point)
                    if(s%shared_controls%copies(point)>1)name='Shared control '//integer_text(point)
                    if(allocated(s%selected_shared_controls))then
                        if(size(s%selected_shared_controls)>1)name=integer_text(size(s%selected_shared_controls))// &
                            ' selected · Active '//integer_text(point)
                    end if
                    call show_control(s%shared_controls%points(:,point),s%shared_controls%weights(point))
                    return
                end if
            end if
        else if(point>0.and.s%live_scene%valid)then
            call s%document%patches%inspect(s%entity_kind,s%live_scene%variant,control,0,0,point-1,1)
            if(control%valid.and.point<=control%control_count)then
                name='Control ('//control_index_text(point,control%control_counts,s%entity_kind)//')'
                call show_control(real(control%points(:,1),dp),real(control%weights(1),dp))
                return
            end if
        end if
        call hide_control_fields(s)
        call s%inspector%selected_control_row%hide()
    contains
        subroutine show_control(position,weight)
            real(dp),intent(in) :: position(3),weight
            type(frame_t) :: frame
            character(:),allocatable :: caption
            integer :: unit
            unit=active_length_unit(s)
            call display_control_fields(s,point,position,weight,unit)
            ! Closing the live fields reveals the readout without another geometry query.
            frame=s%document%frames%current()
            caption=s%document%frames%name_at(s%document%frames%active)
            if(unit/=unitless)caption=length_caption(caption,unit)
            call s%inspector%selected_control_label%setText(name)
            call s%inspector%selected_control_detail%setText(caption//' · '//coordinates_text( &
                display_length(frame%point_to_local(position),s%document%model_unit,unit),.false.)//' · Weight '//compact_scalar(weight))
            call s%inspector%selected_control_row%show()
        end subroutine
    end subroutine update_control_inspector

    module procedure refresh_edit_actions
        use forcad_studio_commands, only: fill_surface_command
        use forcad_studio_command_registry, only: command_enabled
        integer :: i,opacity
        logical::can_remove,can_edit,has_group,has_shape
        type(command_context) :: context

        call prune_document_redo(s%document)
        call refresh_project_tab_actions(s)
        call sync_result_history(s)
        call sync_alignment_action(s)
        context=workspace_command_context(s)
        has_group=s%selected_multipatch>0
        has_shape=context%has_shape
        can_edit=context%can_edit
        can_remove=context%can_remove_knot
        call s%widgets%ribbon%clear_selection_action%setEnabled(context%has_selection)
        call s%widgets%ribbon%fit_all_action%setEnabled(command_enabled(fit_scene_command,context))
        call s%widgets%ribbon%fit_area_action%setEnabled(command_enabled(fit_around_panels_command,context))
        call s%widgets%viewport_show_all_action%setEnabled(command_enabled(project_show_all_command,context))
        call s%widgets%edit_controls_action%setEnabled(command_enabled(edit_controls_command,context))
        call s%widgets%undo_patch_action%setEnabled(context%can_undo)
        call s%widgets%ribbon%redo_action%setEnabled(context%can_redo)
        call s%widgets%ribbon%offset_copy%setEnabled(command_enabled(add_patch_command,context))
        call s%widgets%ribbon%alternate_redo_action%setEnabled(context%can_redo)
        call s%widgets%insert_knot_action%setEnabled(can_edit)
        call s%widgets%remove_knot_action%setEnabled(can_remove)
        call s%widgets%elevate_degree_action%setEnabled(can_edit)
        call s%widgets%reduce_degree_action%setEnabled(context%can_reduce_degree)
        call s%widgets%domain_knots_button%setEnabled(can_edit)
        call s%widgets%edit_knot_values_action%setEnabled(can_remove)
        call s%widgets%domain_values_button%setEnabled(can_remove)
        call s%widgets%domain_refine_button%setEnabled(can_edit)
        call s%widgets%ribbon%refinement_action%setEnabled(can_edit)
        call s%widgets%ribbon%patch_tool_actions(1)%setEnabled(command_enabled(split_patch_command,context))
        call s%widgets%ribbon%patch_tool_actions(2)%setEnabled(command_enabled(extract_patch_command,context))
        call s%widgets%ribbon%patch_tool_actions(3)%setEnabled(command_enabled(reverse_patch_command,context))
        call s%widgets%ribbon%patch_tool_actions(4)%setEnabled(command_enabled(extract_section_command,context))
        call s%widgets%ribbon%patch_tool_actions(5)%setEnabled(command_enabled(extract_face_command,context))
        call s%widgets%ribbon%patch_tool_actions(6)%setEnabled(command_enabled(extract_edge_command,context))
        call s%widgets%ribbon%patch_tool_actions(7)%setEnabled(command_enabled(bezier_command,context))
        call s%widgets%ribbon%patch_tool_actions(8)%setEnabled(command_enabled(fit_bspline_command,context))
        call s%widgets%ribbon%patch_tool_actions(9)%setEnabled(command_enabled(fit_nurbs_command,context))
        call s%widgets%domain_knot_buttons(3)%setEnabled(can_edit.and.can_remove_knot(s))
        call s%widgets%edit_interval_action%setEnabled(can_edit)
        call s%widgets%ribbon%parameters_ribbon%setEnabled(can_edit)
        do i=1,size(s%basis_buttons)
            call s%basis_buttons(i)%setEnabled(can_edit)
        end do
        call update_assembly_ribbon(s,context%has_multipatch)
        call update_mesh_ribbon(s)
        call s%viewport_presets(2)%setEnabled(context%has_guides)
        do i=3,size(s%viewport_layers)
            call s%viewport_layers(i)%setEnabled(context%has_guides)
        end do
        call s%widgets%ribbon%measure_action%setEnabled(context%can_measure)
        call s%widgets%ribbon%mesh_sets%setEnabled(context%has_field_owner)
        call s%widgets%ribbon%field_view%setEnabled(context%can_view_field)
        call s%widgets%ribbon%field_probe%setEnabled(context%can_probe_field)
        call s%panel_actions(5)%setEnabled(.not.has_group)
        call s%panel_actions(6)%setEnabled(.not.has_group)
        do i=1,size(s%widgets%ribbon%profile_actions)
            call s%widgets%ribbon%profile_actions(i)%setEnabled(command_enabled(construction_command+i-1,context))
        end do
        opacity=255
        if(context%can_style)opacity=focused_opacity(s)
        call s%widgets%translucent_action%setEnabled(command_enabled(translucent_command,context))
        call s%widgets%translucent_action%setChecked(opacity<255)
        call s%widgets%material_color_action%setEnabled(command_enabled(color_command,context))
        if(s%material%active)call sync_material_strip(s)
        call s%widgets%ribbon%sketch_segment%setEnabled(command_enabled(sketch_edge_command,context))
        do i=1,size(s%widgets%ribbon%boundary_tools)
            call s%widgets%ribbon%boundary_tools(i)%setEnabled(command_enabled(fill_surface_command+i-1,context))
        end do
        call s%widgets%ribbon%affine%setEnabled(command_enabled(affine_geometry_command,context))
        call s%widgets%transform_action%setEnabled(context%can_transform)
        call s%widgets%ribbon%deform%setEnabled(context%can_deform)
        do i=1,size(s%widgets%ribbon%transform_tools)
            call s%widgets%ribbon%transform_tools(i)%setEnabled(context%can_transform)
        end do
        do i=1,size(s%widgets%ribbon%pattern_tools)
            call s%widgets%ribbon%pattern_tools(i)%setEnabled(context%can_pattern)
        end do
        call s%widgets%export_iges_action%setEnabled(command_enabled(export_iges_command,context))
        call s%widgets%export_vtk_action%setEnabled(has_shape)
    end procedure refresh_edit_actions

    module procedure can_reduce_degree

        available=s%live_scene%valid.and.any(s%live_scene%degree(:s%entity_kind)>0)
    end procedure can_reduce_degree

    module procedure can_remove_knot
        integer::axis,first,last

        available=.false.
        if(present(direction))direction=0
        if(.not.s%live_scene%valid)return
        first=s%knot_axis
        last=first
        if(present(any_direction))then
            if(any_direction)then
                first=1
                last=s%entity_kind
            end if
        end if
        do axis=first,last
            if(.not.allocated(s%live_scene%axes(axis)%knots))cycle
            associate(knots=>s%live_scene%axes(axis)%knots,bounds=>s%live_scene%bounds(:,axis))
                available=any(knots>bounds(1).and.knots<bounds(2))
            end associate
            if(available)then
                if(present(direction))direction=axis
                return
            end if
        end do
    end procedure can_remove_knot

    module procedure refresh_studio_diagnostics
        character(:),allocatable :: issue

        issue=studio_diagnostic_summary(s)
        call s%inspector%sections(2)%setVisible(len(issue)>0)
        call s%inspector%repair_diagnostic%setVisible(len(issue)>0)
        call s%diagnostic_label%setText(issue)
    end procedure refresh_studio_diagnostics

    module procedure reset_mesh_quality
        select type(s=>data)
        type is(studio_t)
            s%inspector%quality_mesh=0
            call sync_mesh_quality(s)
        end select
    end procedure reset_mesh_quality

    subroutine sync_mesh_quality(s)
        type(studio_t),intent(inout) :: s
        integer :: id
        logical :: valid

        id=s%selected_mesh
        valid=s%document%mesh_valid(id)
        associate(v=>s%inspector)
            call v%mesh_card%setVisible(valid)
            if(.not.valid)then
                v%quality_mesh=0
                return
            end if
            if(v%quality_mesh/=id.or.v%quality%revision/=s%document%meshes(id)%content_revision)then
                v%quality_mesh=0
                v%quality_index=0
                v%inverted=0
                v%near=0
                call v%quality_check%setText('Check')
                call v%quality_report%setText('')
                call v%quality_cell%setText('')
            end if
            call v%quality_locate%setEnabled(v%quality_mesh==id.and.v%quality%shown>0.and.scene_mesh_drawn(s,id))
        end associate
    end subroutine sync_mesh_quality

    module procedure check_mesh_quality
        character(:),allocatable :: error,text
        integer :: id,offset

        select type(s=>data)
        type is(studio_t)
            call sync_mesh_quality(s)
            id=s%selected_mesh
            if(.not.s%document%mesh_valid(id))return
            associate(v=>s%inspector,page=>s%inspector%quality)
                offset=0
                if(v%quality_mesh==id.and.page%next_offset<page%total)offset=page%next_offset
                if(offset==0)then
                    v%inverted=0
                    v%near=0
                end if
                call s%document%meshes(id)%quality_page(page,error,offset,threshold=v%quality_threshold%value(),stop_on_full=.true.)
                if(len(error)>0)then
                    call reset_mesh_quality(s)
                    call v%quality_report%setText(error)
                    return
                end if
                v%quality_mesh=id
                v%quality_index=0
                v%inverted=v%inverted+page%inverted
                v%near=v%near+page%near
                text=integer_text(page%next_offset)//' / '//integer_text(page%total)//' scanned · '// &
                    integer_text(v%inverted)//' inverted · '//integer_text(v%near)//' near-degenerate'//new_line('a')// &
                    integer_text(page%shown)//' findings on this page'
                call v%quality_report%setText(text)
                call v%quality_cell%setText('')
                if(page%next_offset<page%total)then
                    call v%quality_check%setText('Next')
                else
                    call v%quality_check%setText('Check')
                end if
                call sync_mesh_quality(s)
            end associate
        end select
    end procedure check_mesh_quality

    module procedure locate_mesh_finding
        character(:),allocatable :: error,text
        integer :: i,part,cell
        type(studio_t),pointer :: s

        s=>callback_workspace(data)
        if(.not.associated(s))return
        call sync_mesh_quality(s)
        associate(v=>s%inspector,page=>s%inspector%quality)
            if(v%quality_mesh==0.or.page%shown==0)return
            i=mod(v%quality_index,page%shown)+1
            call select_workspace_mesh_cell(s,v%quality_mesh,page%cell(i),part,cell,error)
            if(len(error)>0)then
                call v%quality_cell%setText(error)
                return
            end if
            v%quality_index=i
            text='Cell '//integer_text(page%cell(i))//' · Patch '//integer_text(page%patch(i))// &
                ' · Local '//integer_text(cell)//new_line('a')//'Scaled Jacobian '//compact_scalar(page%jacobian(i))// &
                ' · Edge ratio '//compact_scalar(page%ratio(i))
            call v%quality_cell%setText(text)
        end associate
    end procedure locate_mesh_finding

    subroutine refresh_field_summary(s)
        type(studio_t),intent(inout) :: s
        type(selection_target_t) :: item
        integer :: k,i
        character(:),allocatable :: text
        character,parameter :: line=new_line('a')

        text=''
        if(s%document%fields%count()>0)then
            item=field_target(s)
            k=s%document%field_index(item)
            if(k>0)then
                associate(a=>s%document%fields%entries(k)%data,v=>s%document%field_view)
                    if(a%set_count()+a%field_count()>0)then
                        text='Sets '//integer_text(a%set_count())//' · Fields '//integer_text(a%field_count())
                    end if
                    if(s%document%field_visible().and.v%target%id==item%id.and. &
                        v%target%category==item%category.and.v%target%rank==item%rank)then
                        i=a%field_id(v%name)
                        text=text//line//v%name//' · '//trim(a%field_location(i))//' · '//integer_text(a%components(i))//' components'
                        text=text//line//compact_scalar(v%lower)//' … '//compact_scalar(v%upper)//' '//v%units
                        if(len(v%deformation)>0)text=text//line//v%deformation//' × '//compact_scalar(v%scale)
                    end if
                end associate
            end if
        end if
        call s%inspector%field_summary%setText(text)
        call s%inspector%field_summary%setVisible(len(text)>0)
    end subroutine refresh_field_summary

    subroutine refresh_inspector_context(s)
        type(studio_t),intent(inout)::s
        character(len=:),allocatable::text,degrees,controls
        integer,parameter::icons(3)=[23,24,8]
        integer::i

        call s%inspector%sections(1)%setVisible(s%selected_mesh==0.and.s%selected_multipatch==0.and.s%live_scene%valid)
        call sync_mesh_quality(s)
        call refresh_field_summary(s)
        if(s%selected_multipatch>0)return
        if(s%selected_mesh>0)then
            associate(mesh=>s%document%meshes(s%selected_mesh))
                call s%inspector%context_identity%setText(mesh%name)
                text=entity_name(mesh%kind)//' mesh · '//integer_text(mesh%nodes)//' nodes · '//integer_text(mesh%elements)//' cells'
                if(.not.s%document%mesh_valid(s%selected_mesh))text=text//new_line('a')//'Needs update · Mesh → Update stale'
                call s%inspector%context_dimensions%setText(text)
            end associate
            call set_inspector_context_icon(s,5,icon_mesh)
            return
        end if
        if(.not.s%live_scene%valid)then
            call set_inspector_context_icon(s,0,18)
            call s%inspector%context_identity%setText('No selection')
            call s%inspector%context_dimensions%setText('Select an item in Scene or the viewport.')
            return
        end if
        call set_inspector_context_icon(s,s%entity_kind,icons(s%entity_kind))
        call s%inspector%context_identity%setText(s%document%patches%patch_name(s%entity_kind,s%document%patches%active_id(s%entity_kind)))

        associate(scene=>s%live_scene)
        degrees=''
        controls=''
        do i=1,scene%dimension
            if(i>1)then
                degrees=degrees//' × '
                controls=controls//' × '
            end if
            degrees=degrees//integer_text(scene%degree(i))
            controls=controls//integer_text(scene%control_counts(i))
        end do
        text=entity_name(scene%dimension)
        if(scene%dimension==1.and.scene%control_counts(1)==1)text='Point'
        call s%inspector%context_dimensions%setText(text//' · Degree '//degrees// &
            new_line('a')//'Control points '//controls)
        end associate
    end subroutine refresh_inspector_context

    subroutine refresh_probe_widgets(s)
        type(studio_t), intent(inout) :: s
        logical :: was_updating

        call refresh_studio_diagnostics(s)
        call refresh_domain_readout(s)
        call refresh_basis_readout(s)
        was_updating=s%updating; s%updating=.true.
        call s%inspector%fixed_axis%setVisible(s%entity_kind==3)
        call s%inspector%fixed_axis%setCurrentIndex(s%fixed_axis-1)
        call s%probe_u%setValue(s%u); call s%probe_v%setValue(s%v); call s%probe_w%setValue(s%w)
        s%updating=was_updating
        call refresh_probe_coordinates(s)
    end subroutine refresh_probe_widgets

    module procedure refresh_probe_coordinates
        use forcad_studio_measurements, only: probe_in_frame
        character(:), allocatable :: text,parameters,note,caption
        real(dp) :: point(3),derivatives(3,3)
        character(len=3), parameter :: axes='UVW',derivative_axes='uvw'
        character(*),parameter :: table_header='<table cellspacing="0" cellpadding="1" width="100%">'// &
            '<tr style="color:#a7c0d0;"><td width="16%"></td><td align="right" width="28%">X</td>'// &
            '<td align="right" width="28%">Y</td><td align="right" width="28%">Z</td></tr>'
        integer :: i

        call s%inspector%probe_frame%setVisible(s%selected_multipatch==0.and.s%selected_mesh==0.and.s%live_scene%valid.and.s%live_probe%valid)
        if(s%selected_multipatch>0.or.s%selected_mesh>0.or..not.s%live_scene%valid)then
            call set_probe_readout(s%probe_label,'')
            call set_status_hint(s%probe_label,'')
            return
        end if

        associate(info=>s%live_probe)
        call s%inspector%derivative_toggle%setVisible(info%valid)
        call s%inspector%derivative_label%setVisible(info%valid.and.s%inspector%derivative_toggle%isChecked())
        if(.not.info%valid)then
            note='Probe data unavailable.'
            if(allocated(info%diagnostic))note=trim(info%diagnostic%get_message())
            call set_probe_readout(s%probe_label,'Probe unavailable.')
            call set_status_hint(s%probe_label,note)
            return
        end if
        caption=length_caption(s%document%frames%name_at(s%document%frames%active),active_length_unit(s))
        call s%inspector%probe_frame%setText(caption)
        call probe_in_frame(info,s%document%frames%current(),s%document%model_unit,active_length_unit(s),point,derivatives)
        parameters=''
        note=caption//' · Point '//coordinates_text(point,.true.)
        do i=1,info%dimension
            if(all(info%bounds(:,i)==[0.0_dp,1.0_dp]))cycle
            parameters=parameters//' · '//axes(i:i)//'&nbsp;'//compact_scalar(info%parameters(i))
            note=note//' · '//axes(i:i)//' '//number_text(info%parameters(i))
        end do
        text=table_header//probe_row('Point',point)//'</table>'
        if(len(parameters)>0)text=text//'<p style="margin:3px 0;color:#bdd2de;font-size:12px"><b>Patch</b>'//parameters//'</p>'
        call set_probe_readout(s%probe_label,text)
        call set_status_hint(s%probe_label,note)
        text=table_header
        note=caption
        do i=1,info%dimension
            text=text//probe_row('∂P/∂'//derivative_axes(i:i),derivatives(:,i))
            note=note//new_line('a')//'∂P/∂'//derivative_axes(i:i)//': '// &
                coordinates_text(derivatives(:,i),.true.)
        end do
        call set_probe_readout(s%inspector%derivative_label,text//'</table>')
        call set_status_hint(s%inspector%derivative_label,note)
        end associate
    end procedure refresh_probe_coordinates

    subroutine set_probe_readout(label,text)
        type(QLabel), intent(inout) :: label
        character(*), intent(in) :: text

        ! Measuring rich text forces layout. Size hidden rows when shown.
        if(label%text()==text)return
        call label%setText(text)
        if(label%isVisible())call size_probe_readout(label)
    end subroutine set_probe_readout

    subroutine size_probe_readout(label)
        type(QLabel), intent(inout) :: label

        associate(hint=>label%minimumSizeHint())
            call label%setMinimumHeight(hint%height)
        end associate
    end subroutine size_probe_readout

    module procedure show_multipatch_inspector_summary
        use forcad_studio_multipatch_dialog,only: continuity_text
        character(:),allocatable :: details,continuity
        integer :: id,i,failed

        id=s%selected_multipatch
        if(id<1.or.id>count_multipatches(s%document%multipatches))return
        associate(group=>s%document%multipatches%groups(id))
            call s%inspector%context_identity%setText(group%definition%name)
            details=entity_name(group%definition%kind)//' multipatch · '//integer_text(size(group%definition%members))//' members'
            if(allocated(group%definition%joins))then
                associate(joins=>group%definition%joins)
                    if(size(joins)>0)then
                        details=details//new_line('a')//integer_text(size(joins))//' interface'
                        if(size(joins)/=1)details=details//'s'
                        if(group%validation%valid)then
                            do i=1,size(joins)
                                if(i>1)then
                                    if(joins(i-1)%continuity==joins(i)%continuity.and. &
                                        (joins(i-1)%geometric.eqv.joins(i)%geometric))cycle
                                end if
                                continuity=continuity_text(joins(i))
                                if(index(details//' ',' · '//continuity//' ')==0)details=details//' · '//continuity
                            end do
                        else if(allocated(group%validation%joins))then
                            failed=count(.not.group%validation%joins%valid)
                            if(failed>0)details=details//' · '//integer_text(failed)//' invalid'
                        end if
                    end if
                end associate
            end if
            if(group%validation%valid.and.group%validation%controls>0)details=details//new_line('a')// &
                integer_text(group%validation%shared_controls)//' unique controls of '//integer_text(group%validation%controls)
            if(.not.group%validation%valid.and.allocated(group%validation%message))then
                if(len(group%validation%message)>0)details=details//new_line('a')//group%validation%message
            end if
            call s%inspector%context_dimensions%setText(details)
        end associate
        call set_inspector_context_icon(s,4,87)
    end procedure show_multipatch_inspector_summary

    subroutine set_inspector_context_icon(s,kind,glyph)
        type(studio_t), intent(inout) :: s
        integer, intent(in) :: kind,glyph
        type(QIcon) :: icon

        if(s%inspector%context_kind==kind)return
        icon=line_icon(glyph,s%inspector%context_icon)
        call icon%delete()
        s%inspector%context_kind=kind
    end subroutine set_inspector_context_icon

    module procedure refresh_inline_interval
        integer::axis,context(3)
        integer(int64)::revision
        logical::available

        axis=s%knot_axis
        available=s%live_scene%valid.and.s%selected_multipatch==0.and.s%selected_mesh==0.and.s%selection%count()<=1
        call s%widgets%interval_lower%setEnabled(available)
        call s%widgets%interval_upper%setEnabled(available)
        call s%widgets%interval_label%setText(parameter_directions(axis:axis)//' range')
        if(.not.available)then
            s%widgets%interval_context=0
            call s%widgets%interval_lower%setText('')
            call s%widgets%interval_upper%setText('')
            return
        end if
        context=[s%entity_kind,s%live_scene%variant,axis]
        revision=s%document%patches%patch_revision(context(1),context(2))
        if(all(s%widgets%interval_context==context).and.s%widgets%interval_revision==revision.and. &
            s%widgets%interval_document==s%document%document_revision)return
        s%widgets%interval_document=s%document%document_revision
        s%widgets%interval_context=context
        s%widgets%interval_revision=revision
        call s%widgets%interval_lower%setText(number_text(s%live_scene%bounds(1,axis)))
        call s%widgets%interval_upper%setText(number_text(s%live_scene%bounds(2,axis)))
    end procedure refresh_inline_interval

    module procedure refresh_domain_readout
        character(:),allocatable::hint,selected_knot
        character::axis

        if(.not.s%live_probe%valid.or.s%selected_mesh>0.or.s%selected_multipatch>0)then
            call set_status_hint(s%domain,'Select a patch to explore its parameter space')
            return
        end if
        hint='Drag to probe · Scroll to zoom · Middle-drag to pan'
        if(s%live_probe%dimension==3)hint=hint//' · Shift+middle or right drag to orbit'
        hint=hint//' · Shift to edit knots'
        if(s%domain_edit_knots)then
            axis=parameter_directions(s%knot_axis:s%knot_axis)
            select case(s%domain_knot_tool)
            case(knot_insert_tool)
                hint='Click a gap on the '//axis//' ruler to insert a knot'
            case(knot_split_tool)
                hint='Click the '//axis//' ruler to split the patch'
            case(knot_remove_tool)
                hint='Click an interior '//axis//' knot to remove it'
            case default
                hint='Drag to move · Double-click to edit or insert · Delete to remove'
                selected_knot=knot_status_text(s)
                if(len(selected_knot)>0)hint=selected_knot//' · '//hint
            end select
        end if
        call set_status_hint(s%domain,hint)
    end procedure refresh_domain_readout

    module procedure refresh_knot_table
        character::axis_name
        type(QHeaderView)::header,rows
        integer::row_height,visible_groups
        character(*),parameter::indices_title='Indices',multiplicity_title='Mult.'

        call cancel_knot_edit(s)
        s%pending_knots=s%applying_selection.and..not.s%panels(8)%isVisible()
        if(s%pending_knots)return
        axis_name=achar(iachar('U')+s%knot_axis-1)
        call s%knot_table%setHorizontalHeaderLabels([character(len=12)::indices_title,'Knot '//axis_name,multiplicity_title])
        call refresh_live_knots(s,axis_name)
        header=s%knot_table%horizontalHeader()
        call header%setFixedHeight(max(22,header%lineHeight()+6))
        call header%resizeSection(0,max(56,header%textWidth(indices_title)+12))
        call header%resizeSection(2,max(56,header%textWidth(multiplicity_title)+12))
        rows=s%knot_table%verticalHeader()
        row_height=max(23,s%knot_table%lineHeight()+6)
        call rows%setMinimumSectionSize(row_height)
        call rows%setDefaultSectionSize(row_height)
        visible_groups=min(3,s%knot_table%rowCount())
        call s%knot_table%setFixedHeight(header%height()+2+visible_groups*row_height)
        call s%knot_table%scrollToTop()
        call s%knot_table%setCurrentCell(-1,-1)
    end procedure refresh_knot_table

    subroutine refresh_live_knots(s,axis_name)
        type(studio_t),intent(inout)::s
        character(len=1),intent(in)::axis_name
        character(len=:),allocatable::indices,detail
        character(len=26)::precise_knot
        integer::n,last,first,row

        n=0
        if(s%live_scene%valid.and.s%live_scene%dimension==s%entity_kind)then
            if(allocated(s%live_scene%axes(s%knot_axis)%knots))n=size(s%live_scene%axes(s%knot_axis)%knots)
        end if
        if(n==0)then
            s%live_knots=[real(dp)::]
            s%live_knot_groups=[real(dp)::]
            call s%domain%update()
            call s%knot_table%setRowCount(0)
            detail='Knot data unavailable.'
            call set_status_hint(s%knot_table,detail)
            return
        end if
        s%live_knots=s%live_scene%axes(s%knot_axis)%knots
        associate(knots=>s%live_knots)
        s%live_knot_groups=pack(knots,[.true.,knots(2:n)/=knots(:n-1)])
        call s%domain%update()
        call set_status_hint(s%knot_table,integer_text(n)//' stored '//axis_name// &
            ' knots · Double-click an interior value or press Enter to move its group')
        call s%knot_table%setRowCount(size(s%live_knot_groups))
        first=1
        row=0
        do last=1,n
            if(last<n)then
                if(knots(last)==knots(last+1))cycle
            end if
            indices=integer_text(first-1)
            if(last>first)indices=indices//'–'//integer_text(last-1)
            write(precise_knot,'(es26.17e3)')knots(first)
            call set_knot_item(s%knot_table,row,0,indices)
            call set_knot_item(s%knot_table,row,1,compact_scalar(knots(first)),trim(adjustl(precise_knot)))
            call set_knot_item(s%knot_table,row,2,integer_text(last-first+1))
            first=last+1
            row=row+1
        end do
        end associate
    end subroutine refresh_live_knots

    subroutine set_knot_item(table,row,column,text,detail)
        type(QTableWidget),intent(in)::table
        integer,intent(in)::row,column
        character(len=*),intent(in)::text
        character(len=*),intent(in),optional::detail
        type(QTableWidgetItem)::item
        item=QTableWidgetItem(text)
        call item%setFlags(ior(Qt_ItemIsEnabled,Qt_ItemIsSelectable))
        call item%setTextAlignment(Qt_AlignCenter)
        if(present(detail))then
            call set_status_hint(item,detail)
        else
            call set_status_hint(item,text)
        end if
        call table%setItem(row,column,item)
    end subroutine set_knot_item

    module procedure on_knot_double_click
        real(dp)::value
        type(studio_t),pointer :: s

        s=>callback_workspace(data)
        if(.not.associated(s))return
        if(column/=1)return
        if(.not.allocated(s%live_knot_groups))return
        if(row<0.or.row>=size(s%live_knot_groups))return
        value=s%live_knot_groups(row+1)
        associate(bounds=>s%live_scene%bounds(:,s%knot_axis))
            if(value>bounds(1).and.value<bounds(2))call edit_exact_knot(s,value)
        end associate
    end procedure on_knot_double_click

    module procedure on_knot_table_selection
        character(:),allocatable :: text

        if(merge(row,-1,column>=0)==merge(previous_row,-1,previous_column>=0))return
        select type(s=>data)
        type is(studio_t)
            call s%domain%update()
            if(s%basis%isVisible())call s%basis%update()
            call refresh_domain_readout(s)
            if(s%updating.or..not.(s%domain%hasFocus().or.s%knot_table%hasFocus()))return
            text=knot_status_text(s)
            if(len(text)>0)call s%status%showMessage(text,3800,record=.false.)
        end select
    end procedure on_knot_table_selection

    module procedure on_domain
        integer::i
        select type(s=>data)
        type is(studio_t)
            if(s%updating)return
            do i=1,5
                s%domain_layers(i)=s%domain_overlays(i)%isChecked()
            end do
            call sync_controls(s); call s%domain%update()
        end select
    end procedure on_domain

    module procedure on_fixed_axis
        select type(s=>data)
        type is(studio_t)
            if(s%updating.or.index<0.or.index>2.or.s%entity_kind/=3)return
            call set_parameter_probe(s,[s%u,s%v,s%w],index+1)
        end select
    end procedure on_fixed_axis

    module procedure on_probe
        select type(s=>data)
        type is(studio_t)
            if(s%updating)return
            call set_parameter_probe(s,[s%probe_u%value(),s%probe_v%value(),s%probe_w%value()])
        type is(QLabel)
            call size_probe_readout(s)
        end select
    end procedure on_probe

    module procedure set_parameter_probe
        character(:),allocatable :: text
        logical :: context_changed,slice_changed

        if(present(fixed_axis))s%fixed_axis=fixed_axis
        slice_changed=(s%fixed_axis/=s%live_slice_axis.or. &
            normalized(s%fixed_axis)/=s%live_normalized(s%fixed_axis)).and.show_volume_slice(s)
        s%u=normalized(1); s%v=normalized(2); s%w=normalized(3)
        call refresh_live_data(s,context_changed)
        if(context_changed)then
            call refresh_inspector(s)
        else
            call refresh_probe_widgets(s)
        end if
        if(context_changed.or.slice_changed)then
            call repaint_all(s)
        else
            call s%surface%QtfWidget%update()
            call s%domain%update()
            call s%basis%update()
        end if
        text=probe_status_text(s)
        if(len(text)>0)call s%status%showMessage(text,3500,record=.false.)
    end procedure set_parameter_probe
end submodule forcad_studio_ui_inspection
