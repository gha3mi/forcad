submodule(studio_ui) studio_ui_inspection
    use studio_parametric, only: edit_dimension, describe_dimension, dimension_ids
    use qt, only: QHeaderView, Qt_NoButton
    use studio_knot_interaction, only: edit_exact_knot,cancel_knot_edit
    use studio_viewport_scene, only: show_volume_slice
    use studio_selection_status, only: probe_status_text,knot_status_text
    implicit none(type, external)
contains
    function fixed(value,places) result(text)
        real(dp),intent(in)::value
        integer,intent(in),optional::places
        character(len=:),allocatable::text
        character(len=32)::buffer,fmt
        integer::n
        n=4; if(present(places))n=places
        write(fmt,'("(F20.",I0,")")')n
        write(buffer,fmt)value
        text=trim(adjustl(buffer))
    end function fixed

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
            call set_active_patch(kind,variant,catalog=s%document%patches)
            if(reveal)then
                call studio_scene_set_visible(s%document%scene,kind,variant,.true.,catalog=s%document%patches)
                call sync_scene_visibility_icons(s%widgets%project_browser,s,kind,variant)
            end if
        end if
        call forget_workspace_selection(s)
        new_target=s%selected_mesh>0.or.s%selected_multipatch>0.or.kind/=s%entity_kind.or. &
            active_patch_id(kind,catalog=s%document%patches)/=s%live_scene%variant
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
        call repaint_all(s)
    end procedure select_patch

    module procedure connect_dimension_inputs
        call s%inspector%parameter%currentIndexChanged%connect(pick_dimension,s)
        call s%inspector%formula%returnPressed%connect(commit_dimension,s)
        call s%inspector%edit_formula%clicked%connect(unlock_dimension,s)
        call s%inspector%detach_feature%clicked%connect(detach_dimension,s)
    end procedure

    subroutine refresh_dimensions(s)
        type(studio_t),intent(inout) :: s
        integer :: i,id,selected,unit
        integer(int64) :: stamp

        associate(v=>s%inspector,c=>s%document%patches)
            id=0
            if(s%live_scene%valid.and.s%selected_mesh==0.and.s%selected_multipatch==0)then
                id=c%linked_feature(s%entity_kind,s%live_scene%variant)
                if(id>0)then
                    if(c%design%unit/=s%document%model_unit)id=0
                end if
            end if
            if(id==0)then
                if(allocated(v%dimension_ids))deallocate(v%dimension_ids)
                call v%dimension_card%setVisible(.false.)
                return
            end if
            stamp=c%patch_revision(s%entity_kind,s%live_scene%variant)
            unit=active_length_unit(s)
            if(allocated(v%dimension_ids).and.stamp==v%dimension_stamp.and.unit==v%dimension_unit.and. &
                v%design_revision==c%design%model%revision())return
            selected=0
            if(allocated(v%dimension_ids))then
                i=v%parameter%currentIndex()+1
                if(i>0.and.i<=size(v%dimension_ids))selected=v%dimension_ids(i)
            end if
            v%binding=.true.
            call dimension_ids(c,s%entity_kind,s%live_scene%variant,v%dimension_ids)
            call v%parameter%clear()
            do i=1,size(v%dimension_ids)
                call v%parameter%addItem(c%design%model%name(v%dimension_ids(i)))
            end do
            i=max(1,findloc(v%dimension_ids,selected,dim=1))
            call v%parameter%setCurrentIndex(i-1)
            v%dimension_stamp=stamp
            v%design_revision=c%design%model%revision()
            v%dimension_unit=unit
            v%binding=.false.
            call pick_dimension(i-1,s)
            call v%dimension_card%setVisible(size(v%dimension_ids)>0)
        end associate
    end subroutine

    subroutine pick_dimension(index,data)
        integer,intent(in) :: index
        class(*),intent(inout),optional :: data
        character(:),allocatable :: name,formula,value,links

        select type(s=>data)
        type is(studio_t)
            associate(v=>s%inspector)
                if(v%binding.or..not.allocated(v%dimension_ids))return
                if(index<0.or.index>=size(v%dimension_ids))return
                call describe_dimension(s%document%patches,v%dimension_ids(index+1),v%dimension_unit, &
                    name,formula,value,v%editable,links)
                call v%dimension_value%setText(trim(merge('Driving','Derived',v%editable))//' · '//value)
                call v%formula%setText(formula)
                call v%formula%setReadOnly(.not.v%editable)
                call v%edit_formula%setVisible(.not.v%editable)
                call v%dimension_links%setText(links)
                call v%dimension_links%setVisible(len(links)>0)
            end associate
        end select
    end subroutine

    subroutine detach_dimension(data)
        class(*),intent(inout),optional :: data
        character(:),allocatable :: error
        select type(s=>data)
        type is(studio_t)
            associate(v=>s%inspector,c=>s%document%patches)
                if(v%binding.or..not.s%live_scene%valid.or..not.allocated(c%design))return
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
    end subroutine

    subroutine unlock_dimension(data)
        class(*),intent(inout),optional :: data
        select type(s=>data)
        type is(studio_t)
            associate(v=>s%inspector)
                v%editable=.true.
                call v%formula%setReadOnly(.false.)
                call v%edit_formula%setVisible(.false.)
                call v%formula%setFocus()
            end associate
        end select
    end subroutine

    subroutine commit_dimension(data)
        class(*),intent(inout),optional :: data
        integer :: i
        character(:),allocatable :: error
        logical :: changed

        select type(s=>data)
        type is(studio_t)
            associate(v=>s%inspector,c=>s%document%patches)
                if(v%binding.or..not.v%editable.or..not.allocated(v%dimension_ids))return
                if(.not.allocated(c%design))return
                if(c%patch_revision(s%entity_kind,s%live_scene%variant)/=v%dimension_stamp.or. &
                    c%design%model%revision()/=v%design_revision)then
                    call refresh_dimensions(s)
                    return
                end if
                i=v%parameter%currentIndex()+1
                if(i<1.or.i>size(v%dimension_ids))return
                call edit_dimension(s%document,v%dimension_ids(i),v%formula%text(),v%dimension_unit,changed,error)
                if(.not.changed)v%design_revision=c%design%model%revision()
                if(len(error)>0)then
                    call s%status%showMessage(error,5000,warning=.true.)
                    return
                end if
                if(.not.changed)then
                    call pick_dimension(i-1,s)
                    return
                end if
            end associate
            s%live_scene%valid=.false.
            call refresh_inspector(s)
            call refresh_knot_table(s)
            call sync_controls(s)
            call repaint_all(s)
        end select
    end subroutine

    module procedure refresh_inspector
        character(len=:),allocatable::parameter_summary
        integer::i,variant
        integer,parameter::icons(3)=[23,24,8]
        call refresh_parameters(s)
        select case(s%entity_kind)
        case(1)
            parameter_summary='1 parameter · U'
            call s%domain%setAccessibleName('Curve parameter domain U')
        case(3)
            parameter_summary='3 parameters · U / V / W'
            call s%domain%setAccessibleName('Three-dimensional volume parameter domain U, V and W')
        case default
            parameter_summary='2 parameters · U / V'
            call s%domain%setAccessibleName('Surface parameter domain U and V')
        end select
        call s%inspector%context_dimensions%setText(parameter_summary)
        if(s%selected_mesh==0.and.s%selected_multipatch==0)call set_inspector_context_icon(s,s%entity_kind,icons(s%entity_kind))
        call s%probe_v%setEnabled(s%entity_kind>=2)
        call s%probe_w%setEnabled(s%entity_kind==3)
        call s%inspector%probe_v_label%setEnabled(s%entity_kind>=2)
        call s%probe_v%setVisible(s%entity_kind>=2); call s%inspector%probe_v_label%setVisible(s%entity_kind>=2)
        call s%probe_w%setVisible(s%entity_kind==3); call s%inspector%probe_w_label%setVisible(s%entity_kind==3)
        do i=1,3
            call s%knot_buttons(i)%setEnabled(i<=s%entity_kind)
            call s%knot_buttons(i)%setVisible(i<=s%entity_kind)
            call s%widgets%entity_menu_actions(i)%setEnabled(any([(document_patch(s,i,variant),variant=1,single_patch_count(i,catalog=s%document%patches))]))
        end do
        call refresh_live_data(s)
        call refresh_inline_interval(s)
        call refresh_inspector_context(s,parameter_summary)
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
        patch_id=active_patch_id(s%entity_kind,catalog=s%document%patches)
        if((allocated(s%selection%items).and.s%selection%count()==0).or. &
            s%selected_mesh>0.or..not.document_patch(s,s%entity_kind,patch_id))then
            s%live_scene%valid=.false.
            s%live_probe%valid=.false.
            s%live_plot%valid=.false.
            return
        end if
        same_patch=s%live_scene%dimension==s%entity_kind.and.s%live_scene%variant==patch_id
        if(present(context_changed))context_changed=.not.same_patch.or..not.s%live_scene%valid
        if(.not.same_patch.or..not.s%live_scene%valid)then
            call refresh_studio_scene(s%document%scene,catalog=s%document%patches)
            previous_counts=s%live_scene%control_counts
            associate(entry=>s%document%scene%catalog(s%entity_kind)%entries(patch_id))
                if(entry%revision==single_patch_revision(s%entity_kind,patch_id,catalog=s%document%patches))then
                    s%live_scene=entry%patch
                else
                    call read_single_patch_scene(s%entity_kind,s%live_scene,patch_id,catalog=s%document%patches)
                end if
            end associate
            if(.not.same_patch.or.any(previous_counts/=s%live_scene%control_counts))then
                s%selected_control=0
                s%control_dragging=.false.
            end if
            s%live_normalized=-1.0_dp
            s%live_plot_axis=0
            s%live_slice_w=-1.0_dp
            if(allocated(s%live_slice))deallocate(s%live_slice)
        end if
        if(.not.s%live_scene%valid)then
            s%live_probe%valid=.false.
            s%live_probe%message='Patch data unavailable.'
            s%live_plot%valid=.false.
            return
        end if

        normalized=[s%u,s%v,s%w]
        moved=any(normalized(:s%entity_kind)/=s%live_normalized(:s%entity_kind))
        if(moved.or.s%live_probe_axis/=s%knot_axis)then
            call read_single_patch(s%entity_kind,normalized,s%knot_axis,s%live_probe,patch_id,catalog=s%document%patches)
            s%live_probe_axis=s%knot_axis
        end if
        axis=s%knot_axis
        ! A change along the sampled direction moves the guide only.
        slice_moved=any(normalized(:axis-1)/=s%live_normalized(:axis-1)).or. &
            any(normalized(axis+1:s%entity_kind)/=s%live_normalized(axis+1:s%entity_kind))
        if(s%live_plot_axis/=axis.or.(s%live_plot_derivative.neqv.s%basis_derivative).or.slice_moved)then
            call read_single_patch_plot(s%entity_kind,normalized,axis,s%basis_derivative,s%live_plot,patch_id,catalog=s%document%patches)
            s%live_plot_axis=axis
            s%live_plot_derivative=s%basis_derivative
        end if
        if(s%entity_kind==3.and.s%w/=s%live_slice_w)then
            call read_single_patch_slice(normalized,s%live_scene,s%live_slice,catalog=s%document%patches)
            s%live_slice_w=s%w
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
        if(id>0.and..not.s%mesh_only.and.(s%layers(4).or.s%feature_pick_mode==pick_control_points))then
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
        use studio_canvas_controls, only: display_control_fields,hide_control_fields
        use forcad, only: coordinate_frame
        type(studio_t), intent(inout) :: s
        type(coordinate_frame) :: frame
        type(single_patch_controls)::controls
        integer::point
        character(:),allocatable::name

        frame=s%document%frames%current()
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
                    name=name//' · '//s%document%frames%name_at(s%document%frames%active)
                    if(active_length_unit(s)/=unitless)name=length_caption(name,active_length_unit(s))
                    call s%inspector%selected_control_label%setText(name//new_line('a')// &
                        coordinates_text(display_length(frame%point_to_local(s%shared_controls%points(:,point)),s%document%model_unit, &
                            active_length_unit(s)),.false.)//' · Weight '//compact_scalar(s%shared_controls%weights(point)))
                    call display_control_fields(s,point,s%shared_controls%points(:,point),s%shared_controls%weights(point),active_length_unit(s))
                    call s%inspector%selected_control_row%show()
                    return
                end if
            end if
            call hide_control_fields(s)
            call s%inspector%selected_control_row%hide()
            return
        end if
        if(point>0.and.s%live_scene%valid)then
            call read_single_patch_controls(s%entity_kind,controls,variant=s%live_scene%variant,catalog=s%document%patches)
            if(controls%valid)then
                if(point<=size(controls%weights))then
                    name='Control point ('//control_index_text(point,controls%counts,s%entity_kind)//')'
                    name=name//' · '//s%document%frames%name_at(s%document%frames%active)
                    if(active_length_unit(s)/=unitless)name=length_caption(name,active_length_unit(s))
                    call s%inspector%selected_control_label%setText(name//new_line('a')// &
                        coordinates_text(display_length(frame%point_to_local(controls%points(:,point)),s%document%model_unit,active_length_unit(s)),.false.)// &
                        ' · Weight '//compact_scalar(controls%weights(point)))
                    call display_control_fields(s,point,controls%points(:,point),controls%weights(point),active_length_unit(s))
                    call s%inspector%selected_control_row%show()
                    return
                end if
            end if
        end if
        call hide_control_fields(s)
        call s%inspector%selected_control_row%hide()
    end subroutine update_control_inspector

    module procedure refresh_edit_actions
        use studio_command_registry, only: command_enabled
        integer::i,kind,variant,rgb(3),opacity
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
        call s%widgets%edit_controls_action%setEnabled(command_enabled(edit_controls_command,context))
        call s%widgets%undo_patch_action%setEnabled(context%can_undo)
        call s%toolbar_actions(5)%setEnabled(context%can_redo)
        call s%widgets%ribbon%alternate_redo_action%setEnabled(context%can_redo)
        call s%widgets%insert_knot_action%setEnabled(can_edit)
        call s%widgets%insert_knot_button%setEnabled(can_edit)
        call s%widgets%remove_knot_action%setEnabled(can_remove)
        call s%widgets%remove_knot_button%setEnabled(can_remove)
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
        call s%panel_actions(5)%setEnabled(.not.has_group)
        call s%panel_actions(6)%setEnabled(.not.has_group)
        do i=1,size(s%widgets%ribbon%profile_actions)
            call s%widgets%ribbon%profile_actions(i)%setEnabled(command_enabled(construction_command+i-1,context))
        end do
        kind=s%entity_kind
        variant=active_patch_id(kind,catalog=s%document%patches)
        if(has_group)then
            kind=s%document%multipatches%groups(s%selected_multipatch)%definition%kind
            variant=s%document%multipatches%groups(s%selected_multipatch)%definition%members(1)
        end if
        call get_studio_material(s%document%scene,kind,variant,rgb,opacity)
        call s%widgets%translucent_action%setEnabled(has_shape)
        call s%widgets%translucent_action%setChecked(has_shape.and.opacity<255)
        call s%widgets%material_color_action%setEnabled(has_shape)
        call s%widgets%transform_action%setEnabled(has_shape)
        call s%widgets%ribbon%deform%setEnabled(context%can_deform)
        do i=1,size(s%widgets%ribbon%transform_tools)
            call s%widgets%ribbon%transform_tools(i)%setEnabled(has_shape)
        end do
        do i=1,size(s%widgets%ribbon%pattern_tools)
            call s%widgets%ribbon%pattern_tools(i)%setEnabled(context%can_pattern)
        end do
        call s%widgets%export_iges_action%setEnabled(command_enabled(export_iges_command,context))
        call s%widgets%export_vtk_action%setEnabled(has_shape)
        if(can_remove)then
            call set_status_hint(s%widgets%remove_knot_button,'Choose a direction and remove an interior knot')
        else
            call set_status_hint(s%widgets%remove_knot_button,'This patch has no interior knots')
        end if
    end procedure refresh_edit_actions

    module procedure can_reduce_degree

        available=s%live_scene%valid.and.any(s%live_scene%degree(:s%entity_kind)>0)
    end procedure can_reduce_degree

    module procedure can_remove_knot
        integer::axis,first,last

        available=.false.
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
            if(available)return
        end do
    end procedure can_remove_knot

    module procedure refresh_studio_diagnostics
        character(:),allocatable :: issue

        issue=studio_diagnostic_summary(s)
        call s%inspector%repair_diagnostic%setVisible(len(issue)>0)
        if(len(issue)==0)issue='No issues reported for this selection.'
        call s%diagnostic_label%setText(issue)
    end procedure refresh_studio_diagnostics

    subroutine refresh_inspector_context(s,parameter_summary)
        type(studio_t),intent(inout)::s
        character(len=*),intent(in)::parameter_summary
        character(len=:),allocatable::text,degrees,controls
        integer::i

        call s%inspector%sections(1)%setVisible(s%selected_mesh==0.and.s%selected_multipatch==0.and.s%live_scene%valid)
        if(s%selected_multipatch>0)return
        if(s%selected_mesh>0)then
            associate(mesh=>s%document%meshes(s%selected_mesh))
                call s%inspector%context_identity%setText(mesh%name)
                text=entity_name(mesh%kind)//' mesh · '//integer_text(mesh%nodes)//' nodes · '//integer_text(mesh%elements)//' cells'
                if(.not.studio_mesh_valid(s,s%selected_mesh))text=text//new_line('a')//'Needs update · Mesh → Update stale'
                call s%inspector%context_dimensions%setText(text)
            end associate
            call set_inspector_context_icon(s,5,icon_mesh)
            return
        end if
        if(.not.s%live_scene%valid)then
            call s%inspector%context_identity%setText('No patch selected')
            call s%inspector%context_dimensions%setText('Create or select geometry to inspect it.')
            return
        end if
        call s%inspector%context_identity%setText(single_patch_name(s%entity_kind,active_patch_id(s%entity_kind,catalog=s%document%patches),catalog=s%document%patches))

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
        call s%inspector%context_dimensions%setText(parameter_summary//new_line('a')//'Degree '//degrees// &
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
        call s%probe_u%setValue(s%u); call s%probe_v%setValue(s%v); call s%probe_w%setValue(s%w)
        s%updating=was_updating
        call refresh_probe_coordinates(s)
    end subroutine refresh_probe_widgets

    module procedure refresh_probe_coordinates
        use studio_measurements, only: probe_in_frame
        character(:), allocatable :: text,parameters,note,caption
        real(dp) :: point(3),derivatives(3,3)
        character(len=3), parameter :: axes='UVW',derivative_axes='uvw'
        integer :: i

        call s%inspector%probe_frame%setVisible(s%selected_multipatch==0.and.s%selected_mesh==0.and.s%live_scene%valid.and.s%live_probe%valid)
        if(s%selected_multipatch>0)return
        if(s%selected_mesh>0.or..not.s%live_scene%valid)then
            call set_probe_readout(s%probe_label,'')
            call set_status_hint(s%probe_label,'')
            return
        end if

        associate(info=>s%live_probe)
        if(.not.info%valid)then
            note='Probe data unavailable.'
            if(allocated(info%message))then
                if(len(info%message)>0)note=info%message
            end if
            call set_probe_readout(s%probe_label,'Probe unavailable.')
            call set_status_hint(s%probe_label,note)
            return
        end if
        caption=length_caption(s%document%frames%name_at(s%document%frames%active),active_length_unit(s))
        call s%inspector%probe_frame%setText(caption)
        call probe_in_frame(info,s%document%frames%current(),s%document%model_unit,active_length_unit(s),point,derivatives)
        parameters=''
        do i=1,info%dimension
            if(i>1)parameters=parameters//' · '
            parameters=parameters//axes(i:i)//' '//fixed(info%parameters(i))
        end do
        text='<p style="margin:3px 0;color:#bdd2de;font-size:12px"><b>Patch parameters</b> · '//parameters//'</p>'// &
            '<table cellspacing="0" cellpadding="3" width="100%">'// &
            '<tr style="color:#a7c0d0;"><td></td><td align="right">X</td><td align="right">Y</td><td align="right">Z</td></tr>'// &
            probe_row('Point',point)
        note=caption//' · Point '// &
            coordinates_text(point,.true.)
        do i=1,info%dimension
            text=text//probe_row('∂P/∂'//derivative_axes(i:i),derivatives(:,i))
            note=note//new_line('a')//'∂P/∂'//derivative_axes(i:i)//': '// &
                coordinates_text(derivatives(:,i),.true.)
        end do
        call set_probe_readout(s%probe_label,text//'</table>')
        call set_status_hint(s%probe_label,note)
        end associate
    end procedure refresh_probe_coordinates

    subroutine set_probe_readout(label,text)
        type(QLabel), intent(inout) :: label
        character(*), intent(in) :: text

        call label%setText(text)
        associate(hint=>label%minimumSizeHint())
            call label%setMinimumHeight(hint%height)
        end associate
    end subroutine set_probe_readout

    module procedure show_multipatch_inspector_summary
        use studio_multipatch_dialog,only: continuity_text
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
        available=s%live_scene%valid.and.s%selected_multipatch==0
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
        if(all(s%widgets%interval_context==context).and.s%widgets%interval_revision==revision)return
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

    module procedure on_probe
        select type(s=>data)
        type is(studio_t)
            if(s%updating)return
            call set_parameter_probe(s,[s%probe_u%value(),s%probe_v%value(),s%probe_w%value()])
        end select
    end procedure on_probe

    module procedure set_parameter_probe
        character(:),allocatable :: text
        logical :: context_changed,slice_changed

        slice_changed=normalized(3)/=s%w.and.show_volume_slice(s)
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
end submodule studio_ui_inspection
