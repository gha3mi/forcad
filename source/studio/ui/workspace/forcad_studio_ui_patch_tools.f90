submodule(forcad_studio_ui) forcad_studio_ui_patch_tools
    use fordebug, only: debug,debug_error
    use forcad_studio_diagnostics, only: show_studio_diagnostic
    use forcad_studio_signals, only: connect_notification
    use forcad_studio_selection_status, only: knot_status_text
    use forcad_studio_status_hints, only: register_status_menu
    use forcad_studio_state, only: sync_tool_row,refinement_current,clear_refinement_marks,scene_patch_drawn
    use forcad_studio_multipatch_refine, only: multipatch_refinement_bounds,multipatch_refinement_plan_t, &
        plan_multipatch_refinement,commit_multipatch_refinement,edit_document_degree
    use qt, only: QTimer, QSizePolicy_Fixed, QButtonGroup, QCursor_pos, Qt_Key_Return, Qt_Key_Enter
    use forcad_studio_tool_style, only: tool_row,tool_field,tool_shortcuts,exit_refinement
    use forcad_studio_geometry_ops, only: commit_patch_section,commit_patch_reverse
    use forcad_studio_parameter_editor, only: parameter_direction_buttons,focus_exact_input
    use forcad_studio_workspace_widgets, only: workspace_action
    use forcad_studio_selection, only: pick_face
    implicit none(type, external)
contains
    module procedure on_control_open
        if(s%selected_control<1)return
        s%control_fields%dismissed=0
        call on_control_selection(s)
        if(s%control_fields%point==s%selected_control)then
            call s%control_fields%field(1)%setFocus()
        else
            call s%status%showMessage('Show control points and finish the active tool to edit this point.',3500)
        end if
    end procedure on_control_open

    module procedure edit_workspace_controls
        type(multipatch_controls_t) :: shared
        integer :: assembly,point

        assembly=s%selected_multipatch
        point=s%selected_control
        if(assembly==0.and.s%live_scene%valid)then
            assembly=joined_patch_assembly(s%document,s%entity_kind,s%live_scene%variant)
            if(assembly>0)then
                call read_document_multipatch_controls(s%document,assembly,shared)
                point=assembly_control_id(shared,s%live_scene%variant,point)
            end if
        end if
        if(assembly>0)then
            call refresh_multipatch(s%document%multipatches,assembly,.false.,catalog=s%document%patches)
            if(.not.allocated(s%document%multipatches%groups(assembly)%native))then
                call show_patch_issue(s,2047,'Resolve the multipatch interfaces before editing controls.',5000, &
                    'Check the interfaces and reconnect inconsistent members.')
                return
            end if
            if(edit_multipatch_controls(s%window,s%document,assembly,point,active_length_unit(s)))then
                call refresh_edited_multipatch(s,assembly,point,'Multipatch control edit applied')
            end if
        else if(s%live_scene%valid)then
            if(edit_single_patch_controls(s%window,s%entity_kind,point, &
                s%document%model_unit,active_length_unit(s),catalog=s%document%patches,patch_id=s%live_scene%variant, &
                frame=s%document%frames%current(),frame_name=s%document%frames%name_at(s%document%frames%active)))then
                s%live_scene%valid=.false.
                call select_entity(s,s%entity_kind)
                call s%status%showMessage('Control edit applied',3500)
            end if
        end if
    end procedure edit_workspace_controls

    module procedure on_control_move
        call apply_control_values(s,point,position)
    end procedure on_control_move

    module procedure apply_control_values
        use forcad_studio_state, only: selected_patch_controls
        use forcad_studio_multipatch_tools, only: assembly_control_ids,set_control_displacement
        type(debug) :: diagnostic
        type(single_patch_controls)::controls
        type(multipatch_controls_t)::shared
        logical::changed
        character(:),allocatable::error
        integer :: assembly,global_id,moved
        integer,allocatable :: selected(:),ids(:)

        assembly=s%selected_multipatch
        global_id=point
        if(assembly>0)then
            shared=s%shared_controls
        else if(s%live_scene%valid)then
            selected=selected_patch_controls(s,s%entity_kind,s%live_scene%variant,point)
            assembly=joined_patch_assembly(s%document,s%entity_kind,s%live_scene%variant)
            if(assembly>0)then
                call read_document_multipatch_controls(s%document,assembly,shared)
                global_id=assembly_control_id(shared,s%live_scene%variant,point)
            end if
        end if
        if(assembly>0)then
            if(.not.shared%valid)then
                call show_patch_issue(s,2047,'Resolve the multipatch interfaces before editing controls.',5000, &
                    'Check the interfaces and reconnect inconsistent members.')
                return
            end if
            if(global_id<1.or.global_id>size(shared%points,2))return
            moved=1
            if(s%selected_multipatch==assembly.and.allocated(s%selected_shared_controls))then
                if(any(s%selected_shared_controls==global_id))moved=size(s%selected_shared_controls)
                call set_multipatch_control_displacement(shared,global_id,position,s%selected_shared_controls)
            else if(allocated(selected))then
                ids=assembly_control_ids(shared,s%live_scene%variant,selected)
                if(size(ids)==0)return
                call set_multipatch_control_displacement(shared,global_id,position,ids)
                moved=size(ids)
            else
                call set_multipatch_control_displacement(shared,global_id,position)
            end if
            if(present(weight))shared%weights(global_id)=weight
            call commit_document_multipatch_controls(s%document,assembly,shared,changed,error,diagnostic=diagnostic)
        else
            if(.not.s%live_scene%valid)return
            call s%document%patches%read_controls(s%entity_kind,controls,variant=s%live_scene%variant)
            if(.not.controls%valid.or.point<1)return
            if(point>size(controls%weights))return
            call set_control_displacement(controls%points,point,position,selected)
            if(present(weight))controls%weights(point)=weight
            call s%document%patches%commit_controls(s%entity_kind,controls,changed,error, &
                patch_id=s%live_scene%variant,diagnostic=diagnostic)
        end if

        call show_studio_diagnostic(s,diagnostic,5000,'edit_controls')
        if(diagnostic%has_error())then
            call refresh_studio_diagnostics(s)
        else if(len(error)>0)then
            call show_patch_issue(s,2049,error,5000,'Select an editable control and check its assembly membership.')
        else if(.not.changed)then
            return
        else if(assembly>0)then
            if(moved==1)then
                call refresh_edited_multipatch(s,assembly,global_id,'Multipatch control edited')
            else
                call refresh_edited_multipatch(s,assembly,global_id,integer_text(moved)//' multipatch controls edited',ids)
            end if
        else
            s%live_scene%valid=.false.
            call refresh_inspector(s)
            call repaint_all(s)
            if(size(selected)>1)then
                call s%status%showMessage(integer_text(size(selected))//' controls edited',3500)
            else
                call s%status%showMessage('Control edited',3500)
            end if
        end if
    end procedure apply_control_values

    subroutine refresh_edited_multipatch(s,assembly,point,message,selected)
        type(studio_t), intent(inout), target :: s
        integer, intent(in) :: assembly,point
        character(*), intent(in) :: message
        integer,optional,intent(in) :: selected(:)

        s%live_scene%valid=.false.
        if(s%selected_multipatch/=assembly)then
            call apply_workspace_selection(s,selection_target_t(selection_assembly,assembly),selection_replace)
        else
            call refresh_inspector(s)
        end if
        if(s%shared_controls%valid)then
            s%selected_control=point
            if(present(selected))s%selected_shared_controls=selected
            if(point>0.and..not.allocated(s%selected_shared_controls))s%selected_shared_controls=[point]
            call on_control_selection(s)
        end if
        call s%status%showMessage(message,3500)
        call repaint_all(s)
    end subroutine refresh_edited_multipatch

    module procedure on_interval_apply
        type(studio_t),pointer :: s

        s=>callback_workspace(data)
        if(.not.associated(s))return
        call invoke_command(s,apply_interval_command)
    end procedure on_interval_apply

    module procedure reverse_patch
        integer :: kind,source,axis
        logical :: changed
        character(:),allocatable :: name,error

        if(.not.s%live_scene%valid.or.s%selected_multipatch>0.or.s%selected_mesh>0)return
        kind=s%entity_kind
        source=s%live_scene%variant
        if(.not.can_restructure_patch(s))then
            call s%status%showMessage('Detach this patch from its multipatch before reversing it.',5000)
            return
        end if
        name=s%document%patches%patch_name(kind,source)
        axis=1
        if(kind>1)axis=choose_patch_direction(s,kind,source,name,reverse_patch_command)
        if(axis==0)return
        call commit_patch_reverse(s%document,kind,source,axis,changed,error)
        if(len(error)>0)then
            call show_patch_issue(s,2050,error,6500,'Select one independent patch and a direction to reverse.')
            return
        end if
        if(changed)call finish_patch_tool(s,kind,axis,'Reversed '//parameter_directions(axis:axis)//' direction · '//name)
    end procedure reverse_patch

    module procedure apply_patch_range
        type(debug) :: issue
        integer :: kind,source
        character(:),allocatable :: name,message

        created=0
        error='Select a patch and one of its parameter directions.'
        if(.not.s%live_scene%valid.or.s%selected_multipatch>0.or.s%selected_mesh>0)return
        kind=s%entity_kind
        if(axis<1.or.axis>kind)return
        source=s%live_scene%variant
        name=s%document%patches%patch_name(kind,source)
        call commit_patch_range(s%document,kind,source,axis,lower,upper,splitting,created,error,split_members,issue)
        if(present(diagnostic))then
            diagnostic=issue
        else
            call show_studio_diagnostic(s,issue,5500,'edit_patch')
        end if
        if(len(error)>0.or.created==0)return
        if(splitting)then
            message='Split '//name//' at '//parameter_directions(axis:axis)//' = '//number_text(lower)
        else
            message='Extracted '//parameter_directions(axis:axis)//' range from '//name
        end if
        call finish_patch_tool(s,kind,axis,message)
    end procedure apply_patch_range

    module procedure run_geometry_input
        use forcad_studio_command_registry, only: command_visual,command_enabled
        use forcad_studio_geometry_fit, only: bezier_output_count
        integer :: i,n,shape_uvw(3)
        logical :: extracting,fitting
        character(:),allocatable :: error,title

        if(.not.command_enabled(command,workspace_command_context(s)))return
        extracting=command==bezier_command
        fitting=any(command==[fit_bspline_command,fit_nurbs_command])
        if(extracting)then
            ! A single element can fit even when a full decomposition cannot.
            call bezier_output_count(s%document,s%entity_kind,s%live_scene%variant,1,n,error,shape_uvw)
            if(len(error)>0)then
                call s%status%showMessage(error,5500,warning=.true.)
                return
            end if
            n=product(shape_uvw)
        end if
        associate(visual=>command_visual(command,'',0))
            title=trim(visual%caption)
        end associate
        associate(r=>s%refinement)
            r%active=.true.
            r%loading=.true.
            call clear_refinement_marks(s)
            r%command=command
            r%document=s%document%document_revision
            r%input_frame=s%document%frames%active
            r%assembly=0
            r%axis=0
            r%kind=0
            r%patch=0
            r%revision=document_undo_stamp(s%document)
            if(fitting.or.extracting.or.command==sketch_edge_command)then
                r%kind=s%entity_kind
                r%patch=s%live_scene%variant
                r%revision=s%document%patches%patch_revision(r%kind,r%patch)
            end if
            do i=0,3
                call r%direction(i)%hide()
            end do
            call r%member%hide()
            call r%affected%hide()
            call r%divisions_label%hide()
            call r%divisions%hide()
            call r%value_label%hide()
            call r%value%hide()
            call r%steps_label%setVisible(extracting)
            call r%steps%setVisible(extracting)
            call r%summary%hide()
            call r%geometry_input%clear()
            call r%geometry_input%setVisible(.not.extracting)
            call r%source_action%show()
            call r%action%setEnabled(.true.)
            if(extracting)then
                call r%steps_label%setText('Element')
                call r%steps%setPrefix('')
                call r%steps%setRange(1,n)
                call r%steps%setValue(1)
                call r%steps%setFixedWidth(110)
                call r%steps%setEnabled(.true.)
                call r%steps%setAccessibleName('Bézier element')
                call set_status_hint(r%steps,'One-based element index · U varies fastest, then V and W')
                call r%action%setText('Extract')
                call r%source_action%setText('All ('//integer_text(n)//')')
                call r%source_action%setVisible(n>1)
                call set_status_hint(r%source_action,'Extract all nonempty spans in one edit')
            else
                call r%geometry_input%setAccessibleName(title//' · Data')
                call r%source_action%setText('Open JSON…')
                call set_status_hint(r%source_action,'Use a geometry data file instead of the inline input')
                if(fitting)then
                    call r%action%setText('Fit')
                    call r%geometry_input%setPlaceholderText('Counts, then parameters and coordinates per row, or JSON')
                    call set_status_hint(r%geometry_input,'Paste counts first, then one row per sample, U fastest. '// &
                        'Separate rows with line breaks or semicolons.')
                else
                    call r%action%setText('Create')
                    call r%geometry_input%setPlaceholderText('Paste a JSON object')
                    call set_status_hint(r%geometry_input,title//' · Omit target to use the current selection')
                end if
            end if
            call set_status_hint(r%action,title//' · Enter to finish · Esc to leave')
            r%loading=.false.
            call sync_tool_row(s)
            if(extracting)then
                call focus_exact_input(r%steps)
            else
                call r%geometry_input%setFocus()
            end if
        end associate
    end procedure run_geometry_input

    subroutine geometry_source_action(data)
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s

        s=>callback_workspace(data)
        if(.not.associated(s))return
        if(s%refinement%input_frame<0.or..not.refinement_current(s))return
        call submit_geometry_input(s,.true.)
    end subroutine geometry_source_action

    subroutine submit_geometry_input(s,alternate)
        use forcad_studio_operations, only: activate_command
        use forcad_studio_ai_transport, only: read_text
        use forcad_studio_system_memory, only: operation_memory_budget
        use forcad_studio_command_registry, only: command_visual
        use forcad_studio_mcp_inspection, only: design_revision
        use qt, only: QJsonDocument,QJsonDocument_fromJson,QJsonObject
        type(studio_t),target,intent(inout) :: s
        logical,intent(in) :: alternate
        type(QJsonDocument) :: file
        type(QJsonObject) :: args,result
        character(:),allocatable :: path,payload,title
        integer(int64) :: project,revision
        integer :: command,frame,limit,id
        logical :: valid

        associate(r=>s%refinement)
            command=r%command
            frame=r%input_frame
            if(command==bezier_command)then
                args=QJsonObject()
                if(.not.alternate)call args%insert('element',r%steps%value())
            else
                limit=int(min(int(huge(1)-1,int64),operation_memory_budget()/8))
                if(alternate)then
                    project=r%document
                    revision=r%revision
                    id=r%patch
                    associate(visual=>command_visual(command,'',0))
                        title=trim(visual%caption)
                    end associate
                    path=QFileDialog_getOpenFileName(title,filter='Geometry data (*.json)',parent=s%window)
                    if(len(path)==0)return
                    ! An open file chooser runs a nested Qt event loop.
                    if(.not.refinement_current(s).or.r%command/=command.or.r%document/=project.or.r%input_frame/=frame &
                        .or.r%patch/=id.or.r%revision/=revision)return
                    payload=read_text(path,limit)
                else
                    payload=r%geometry_input%text()
                end if
                if(len(payload)==0.or.len(payload)>limit)then
                    call s%status%showMessage('Supply readable geometry data that fits available memory.',5500,warning=.true.)
                    return
                end if
                file=QJsonDocument_fromJson(payload)
                valid=file%isObject()
                if(valid)args=file%object()
                call file%delete()
                if(.not.valid)then
                    if(.not.alternate.and.any(command==[fit_bspline_command,fit_nurbs_command]))then
                        if(.not.sample_table(s,payload,args))then
                            call s%status%showMessage('Enter counts, then parameter and point rows, or a JSON object.',5500,warning=.true.)
                            return
                        end if
                    else
                        call s%status%showMessage('Supply one JSON object containing geometry data.',5500,warning=.true.)
                        return
                    end if
                end if
                if(args%contains('target'))then
                    call args%delete()
                    call s%status%showMessage('Select the source in Studio and omit target from the data.',5500,warning=.true.)
                    return
                end if
                if(any(command==[sketch_command,sketch_edge_command]).and..not.args%contains('design_revision'))then
                    call args%insert('design_revision',design_revision(s))
                end if
                if(r%kind==0.and.frame>0.and..not.args%contains('frame'))call args%insert('frame',s%document%frames%name_at(frame))
            end if
        end associate
        call activate_command(s,command,args,result)
        if(.not.result%boolValue('ok'))then
            call s%status%showMessage(result%stringValue('error'),6500,warning=.true.)
        else
            call cancel_refinement(s%callback)
            if(command==sketch_command.or.command==sketch_edge_command)then
                call s%status%showMessage(result%stringValue('summary'),5500)
            else if(command==bezier_command)then
                call s%status%showMessage('Extracted Bézier patches · '//integer_text(result%intValue('created_count'))// &
                    ' · Ctrl+Z to undo',5500)
            else if(result%contains('max_residual'))then
                call s%status%showMessage('Fit converged · '//integer_text(result%intValue('sample_count'))// &
                    ' samples · Max residual '//number_text(result%doubleValue('max_residual'))//' '//result%stringValue('unit'),5500)
            end if
        end if
        call args%delete()
        call result%delete()
    end subroutine submit_geometry_input

    ! Convert spreadsheet rows to the same input as a file or Assistant request.
    ! The command and Core still own grid, basis, solver and memory checks.
    logical function sample_table(s,text,args) result(valid)
        use qt, only: QJsonArray,QJsonObject
        use forcad_studio_patch, only: patch_inspection
        use forcad_studio_parameter_editor, only: parse_parameter_row
        use forcad_studio_system_memory, only: operation_memory_budget
        type(studio_t),intent(inout) :: s
        character(*),intent(in) :: text
        type(QJsonObject),intent(out) :: args
        type(QJsonArray) :: counts,params,points,row
        type(patch_inspection) :: patch
        character(*),parameter :: space=' '//achar(9),breaks=';'//achar(10)//achar(13)
        integer :: rank,i,j,k,n,pos,endpos,cols
        real(dp),allocatable :: values(:)

        valid=.false.
        if(len(text)>operation_memory_budget()/64)return
        rank=s%refinement%kind
        call s%document%patches%inspect(rank,s%refinement%patch,patch,0,0,0,0)
        if(.not.patch%valid)return
        cols=rank+patch%coordinate_count
        allocate(values(cols))
        counts=QJsonArray()
        params=QJsonArray()
        points=QJsonArray()
        pos=1
        n=0
        do while(pos<=len(text))
            i=verify(text(pos:),space//breaks)
            if(i==0)then
                pos=len(text)+1
                exit
            end if
            pos=pos+i-1
            j=scan(text(pos:),breaks)
            endpos=merge(pos+j-2,len(text),j>0)
            k=parse_parameter_row(s%widgets%interval_validator,text(pos:endpos),values)
            if(k/=merge(rank,cols,n==0))exit
            if(n==0)then
                call counts%appendDoubles(values(:rank))
            else
                row=QJsonArray()
                call row%appendDoubles(values(:rank))
                call params%append(row)
                call row%delete()
                row=QJsonArray()
                call row%appendDoubles(values(rank+1:))
                call points%append(row)
                call row%delete()
            end if
            n=n+1
            pos=endpos+2
        end do
        valid=n>1.and.pos>len(text)
        if(valid)then
            args=QJsonObject()
            call args%insert('counts',counts)
            call args%insert('parameters',params)
            call args%insert('points',points)
        end if
        call counts%delete()
        call params%delete()
        call points%delete()
    end function sample_table

    module procedure run_extract_edge
        use forcad_studio_selection, only: pick_edge
        use forcad_studio_geometry_ops, only: commit_patch_edge
        type(selection_target_t) :: target
        type(debug) :: issue
        character(:), allocatable :: error
        integer :: created

        target=primary_workspace_target(s)
        if(.not.target%is_patch_feature().or.target%feature/=pick_edge.or.s%selection%count()>1)return
        call commit_patch_edge(s%document,target%rank,target%id,target%item,created,error,issue)
        call show_studio_diagnostic(s,issue,6500,'edit_patch')
        if(len(error)>0.and.issue%ok)call show_patch_issue(s,2051,error,6500,'Select one surface or volume edge.')
        if(len(error)==0)call finish_patch_tool(s,1,1,'Extracted edge')
    end procedure run_extract_edge

    module procedure run_extract_face
        type(debug) :: issue
        character(:),allocatable :: error
        integer :: source,axis,side,created
        real(dp) :: parameter

        if(.not.s%live_scene%valid.or.s%selected_multipatch>0.or.s%selected_mesh>0.or.s%entity_kind/=3)return
        source=s%live_scene%variant
        side=0
        if(all(s%viewport_feature(:3)==[3,source,pick_face]))side=s%viewport_feature(4)
        if(side<1.or.side>6)then
            side=choose_patch_direction(s,3,source,s%document%patches%patch_name(3,source),extract_face_command)
            if(side==0)return
        end if
        axis=(side+1)/2
        parameter=s%live_scene%bounds(2-mod(side,2),axis)
        call apply_patch_section(s,axis,parameter,created,error,issue)
        call show_studio_diagnostic(s,issue,6500,'edit_patch')
        if(len(error)>0.and.issue%ok)call show_patch_issue(s,2051,error,6500,'Select an active surface or volume and choose a section in its domain.')
    end procedure run_extract_face

    integer function choose_patch_direction(s,kind,source,name,command) result(choice)
        use forcad_studio_command_registry,only: command_visual
        type(studio_t),intent(inout) :: s
        integer,intent(in) :: kind,source,command
        character(*),intent(in) :: name
        character(5),parameter :: sides(6)=[character(5) :: 'U min','U max','V min','V max','W min','W max']
        type(QMenu) :: menu
        type(QAction) :: options(6),chosen
        type(QPoint) :: at
        integer :: i,n
        integer(int64) :: revision,document_revision
        character(:),allocatable :: label,hint

        document_revision=s%document%document_revision
        revision=s%document%patches%patch_revision(kind,source)
        n=merge(6,kind,command==extract_face_command)
        associate(visual=>command_visual(command,'',0))
            menu=QMenu(visual%caption,s%window)
            call register_status_menu(menu)
            do i=1,n
                if(command==extract_face_command)then
                    label=sides(i)//' · '//number_text(s%live_scene%bounds(2-mod(i,2),(i+1)/2))
                    hint='Extract the '//sides(i)//' face of '//name
                else
                    label='Reverse '//parameter_directions(i:i)
                    hint='Reverse the '//parameter_directions(i:i)//' direction of '//name
                end if
                options(i)=workspace_action(menu,label,visual%glyph,hint)
                call menu%addAction(options(i))
            end do
        end associate
        at=QCursor_pos()
        chosen=menu%exec(at%x,at%y)
        choice=0
        do i=1,n
            if(c_associated(chosen%ptr,options(i)%ptr))choice=i
        end do
        call menu%delete()
        if(choice==0)return
        ! The popup processes events. A command may have replaced the active project or patch.
        if(s%document%document_revision==document_revision.and.s%live_scene%valid.and.s%entity_kind==kind.and. &
            s%live_scene%variant==source.and.s%selection%count()<=1.and.s%selected_mesh==0.and.s%selected_multipatch==0)then
            if(s%document%patches%patch_revision(kind,source)==revision)then
                if(command==extract_face_command.or.can_restructure_patch(s))return
            end if
        end if
        choice=0
        call s%status%showMessage('The active patch changed. Choose the direction again.',5500)
    end function choose_patch_direction

    module procedure apply_patch_section
        type(debug) :: issue
        integer :: kind,source
        character(:), allocatable :: name,message

        created=0
        error='Select one surface or volume to extract a section.'
        if(.not.s%live_scene%valid.or.s%selected_multipatch>0.or.s%selected_mesh>0.or.s%selection%count()>1)return
        kind=s%entity_kind
        source=s%live_scene%variant
        name=s%document%patches%patch_name(kind,source)
        call commit_patch_section(s%document,kind,source,axis,parameter,created,error,issue)
        if(present(diagnostic))then
            diagnostic=issue
        else
            call show_studio_diagnostic(s,issue,5500,'edit_patch')
        end if
        if(len(error)>0.or.created==0)return
        message='Extracted '//parameter_directions(axis:axis)//' = '//number_text(parameter)//' from '//name
        call finish_patch_tool(s,kind-1,1,message)
    end procedure apply_patch_section

    subroutine show_patch_issue(s,code,error,duration,suggestion)
        type(studio_t), intent(inout) :: s
        integer, intent(in) :: code,duration
        character(*), intent(in) :: error,suggestion
        type(debug) :: issue
        character(128) :: summary

        summary='The selected patch cannot be edited in the current workspace.'
        if(len_trim(error)<=len(summary).and.index(error,new_line('a'))==0)summary=error
        call issue%set(code=code,category='workspace',location='edit_patch',message=summary, &
            suggestion=suggestion,severity=debug_error)
        call show_studio_diagnostic(s,issue,duration,'edit_patch',error)
        call refresh_studio_diagnostics(s)
    end subroutine show_patch_issue

    subroutine finish_patch_tool(s,kind,axis,message)
        type(studio_t),intent(inout),target :: s
        integer,intent(in) :: kind,axis
        character(*),intent(in) :: message

        call on_transform_exit(s)
        s%selected_control=0
        s%knot_axis=axis
        s%live_scene%valid=.false.
        call rebuild_project_tree(s)
        call select_patch(s,kind,reveal=.false.)
        call s%status%showMessage(message//' · Ctrl+Z to undo',6500)
    end subroutine finish_patch_tool

    module procedure apply_inline_interval
        real(dp)::lower,upper
        integer::axis

        if(.not.s%live_scene%valid.or.s%selected_multipatch>0.or.s%selected_mesh>0.or.s%selection%count()>1)return
        axis=s%knot_axis
        if(any(s%widgets%interval_context/=[s%entity_kind,s%live_scene%variant,axis]).or. &
            s%widgets%interval_document/=s%document%document_revision.or. &
            s%widgets%interval_revision/=s%document%patches%patch_revision(s%entity_kind,s%live_scene%variant))then
            call refresh_inline_interval(s)
            call s%status%showMessage('The selected interval changed. Review the current bounds.',5000)
            return
        end if
        if(.not.parse_parameter_number(s%widgets%interval_validator,s%widgets%interval_lower%text(),lower))then
            call s%widgets%interval_lower%setFocus()
            call s%status%showMessage('Enter a finite lower bound.',5500)
            return
        end if
        if(.not.parse_parameter_number(s%widgets%interval_validator,s%widgets%interval_upper%text(),upper))then
            call s%widgets%interval_upper%setFocus()
            call s%status%showMessage('Enter a finite upper bound.',5500)
            return
        end if
        call apply_parameter_interval(s,axis,lower,upper)
    end procedure apply_inline_interval

    subroutine apply_parameter_interval(s,axis,lower,upper)
        type(debug) :: issue
        type(studio_t), intent(inout), target :: s
        integer, intent(in) :: axis
        real(dp), intent(in) :: lower,upper
        character(:), allocatable :: error
        logical :: changed

        call s%document%patches%commit_interval(s%entity_kind,axis,lower,upper,changed,error,s%live_scene%variant,issue)
        call show_studio_diagnostic(s,issue,5500,'edit_patch')
        if(issue%has_error())return
        if(len(error)>0)then
            call show_patch_issue(s,2052,error,5500,'Choose an active patch and edit the interval in its current direction.')
            return
        end if
        if(.not.changed)return
        s%live_scene%valid=.false.
        call select_entity(s,s%entity_kind)
        call s%status%showMessage(parameter_directions(axis:axis)//' parameter interval updated',5000)
    end subroutine apply_parameter_interval

    module procedure build_refinement_bar
        use forcad_studio_theme,only: studio_style_primary
        type(QHBoxLayout) :: row
        type(QButtonGroup) :: buttons
        type(QWidget) :: choices
        type(QPushButton) :: dismiss
        type(QtfEventFilter) :: keys
        integer :: i

        associate(r=>s%refinement)
            r%bar=QWidget(parent)
            call r%bar%setObjectName('studioPatchRefinement')
            call r%bar%setProperty('liveTool',.true.)
            row=QHBoxLayout(r%bar)
            call tool_row(row)
            call row%setSpacing(4)
            r%member=QComboBox(r%bar)
            call r%member%setAccessibleName('Starting patch')
            call set_status_hint(r%member,'Starting patch · Refinement follows the connected parameter directions')
            call r%member%setSizePolicy(QSizePolicy_Ignored,QSizePolicy_Fixed)
            call r%member%setMinimumWidth(88)
            call r%member%setMaximumWidth(195)
            call row%addWidget(r%member,1)
            call r%member%currentIndexChanged%connect(change_refinement_member,s%callback)
            choices=parameter_direction_buttons(r%bar,3,1,'studioRefineAxis',buttons,change_refinement_axis,s%callback,include_all=.true.)
            call choices%findChild('studioRefineAxisAll',r%direction(0))
            do i=1,3
                call choices%findChild('studioRefineAxis'//parameter_directions(i:i),r%direction(i))
            end do
            call choices%setSizePolicy(QSizePolicy_Fixed,QSizePolicy_Fixed)
            call row%addWidget(choices)
            r%divisions_label=QLabel('Divisions')
            call row%addWidget(r%divisions_label)
            r%divisions=QSpinBox(r%bar)
            call r%divisions%setAccessibleName('Divisions per span')
            call set_status_hint(r%divisions,'Divisions per existing span · 1 keeps the current spans')
            call r%divisions%setFixedSize(72,26)
            call row%addWidget(r%divisions)
            keys=QtfEventFilter(r%divisions)
            call keys%keyPressEvent%connect(refinement_key,s%callback)
            r%steps_label=QLabel('Degree')
            call row%addWidget(r%steps_label)
            r%steps=QSpinBox(r%bar)
            call r%steps%setFixedSize(66,26)
            call row%addWidget(r%steps)
            keys=QtfEventFilter(r%steps)
            call keys%keyPressEvent%connect(refinement_key,s%callback)
            call connect_notification(r%steps%valueChanged,refresh_refinement,s%callback)
            r%summary=QLabel('')
            call r%summary%setObjectName('studioToolCaption')
            call set_status_hint(r%summary,'Current and requested degree on the selected axis')
            call row%addWidget(r%summary)
            r%value_label=QLabel('Tolerance')
            call row%addWidget(r%value_label)
            r%value=QLineEdit(parent=r%bar)
            call tool_field(r%value)
            call r%value%setMaxLength(48)
            call connect_notification(r%value%textChanged,refresh_refinement,s%callback)
            call row%addWidget(r%value)
            keys=QtfEventFilter(r%value)
            call keys%keyPressEvent%connect(refinement_key,s%callback)
            r%affected=QComboBox(r%bar)
            call r%affected%setAccessibleName('Affected patches and directions')
            call set_status_hint(r%affected,'Check each patch and its mapped parameter direction')
            call r%affected%setFixedWidth(113)
            call row%addWidget(r%affected)
            r%update_timer=QTimer(r%bar)
            call r%update_timer%setSingleShot(.true.)
            call r%update_timer%timeout%connect(show_linked_directions,s%callback)
            r%geometry_input=QLineEdit(parent=r%bar)
            call r%geometry_input%setFixedHeight(26)
            call r%geometry_input%setMaxLength(huge(1)-1)
            call row%addWidget(r%geometry_input,1)
            keys=QtfEventFilter(r%geometry_input)
            call keys%keyPressEvent%connect(refinement_key,s%callback)
            r%source_action=QPushButton('',r%bar)
            call r%source_action%setFixedHeight(26)
            call r%source_action%clicked%connect(geometry_source_action,s%callback)
            call row%addWidget(r%source_action)
            r%action=QPushButton('',r%bar)
            call r%action%setFixedHeight(26)
            call studio_style_primary(r%action)
            call r%action%clicked%connect(commit_refinement,s%callback)
            call row%addWidget(r%action)
            call row%addStretch()
            dismiss=QPushButton('',r%bar)
            call dismiss%setAccessibleName('Close patch refinement')
            call set_status_hint(dismiss,'Close patch refinement without changing the patch · Esc')
            call s%strip%add_exit(dismiss,exit_refinement)
            call dismiss%clicked%connect(cancel_refinement,s%callback)
            call tool_shortcuts(r%bar,s%callback,cancel_refinement)
            call layout%addWidget(r%bar)
            call r%bar%hide()
        end associate
    end procedure build_refinement_bar

    module procedure run_refinement
        integer :: i,axis
        logical :: reducing,refining,joined,inserting

        inserting=command==insert_assembly_knot_command
        joined=inserting.or.command==elevate_assembly_degree_command
        if(s%selected_mesh>0.or.s%selection%count()>1)return
        if(joined)then
            if(s%selected_multipatch<1.or.s%selected_multipatch>count_multipatches(s%document%multipatches))return
            associate(g=>s%document%multipatches%groups(s%selected_multipatch))
                if(.not.allocated(g%native).or..not.allocated(g%definition%members))return
                if(size(g%definition%members)==0)return
            end associate
        else if(.not.s%live_scene%valid.or.s%selected_multipatch>0)then
            return
        end if
        reducing=command==reduce_degree_command
        refining=command==refine_command
        if(reducing.and..not.can_reduce_degree(s))return
        associate(r=>s%refinement)
            r%active=.true.
            r%loading=.true.
            r%command=command
            r%assembly=s%selected_multipatch
            r%input_frame=-1
            call r%geometry_input%hide()
            call r%source_action%hide()
            call r%steps%show()
            call r%member%clear()
            call r%member%setVisible(joined)
            call r%affected%setVisible(joined)
            call r%summary%setVisible(.not.joined)
            if(joined)then
                associate(group=>s%document%multipatches%groups(r%assembly)%definition)
                    r%kind=group%kind
                    r%patch=group%members(1)
                    do i=1,size(group%members)
                        call r%member%addItem(s%document%patches%patch_name(r%kind,group%members(i)))
                    end do
                end associate
                r%revision=document_undo_stamp(s%document)
            else
                r%kind=s%entity_kind
                r%patch=s%live_scene%variant
                r%revision=s%document%patches%patch_revision(r%kind,r%patch)
            end if
            r%document=s%document%document_revision
            r%max_steps=-1
            r%axis=-1
            axis=merge(1,max(1,min(r%kind,s%knot_axis)),joined)
            if(reducing.and.s%live_scene%degree(axis)==0)axis=maxloc(s%live_scene%degree(:r%kind),dim=1)
            do i=1,3
                call r%direction(i)%setVisible(i<=r%kind)
                call r%direction(i)%setEnabled(.not.reducing.or.s%live_scene%degree(i)>0)
            end do
            call r%direction(0)%setVisible(refining.and.r%kind>1)
            call r%direction(axis)%setChecked(.true.)
            call r%divisions_label%setVisible(refining)
            call r%divisions%setVisible(refining)
            call r%value_label%setVisible(reducing.or.inserting)
            call r%value%setVisible(reducing.or.inserting)
            call r%steps_label%show()
            call r%steps%setFixedWidth(66)
            call r%steps_label%setText('Degree')
            call r%steps%setPrefix(merge('-','+',reducing))
            if(inserting)then
                call r%steps_label%setText('Copies')
                call r%steps%setPrefix('')
                call r%steps%setAccessibleName('Knot copies')
                call set_status_hint(r%steps,'Number of copies of the knot to insert')
                call r%value_label%setText('Knot')
                call r%value%setAccessibleName('Knot value')
                call r%action%setText('Insert')
            else if(reducing)then
                call r%value_label%setText('Tolerance')
                call r%value%setText('1e-10')
                call r%value%setAccessibleName('Error tolerance in model units')
                call set_status_hint(r%value,'Maximum total change in model units · Fewer steps may meet the tolerance')
                call r%steps%setAccessibleName('Degree decrease')
                call set_status_hint(r%steps,'Number of degrees to remove within the tolerance')
                call r%action%setText('Reduce')
            else
                call r%steps%setAccessibleName('Degree increase')
                call set_status_hint(r%steps,'Degree increase before span subdivision')
                if(refining)then
                    call r%action%setText('Refine')
                else
                    call r%action%setText('Elevate')
                end if
            end if
            call set_status_hint(r%action,r%action%text()//' · Enter to finish · Esc to leave')
            r%loading=.false.
            if(inserting)call resize_tool_labels(s)
            call change_refinement_axis(axis-1,s%callback)
            call sync_tool_row(s)
            if(inserting)then
                call focus_exact_input(r%value)
            else if(refining)then
                call focus_exact_input(r%divisions)
            else
                call focus_exact_input(r%steps)
            end if
        end associate
    end procedure run_refinement

    subroutine change_refinement_member(index,data)
        integer,intent(in) :: index
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s
        integer :: axis

        s=>callback_workspace(data)
        if(.not.associated(s).or.index<0)return
        associate(r=>s%refinement)
            if(r%loading.or.r%assembly==0.or..not.refinement_current(s))return
            r%patch=s%document%multipatches%groups(r%assembly)%definition%members(index+1)
            r%max_steps=-1
            axis=r%axis
            r%axis=-1
            call change_refinement_axis(axis-1,data)
        end associate
    end subroutine

    subroutine change_refinement_axis(index,data)
        integer,intent(in) :: index
        class(*),optional,intent(inout) :: data
        type(studio_t),pointer :: s
        integer :: axis
        real(dp) :: bounds(2)
        logical :: initial,refining

        s=>callback_workspace(data)
        if(.not.associated(s))return
        if(.not.refinement_current(s))return
        associate(r=>s%refinement)
            axis=mod(index+1,4)
            if(r%loading.or.axis==r%axis.or.axis>r%kind)return
            refining=r%command==refine_command
            if(axis==0.and..not.refining)return
            initial=r%axis<0
            r%axis=axis
            r%loading=.true.
            ! Compute limits once per requested direction, never during a redraw.
            if(r%assembly>0)call set_status_hint(r%member,'Starting patch · '//r%member%currentText())
            if(r%command==insert_assembly_knot_command)then
                if(multipatch_refinement_bounds(s%document,r%assembly,r%patch,axis,bounds))then
                    r%max_steps(axis)=huge(1)
                    call r%value%setText(number_text(0.5_dp*bounds(1)+0.5_dp*bounds(2)))
                    call set_status_hint(r%value,'Interior knot between '//number_text(bounds(1))//' and '//number_text(bounds(2)))
                else
                    r%max_steps(axis)=0
                    call r%value%clear()
                end if
            else if(r%max_steps(axis)<0)then
                if(r%command==reduce_degree_command)then
                    r%max_steps(axis)=s%live_scene%degree(axis)
                else if(refining)then
                    call s%document%patches%refinement_limits(r%kind,axis,r%max_divisions(axis),r%max_steps(axis),r%patch)
                else
                    call s%document%patches%refinement_limits(r%kind,axis,max_steps=r%max_steps(axis),patch_id=r%patch)
                end if
            end if
            call r%divisions%setRange(1,r%max_divisions(axis))
            call r%steps%setRange(merge(0,1,refining.or.r%max_steps(axis)==0),r%max_steps(axis))
            call r%steps%setEnabled(r%max_steps(axis)>0)
            call r%action%setEnabled(refining.or.r%max_steps(axis)>0)
            if(initial)then
                call r%divisions%setValue(2)
                call r%steps%setValue(merge(0,1,refining))
            end if
            r%loading=.false.
            call refresh_refinement(data)
        end associate
    end subroutine

    subroutine refresh_refinement(data)
        class(*),optional,intent(inout) :: data
        type(studio_t),pointer :: s
        integer :: degree,target

        s=>callback_workspace(data)
        if(.not.associated(s))return
        associate(r=>s%refinement)
            if(.not.r%active.or.r%loading.or.r%input_frame>=0)return
            if(r%assembly>0)then
                call clear_refinement_marks(s)
                call r%action%setEnabled(r%max_steps(r%axis)>0)
                if(r%action%isEnabled())call r%update_timer%start(120)
                return
            end if
            call r%summary%setVisible(r%axis>0)
            if(r%axis<=0)return
            degree=s%live_scene%degree(r%axis)
            target=degree+merge(-1,1,r%command==reduce_degree_command)*r%steps%value()
            call r%summary%setText(integer_text(degree)//' → '//integer_text(target))
        end associate
    end subroutine

    ! Read the same fields for the delayed interface highlight and the final edit.
    subroutine linked_refinement(s,error,plan,changed,diagnostic)
        type(debug), optional, intent(out) :: diagnostic
        type(studio_t),intent(inout) :: s
        character(:),allocatable,intent(out) :: error
        type(multipatch_refinement_plan_t),optional,intent(out) :: plan
        logical,optional,intent(out) :: changed
        real(dp),allocatable :: knot
        integer :: steps

        associate(r=>s%refinement)
            if(r%command==insert_assembly_knot_command)then
                allocate(knot)
                if(.not.parse_parameter_number(s%widgets%interval_validator,r%value%text(),knot))then
                    error='Enter a finite knot inside the parameter range.'
                    return
                end if
            end if
            steps=r%steps%value()
            if(present(plan))then
                call plan_multipatch_refinement(s%document,r%assembly,r%patch,r%axis,steps,plan,error,knot,diagnostic)
            else if(present(changed))then
                call commit_multipatch_refinement(s%document,r%assembly,r%patch,r%axis,steps,error,changed,knot,diagnostic)
            end if
        end associate
    end subroutine

    subroutine show_linked_directions(data)
        type(debug) :: issue
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s
        type(multipatch_refinement_plan_t) :: plan
        character(:),allocatable :: error,label
        integer :: i,id,axis,visible,total

        s=>callback_workspace(data)
        if(.not.associated(s))return
        if(s%refinement%assembly==0.or..not.refinement_current(s))return
        call linked_refinement(s,error,plan=plan,diagnostic=issue)
        if(len(error)>0)then
            call s%refinement%action%setEnabled(.false.)
            if(issue%has_error())then
                call show_studio_diagnostic(s,issue,4500,'edit_patch')
            else
                call s%status%showMessage(error,4500,warning=.true.)
            end if
            return
        end if
        s%refinement_preview_kind=plan%kind
        allocate(s%refinement_preview_patches(maxval(plan%rows%member)),source=.false.)
        visible=0
        do i=1,size(plan%rows)
            id=plan%rows(i)%member
            if(s%refinement_preview_patches(id))cycle
            s%refinement_preview_patches(id)=.true.
            if(scene_patch_drawn(s,plan%kind,id))visible=visible+1
        end do
        total=count(s%refinement_preview_patches)
        call s%refinement%affected%addItem(integer_text(total)//' affected')
        do i=1,size(plan%rows)
            id=plan%rows(i)%member
            axis=plan%rows(i)%axis
            label=s%document%patches%patch_name(plan%kind,id)//' · '//parameter_directions(axis:axis)
            if(plan%inserting)label=label//' = '//number_text(plan%rows(i)%knot)
            call s%refinement%affected%addItem(label//' · +'//integer_text(plan%steps))
        end do
        call s%surface%update()
        label=integer_text(total)//' affected · '//integer_text(size(plan%rows))//' directions'
        if(visible>0)label=label//' · Outlined in amber'
        if(visible<total)label=label//' · '//integer_text(total-visible)//' hidden'
        call s%status%showMessage(label,4500)
    end subroutine

    subroutine refinement_key(event,data)
        type(QKeyEvent),intent(in) :: event
        class(*),optional,intent(inout) :: data
        if(.not.any(event%key()==[Qt_Key_Return,Qt_Key_Enter,Qt_Key_Escape]))return
        call event%accept()
        if(event%isAutoRepeat())return
        if(event%key()==Qt_Key_Escape)then
            call cancel_refinement(data)
        else
            call commit_refinement(data)
        end if
    end subroutine

    subroutine cancel_refinement(data)
        class(*),optional,intent(inout) :: data
        type(studio_t),pointer :: s

        s=>callback_workspace(data)
        if(.not.associated(s))return
        s%refinement%active=.false.
        call clear_refinement_marks(s)
        call sync_tool_row(s)
        call s%surface%setFocus()
    end subroutine

    subroutine commit_refinement(data)
        type(debug) :: issue
        class(*),optional,intent(inout) :: data
        type(studio_t),pointer :: s
        integer :: axis,accepted,steps,degree
        real(dp) :: tolerance,bound
        logical :: changed,reducing,valid
        character(:),allocatable :: error,message

        s=>callback_workspace(data)
        if(.not.associated(s))return
        associate(r=>s%refinement)
            if(.not.r%active.or.r%loading.or..not.r%action%isEnabled())return
            valid=refinement_current(s)
            if(valid.and.r%assembly==0.and.r%kind>0)valid=s%document%patches%active_id(r%kind)==r%patch
            if(.not.valid)then
                call cancel_refinement(data)
                call s%status%showMessage('The active patch changed. Start the operation again.',5000)
                return
            end if
            if(r%input_frame>=0)then
                call submit_geometry_input(s,.false.)
                return
            end if
            axis=r%axis
            steps=r%steps%value()
            if(r%assembly>0)then
                call linked_refinement(s,error,changed=changed,diagnostic=issue)
                call show_studio_diagnostic(s,issue,5500,'edit_patch')
                if(issue%has_error())return
                if(len(error)>0)then
                    call show_patch_issue(s,2053,error,5500,'Check the connected members and choose a compatible refinement.')
                    return
                end if
                call cancel_refinement(data)
                if(.not.changed)return
                s%live_scene%valid=.false.
                call refresh_inspector(s)
                call refresh_knot_table(s)
                call repaint_all(s)
                call s%status%showMessage('Multipatch refined · Ctrl+Z to undo',5000)
                return
            else if(r%command==refine_command)then
                call edit_document_degree(s%document,r%kind,r%patch,axis,'refine',steps,r%divisions%value(),0.0_dp, &
                    accepted,bound,changed,error,issue)
                if(.not.changed.and.len(error)==0)error='Increase the divisions or degree to refine the patch.'
                message='Patch refined'
            else
                reducing=r%command==reduce_degree_command
                tolerance=0.0_dp
                if(reducing)then
                    valid=parse_parameter_number(s%widgets%interval_validator,r%value%text(),tolerance)
                    if(.not.valid)then
                        call s%status%showMessage('Enter a finite, nonnegative tolerance in model units.',5500,warning=.true.)
                        call focus_exact_input(r%value)
                        return
                    end if
                end if
                degree=s%live_scene%degree(axis)
                call edit_document_degree(s%document,r%kind,r%patch,axis,trim(merge('reduce_degree ','elevate_degree',reducing)), &
                    steps,1,tolerance,accepted,bound,changed,error,issue)
                message=parameter_directions(axis:axis)//' degree '//integer_text(degree)//' → '// &
                    integer_text(degree+merge(-accepted,accepted,reducing))
                if(accepted<steps)message=message//' · '//integer_text(accepted)//' of '//integer_text(steps)//' steps'
                if(reducing)message=message//' · Error bound '//compact_scalar(bound)//' model units'
            end if
            call show_studio_diagnostic(s,issue,5500,'edit_patch')
            if(issue%has_error().or.(issue%has_warning().and..not.changed))return
            if(len(error)>0)then
                call show_patch_issue(s,2054,error,5500,'Check the active patch and the requested refinement.')
                return
            end if
            call cancel_refinement(data)
            if(axis>0)s%knot_axis=axis
            s%live_scene%valid=.false.
            call select_entity(s,r%kind)
            call s%status%showMessage(message//' · Ctrl+Z to undo',6000)
        end associate
    end subroutine

    module procedure run_knot_values_editor
        character::direction
        integer::axis

        if(.not.can_remove_knot(s,any_direction=.true.))return
        axis=s%knot_axis
        if(.not.edit_single_patch_knot_values(s,s%entity_kind,axis,s%live_scene%variant))return
        s%live_scene%valid=.false.
        call select_entity(s,s%entity_kind)
        direction=parameter_directions(axis:axis)
        call s%status%showMessage(direction//' knot values updated',5000)
    end procedure run_knot_values_editor

    module procedure on_knot_interaction
        type(debug) :: issue
        integer::row,created
        character(:),allocatable :: text

        if(operation=='Split at ruler')then
            if(s%selection%count()>1)then
                call show_patch_issue(s,2048,'Select just one patch to split.',4500,'Clear the selection and pick the patch again.')
                return
            end if
            call apply_patch_range(s,s%knot_axis,value,value,.true.,created,text,diagnostic=issue)
            call show_studio_diagnostic(s,issue,5500,'edit_patch')
            if(len(text)>0.and.issue%ok)call show_patch_issue(s,2048,text,5500,'Clear the selection and pick the patch again.')
            return
        end if
        if(operation=='Select knot tool')then
            call sync_controls(s)
            call refresh_domain_readout(s)
            call s%domain%update()
            return
        end if
        if(len(error)>0)then
            call show_patch_issue(s,2055,error,5500,'Check the selected knot and its permitted range.')
            return
        end if
        if(changed)then
            s%live_scene%valid=.false.
            call select_entity(s,s%entity_kind)
        end if
        if(.not.allocated(s%live_knot_groups))return
        row=findloc(s%live_knot_groups,value,dim=1)-1
        if(row>=0)call s%knot_table%setCurrentCell(row,1)
        if(changed)then
            call s%status%showMessage(operation,4000)
        else
            text=knot_status_text(s)
            if(len(text)>0)call s%status%showMessage(text,3800,record=.false.)
        end if
    end procedure on_knot_interaction

    module procedure can_restructure_patch

        allowed=s%live_scene%valid.and.s%selected_multipatch==0
        if(allowed)allowed=.not.s%document%in_multipatch(s%entity_kind,s%live_scene%variant)
    end procedure can_restructure_patch
end submodule forcad_studio_ui_patch_tools
