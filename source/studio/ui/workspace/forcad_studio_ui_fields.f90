submodule(forcad_studio_ui) forcad_studio_ui_fields
    use qt, only: QJsonObject, QJsonArray, QSlider
    use forcad_core, only: diagnostic
    use forcad_studio_field_controls, only: sync_time_controls, update_field_history
    use forcad_studio_viewport_mesh, only: set_workspace_time
    use forcad_render, only: default_raster
    use forcad_studio_mcp_inspection, only: append_selection_target, max_scene_page
    use forcad_studio_operations, only: activate_command
    use forcad_studio_parameter_editor, only: parse_parameter_row
    use forcad_studio_state, only: sync_tool_row
    use forcad_studio_tool_style, only: tool_field, tool_row, tool_shortcuts, exit_fields
    use forcad_studio_workspace_select, only: selected_targets
    implicit none(type,external)

contains

    module procedure field_target
        item=primary_workspace_target(s)
        if(item%is_control())item%category=selection_patch
        item%part=0
        item%item=0
        item%feature=0
        if(item%is_mesh())then
            if(.not.s%document%mesh_valid(item%id))item=selection_target_t()
        end if
    end procedure field_target

    module procedure build_field_strip
        use forcad_studio_theme, only: studio_style_primary
        type(QHBoxLayout) :: row,box
        type(QPushButton) :: dismiss
        character(:),allocatable :: palettes(:)
        integer :: i

        associate(f=>s%field_tool)
            f%bar=QWidget(parent)
            call f%bar%setObjectName('studioFieldBar')
            call f%bar%setProperty('liveTool',.true.)
            row=QHBoxLayout(f%bar)
            call tool_row(row)
            f%source=QLabel('')
            call f%source%setTextFormat(Qt_PlainText)
            call row%addWidget(f%source)
            call add_choice(row,f%names,'Set or field')
            call f%names%currentIndexChanged%connect(choose_name,s)
            f%decimal=QRegularExpressionValidator(parameter_number_pattern,f%bar)
            call add_toggle(row,f%timeline,'Playback','Switch between display options and playback controls')
            call f%timeline%clicked%connect(toggle_timeline,s)
            f%playback=QWidget(f%bar)
            box=QHBoxLayout(f%playback)
            call tool_row(box)
            f%play=QPushButton('Play')
            call set_status_hint(f%play,'Play or pause recorded results')
            call f%play%clicked%connect(play_pause,s)
            call box%addWidget(f%play)
            f%step=QSpinBox(f%playback)
            call f%step%setAccessibleName('Recorded step')
            call f%step%setPrefix('Step ')
            call f%step%valueChanged%connect(seek_step,s)
            call box%addWidget(f%step)
            f%scrub=QSlider(Qt_Horizontal,f%playback)
            call f%scrub%setAccessibleName('Scrub recorded steps')
            call f%scrub%setProperty('viewportSlider',.true.)
            call f%scrub%setMinimumSize(54,24)
            call f%scrub%setMaximumWidth(240)
            call f%scrub%valueChanged%connect(seek_step,s)
            call box%addWidget(f%scrub,1)
            call add_text(box,f%time,'Time')
            call f%time%setValidator(f%decimal)
            call set_status_hint(f%time,'Seek to simulation time in seconds')
            call f%time%editingFinished%connect(seek_time,s)
            call box%addWidget(QLabel('s'))
            call add_text(box,f%speed,'Speed')
            call f%speed%setValidator(f%decimal)
            call f%speed%setMaximumWidth(66)
            call f%speed%editingFinished%connect(set_speed,s)
            call set_status_hint(f%speed,'Simulation seconds per second of playback')
            f%multiplier=QLabel('×')
            call box%addWidget(f%multiplier)
            call add_toggle(box,f%loop,'Loop','Restart at the first recorded step after the last')
            call add_toggle(box,f%interpolate,'Linear','Interpolate field components between recorded times')
            call add_toggle(box,f%follow,'Follow','Follow incoming live results')
            call f%loop%clicked%connect(change_mode,s)
            call f%interpolate%clicked%connect(change_mode,s)
            call f%follow%clicked%connect(change_mode,s)
            call row%addWidget(f%playback)

            f%sets=QWidget(f%bar)
            box=QHBoxLayout(f%sets)
            call tool_row(box)
            call add_text(box,f%title,'Set name')
            call add_choice(box,f%location,'Entity')
            call f%location%currentIndexChanged%connect(choose_location,s)
            call add_text(box,f%ids,'IDs')
            call f%ids%setMaximumWidth(240)
            call set_status_hint(f%ids,'One-based member IDs separated by spaces. Use cell IDs for sides.')
            call add_text(box,f%sides,'Local sides')
            call set_status_hint(f%sides,'Enter one local side for each cell ID, in the same order.')
            f%store=QPushButton('Create')
            call studio_style_primary(f%store)
            call f%store%clicked%connect(store_set,s)
            call box%addWidget(f%store)
            f%rename=QPushButton('Rename')
            call f%rename%clicked%connect(rename_set,s)
            call box%addWidget(f%rename)
            f%remove=QPushButton('')
            call f%remove%setIcon(line_icon(icon_delete))
            call f%remove%setAccessibleName('Remove set')
            call set_status_hint(f%remove,'Remove this named set. Its source is unchanged.')
            call f%remove%clicked%connect(remove_set,s)
            call box%addWidget(f%remove)
            call row%addWidget(f%sets)

            f%display=QWidget(f%bar)
            box=QHBoxLayout(f%display)
            call tool_row(box)
            call add_choice(box,f%component,'Component')
            call add_choice(box,f%palette,'Colormap')
            palettes=default_raster%field_palettes()
            do i=1,size(palettes)
                call f%palette%addItem(trim(palettes(i)))
            end do
            call add_choice(box,f%range,'Range')

            call add_text(box,f%lower,'Minimum',.true.)
            call add_text(box,f%upper,'Maximum',.true.)
            call add_choice(box,f%displacement,'Deformation')
            call add_text(box,f%scale,'Scale',.true.)
            call set_status_hint(f%scale,'Display displacement multiplier. Original coordinates stay unchanged.')
            call f%component%currentIndexChanged%connect(view_choice,s)
            call f%palette%currentIndexChanged%connect(view_choice,s)
            call f%range%currentIndexChanged%connect(view_choice,s)
            call f%displacement%currentIndexChanged%connect(view_choice,s)
            call row%addWidget(f%display)

            f%probe=QWidget(f%bar)
            box=QHBoxLayout(f%probe)
            call tool_row(box)
            f%row=QSpinBox(f%probe)
            call f%row%setAccessibleName('One-based entity ID')
            call f%row%valueChanged%connect(view_choice,s)
            call box%addWidget(f%row)
            call add_toggle(box,f%history,'History','Plot this result over recorded time')
            call f%history%clicked%connect(toggle_history,s)
            call add_choice(box,f%channel,'History component')
            call f%channel%currentIndexChanged%connect(choose_channel,s)
            f%values=QLabel('')
            call f%values%setTextFormat(Qt_PlainText)
            call box%addWidget(f%values)
            call row%addWidget(f%probe)
            call row%addStretch()
            dismiss=QPushButton('')
            call dismiss%setAccessibleName('Exit sets and results')
            call set_status_hint(dismiss,'Exit sets and results · Esc')
            call dismiss%clicked%connect(close_fields,s)
            call s%strip%add_exit(dismiss,exit_fields)
            call tool_shortcuts(f%bar,s,close_fields)
            call stack%addWidget(f%bar)
            call f%bar%hide()
        end associate
    contains
        subroutine add_toggle(layout,button,label,hint)
            type(QHBoxLayout),intent(inout) :: layout
            type(QPushButton),intent(out) :: button
            character(*),intent(in) :: label,hint
            button=QPushButton(label)
            call button%setCheckable(.true.)
            call set_status_hint(button,hint)
            call layout%addWidget(button)
        end subroutine

        subroutine add_choice(layout,combo,label)
            type(QHBoxLayout),intent(inout) :: layout
            type(QComboBox),intent(out) :: combo
            character(*),intent(in) :: label
            combo=QComboBox(s%field_tool%bar)
            call combo%setAccessibleName(label)
            call combo%setMaximumWidth(170)
            call layout%addWidget(combo)
        end subroutine

        subroutine add_text(layout,edit,label,numeric)
            type(QHBoxLayout),intent(inout) :: layout
            type(QLineEdit),intent(out) :: edit
            character(*),intent(in) :: label
            logical,optional,intent(in) :: numeric
            edit=QLineEdit(parent=s%field_tool%bar)
            call tool_field(edit)
            call edit%setAccessibleName(label)
            call edit%setPlaceholderText(label)
            if(present(numeric))then
                call edit%setValidator(s%field_tool%decimal)
                call edit%editingFinished%connect(update_view,s)
            end if
            call layout%addWidget(edit)
        end subroutine
    end procedure build_field_strip

    subroutine toggle_timeline(data)
        class(*),intent(inout),optional :: data
        select type(s=>data)
        type is(studio_t)
            call sync_time_controls(s)
        end select
    end subroutine

    subroutine choose_channel(index,data)
        integer,intent(in) :: index
        class(*),intent(inout),optional :: data
        if(index>=0)call toggle_history(data)
    end subroutine

    subroutine toggle_history(data)
        class(*),intent(inout),optional :: data
        select type(s=>data)
        type is(studio_t)
            if(.not.s%field_tool%syncing)call update_field_history(s)
        end select
    end subroutine

    recursive subroutine seek_step(index,data)
        integer,intent(in) :: index
        class(*),intent(inout),optional :: data
        type(diagnostic) :: issue
        type(studio_t),pointer :: s

        s=>callback_workspace(data)
        if(.not.associated(s))return
        if(.not.playback_active(s))return
        call set_workspace_time(s,issue,step=index)
        call show_time_error(s,issue)
    end subroutine

    subroutine seek_time(data)
        class(*),intent(inout),optional :: data
        real(dp) :: time
        type(diagnostic) :: issue
        type(studio_t),pointer :: s

        s=>callback_workspace(data)
        if(.not.associated(s))return
        if(.not.playback_active(s))return
        associate(f=>s%field_tool)
            if(.not.parse_parameter_number(f%decimal,f%time%text(),time))then
                call f%time%setText(number_text(s%document%timeline%time))
                return
            end if
        end associate
        call set_workspace_time(s,issue,time=time)
        call show_time_error(s,issue)
        call s%field_tool%time%setText(number_text(s%document%timeline%time))
    end subroutine

    subroutine set_speed(data)
        class(*),intent(inout),optional :: data
        real(dp) :: speed
        type(diagnostic) :: issue
        type(studio_t),pointer :: s

        s=>callback_workspace(data)
        if(.not.associated(s))return
        if(.not.playback_active(s))return
        associate(f=>s%field_tool)
            if(.not.parse_parameter_number(f%decimal,f%speed%text(),speed))then
                call f%speed%setText(number_text(s%document%timeline%speed))
                return
            end if
        end associate
        call set_workspace_time(s,issue,speed=speed)
        call show_time_error(s,issue)
        call s%field_tool%speed%setText(number_text(s%document%timeline%speed))
    end subroutine

    subroutine play_pause(data)
        class(*),intent(inout),optional :: data
        type(diagnostic) :: issue
        type(studio_t),pointer :: s

        s=>callback_workspace(data)
        if(.not.associated(s))return
        if(.not.playback_active(s))return
        call set_workspace_time(s,issue,playing=.not.s%document%timeline%playing)
        call show_time_error(s,issue)
    end subroutine

    subroutine change_mode(data)
        class(*),intent(inout),optional :: data
        type(diagnostic) :: issue
        type(studio_t),pointer :: s

        s=>callback_workspace(data)
        if(.not.associated(s))return
        if(.not.playback_active(s))return
        associate(f=>s%field_tool,t=>s%document%timeline)
            if(f%loop%isChecked().neqv.t%loop)then
                call set_workspace_time(s,issue,loop=f%loop%isChecked())
            else if(f%interpolate%isChecked().neqv.t%interpolate)then
                call set_workspace_time(s,issue,interpolate=f%interpolate%isChecked())
            else
                call set_workspace_time(s,issue,follow=f%follow%isChecked())
            end if
        end associate
        call show_time_error(s,issue)
    end subroutine

    logical function playback_active(s) result(active)
        type(studio_t),intent(in) :: s
        associate(f=>s%field_tool,t=>s%document%timeline)
            active=.not.f%syncing.and..not.s%updating.and.t%ready.and.f%command/=0.and.f%timeline%isChecked()
            if(active)active=f%document==s%document%document_revision.and.f%stamp==document_undo_stamp(s%document).and. &
                t%index==s%document%field_index(f%target)
        end associate
    end function

    subroutine show_time_error(s,issue)
        type(studio_t),intent(inout) :: s
        type(diagnostic),intent(in) :: issue
        if(issue%ok)return
        call s%status%showMessage(trim(issue%get_message()),4500,warning=.true.)
        call sync_time_controls(s)
    end subroutine

    subroutine close_fields(data)
        class(*),intent(inout),optional :: data
        select type(s=>data)
        type is(studio_t)
            s%field_tool%command=0
            call sync_tool_row(s)
            if(allocated(s%field_tool%chart_x))then
                deallocate(s%field_tool%chart_x,s%field_tool%chart_y)
                call repaint_interaction(s)
            end if
            call s%surface%setFocus()
        end select
    end subroutine

    module procedure open_field_tool
        integer :: i,k
        logical :: sets,display,current
        character(:),allocatable :: kind

        associate(f=>s%field_tool,v=>s%document%field_view)
            f%target=field_target(s)
            if(.not.f%target%is_whole())return
            k=s%document%field_index(f%target)
            sets=command==mesh_sets_command
            display=command==field_view_command
            if(.not.sets)then
                if(k==0)return
                if(s%document%fields%entries(k)%data%field_count()==0)return
            end if
            f%command=command
            f%document=s%document%document_revision
            f%stamp=document_undo_stamp(s%document)
            f%syncing=.true.
            kind='Multipatch'
            if(f%target%is_mesh())kind='Mesh'
            if(f%target%is_patch())kind=entity_name(f%target%rank)
            call f%source%setText(kind//' '//integer_text(f%target%id))
            call f%timeline%setChecked(.false.)
            call f%timeline%hide()
            call f%playback%hide()
            call f%history%setChecked(.false.)
            if(allocated(f%chart_x))then
                deallocate(f%chart_x,f%chart_y)
                call repaint_interaction(s)
            end if
            call f%source%show()
            call f%sets%setVisible(sets)
            call f%display%setVisible(display)
            call f%probe%setVisible(command==field_probe_command)
            call f%names%clear()
            if(sets)then
                call f%names%addItem('New set')
                if(k>0)then
                    associate(a=>s%document%fields%entries(k)%data)
                        do i=1,a%set_count()
                            call f%names%addItem(a%set_name(i))
                        end do
                    end associate
                end if
                call f%location%clear()
                if(f%target%is_mesh())then
                    call f%location%addItem('node')
                    call f%location%addItem('cell')
                    call f%location%addItem('side')
                else
                    call f%location%addItem('coefficient')
                    call f%location%addItem('element')
                end if
            else
                current=v%target%category==f%target%category.and.v%target%id==f%target%id.and. &
                    v%target%rank==f%target%rank.and.s%document%field_visible()
                call f%displacement%clear()
                call f%displacement%addItem('Undeformed')
                if(display)call f%names%addItem('Field off')
                associate(a=>s%document%fields%entries(k)%data)
                    do i=1,a%field_count()
                        call f%names%addItem(a%field_name(i))
                        if(any(a%field_location(i)==[character(11)::'node','coefficient']).and.a%components(i)<=3) then
                            call f%displacement%addItem(a%field_name(i))
                        end if
                    end do
                    if(current)call f%names%setCurrentIndex(a%field_id(v%name)-merge(0,1,display))
                end associate
                call f%palette%setCurrentText('viridis')
                call f%scale%setText('1')
                if(current)then
                    call f%palette%setCurrentText(v%palette)
                    call f%scale%setText(number_text(v%scale))
                    if(len(v%deformation)>0)call f%displacement%setCurrentText(v%deformation)
                    call f%lower%setText(number_text(v%lower))
                    call f%upper%setText(number_text(v%upper))
                end if
            end if
            call sync_tool_row(s)
            call configure_choice(s,.true.)
            f%syncing=.false.
            if(command==field_probe_command)call update_view(s)
            if(command==field_view_command)call sync_time_controls(s)
        end associate
    end procedure open_field_tool

    subroutine choose_name(index,data)
        integer,intent(in) :: index
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s

        s=>callback_workspace(data)
        if(.not.associated(s).or.index<0)return
        if(s%field_tool%syncing)return
        call sync_tool_row(s)
        if(s%field_tool%command==0)return
        s%field_tool%syncing=.true.
        call configure_choice(s,.false.)
        s%field_tool%syncing=.false.
        if(s%field_tool%command/=mesh_sets_command)call update_view(s)
    end subroutine

    subroutine configure_choice(s,opening)
        type(studio_t),intent(inout) :: s
        logical,intent(in) :: opening
        integer :: i,k,n,j,component,first
        integer,allocatable :: ids(:)
        type(selection_target_t),allocatable :: items(:)
        character(:),allocatable :: location

        associate(f=>s%field_tool,view=>s%document%field_view)
            k=s%document%field_index(f%target)
            i=f%names%currentIndex()
            select case(f%command)
            case(mesh_sets_command)
                call f%location%setEnabled(i==0)
                call f%store%setText(merge('Create ','Replace',i==0))
                call f%rename%setVisible(i>0)
                call f%remove%setVisible(i>0)
                call f%title%clear()
                call f%ids%clear()
                call f%sides%clear()
                call f%ids%setPlaceholderText('IDs')
                if(i==0)then
                    call selected_targets(s,items)
                    if(size(items)>0)then
                        if(all(items%is_cell()).and.all(items%id==f%target%id))then
                            allocate(ids(size(items)))
                            associate(mesh=>s%document%meshes(f%target%id))
                                do j=1,size(items)
                                    ids(j)=mesh%global_cell(items(j)%part,items(j)%item)
                                end do
                            end associate
                            call f%location%setCurrentText('cell')
                            call set_id_text(f%ids,ids)
                            if(all(items%feature>0))call set_id_text(f%sides,items%feature)
                        else if(all(items%is_control().or.items%is_shared_control()).and.all(items%id==f%target%id).and. &
                            all(items%rank==f%target%rank))then
                            call f%location%setCurrentText('coefficient')
                            call set_id_text(f%ids,items%item)
                        end if
                    end if
                else if(k>0)then
                    associate(a=>s%document%fields%entries(k)%data)
                        call f%title%setText(a%set_name(i))
                        call f%location%setCurrentText(trim(a%set_location(i)))
                        n=a%set_size(i)
                        if(n<=max_scene_page)then
                            call set_id_text(f%ids,[(a%set_member(i,j),j=1,n)])
                            if(a%set_location(i)=='side')call set_id_text(f%sides,[(a%set_side(i,j),j=1,n)])
                        else
                            call f%ids%setPlaceholderText(integer_text(n)//' members · replace all')
                        end if
                    end associate
                end if
                call f%sides%setVisible(f%location%currentText()=='side')
            case(field_view_command)
                call f%display%setVisible(i>0)
                if(i==0.or.k==0)return
                associate(a=>s%document%fields%entries(k)%data)
                    n=a%components(i)
                    call f%range%clear()
                    call f%range%addItem('Auto range')
                    call f%range%addItem('Fixed range')
                    if(a%is_transient(i).and..not.s%document%timeline%live)call f%range%addItem('Global range')
                end associate
                component=merge(1,0,n==1)
                if(opening)then
                    component=view%component
                    call f%range%setCurrentIndex(merge(0,1,view%automatic))
                    if(s%document%timeline%global_range.and.f%range%count()>2)call f%range%setCurrentIndex(2)
                end if
                call add_components(f%component,n,component)
                call sync_display_inputs(s)
            case(field_probe_command)
                if(k==0)return
                associate(a=>s%document%fields%entries(k)%data)
                    location=trim(a%field_location(i+1))
                    n=a%entity_count(location)
                    call f%history%setVisible(a%is_transient(i+1))
                    if(.not.a%is_transient(i+1))call f%history%setChecked(.false.)
                    component=merge(1,0,a%components(i+1)==1)
                    call add_components(f%channel,a%components(i+1),component)
                end associate
                first=1
                associate(t=>primary_workspace_target(s))
                    if(t%is_cell().and.location=='cell')first=s%document%meshes(t%id)%global_cell(t%part,t%item)
                    if((t%is_control().or.t%is_shared_control()).and.location=='coefficient')first=t%item
                end associate
                call f%row%setRange(1,n)
                call f%row%setPrefix(location//' ')
                call f%row%setValue(first)
            case default
                return
            end select
        end associate
    end subroutine

    subroutine add_components(choice,count,component)
        type(QComboBox),intent(inout) :: choice
        integer,intent(in) :: count,component
        integer :: i

        call choice%clear()
        call choice%addItem('Magnitude')
        do i=1,count
            call choice%addItem('Component '//integer_text(i))
        end do
        call choice%setCurrentIndex(component)
    end subroutine

    subroutine set_id_text(edit,ids)
        type(QLineEdit),intent(inout) :: edit
        integer,intent(in) :: ids(:)
        character(:),allocatable :: text
        allocate(character(max(1,12*size(ids))) :: text)
        write(text(:),'(*(i0,1x))')ids
        call edit%setText(trim(text))
        if(edit%text()/=trim(text))then
            call edit%clear()
            call edit%setPlaceholderText('Selection too long · enter IDs')
        end if
    end subroutine

    subroutine choose_location(index,data)
        integer,intent(in) :: index
        class(*),intent(inout),optional :: data
        select type(s=>data)
        type is(studio_t)
            if(index>=0)call s%field_tool%sides%setVisible(s%field_tool%location%currentText()=='side')
        end select
    end subroutine

    subroutine store_set(data)
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s
        s=>callback_workspace(data)
        if(.not.associated(s))return
        if(s%field_tool%names%currentIndex()==0)then
            call submit_set(s,'add')
        else
            call submit_set(s,'update')
        end if
    end subroutine

    subroutine rename_set(data)
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s
        s=>callback_workspace(data)
        if(associated(s))call submit_set(s,'rename')
    end subroutine

    subroutine remove_set(data)
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s
        s=>callback_workspace(data)
        if(associated(s))call submit_set(s,'remove')
    end subroutine

    subroutine submit_set(s,action)
        type(studio_t),intent(inout),target :: s
        character(*),intent(in) :: action
        type(QJsonObject) :: args
        logical :: valid

        call sync_tool_row(s)
        associate(f=>s%field_tool)
            if(f%command/=mesh_sets_command)return
            args=QJsonObject()
            call args%insert('action',action)
            if(action=='add')then
                call args%insert('location',f%location%currentText())
                call args%insert('name',trim(f%title%text()))
            else
                call args%insert('name',f%names%currentText())
                if(action=='rename')call args%insert('new_name',trim(f%title%text()))
            end if
            valid=.true.
            if(action=='add'.or.action=='update')then
                valid=insert_ids(args,'ids',f%ids%text(),f%decimal)
                if(valid.and.f%location%currentText()=='side')valid=insert_ids(args,'sides',f%sides%text(),f%decimal)
            end if
            if(valid)then
                call submit_fields(s,args)
            else
                call s%status%showMessage('Enter positive integer IDs separated by spaces.',4500,warning=.true.)
            end if
            call args%delete()
        end associate
    end subroutine

    logical function insert_ids(args,key,text,decimal) result(valid)
        type(QJsonObject),intent(inout) :: args
        character(*),intent(in) :: key,text
        type(QRegularExpressionValidator),intent(in) :: decimal
        real(dp),allocatable :: numbers(:)
        type(QJsonArray) :: values
        integer :: n

        allocate(numbers(len(text)))
        n=parse_parameter_row(decimal,text,numbers)
        valid=n>0
        if(.not.valid)return
        valid=all(numbers(:n)>=1.and.numbers(:n)<=huge(1).and.numbers(:n)==aint(numbers(:n)))
        if(.not.valid)return
        values=QJsonArray()
        call values%appendInts(int(numbers(:n)))
        call args%insert(key,values)
        call values%delete()
    end function

    subroutine sync_display_inputs(s)
        type(studio_t),intent(inout) :: s
        associate(f=>s%field_tool)
            call f%scale%setVisible(f%displacement%currentIndex()>0)
            call f%lower%setVisible(f%range%currentIndex()==1)
            call f%upper%setVisible(f%range%currentIndex()==1)
        end associate
    end subroutine

    subroutine view_choice(index,data)
        integer,intent(in) :: index
        class(*),intent(inout),optional :: data
        select type(s=>data)
        type is(studio_t)
            if(index>=0.and..not.s%field_tool%syncing)call update_view(data)
        end select
    end subroutine

    subroutine update_view(data)
        class(*),intent(inout),optional :: data
        type(studio_t),pointer :: s
        type(QJsonObject) :: args
        real(dp) :: lower,upper,scale
        logical :: valid

        s=>callback_workspace(data)
        if(.not.associated(s))return
        associate(f=>s%field_tool)
            if(f%syncing.or.s%updating)return
            call sync_tool_row(s)
            if(f%command/=field_view_command.and.f%command/=field_probe_command)return
            args=QJsonObject()
            valid=.true.
            if(f%command==field_probe_command)then
                call args%insert('name',f%names%currentText())
                call args%insert('row',f%row%value())
                call args%insert('include_sets',.true.)
            else if(f%names%currentIndex()==0)then
                call args%insert('name','')
            else
                call sync_display_inputs(s)
                call args%insert('name',f%names%currentText())
                ! Keep an explicitly selected IGA display mesh when changing the color or range.
                associate(v=>s%document%field_view)
                    if(v%target%category==f%target%category.and.v%target%id==f%target%id.and. &
                        v%target%rank==f%target%rank.and.s%document%field_visible())call args%insert('mesh_id',v%mesh)
                end associate
                call args%insert('component',f%component%currentIndex())
                call args%insert('palette',f%palette%currentText())
                if(f%range%currentIndex()==2)call args%insert('global_range',.true.)
                if(f%range%currentIndex()==1)then
                    valid=parse_parameter_number(f%decimal,f%lower%text(),lower)
                    if(valid)valid=parse_parameter_number(f%decimal,f%upper%text(),upper)
                    if(valid)then
                        call args%insert('lower',lower)
                        call args%insert('upper',upper)
                    end if
                end if
                if(f%displacement%currentIndex()>0)then
                    if(valid)valid=parse_parameter_number(f%decimal,f%scale%text(),scale)
                    if(valid)then
                        call args%insert('deformation',f%displacement%currentText())
                        call args%insert('scale',scale)
                    end if
                end if
            end if
            if(valid)then
                call submit_fields(s,args)
            else
                call s%status%showMessage('Enter finite range or scale values.',4500,warning=.true.)
            end if
            call args%delete()
        end associate
    end subroutine

    subroutine submit_fields(s,args)
        type(studio_t),intent(inout),target :: s
        type(QJsonObject),intent(inout) :: args
        type(QJsonArray) :: targets,values
        type(QJsonObject) :: item,result
        character(:),allocatable :: text
        integer :: i,command

        associate(f=>s%field_tool)
            targets=QJsonArray()
            call append_selection_target(targets,f%target)
            item=targets%objectAt(0)
            call args%insert('target',item)
            call item%delete()
            call targets%delete()
            command=f%command
            f%syncing=.true.
            call activate_command(s,command,args,result)
            if(.not.result%boolValue('ok'))then
                call s%status%showMessage(result%stringValue('error'),5000,warning=.true.)
                if(command==field_probe_command)call f%values%setText('')
            else if(command==mesh_sets_command)then
                call close_fields(s)
            else if(command==field_probe_command)then
                values=result%arrayValue('values')
                f%probe_components=values%size()
                text=''
                do i=0,values%size()-1
                    if(i>0)text=text//', '
                    text=text//compact_scalar(values%doubleAt(i))
                end do
                if(result%boolValue('has_more'))text=text//' …'
                text=trim(text//' '//result%stringValue('unit'))
                call values%delete()
                values=result%arrayValue('sets')
                f%memberships=''
                do i=0,values%size()-1
                    f%memberships=f%memberships//' · '//values%stringAt(i)
                end do
                if(result%intValue('set_count')>values%size())f%memberships=f%memberships//' …'
                call f%values%setText(text//f%memberships)
                call values%delete()
            else if(result%boolValue('enabled').and.result%boolValue('automatic'))then
                call f%lower%setText(number_text(result%doubleValue('lower')))
                call f%upper%setText(number_text(result%doubleValue('upper')))
            end if
            f%syncing=.false.
            if(command==field_probe_command)call update_field_history(s)
            call sync_time_controls(s)
            call result%delete()
        end associate
    end subroutine
end submodule forcad_studio_ui_fields
