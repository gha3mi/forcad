! Native command finder for presentation actions already provided by ForCAD Studio.
module forcad_studio_command_finder
    use forcad_studio_command_registry, only: command_context, commands, search_commands, popup_label
    use forcad_studio_icons, only: line_icon
    use forcad_studio_status_hints, only: set_status_hint,watch_status_hint
    use forcad_studio_theme, only: dialog_layout,size_dialog, studio_frame_edge, studio_active_edge, studio_selected_fill, studio_style_primary
    use qt, only: QDialog, QDialog_Accepted, QDialogButtonBox, QDialogButtonBox_AcceptRole, &
        QDialogButtonBox_Cancel, QHBoxLayout, QKeyEvent, QLabel, QLineEdit, QPushButton, &
        QTableWidget, QTableWidgetItem, QHeaderView, QHeaderView_Stretch, QHeaderView_ResizeToContents, QIcon, &
        QAbstractItemView_NoEditTriggers, QAbstractItemView_SelectRows, QAbstractItemView_SingleSelection, Qt_AlignRight, Qt_AlignVCenter, &
        QStackedWidget, Qt_AlignCenter, Qt_Key_Down, Qt_Key_Enter, Qt_Key_Return, Qt_Key_Up, Qt_NoModifier, &
        QtfEventFilter, QVBoxLayout, QWidget
    implicit none(type, external)
    private
    public :: find_studio_command

    type :: finder_state
        type(QDialog) :: dialog
        type(QTableWidget) :: results
        type(QIcon) :: icons(maxval(commands%glyph))
        type(QStackedWidget) :: views
        type(QPushButton) :: run
        type(command_context) :: context
        integer :: result_ids(size(commands)) = 0
        integer :: selected_id = 0
    end type finder_state
contains
    integer function find_studio_command(parent,context) result(command)
        class(QWidget), intent(in) :: parent
        type(command_context), intent(in) :: context
        type(finder_state), target :: state
        type(QVBoxLayout) :: layout
        type(QHBoxLayout) :: footer
        type(QLineEdit) :: query
        type(QLabel) :: empty, keys, title
        type(QDialogButtonBox) :: buttons
        type(QtfEventFilter) :: query_keys, result_keys
        type(QHeaderView) :: columns
        integer :: i

        state%context=context
        state%dialog = QDialog(parent)
        call state%dialog%setObjectName('studioCommandFinder')
        call state%dialog%setWindowTitle('Find command')
        call state%dialog%setMinimumHeight(285)
        call state%dialog%setStyleSheet( &
            'QLineEdit#studioCommandQuery { min-height:32px; padding:3px 10px; }'// &
            'QLineEdit#studioCommandQuery:focus { border-color:'//studio_active_edge//'; }'// &
            'QTableWidget#studioCommandResults, QLabel#studioCommandEmpty {'// &
            'background:#151f29; border:1px solid '//studio_frame_edge//'; padding:5px; }'// &
            'QTableWidget#studioCommandResults::item { padding:2px 6px; border:0; }'// &
            'QTableWidget#studioCommandResults::item:hover:!selected { background:#243541; }'// &
            'QTableWidget#studioCommandResults::item:selected { background:'//studio_selected_fill//'; color:#f0f8fa; }')
        layout = QVBoxLayout(state%dialog)
        call dialog_layout(layout)

        title=QLabel('Find command',state%dialog)
        call title%setObjectName('studioDialogTitle')
        call layout%addWidget(title)
        query = QLineEdit(parent=state%dialog)
        call query%setObjectName('studioCommandQuery')
        call query%setAccessibleName('Search commands')
        call query%setPlaceholderText('Search by command name or shortcut')
        call query%setClearButtonEnabled(.true.)
        call layout%addWidget(query)

        state%views = QStackedWidget(state%dialog)
        state%results = QTableWidget(0,2,state%views)
        call state%results%setObjectName('studioCommandResults')
        call state%results%setAccessibleName('Matching commands')
        call state%results%setMouseTracking(.true.)
        call state%results%setHorizontalHeaderVisible(.false.)
        call state%results%setVerticalHeaderVisible(.false.)
        call state%results%setIconSize(17,17)
        call state%results%setEditTriggers(QAbstractItemView_NoEditTriggers)
        call state%results%setSelectionBehavior(QAbstractItemView_SelectRows)
        call state%results%setSelectionMode(QAbstractItemView_SingleSelection)
        call state%results%setShowGrid(.false.)
        call state%results%setWordWrap(.false.)
        columns=state%results%horizontalHeader()
        call columns%setSectionResizeMode(0,QHeaderView_Stretch)
        call columns%setSectionResizeMode(1,QHeaderView_ResizeToContents)
        call watch_status_hint(state%results)
        empty = QLabel('No available commands match this search.',state%views)
        call empty%setObjectName('studioCommandEmpty')
        call empty%setAlignment(Qt_AlignCenter)
        call state%views%addWidget(state%results)
        call state%views%addWidget(empty)
        call layout%addWidget(state%views,1)

        footer = QHBoxLayout()
        keys = QLabel('↑ ↓ Select  ·  Enter Run')
        call keys%setProperty('dialogRole','detail')
        call footer%addWidget(keys)
        call footer%addStretch()
        buttons = QDialogButtonBox(QDialogButtonBox_Cancel,state%dialog)
        state%run = buttons%addButton('Run',QDialogButtonBox_AcceptRole)
        call state%run%setObjectName('studioCommandRun')
        call studio_style_primary(state%run)
        call state%run%setDefault(.true.)
        call footer%addWidget(buttons)
        call layout%addLayout(footer)

        call query%textChanged%connect(filter_commands,state)
        call state%results%currentCellChanged%connect(update_run_button,state)
        call state%results%cellDoubleClicked%connect(pick_row,state)
        call buttons%accepted%connect(pick_current,state)
        call buttons%rejected%connect(cancel,state)
        query_keys = QtfEventFilter(query)
        result_keys = QtfEventFilter(state%results)
        call query_keys%keyPressEvent%connect(on_query_key,state)
        call result_keys%keyPressEvent%connect(on_result_key,state)
        call filter_commands('',state)
        call size_dialog(state%dialog,parent,510,404)
        call query%setFocus()

        command = 0
        if (state%dialog%exec()==QDialog_Accepted) command=state%selected_id
        call state%dialog%delete()
        do i=1,size(state%icons)
            call state%icons(i)%delete()
        end do
    end function find_studio_command

    subroutine filter_commands(input,data)
        character(len=*), intent(in) :: input
        class(*), intent(inout), optional :: data
        character(:), allocatable :: row_text
        integer, allocatable :: indices(:)
        type(QTableWidgetItem) :: cell
        integer :: i,j,glyph
        select type(state=>data)
        type is(finder_state)
            indices=search_commands(state%context,input)
            call state%results%setRowCount(0)
            call state%results%setRowCount(size(indices))
            state%result_ids=0
            do j=1,size(indices)
                i=indices(j)
                associate(entry=>commands(i))
                    row_text=trim(entry%caption)
                    ! Some captions rely on an enclosing menu (e.g. picking vs snapping to vertices).
                    if(len(row_text)==0.or.index(entry%key,'pick.')==1.or.index(entry%key,'view.snap-')==1.or. &
                       index(entry%key,'view.control-')==1.or.entry%key=='inspector.show')row_text=trim(entry%label)
                    state%result_ids(j)=entry%id
                    cell=QTableWidgetItem(popup_label(entry%id,row_text))
                    glyph=entry%glyph
                    if(glyph>0)then
                        ! Keep one high-DPI icon per glyph while searching, independent of keystroke count.
                        if(state%icons(glyph)%isNull())state%icons(glyph)=line_icon(glyph,pixels=64)
                        call cell%setIcon(state%icons(glyph))
                    end if
                    call set_status_hint(cell,trim(entry%label))
                    call state%results%setItem(j-1,0,cell)
                    cell=QTableWidgetItem(trim(entry%shortcut))
                    call cell%setTextAlignment(ior(Qt_AlignRight,Qt_AlignVCenter))
                    call set_status_hint(cell,trim(entry%label))
                    call state%results%setItem(j-1,1,cell)
                end associate
            end do
            call state%views%setCurrentIndex(merge(1,0,size(indices)==0))
            if (size(indices)>0.and.len_trim(input)>0) call state%results%setCurrentCell(0,0)
            call state%run%setEnabled(state%results%currentRow()>=0)
        end select
    end subroutine filter_commands

    subroutine update_run_button(row,column,previous_row,previous_column,data)
        integer,intent(in) :: row,column,previous_row,previous_column
        class(*),intent(inout),optional :: data
        select type(state=>data)
        type is(finder_state)
            if(row/=previous_row.or.column/=previous_column)call state%run%setEnabled(row>=0)
        end select
    end subroutine update_run_button

    subroutine pick_row(row,column,data)
        integer,intent(in) :: row,column
        class(*),intent(inout),optional :: data
        select type(state=>data)
        type is(finder_state)
            if(column<0.or.row<0.or.row>=state%results%rowCount())return
            state%selected_id=state%result_ids(row+1)
            if(state%selected_id>0)call state%dialog%accept()
        end select
    end subroutine pick_row

    subroutine pick_current(data)
        class(*), intent(inout), optional :: data
        select type(state=>data)
        type is(finder_state)
            call pick_row(state%results%currentRow(),state%results%currentColumn(),state)
        end select
    end subroutine pick_current

    subroutine cancel(data)
        class(*), intent(inout), optional :: data
        select type(state=>data)
        type is(finder_state)
            call state%dialog%reject()
        end select
    end subroutine cancel

    subroutine on_query_key(event,data)
        type(QKeyEvent), intent(in) :: event
        class(*), intent(inout), optional :: data
        integer :: row, count
        select type(state=>data)
        type is(finder_state)
            if (event%key()==Qt_Key_Return.or.event%key()==Qt_Key_Enter) then
                call on_result_key(event,state)
                return
            end if
            if (event%modifiers()/=Qt_NoModifier) return
            count=state%results%rowCount()
            if (count==0) return
            row=state%results%currentRow()
            select case(event%key())
            case(Qt_Key_Up)
                call state%results%setCurrentCell(max(0,row-1),0)
            case(Qt_Key_Down)
                call state%results%setCurrentCell(min(count-1,row+1),0)
            case default
                return
            end select
            call event%accept()
        end select
    end subroutine on_query_key

    subroutine on_result_key(event,data)
        type(QKeyEvent), intent(in) :: event
        class(*), intent(inout), optional :: data
        if (event%key()/=Qt_Key_Return.and.event%key()/=Qt_Key_Enter) return
        call event%accept()
        call pick_current(data)
    end subroutine on_result_key
end module forcad_studio_command_finder
