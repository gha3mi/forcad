! Native command finder for presentation actions already provided by ForCAD Studio.
module studio_command_finder
    use studio_command_registry, only: command_context, commands, search_commands
    use studio_theme, only: studio_frame_edge, studio_active_edge, studio_selected_fill, studio_style_primary
    use qt, only: QDialog, QDialog_Accepted, QDialogButtonBox, QDialogButtonBox_AcceptRole, &
        QDialogButtonBox_Cancel, QHBoxLayout, QKeyEvent, QLabel, QLineEdit, QListWidget, QPushButton, &
        QStackedWidget, Qt_AlignCenter, Qt_Key_Down, Qt_Key_Enter, Qt_Key_Return, Qt_Key_Up, Qt_NoModifier, &
        QtfEventFilter, QVBoxLayout, QWidget
    implicit none(type, external)
    private
    public :: find_studio_command

    type :: finder_state
        type(QDialog) :: dialog
        type(QListWidget) :: results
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

        state%context=context
        state%dialog = QDialog(parent)
        call state%dialog%setObjectName('studioCommandFinder')
        call state%dialog%setWindowTitle('Find command')
        call state%dialog%setMinimumSize(480,330)
        call state%dialog%resize(530,410)
        call state%dialog%setStyleSheet( &
            'QLineEdit#studioCommandQuery { min-height:32px; padding:3px 10px; }'// &
            'QLineEdit#studioCommandQuery:focus { border-color:'//studio_active_edge//'; }'// &
            'QListWidget#studioCommandResults, QLabel#studioCommandEmpty {'// &
            'background:#151f29; border:1px solid '//studio_frame_edge//'; padding:5px; }'// &
            'QListWidget#studioCommandResults::item { padding:7px 9px; }'// &
            'QListWidget#studioCommandResults::item:hover:!selected { background:#243541; }'// &
            'QListWidget#studioCommandResults::item:selected { background:'//studio_selected_fill//'; color:#f0f8fa; }')
        layout = QVBoxLayout(state%dialog)
        call layout%setContentsMargins(18,16,18,16)
        call layout%setSpacing(10)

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
        state%results = QListWidget(state%views)
        call state%results%setObjectName('studioCommandResults')
        call state%results%setAccessibleName('Matching commands')
        call state%results%setMouseTracking(.true.)
        empty = QLabel('No available commands match this search.',state%views)
        call empty%setObjectName('studioCommandEmpty')
        call empty%setAlignment(Qt_AlignCenter)
        call state%views%addWidget(state%results)
        call state%views%addWidget(empty)
        call layout%addWidget(state%views,1)

        footer = QHBoxLayout()
        keys = QLabel('↑ ↓ Select  ·  Enter Run  ·  Esc Close')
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
        call state%results%currentRowChanged%connect(update_run_button,state)
        call state%results%itemDoubleClicked%connect(pick_row,state)
        call buttons%accepted%connect(pick_current,state)
        call buttons%rejected%connect(cancel,state)
        query_keys = QtfEventFilter(query)
        result_keys = QtfEventFilter(state%results)
        call query_keys%keyPressEvent%connect(on_query_key,state)
        call result_keys%keyPressEvent%connect(on_result_key,state)
        call filter_commands('',state)
        call query%setFocus()

        command = 0
        if (state%dialog%exec()==QDialog_Accepted) command=state%selected_id
        call state%dialog%delete()
    end function find_studio_command

    subroutine filter_commands(input,data)
        character(len=*), intent(in) :: input
        class(*), intent(inout), optional :: data
        character(:), allocatable :: row_text
        integer, allocatable :: indices(:)
        integer :: i,j
        select type(state=>data)
        type is(finder_state)
            indices=search_commands(state%context,input)
            call state%results%clear()
            state%result_ids=0
            do j=1,size(indices)
                i=indices(j)
                row_text=trim(commands(i)%label)
                if(len_trim(commands(i)%shortcut)>0)row_text=row_text//'  ·  '//trim(commands(i)%shortcut)
                state%result_ids(j)=commands(i)%id
                call state%results%insertItem(j-1,row_text)
            end do
            call state%views%setCurrentIndex(merge(1,0,size(indices)==0))
            if (size(indices)>0.and.len_trim(input)>0) call state%results%setCurrentRow(0)
            call update_run_button(state%results%currentRow(),state)
        end select
    end subroutine filter_commands

    subroutine update_run_button(row,data)
        integer, intent(in) :: row
        class(*), intent(inout), optional :: data
        select type(state=>data)
        type is(finder_state)
            call state%run%setEnabled(row>=0.and.row<state%results%count())
        end select
    end subroutine update_run_button

    subroutine pick_row(row,data)
        integer, intent(in) :: row
        class(*), intent(inout), optional :: data
        select type(state=>data)
        type is(finder_state)
            if (row<0.or.row>=state%results%count()) return
            state%selected_id=state%result_ids(row+1)
            if (state%selected_id>0) call state%dialog%accept()
        end select
    end subroutine pick_row

    subroutine pick_current(data)
        class(*), intent(inout), optional :: data
        select type(state=>data)
        type is(finder_state)
            call pick_row(state%results%currentRow(),state)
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
            count=state%results%count()
            if (count==0) return
            row=state%results%currentRow()
            select case(event%key())
            case(Qt_Key_Up)
                call state%results%setCurrentRow(max(0,row-1))
            case(Qt_Key_Down)
                call state%results%setCurrentRow(min(count-1,row+1))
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
end module studio_command_finder
