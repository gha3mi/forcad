! The project table shares the Inspector column and the document's design.
! No retained copies of geometry and no evaluation on search or selection.
submodule(studio_ui) studio_ui_parameters
    use qt, only: QHeaderView,QHeaderView_Stretch,QHeaderView_ResizeToContents,QCompleter,Qt_CaseInsensitive
    use forcad_parameters, only: functions
    use studio_command_registry, only: lowercase
    use studio_parametric, only: describe_dimension,manage_parameter
    implicit none(type,external)

    character(6),parameter :: quantities(*)=[character(6)::'length','angle','number']
contains

    module procedure build_parameter_panel
        type(QVBoxLayout) :: box
        type(QHBoxLayout) :: row
        type(QHeaderView) :: header

        associate(v=>s%parameters)
            row=QHBoxLayout()
            v%inspect=QPushButton('Selection')
            v%parameters=QPushButton('Parameters')
            call v%inspect%setCheckable(.true.)
            call v%parameters%setCheckable(.true.)
            call v%inspect%setChecked(.true.)
            call row%addWidget(v%inspect,1)
            call row%addWidget(v%parameters,1)
            call layout%addLayout(row)
            v%inspector=QWidget()
            body=QVBoxLayout(v%inspector)
            call body%setContentsMargins(0,0,0,0)
            call layout%addWidget(v%inspector,1)
            v%page=QWidget()
            call v%page%setObjectName('studioProjectParameters')
            box=QVBoxLayout(v%page)
            call box%setContentsMargins(6,4,6,6)
            call box%setSpacing(6)
            call layout%addWidget(v%page,1)
            call v%page%hide()

            row=QHBoxLayout()
            v%search=QLineEdit()
            call v%search%setPlaceholderText('Find name or expression')
            call v%search%setClearButtonEnabled(.true.)
            call row%addWidget(v%search,1)
            v%scope=QComboBox()
            call v%scope%addItems([character(7)::'All','Driving','Derived'])
            call row%addWidget(v%scope)
            call box%addLayout(row)
            v%table=QTableWidget(0,3,v%page)
            call v%table%setObjectName('studioParameterTable')
            call v%table%setHorizontalHeaderLabels([character(10)::'Name','Expression','Value'])
            call v%table%setSelectionBehavior(QAbstractItemView_SelectRows)
            call v%table%setSelectionMode(QAbstractItemView_SingleSelection)
            call v%table%setAlternatingRowColors(.true.)
            header=v%table%verticalHeader()
            call header%hide()
            header=v%table%horizontalHeader()
            call header%setSectionResizeMode(0,QHeaderView_Stretch)
            call header%setSectionResizeMode(1,QHeaderView_Stretch)
            call header%setSectionResizeMode(2,QHeaderView_ResizeToContents)
            call box%addWidget(v%table,1)
            row=QHBoxLayout()
            v%add=QPushButton('New')
            v%copy=QPushButton('Duplicate')
            v%remove=QPushButton('Delete')
            call row%addWidget(v%add,1)
            call row%addWidget(v%copy,1)
            call row%addWidget(v%remove,1)
            call box%addLayout(row)

            v%caption=QLabel('')
            call v%caption%setObjectName('contextIdentity')
            call v%caption%setTextFormat(Qt_PlainText)
            call v%caption%setWordWrap(.true.)
            call box%addWidget(v%caption)
            row=QHBoxLayout()
            v%name=QLineEdit()
            call v%name%setPlaceholderText('Parameter name')
            call row%addWidget(v%name,1)
            v%quantity=QComboBox()
            call v%quantity%addItems([character(6)::'Length','Angle','Number'])
            call row%addWidget(v%quantity)
            call box%addLayout(row)
            v%expression=QLineEdit()
            call v%expression%setPlaceholderText('Value or expression')
            call set_status_hint(v%expression,'Edit the expression and press Enter to save.')
            v%completion=QCompleter(functions,v%expression)
            call v%completion%setCaseSensitivity(Qt_CaseInsensitive)
            call v%completion%setMaxVisibleItems(7)
            call v%expression%setCompleter(v%completion)
            row=QHBoxLayout()
            call row%addWidget(v%expression,1)
            v%fx=QComboBox()
            call v%fx%addItem('ƒx')
            call v%fx%addItems(functions)
            call v%fx%setAccessibleName('Insert function')
            call set_status_hint(v%fx,'Insert a function at the cursor. Press Enter in the expression to save.')
            call row%addWidget(v%fx)
            call box%addLayout(row)
            v%save=QPushButton('Create parameter')
            call box%addWidget(v%save)
            v%detail=QLabel('')
            call v%detail%setObjectName('contextDimensions')
            call v%detail%setTextFormat(Qt_PlainText)
            call v%detail%setWordWrap(.true.)
            call box%addWidget(v%detail)
            v%highlight=QPushButton('Select dependent geometry')
            call box%addWidget(v%highlight)
            call v%inspect%clicked%connect(select_inspector,s)
            call v%parameters%clicked%connect(select_parameters,s)
            call v%search%textChanged%connect(search_parameters,s)
            call v%scope%currentIndexChanged%connect(filter_parameters,s)
            call v%table%currentCellChanged%connect(select_parameter,s)
            call v%table%cellChanged%connect(edit_cell,s)
            call v%add%clicked%connect(new_parameter,s)
            call v%remove%clicked%connect(remove_parameter,s)
            call v%copy%clicked%connect(copy_parameter,s)
            call v%name%returnPressed%connect(focus_formula,s)
            call v%fx%currentIndexChanged%connect(insert_function,s)
            call v%expression%textEdited%connect(complete_expression,s)
            call v%expression%returnPressed%connect(save_parameter,s)
            call v%save%clicked%connect(save_parameter,s)
            call v%highlight%clicked%connect(highlight_users,s)
        end associate
    end procedure

    subroutine select_inspector(data)
        class(*),intent(inout),optional :: data
        select type(s=>data)
        type is(studio_t)
            call show_parameters(s,.false.)
        end select
    end subroutine

    subroutine select_parameters(data)
        class(*),intent(inout),optional :: data
        select type(s=>data)
        type is(studio_t)
            call show_parameters(s,.true.)
        end select
    end subroutine

    module procedure show_parameters
        associate(v=>s%parameters)
            v%active=visible
            call v%inspect%setChecked(.not.visible)
            call v%parameters%setChecked(visible)
            call v%inspector%setVisible(.not.visible)
            call v%page%setVisible(visible)
            if(.not.visible)return
            call refresh_parameters(s)
            if(v%creating)then
                call v%name%setFocus()
            else
                call v%search%setFocus()
            end if
        end associate
    end procedure

    module procedure refresh_parameters
        integer(int64) :: revision,state
        integer :: unit
        associate(v=>s%parameters,c=>s%document%patches)
            if(.not.v%active.or.v%binding)return
            if(.not.v%page%isVisible())return
            revision=0
            state=0
            if(allocated(c%design))then
                revision=c%design%model%revision()
                state=c%design%state
            end if
            unit=active_length_unit(s)
            if(v%document/=s%document%document_revision)then
                v%document=s%document%document_revision
                v%selected=0
                call reset_filter(s)
            else if(v%revision==revision.and.v%state==state.and.v%unit==unit)then
                return
            end if
            v%unit=unit
            v%revision=revision
            v%state=state
            call populate_table(s)
        end associate
    end procedure

    subroutine reset_filter(s)
        type(studio_t),intent(inout) :: s
        associate(v=>s%parameters)
            v%binding=.true.
            call v%search%clear()
            call v%scope%setCurrentIndex(0)
            v%binding=.false.
        end associate
    end subroutine

    subroutine search_parameters(text,data)
        character(*),intent(in) :: text
        class(*),intent(inout),optional :: data
        select type(s=>data)
        type is(studio_t)
            if(.not.s%parameters%binding)call filter_rows(s,text)
        end select
    end subroutine

    subroutine filter_parameters(index,data)
        integer,intent(in) :: index
        class(*),intent(inout),optional :: data
        select type(s=>data)
        type is(studio_t)
            if(index>=0.and..not.s%parameters%binding)call filter_rows(s,s%parameters%search%text())
        end select
    end subroutine

    ! The table already holds the expressions. Filter existing rows instead
    ! of allocating Qt objects and walking the design for each keystroke.
    subroutine filter_rows(s,text)
        type(studio_t),intent(inout) :: s
        character(*),intent(in) :: text
        type(QHeaderView) :: rows
        type(QTableWidgetItem) :: item
        character(:),allocatable :: search
        integer :: row,focus,scope
        logical :: hide
        associate(v=>s%parameters)
            v%binding=.true.
            scope=v%scope%currentIndex()
            search=lowercase(trim(adjustl(text)))
            rows=v%table%verticalHeader()
            focus=-1
            do row=0,v%table%rowCount()-1
                hide=.false.
                if(scope>0)then
                    item=v%table%item(row,2)
                    hide=item%data()/=scope
                end if
                if(.not.hide.and.len(search)>0)then
                    item=v%table%item(row,1)
                    hide=index(lowercase(v%words(size(functions)+row+1)),search)==0.and.index(lowercase(item%text()),search)==0
                end if
                if(rows%isSectionHidden(row).neqv.hide)call rows%setSectionHidden(row,hide)
                if(hide)cycle
                if(focus<0.or.v%ids(row+1)==v%selected)focus=row
            end do
            if(focus>=0)call v%table%setCurrentCell(focus,0)
            v%binding=.false.
            call edit_row(s,focus)
        end associate
    end subroutine

    subroutine populate_table(s)
        type(studio_t),intent(inout) :: s
        character(:),allocatable :: name,formula,value
        type(QTableWidgetItem) :: item
        integer :: i,n,k,row,width
        logical :: driving
        associate(v=>s%parameters,c=>s%document%patches)
            v%binding=.true.
            n=0
            if(allocated(c%design))n=c%design%model%definition_count()
            width=8
            k=0
            do i=1,n
                if(c%design%links(i)%kind/=0)cycle
                width=max(width,len(c%design%model%name(i)))
                k=k+1
            end do
            if(allocated(v%words))deallocate(v%words,v%ids)
            allocate(character(width)::v%words(k+size(functions)))
            allocate(v%ids(k))
            do i=1,size(functions)
                v%words(i)=trim(functions(lbound(functions,1)+i-1))//'('
            end do
            call v%table%setRowCount(k)
            row=0
            do i=1,n
                if(c%design%links(i)%kind/=0)cycle
                call describe_dimension(c,i,v%unit,name,formula,value,driving)
                v%words(size(functions)+row+1)=name
                v%ids(row+1)=i
                call update_cell(v%table,row,0,name)
                call update_cell(v%table,row,1,formula)
                call update_cell(v%table,row,2,value)
                item=v%table%item(row,2)
                call item%setData(merge(1,2,driving))
                row=row+1
            end do
            if(allocated(v%prefix))deallocate(v%prefix)
            call filter_rows(s,v%search%text())
        end associate
    end subroutine

    subroutine update_cell(table,row,column,text)
        type(QTableWidget),intent(inout) :: table
        integer,intent(in) :: row,column
        character(*),intent(in) :: text
        type(QTableWidgetItem) :: item
        item=table%item(row,column)
        if(item%isNull())then
            item=QTableWidgetItem(text)
            if(column==2)call item%setFlags(ior(Qt_ItemIsEnabled,Qt_ItemIsSelectable))
            call table%setItem(row,column,item)
        else if(item%text()/=text)then
            call item%setText(text)
        end if
    end subroutine

    subroutine select_parameter(row,column,previous_row,previous_column,data)
        integer,intent(in) :: row,column,previous_row,previous_column
        class(*),intent(inout),optional :: data
        select type(s=>data)
        type is(studio_t)
            if(s%parameters%binding.or.row<0.or.column<0)return
            if(row/=previous_row.or.column/=previous_column)call edit_row(s,row)
        end select
    end subroutine

    subroutine edit_row(s,row)
        type(studio_t),intent(inout) :: s
        integer,intent(in) :: row
        logical :: driving
        character(:),allocatable :: name,formula,value,detail
        integer,allocatable :: users(:)
        associate(v=>s%parameters,c=>s%document%patches)
            v%creating=row<0
            call v%copy%setEnabled(row>=0)
            call v%remove%setEnabled(row>=0)
            call v%name%setVisible(row<0)
            call v%quantity%setVisible(row<0)
            call v%save%setVisible(row<0)
            call v%detail%hide()
            call v%highlight%hide()
            if(row<0)then
                v%selected=0
                call v%table%setCurrentCell(-1,-1)
                call v%name%clear()
                call v%expression%clear()
                call v%caption%setText('New parameter')
                if(size(v%ids)>0.and.row==-1)call v%caption%setText('No matches · New parameter')
            else
                v%selected=v%ids(row+1)
                call describe_dimension(s%document%patches,v%selected,v%unit,name,formula,value,driving,detail)
                call v%caption%setText(name//'  ·  '//trim(merge('Driving','Derived',driving))//'  ·  '//value)
                call v%expression%setText(formula)
                call v%detail%setText(detail)
                call v%detail%setVisible(len(detail)>0)
                call c%design%model%dependencies(name,users=users)
                call v%highlight%setVisible(size(users)>0)
                call v%remove%setEnabled(size(users)==0)
                if(size(users)>0)then
                    call set_status_hint(v%remove,'Unlink dependent expressions before deleting this parameter.')
                else
                    call set_status_hint(v%remove,'Delete the selected parameter.')
                end if
            end if
            call update_completions(s,'')
        end associate
    end subroutine

    subroutine insert_function(index,data)
        integer,intent(in) :: index
        class(*),intent(inout),optional :: data
        character(:),allocatable :: text,token
        integer :: pos
        if(index<1.or.index>size(functions))return
        select type(s=>data)
        type is(studio_t)
            associate(v=>s%parameters)
                text=v%expression%text()
                pos=v%expression%intProperty('cursorPosition')
                if(pos<0.or.pos>len(text))return
                token=trim(functions(lbound(functions,1)+index-1))//'('
                call v%expression%setText(text(:pos)//token//')'//text(pos+1:))
                call v%fx%setCurrentIndex(0)
                call v%expression%setFocus()
                call v%expression%setProperty('cursorPosition',pos+len(token))
            end associate
        end select
    end subroutine

    subroutine complete_expression(text,data)
        character(*),intent(in) :: text
        class(*),intent(inout),optional :: data
        integer :: i
        select type(s=>data)
        type is(studio_t)
            i=scan(text,' +-*/(,)^',back=.true.)
            call update_completions(s,text(:i))
        end select
    end subroutine

    ! QCompleter substitutes the entire field. Keep the existing expression
    ! before the current identifier and rebuild the list only at token boundaries.
    subroutine update_completions(s,prefix)
        type(studio_t),intent(inout) :: s
        character(*),intent(in) :: prefix
        character(:),allocatable :: items(:)
        integer :: i
        associate(v=>s%parameters)
            if(allocated(v%prefix))then
                if(len(v%prefix)==len(prefix).and.v%prefix==prefix)return
            end if
            v%prefix=prefix
            allocate(character(len(prefix)+len(v%words))::items(size(v%words)))
            do i=1,size(items)
                items(i)=prefix//v%words(i)
            end do
            call v%completion%setItems(items)
        end associate
    end subroutine

    subroutine new_parameter(data)
        class(*),intent(inout),optional :: data
        select type(s=>data)
        type is(studio_t)
            call edit_row(s,-2)
            call s%parameters%name%setFocus()
        end select
    end subroutine

    subroutine focus_formula(data)
        class(*),intent(inout),optional :: data
        select type(s=>data)
        type is(studio_t)
            call s%parameters%expression%setFocus()
        end select
    end subroutine

    subroutine remove_parameter(data)
        class(*),intent(inout),optional :: data
        select type(s=>data)
        type is(studio_t)
            call commit_parameter(s,'delete',s%parameters%selected,'','')
        end select
    end subroutine

    subroutine copy_parameter(data)
        class(*),intent(inout),optional :: data
        integer :: i
        character(:),allocatable :: base,name
        select type(s=>data)
        type is(studio_t)
            associate(d=>s%document%patches%design,v=>s%parameters)
                if(v%selected<1)return
                base=d%model%name(v%selected)//'_copy'
                name=base
                i=1
                do while(d%model%id(name)>0)
                    i=i+1
                    name=base//integer_text(i)
                end do
                call commit_parameter(s,'duplicate',v%selected,name,'')
            end associate
        end select
    end subroutine

    subroutine save_parameter(data)
        class(*),intent(inout),optional :: data
        select type(s=>data)
        type is(studio_t)
            associate(v=>s%parameters)
                if(v%creating)then
                    call commit_parameter(s,'create',0,v%name%text(),v%expression%text())
                else
                    call commit_parameter(s,'set',v%selected,'',v%expression%text())
                end if
            end associate
        end select
    end subroutine

    subroutine edit_cell(row,column,data)
        integer,intent(in) :: row,column
        class(*),intent(inout),optional :: data
        type(QTableWidgetItem) :: cell
        select type(s=>data)
        type is(studio_t)
            associate(v=>s%parameters)
                if(v%binding.or.row<0.or.column<0.or.column>1)return
                cell=v%table%item(row,column)
                call commit_parameter(s,merge('rename','set   ',column==0),v%ids(row+1),cell%text(),cell%text(),.true.)
            end associate
        end select
    end subroutine

    subroutine commit_parameter(s,action,selected,name,formula,cell)
        type(studio_t),intent(inout) :: s
        character(*),intent(in) :: action,name,formula
        integer,intent(in),value :: selected
        logical,optional,intent(in) :: cell
        character(:),allocatable :: error
        logical :: changed
        integer :: id
        associate(v=>s%parameters)
            if(v%binding)return
            id=selected
            call manage_parameter(s%document,action,id,name,formula,quantities(v%quantity%currentIndex()+1),v%unit,changed,error)
            if(len(error)>0)then
                if(present(cell))call populate_table(s)
                call s%status%showMessage(error,5500,warning=.true.)
                return
            end if
            if(.not.changed)then
                call populate_table(s)
                return
            end if
            v%selected=id
            if(action=='create'.or.action=='duplicate')call reset_filter(s)
            call refresh_parameters(s)
            if(action=='set')s%live_scene%valid=.false.
            if(action=='rename')call rebuild_project_tree(s)
            call refresh_inspector(s)
            call sync_controls(s)
            if(action=='set')then
                call refresh_knot_table(s)
                call repaint_all(s)
            end if
        end associate
    end subroutine

    ! Follow the reverse graph once on demand, even if several paths converge.
    subroutine highlight_users(data)
        class(*),intent(inout),optional :: data
        type(selection_target_t),allocatable :: targets(:)
        integer,allocatable :: queue(:),users(:)
        logical,allocatable :: seen(:)
        integer :: i,j,id,n,last,total
        select type(s=>data)
        type is(studio_t)
            associate(c=>s%document%patches,d=>s%document%patches%design)
                if(s%parameters%selected<1)return
                n=d%model%definition_count()
                allocate(queue(n),targets(n))
                allocate(seen(n),source=.false.)
                queue(1)=s%parameters%selected
                seen(queue(1))=.true.
                i=1
                last=1
                total=0
                do while(i<=last)
                    id=queue(i)
                    associate(b=>d%links(id))
                        if(b%kind>0.and.b%variant>0)then
                            if(c%linked_feature(b%kind,b%variant)==id)then
                                total=total+1
                                targets(total)=selection_target_t(selection_patch,b%variant,b%kind)
                            end if
                        end if
                    end associate
                    call d%model%dependencies(d%model%name(id),users=users)
                    do j=1,size(users)
                        if(seen(users(j)))cycle
                        seen(users(j))=.true.
                        last=last+1
                        queue(last)=users(j)
                    end do
                    i=i+1
                end do
            end associate
            if(total>0)then
                call apply_workspace_selection_batch(s,targets(:total),selection_replace)
            else
                call s%status%showMessage('No linked geometry uses this parameter.',3000)
            end if
        end select
    end subroutine
end submodule studio_ui_parameters
